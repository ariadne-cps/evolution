/***************************************************************************
 *            test_enclosure_recombination.cpp
 *
 *  Copyright  2026  Luca Geretti
 *
 ****************************************************************************/

/*
 *  This file is part of Ariadne Evolution.
 *
 *  Ariadne Evolution is free software: you can redistribute it and/or modify
 *  it under the terms of the GNU General Public License as published by
 *  the Free Software Foundation, either version 3 of the License, or
 *  (at your option) any later version.
 *
 *  Ariadne Evolution is distributed in the hope that it will be useful,
 *  but WITHOUT ANY WARRANTY; without even the implied warranty of
 *  MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE. See the
 *  GNU General Public License for more details.
 *
 *  You should have received a copy of the GNU General Public License
 *  along with Ariadne Evolution. If not, see <https://www.gnu.org/licenses/>.
 */

/** @file tests/test_enclosure_recombination.cpp
 *  @brief Verify continuous union coverage, constraints and clock recombination.
 */

#include <limits>
#include <sstream>
#include <utility>

#include "algebra/sweeper.hpp"
#include "evolution/enclosure_recombiner.hpp"
#include "evolution/ordinary_recombination_configuration.hpp"
#include "function/taylor_function.hpp"
#include "logging/test_runner.hpp"
#include "threading/thread_manager.hpp"

#include "ariadne-testing.hpp"

using namespace Ariadne;

namespace {

// A separate implementation proves that the handle dispatches collection
// strategies, rather than always invoking the single-output free operation.
class SeparateEnclosureRecombiner : public EnclosureRecombinerInterface {
  public:
    SeparateEnclosureRecombiner* clone() const override { return new SeparateEnclosureRecombiner(*this); }
    EnclosureRecombinationResult recombine(const List<Enclosure>& enclosures,
                                           const EnclosureRecombinationContext& context) const override {
        EnclosureRecombinationResult result;
        for (SizeType index = 0; index != enclosures.size(); ++index) {
            auto source = enclosures[index];
            if (definitely(source.is_empty())) {
                result.discarded_sources.append(index);
                continue;
            }
            if (context.maximum_enclosure_radius())
                result.radius_limit_satisfied = result.radius_limit_satisfied && definitely(source.radius() <= *context.maximum_enclosure_radius());
            result.outputs.push_back({std::move(source), {index}});
        }
        return result;
    }
    OutputStream& _write(OutputStream& os) const override { return os << "SeparateEnclosureRecombiner()"; }
};

} // namespace

class TestEnclosureRecombination : public Testing::ContextFixture {
  public:
    using ContextFixture::ContextFixture;

  private:
    EnclosureConfiguration config{ValidatedFunctionPatchFactory(
        make_taylor_function_patch_factory(ThresholdSweeper<FloatDP>(dp, 1e-14)))};
    ExactBoxType domain{
        {-1, 1}
    };
    EffectiveScalarMultivariateFunction s = EffectiveScalarMultivariateFunction::coordinate(1u, 0u);
    const auto& factory() const { return config.function_factory(); }

    void expect_bounds(const UpperIntervalType& interval, double lower, double upper) {
        const auto actual_lower = interval.lower_bound().raw().get_d();
        const auto actual_upper = interval.upper_bound().raw().get_d();
        // Both inclusion and tightness matter: a large enclosing box cannot
        // pass the nonlinear-correlation and constrained-domain checks.
        ARIADNE_TESTING_PROVE(actual_lower <= lower);
        ARIADNE_TESTING_PROVE(actual_upper >= upper);
        ARIADNE_TESTING_PROVE(actual_lower >= lower - 1e-10);
        ARIADNE_TESTING_PROVE(actual_upper <= upper + 1e-10);
    }

    String description(const Enclosure& enclosure) {
        std::ostringstream stream;
        stream << enclosure;
        return stream.str();
    }

  public:
    void test_handle_dispatch_clone_lifetime_and_context() {
        auto handle = [] {
            SeparateEnclosureRecombiner implementation;
            const EnclosureRecombinerInterface& interface = implementation;
            return EnclosureRecombiner(interface);
        }();
        const auto copied = handle;
        Enclosure first(domain, EffectiveVectorMultivariateFunction{s, sqr(s)}, config);
        Enclosure second(domain, EffectiveVectorMultivariateFunction{s, sqr(s) + Real(1 / 4_q)}, config);
        const auto separate = copied.recombine({first, second}, EnclosureRecombinationContext(0.25_x));
        ARIADNE_TESTING_EXPECT_EQUAL(separate.outputs.size(), 2u);
        ARIADNE_TESTING_EXPECT_EQUAL(separate.outputs[0].source_indices, List<SizeType>({0u}));
        ARIADNE_TESTING_EXPECT_EQUAL(separate.outputs[1].source_indices, List<SizeType>({1u}));
        ARIADNE_TESTING_PROVE(!separate.radius_limit_satisfied);
        ARIADNE_TESTING_EXPECT_EQUAL(description(separate.outputs[0].enclosure), description(first));
        std::ostringstream stream;
        stream << handle;
        ARIADNE_TESTING_EXPECT_EQUAL(stream.str(), String("SeparateEnclosureRecombiner()"));
    }

    void test_reference_batch_provenance_and_empty_inputs() {
        Enclosure first(domain, EffectiveVectorMultivariateFunction{s, sqr(s)}, config);
        Enclosure second(domain, EffectiveVectorMultivariateFunction{s, sqr(s) + Real(1 / 4_q)}, config);
        auto empty = first;
        empty.new_zero_parameter_constraint(EffectiveScalarMultivariateFunction::constant(1u, Real(1)));
        ReferenceEnclosureRecombiner implementation;
        const EnclosureRecombiner handle(implementation);
        const auto result = handle.recombine({empty, first, second});
        ARIADNE_TESTING_EXPECT_EQUAL(result.outputs.size(), 1u);
        ARIADNE_TESTING_EXPECT_EQUAL(result.outputs.front().source_indices, List<SizeType>({1u, 2u}));
        ARIADNE_TESTING_EXPECT_EQUAL(result.discarded_sources, List<SizeType>({0u}));
        ARIADNE_TESTING_PROVE(result.radius_limit_satisfied);
        ARIADNE_TESTING_EXPECT_EQUAL(description(result.outputs.front().enclosure), description(Ariadne::recombine({first, second})));
        const auto none = handle.recombine({});
        ARIADNE_TESTING_EXPECT_EQUAL(none.outputs.size(), 0u);
        ARIADNE_TESTING_EXPECT_EQUAL(none.discarded_sources.size(), 0u);
        const auto exhausted = handle.recombine({empty, empty});
        ARIADNE_TESTING_EXPECT_EQUAL(exhausted.outputs.size(), 0u);
        ARIADNE_TESTING_EXPECT_EQUAL(exhausted.discarded_sources, List<SizeType>({0u, 1u}));
        ARIADNE_TESTING_PROVE(exhausted.radius_limit_satisfied);
        const auto singleton = handle.recombine({empty, first});
        ARIADNE_TESTING_EXPECT_EQUAL(singleton.outputs.front().source_indices, List<SizeType>({1u}));
        ARIADNE_TESTING_EXPECT_EQUAL(description(singleton.outputs.front().enclosure), description(first));
    }

    void test_shared_recombination_configuration_and_acceptance() {
        using EvolutionDetail::OrdinaryRecombinationConfiguration;
        using EvolutionDetail::recombination_rejection;
        using EvolutionDetail::RecombinationRejection;
        using Reason = RecombinationRejection;
        OrdinaryRecombinationConfiguration settings;
        ARIADNE_TESTING_EXPECT_EQUAL(settings.group_size(), 0u);
        ARIADNE_TESTING_PROVE(!settings.context().maximum_enclosure_radius());
        ARIADNE_TESTING_EXPECT_THROWS(std::invalid_argument, settings.set_group_size(1u));
        ARIADNE_TESTING_EXPECT_EQUAL(settings.group_size(), 0u);
        settings.set_group_size(4u);
        settings.set_context(EnclosureRecombinationContext(2.0_x));
        auto copy = settings;
        copy.set_group_size(0u);
        copy.set_context(EnclosureRecombinationContext{});
        ARIADNE_TESTING_EXPECT_EQUAL(settings.group_size(), 4u);
        ARIADNE_TESTING_REQUIRE(settings.context().maximum_enclosure_radius().has_value());
        ARIADNE_TESTING_EXPECT_EQUAL(settings.context().maximum_enclosure_radius()->get_d(), 2.0);
        ARIADNE_TESTING_EXPECT_EQUAL(copy.group_size(), 0u);
        ARIADNE_TESTING_PROVE(!copy.context().maximum_enclosure_radius());
        ARIADNE_TESTING_EXPECT_THROWS(std::invalid_argument, settings.set_group_size(1u));
        ARIADNE_TESTING_EXPECT_EQUAL(settings.group_size(), 4u);

        Enclosure first(domain, EffectiveVectorMultivariateFunction{s}, config);
        EnclosureRecombinationResult result;
        ARIADNE_TESTING_PROVE(recombination_rejection(result, 2u) == Reason::NO_REDUCTION);
        result.outputs.push_back({
            first, {0u, 1u}
        });
        ARIADNE_TESTING_PROVE(recombination_rejection(result, 1u) == Reason::NO_REDUCTION);
        ARIADNE_TESTING_PROVE(recombination_rejection(result, 2u) == Reason::NONE);
        result.discarded_sources.append(0u);
        ARIADNE_TESTING_PROVE(recombination_rejection(result, 2u) == Reason::DISCARDED_SOURCE);
        result.discarded_sources.clear();
        result.radius_limit_satisfied = false;
        ARIADNE_TESTING_PROVE(recombination_rejection(result, 2u) == Reason::RADIUS_LIMIT);
        result.radius_limit_satisfied = true;
        result.outputs.front().source_indices = {0u};
        ARIADNE_TESTING_PROVE(recombination_rejection(result, 2u) == Reason::INCOMPLETE_PROVENANCE);
        result.outputs.front().source_indices = {0u, 1u, 2u};
        ARIADNE_TESTING_PROVE(recombination_rejection(result, 2u) == Reason::INCOMPLETE_PROVENANCE);
        result.outputs.front().source_indices.clear();
        ARIADNE_TESTING_PROVE(recombination_rejection(result, 2u) == Reason::INCOMPLETE_PROVENANCE);
        // Several outputs may cover different portions of the same source.
        result.outputs.front().source_indices = {0u, 1u};
        result.outputs.push_back({
            first, {1u, 2u}
        });
        ARIADNE_TESTING_PROVE(recombination_rejection(result, 3u) == Reason::NONE);
        result.outputs.back().source_indices.clear();
        ARIADNE_TESTING_PROVE(recombination_rejection(result, 3u) == Reason::INCOMPLETE_PROVENANCE);
    }

    void test_optional_profile_preserves_recombination_results() {
        Enclosure first(domain, EffectiveVectorMultivariateFunction{s, sqr(s)}, config);
        Enclosure second(domain, EffectiveVectorMultivariateFunction{s, sqr(s) + Real(1 / 4_q)}, config);
        ReferenceEnclosureRecombiner reference;
        const auto plain = reference.recombine({first, second});
        EnclosureRecombinationProfile profile;
        profile.filter_ns = 123u;
        const auto profiled = reference.recombine({first, second}, {}, &profile);
        ARIADNE_TESTING_EXPECT_EQUAL(profiled.outputs.size(), plain.outputs.size());
        ARIADNE_TESTING_EXPECT_EQUAL(profiled.discarded_sources, plain.discarded_sources);
        ARIADNE_TESTING_EXPECT_EQUAL(profiled.outputs.front().source_indices, plain.outputs.front().source_indices);
        ARIADNE_TESTING_EXPECT_EQUAL(profiled.radius_limit_satisfied, plain.radius_limit_satisfied);
        ARIADNE_TESTING_EXPECT_EQUAL(description(profiled.outputs.front().enclosure),
                                     description(plain.outputs.front().enclosure));
        ARIADNE_TESTING_PROVE(profile.normalise_ns + profile.image_setup_ns +
                                  profile.output_assembly_ns + profile.output_reduce_ns >
                              0u);
        const auto none = reference.recombine({}, {}, &profile);
        ARIADNE_TESTING_EXPECT_EQUAL(none.outputs.size(), 0u);
        ARIADNE_TESTING_PROVE(profile.filter_ns == 0u && profile.normalise_ns == 0u &&
                              profile.output_reduce_ns == 0u);
    }

    void test_optional_per_source_profile_preserves_results() {
        Enclosure first(domain, EffectiveVectorMultivariateFunction{s, sqr(s)}, config);
        Enclosure second(domain, EffectiveVectorMultivariateFunction{s, sqr(s) + Real(1 / 4_q)}, config);
        // Exercise graph propagation rather than just the unconstrained
        // image-bound shortcut; both inputs have a genuine source predicate.
        const auto state_x = EffectiveScalarMultivariateFunction::coordinate(2u, 0u);
        first.new_positive_state_constraint(state_x + Real(2));
        second.new_positive_state_constraint(state_x + Real(2));
        auto empty = first;
        empty.new_zero_parameter_constraint(EffectiveScalarMultivariateFunction::constant(1u, Real(1)));
        ReferenceEnclosureRecombiner reference;
        const auto original = reference.recombine({first, empty, second});
        EnclosureRecombinationProfile aggregated;
        std::vector<EnclosureRecombinationSourceProfile> individual(5u);
        const auto profiled = reference.recombine({first, empty, second}, {}, &aggregated, &individual);
        ARIADNE_TESTING_EXPECT_EQUAL(profiled.outputs.size(), original.outputs.size());
        ARIADNE_TESTING_EXPECT_EQUAL(profiled.discarded_sources, original.discarded_sources);
        ARIADNE_TESTING_EXPECT_EQUAL(profiled.outputs.front().source_indices, original.outputs.front().source_indices);
        ARIADNE_TESTING_EXPECT_EQUAL(description(profiled.outputs.front().enclosure),
                                     description(original.outputs.front().enclosure));
        ARIADNE_TESTING_EXPECT_EQUAL(individual.size(), 3u);
        for (SizeType i = 0u; i != individual.size(); ++i)
            ARIADNE_TESTING_EXPECT_EQUAL(individual[i].source_index, i);
        ARIADNE_TESTING_PROVE(individual[1].discarded);
        ARIADNE_TESTING_PROVE(!individual[0].discarded && !individual[2].discarded);
        ARIADNE_TESTING_PROVE(individual[0].input_parameters > 0u);
        ARIADNE_TESTING_PROVE(individual[0].graph_dimension > 0u);
        ARIADNE_TESTING_PROVE(individual[0].graph_constraints > 0u);
        ARIADNE_TESTING_PROVE(individual[0].graph_setup_ns > 0u);
        ARIADNE_TESTING_PROVE(aggregated.graph_setup_ns > 0u);
        const auto none = reference.recombine({}, {}, nullptr, &individual);
        ARIADNE_TESTING_EXPECT_EQUAL(none.outputs.size(), 0u);
        ARIADNE_TESTING_EXPECT_EQUAL(individual.size(), 0u);
    }

    void test_parallel_source_recombination_matches_reference() {
        struct ConcurrencyScope {
            std::size_t previous = ThreadManager::instance().concurrency();
            ~ConcurrencyScope() { ThreadManager::instance().set_concurrency(previous); }
        } restore;
        const auto state_x = EffectiveScalarMultivariateFunction::coordinate(2u, 0u);
        List<Enclosure> inputs;
        for (SizeType i = 0u; i != 8u; ++i) {
            auto enclosure = Enclosure(domain,
                                       EffectiveVectorMultivariateFunction{
                                           s, sqr(s) + Real(1 / 8_q) * Real(static_cast<int>(i))},
                                       config);
            enclosure.new_positive_state_constraint(state_x + Real(2));
            inputs.append(enclosure);
        }
        auto empty = inputs[2];
        empty.new_zero_parameter_constraint(EffectiveScalarMultivariateFunction::constant(1u, Real(1)));
        inputs[2] = empty;

        const ReferenceEnclosureRecombiner serial(EnclosureRecombinationExecution::SEQUENTIAL);
        const ReferenceEnclosureRecombiner parallel(EnclosureRecombinationExecution::PARALLEL);
        const auto expected = serial.recombine(inputs);
        ARIADNE_TESTING_EXPECT_EQUAL(expected.outputs.size(), 1u);
        const auto maximum_concurrency = ThreadManager::instance().maximum_concurrency();
        for (const std::size_t concurrency: {0u, 1u, 2u, 4u, 8u}) {
            if (concurrency > maximum_concurrency)
                continue;
            ThreadManager::instance().set_concurrency(concurrency);
            EnclosureRecombinationProfile profile;
            std::vector<EnclosureRecombinationSourceProfile> individual;
            const auto actual = parallel.recombine(inputs, {}, &profile, &individual);
            ARIADNE_TESTING_EXPECT_EQUAL(actual.outputs.size(), expected.outputs.size());
            ARIADNE_TESTING_EXPECT_EQUAL(actual.discarded_sources, expected.discarded_sources);
            ARIADNE_TESTING_EXPECT_EQUAL(actual.outputs.front().source_indices,
                                         expected.outputs.front().source_indices);
            ARIADNE_TESTING_EXPECT_EQUAL(actual.radius_limit_satisfied, expected.radius_limit_satisfied);
            ARIADNE_TESTING_EXPECT_EQUAL(description(actual.outputs.front().enclosure),
                                         description(expected.outputs.front().enclosure));
            ARIADNE_TESTING_EXPECT_EQUAL(individual.size(), inputs.size());
            ARIADNE_TESTING_PROVE(individual[2].discarded);
            ARIADNE_TESTING_PROVE(profile.graph_setup_ns > 0u);
            ARIADNE_TESTING_PROVE(profile.graph_reduce_ns > 0u);
        }
        ARIADNE_TESTING_EXPECT_EQUAL(serial.recombine({}).outputs.size(), 0u);
        ARIADNE_TESTING_EXPECT_EQUAL(parallel.recombine({}).outputs.size(), 0u);
        const auto reference_one = serial.recombine({inputs[0]});
        const auto parallel_one = parallel.recombine({inputs[0]});
        ARIADNE_TESTING_EXPECT_EQUAL(description(reference_one.outputs.front().enclosure),
                                     description(parallel_one.outputs.front().enclosure));
    }

    void test_parallel_filter_across_batch_boundaries() {
        struct ConcurrencyScope {
            std::size_t previous = ThreadManager::instance().concurrency();
            ~ConcurrencyScope() { ThreadManager::instance().set_concurrency(previous); }
        } restore;

        const auto state_x = EffectiveScalarMultivariateFunction::coordinate(2u, 0u);
        Enclosure valid(domain, EffectiveVectorMultivariateFunction{s, sqr(s)}, config);
        valid.new_positive_state_constraint(state_x + Real(2));
        auto impossible = valid;
        impossible.new_zero_parameter_constraint(EffectiveScalarMultivariateFunction::constant(1u, Real(1)));

        // Three batches of 64/64/2 sources. In particular, valid inputs
        // straddle both boundaries and empty inputs occur at both ends.
        const List<SizeType> surviving_indices = {0u, 32u, 63u, 64u, 127u, 128u};
        List<Enclosure> inputs;
        for (SizeType i = 0u; i != 130u; ++i) {
            const bool survives = i == 0u || i == 32u || i == 63u ||
                                  i == 64u || i == 127u || i == 128u;
            inputs.append(survives ? valid : impossible);
        }

        const ReferenceEnclosureRecombiner serial(EnclosureRecombinationExecution::SEQUENTIAL);
        // The default constructor must use the parallel path, while serial
        // reference mode remains explicitly available.
        const ReferenceEnclosureRecombiner parallel;
        std::ostringstream default_strategy, serial_strategy;
        default_strategy << parallel;
        serial_strategy << serial;
        ARIADNE_TESTING_EXPECT_EQUAL(default_strategy.str(), String("ParallelReferenceEnclosureRecombiner()"));
        ARIADNE_TESTING_EXPECT_EQUAL(serial_strategy.str(), String("ReferenceEnclosureRecombiner()"));
        const auto expected = serial.recombine(inputs);
        ARIADNE_TESTING_EXPECT_EQUAL(expected.outputs.size(), 1u);
        ARIADNE_TESTING_EXPECT_EQUAL(expected.outputs.front().source_indices, surviving_indices);
        ARIADNE_TESTING_EXPECT_EQUAL(expected.discarded_sources.size(), inputs.size() - surviving_indices.size());

        const auto maximum_concurrency = ThreadManager::instance().maximum_concurrency();
        for (const std::size_t concurrency: {0u, 1u, 2u, 4u, 8u}) {
            if (concurrency > maximum_concurrency)
                continue;
            ThreadManager::instance().set_concurrency(concurrency);
            EnclosureRecombinationProfile profile;
            std::vector<EnclosureRecombinationSourceProfile> individual;
            const auto actual = parallel.recombine(inputs, {}, &profile, &individual);
            ARIADNE_TESTING_EXPECT_EQUAL(actual.outputs.size(), expected.outputs.size());
            ARIADNE_TESTING_EXPECT_EQUAL(actual.discarded_sources, expected.discarded_sources);
            ARIADNE_TESTING_EXPECT_EQUAL(actual.outputs.front().source_indices,
                                         expected.outputs.front().source_indices);
            ARIADNE_TESTING_EXPECT_EQUAL(actual.radius_limit_satisfied, expected.radius_limit_satisfied);
            ARIADNE_TESTING_EXPECT_EQUAL(description(actual.outputs.front().enclosure),
                                         description(expected.outputs.front().enclosure));
            ARIADNE_TESTING_EXPECT_EQUAL(individual.size(), inputs.size());
            for (SizeType i = 0u; i != individual.size(); ++i) {
                ARIADNE_TESTING_EXPECT_EQUAL(individual[i].source_index, i);
                const bool survives = i == 0u || i == 32u || i == 63u ||
                                      i == 64u || i == 127u || i == 128u;
                ARIADNE_TESTING_EXPECT_EQUAL(individual[i].discarded, !survives);
            }
            ARIADNE_TESTING_PROVE(profile.filter_ns > 0u);
        }
    }

    void test_radius_request_is_reported_without_losing_coverage() {
        Enclosure first(domain, EffectiveVectorMultivariateFunction{s, sqr(s)}, config);
        Enclosure second(domain, EffectiveVectorMultivariateFunction{s, sqr(s) + Real(1 / 4_q)}, config);
        const EnclosureRecombiner handle(ReferenceEnclosureRecombiner{});
        const EnclosureRecombinationContext unrestricted;
        ARIADNE_TESTING_PROVE(!unrestricted.maximum_enclosure_radius().has_value());
        const auto small = handle.recombine({first, second}, EnclosureRecombinationContext(0.25_x));
        ARIADNE_TESTING_PROVE(!small.radius_limit_satisfied);
        ARIADNE_TESTING_EXPECT_EQUAL(small.outputs.size(), 1u);
        ARIADNE_TESTING_EXPECT_EQUAL(small.outputs.front().source_indices, List<SizeType>({0u, 1u}));
        expect_bounds(apply(small.outputs.front().enclosure.state_function().get(1) - sqr(small.outputs.front().enclosure.state_function().get(0)), small.outputs.front().enclosure.domain()), 0, 0.25);
        const auto large = handle.recombine({first, second}, EnclosureRecombinationContext(4.0_x));
        ARIADNE_TESTING_PROVE(large.radius_limit_satisfied);
        ARIADNE_TESTING_EXPECT_EQUAL(description(small.outputs.front().enclosure), description(large.outputs.front().enclosure));
        Enclosure point(ExactBoxType({
                            {1, 1}
        }),
                        config);
        const auto exact = handle.recombine({point}, EnclosureRecombinationContext(0.0_x));
        ARIADNE_TESTING_PROVE(exact.radius_limit_satisfied);
        ARIADNE_TESTING_EXPECT_EXCEPTION(EnclosureRecombinationContext(-1.0_x));
        ARIADNE_TESTING_EXPECT_EXCEPTION(EnclosureRecombinationContext(ExactDouble(std::numeric_limits<double>::infinity())));
        ARIADNE_TESTING_EXPECT_EXCEPTION(EnclosureRecombinationContext(ExactDouble(std::numeric_limits<double>::quiet_NaN())));
    }

    void test_nonlinear_reference_and_full_source_coverage() {
        Enclosure first(domain, EffectiveVectorMultivariateFunction{s, sqr(s)}, config);
        Enclosure second(domain, EffectiveVectorMultivariateFunction{s, sqr(s) + Real(1 / 4_q)}, config);
        const auto first_before = description(first);
        const auto second_before = description(second);
        const auto result = recombine({first, second});
        ARIADNE_TESTING_EXPECT_EQUAL(result.number_of_parameters(), 2u);
        ARIADNE_TESTING_EXPECT_EQUAL(result.variable_kinds().back(), EnclosureVariableKind::ERROR);
        expect_bounds(apply(result.state_function().get(1) - sqr(result.state_function().get(0)), result.domain()), 0, 0.25);
        expect_bounds(apply(result.time_function(), result.domain()), 0, 0);
        expect_bounds(apply(result.dwell_time_function(), result.domain()), 0, 0);

        // Certify whole curves, rather than sampling their points: the result
        // is exactly (2*u-1,(2*u-1)^2+e), with u in [0,1], e in [0,1/4].
        const auto u = factory().create_coordinate(result.domain(), 0u);
        const auto e = factory().create_coordinate(result.domain(), 1u);
        expect_bounds(apply(result.state_function().get(0) - (2 * u - 1), result.domain()), 0, 0);
        expect_bounds(apply(result.state_function().get(1) - (sqr(2 * u - 1) + e), result.domain()), 0, 0);
        ARIADNE_TESTING_PROVE(same(result.domain(), ExactBoxType({
                                                        {0,      1},
                                                        {0, 0.25_x}
        })));
        ARIADNE_TESTING_EXPECT_EQUAL(description(first), first_before);
        ARIADNE_TESTING_EXPECT_EQUAL(description(second), second_before);
    }

    void test_disjoint_constraints_are_united_and_domains_contracted() {
        ExactBoxType wide{
            {-10, 10}
        };
        Enclosure left(wide, EffectiveVectorMultivariateFunction{s}, config);
        left.new_parameter_constraint(ValidatedConstraint(-1, s, Dyadic(-1 / 2_q)));
        Enclosure right(wide, EffectiveVectorMultivariateFunction{s}, config);
        right.new_parameter_constraint(ValidatedConstraint(Dyadic(1 / 2_q), s, 1));
        const auto left_domain = left.reduced_domain();
        const auto right_domain = right.reduced_domain();
        const auto result = recombine({left, right});
        ARIADNE_TESTING_PROVE(!definitely(result.is_empty()));
        expect_bounds(apply(result.state_function().get(0), result.reduced_domain()), -1, 1);
        ARIADNE_TESTING_PROVE(same(left.reduced_domain(), left_domain));
        ARIADNE_TESTING_PROVE(same(right.reduced_domain(), right_domain));

        // Reverse input order: the reference may change, coverage may not.
        const auto reversed = recombine({right, left});
        expect_bounds(apply(reversed.state_function().get(0), reversed.reduced_domain()), -1, 1);
    }

    void test_fixed_image_components_preserve_predicates_and_variable_residuals() {
        const ExactBoxType square{
            {-1, 1},
            {-1, 1}
        };
        const auto coordinates = EffectiveVectorMultivariateFunction::identity(2u);
        const auto x = coordinates[0];
        const auto y = coordinates[1];
        Enclosure first(square, EffectiveVectorMultivariateFunction{x, sqr(x), y},
                        2 * x, {}, config);
        Enclosure second(square, EffectiveVectorMultivariateFunction{x, sqr(x) + x / 4, y},
                         2 * x + Real(1 / 4_q), {}, config);
        first.new_zero_parameter_constraint(x + y);
        second.new_zero_parameter_constraint(x + y);
        const auto result = recombine({first, second});
        // State x/y, dwell time and the oblique predicate have fixed residual
        // images. The nonlinear coordinate and absolute clock remain variable.
        ARIADNE_TESTING_EXPECT_EQUAL(result.number_of_parameters(), 4u);
        ARIADNE_TESTING_EXPECT_EQUAL(result.number_of_constraints(), 1u);
        expect_bounds(UpperIntervalType(result.constraint(0).bounds()), 0, 0);
        expect_bounds(apply(result.state_function().get(1) - sqr(result.state_function().get(0)),
                            result.domain()),
                      -0.25, 0.25);
        expect_bounds(apply(result.time_function() - 2 * result.state_function().get(0),
                            result.domain()),
                      0, 0.25);
        expect_bounds(apply(result.dwell_time_function(), result.domain()), 0, 0);
        const auto reverse = recombine({second, first});
        expect_bounds(UpperIntervalType(reverse.constraint(0).bounds()), 0, 0);
    }

    void test_sparse_high_dimensional_graph_preserves_full_domain_witnesses() {
        const ExactBoxType parameters(19u, ExactIntervalType(-1, 1));
        const auto p = EffectiveVectorMultivariateFunction::identity(19u);
        auto aggregate = p[4];
        for (SizeType k = 5u; k != 18u; ++k)
            aggregate = aggregate + p[k];
        List<Enclosure> sources;
        for (unsigned k = 0u; k != 8u; ++k) {
            const Real offset(ExactDouble(static_cast<double>(k) / 64.0));
            Enclosure source(parameters,
                             EffectiveVectorMultivariateFunction{
                                 p[0], sqr(p[0]) + p[1] + offset * p[18], p[2], p[3], aggregate / 16},
                             EffectiveScalarMultivariateFunction::constant(19u, offset), {}, config);
            source.new_zero_parameter_constraint(p[0] + p[18]);
            for (SizeType j = 1u; j != 10u; ++j)
                source.new_parameter_constraint(ValidatedConstraint(-2, p[j] + p[j + 1u], 2));
            sources.append(std::move(source));
        }
        const auto batch = ReferenceEnclosureRecombiner().recombine(sources);
        ARIADNE_TESTING_EXPECT_EQUAL(batch.outputs.size(), 1u);
        ARIADNE_TESTING_EXPECT_EQUAL(batch.outputs.front().source_indices.size(), 8u);
        ARIADNE_TESTING_PROVE(batch.discarded_sources.empty());
        const auto& result = batch.outputs.front().enclosure;
        ARIADNE_TESTING_EXPECT_EQUAL(result.number_of_constraints(), 10u);
        ARIADNE_TESTING_EXPECT_EQUAL(result.number_of_parameters(), 21u);
        const auto original_p1 = 2 * factory().create_coordinate(result.domain(), 1u) - 1;
        // For each complete feasible source parameter box choose residuals
        // (k*p18/64, k/64). Both belong to the returned residual box; the
        // p0+p18=0 predicate is retained, including its high-index dependency.
        expect_bounds(apply(result.state_function().get(1) - sqr(result.state_function().get(0)) - original_p1,
                            result.domain()),
                      -7.0 / 64.0, 7.0 / 64.0);
        expect_bounds(apply(result.time_function(), result.domain()), 0, 7.0 / 64.0);
        expect_bounds(apply(result.dwell_time_function(), result.domain()), 0, 0);
        expect_bounds(UpperIntervalType(result.constraint(0).bounds()), 0, 0);
        const auto original_p0 = 2 * factory().create_coordinate(result.domain(), 0u) - 1;
        const auto original_p18 = 2 * factory().create_coordinate(result.domain(), 18u) - 1;
        expect_bounds(apply(result.constraint(0).function() - original_p0 - original_p18,
                            result.domain()),
                      0, 0);
    }

    void test_oblique_common_constraint_and_different_constraint_lists() {
        ExactBoxType square{
            {-1, 1},
            {-1, 1}
        };
        auto coordinates = EffectiveVectorMultivariateFunction::identity(2u);
        auto sum = coordinates[0] + coordinates[1];
        Enclosure first(square, coordinates, config);
        first.new_zero_parameter_constraint(sum);
        Enclosure second(square, coordinates, config);
        second.new_parameter_constraint(ValidatedConstraint(-2, coordinates[0], 2));
        second.new_zero_parameter_constraint(sum);
        const auto result = recombine({first, second});
        ARIADNE_TESTING_EXPECT_EQUAL(result.number_of_constraints(), 1u);
        expect_bounds(UpperIntervalType(result.constraint(0).bounds()), 0, 0);
        ARIADNE_TESTING_PROVE(same(result.reduced_domain(), result.domain()));
        ARIADNE_TESTING_PROVE(!definitely(result.is_empty()));

        // An unconstrained alternative must not inherit the first predicate.
        const auto relaxed = recombine({first, Enclosure(square, coordinates, config)});
        expect_bounds(UpperIntervalType(relaxed.constraint(0).bounds()), -2, 2);
        const auto reordered = recombine({second, first});
        ARIADNE_TESTING_PROVE(!definitely(reordered.is_empty()));
        expect_bounds(UpperIntervalType(reordered.constraint(1).bounds()), 0, 0);
    }

    void test_constraints_reduce_residuals_without_reducing_the_box() {
        ExactBoxType square{
            {-1, 1},
            {-1, 1}
        };
        const auto coordinates = EffectiveVectorMultivariateFunction::identity(2u);
        const auto x = coordinates[0];
        const auto sum = coordinates[0] + coordinates[1];
        Enclosure first(square, EffectiveVectorMultivariateFunction{x, sqr(x)}, config);
        first.new_zero_parameter_constraint(sum);
        Enclosure second(square, EffectiveVectorMultivariateFunction{x, sqr(x) + sum}, config);
        second.new_zero_parameter_constraint(sum);
        const auto result = recombine({first, second});
        // Every source point has u+v=0, so the apparently different state maps
        // describe the same whole parabola. Boxing the domains alone would
        // introduce an artificial residual of width four.
        ARIADNE_TESTING_EXPECT_EQUAL(result.number_of_parameters(), 2u);
        expect_bounds(apply(result.state_function().get(1) - sqr(result.state_function().get(0)), result.domain()), 0, 0);
        expect_bounds(UpperIntervalType(result.constraint(0).bounds()), 0, 0);
    }

    void test_clock_maps_and_continued_evolution() {
        ExactBoxType unit{
            {0, 1}
        };
        Enclosure first(unit, EffectiveVectorMultivariateFunction{s, sqr(s)}, s, {}, config);
        Enclosure second(unit, EffectiveVectorMultivariateFunction{s, sqr(s)}, s + 1, {}, config);
        const auto flow_coordinates = EffectiveVectorMultivariateFunction::identity(3u);
        EffectiveVectorMultivariateFunction stationary_flow{flow_coordinates[0], flow_coordinates[1]};
        first.apply_parameter_evolve_step(stationary_flow, s);
        second.apply_parameter_evolve_step(stationary_flow, s + Real(1 / 4_q));
        auto result = recombine({first, second});
        expect_bounds(apply(result.time_function() - 2 * result.state_function().get(0), result.domain()), 0, 1.25);
        expect_bounds(apply(result.dwell_time_function() - result.state_function().get(0), result.domain()), 0, 0.25);

        // Exact nonlinear flow of dx/dt=1, dy/dt=x^2. The result must remain
        // usable by ordinary Enclosure evolution, preserving both clocks.
        const auto x = flow_coordinates[0];
        const auto h = flow_coordinates[2];
        EffectiveVectorMultivariateFunction nonlinear_flow{x + h,
                                                           flow_coordinates[1] + (sqr(x + h) * (x + h) - sqr(x) * x) / 3};
        const auto flow_domain = product(cast_exact_box(result.bounding_box()), ExactIntervalType(0, 0.5_x));
        result.apply_fixed_evolve_step(factory().create(flow_domain, nonlinear_flow), Dyadic(1 / 2_q));
        expect_bounds(apply(result.time_function() - 2 * result.state_function().get(0), result.domain()), -0.5, 0.75);
        expect_bounds(apply(result.dwell_time_function() - result.state_function().get(0), result.domain()), 0, 0.25);
        const auto initial_x = result.state_function().get(0) - FloatDPBounds(0.5_x, dp);
        expect_bounds(apply(result.state_function().get(1) - (FloatDPBounds(1.5_x, dp) * sqr(initial_x) + FloatDPBounds(0.25_x, dp) * initial_x + FloatDPBounds(Real(1 / 24_q), dp)), result.domain()), 0, 0);

        // Finish all the differently timed sources at one absolute horizon.
        // The same exact flow gives y_final=s^2+(x_final^3-s^3)/3.
        const auto finishing_domain = product(cast_exact_box(result.bounding_box()), ExactIntervalType(0, 4));
        result.apply_finishing_parameter_evolve_step(factory().create(finishing_domain, nonlinear_flow),
                                                     EffectiveScalarMultivariateFunction::constant(result.number_of_parameters(), Real(4)));
        expect_bounds(apply(result.time_function(), result.domain()), 4, 4);
        expect_bounds(apply(result.dwell_time_function() - result.state_function().get(0), result.domain()), 0, 0.25);
        const auto original_x = factory().create_coordinate(result.domain(), 0u);
        const auto final_x = result.state_function().get(0);
        expect_bounds(apply(result.state_function().get(1) - sqr(original_x) - (sqr(final_x) * final_x - sqr(original_x) * original_x) * FloatDPBounds(Real(1 / 3_q), dp), result.domain()), 0, 0);
    }

    // Full-domain algebraic witness for joint state/time/dwell coverage.
    // Sources share u in [0,1] and differ by exact constant offsets. The
    // recombined enclosure has independent residual coordinates containing
    // BOTH offset triples, so each whole source curve embeds in its graph.
    // No sampled points, tolerance-based point matching or source boxing.
    void test_exact_joint_clock_and_state_coverage_witness() {
        const ExactBoxType unit{
            {0, 1}
        };
        Enclosure first(unit, EffectiveVectorMultivariateFunction{s, sqr(s)}, s, {}, config);
        Enclosure second(unit, EffectiveVectorMultivariateFunction{s, sqr(s) + Real(1 / 4_q)},
                         s + Real(1 / 2_q), {}, config);
        const auto coords = EffectiveVectorMultivariateFunction::identity(3u);
        const EffectiveVectorMultivariateFunction stationary{coords[0], coords[1]};
        first.apply_parameter_evolve_step(stationary, s);
        second.apply_parameter_evolve_step(stationary, s + Real(1 / 4_q));
        // Joint source maps:
        // first (u,u^2,2u,u), second (u,u^2+1/4,2u+3/4,u+1/4).
        const auto result = recombine({first, second});
        ARIADNE_TESTING_EXPECT_EQUAL(result.number_of_parameters(), 4u);
        ARIADNE_TESTING_EXPECT_EQUAL(result.number_of_constraints(), 0u);
        const auto u = factory().create_coordinate(result.domain(), 0u);
        const auto ey = factory().create_coordinate(result.domain(), 1u);
        const auto et = factory().create_coordinate(result.domain(), 2u);
        const auto ed = factory().create_coordinate(result.domain(), 3u);
        expect_bounds(apply(result.state_function().get(0) - u, result.domain()), 0, 0);
        expect_bounds(apply(result.state_function().get(1) - (sqr(u) + ey), result.domain()), 0, 0);
        expect_bounds(apply(result.time_function() - (2 * u + et), result.domain()), 0, 0);
        expect_bounds(apply(result.dwell_time_function() - (u + ed), result.domain()), 0, 0);
        // For every u, either constant residual triple (0,0,0) or
        // (1/4,3/4,1/4) is in this independent residual box.
        expect_bounds(UpperIntervalType(result.domain()[1]), 0, 0.25);
        expect_bounds(UpperIntervalType(result.domain()[2]), 0, 0.75);
        expect_bounds(UpperIntervalType(result.domain()[3]), 0, 0.25);
    }

    // An algebraic whole-domain coverage witness for two urgent-guard curves.
    // The two source maps satisfy x+y=0 identically while their absolute
    // birth times differ. One shared reference parameter and independent
    // residuals preserve both entire curves and their clock correlations.
    void test_guard_constrained_joint_coverage_witness() {
        const ExactBoxType unit{
            {0, 1}
        };
        Enclosure first(unit, EffectiveVectorMultivariateFunction{-s, s}, s, {}, config);
        Enclosure second(unit, EffectiveVectorMultivariateFunction{-s - Real(1 / 4_q), s + Real(1 / 4_q)},
                         s + Real(1 / 4_q), {}, config);
        const auto coordinates = EffectiveVectorMultivariateFunction::identity(2u);
        first.new_zero_state_constraint(coordinates[0] + coordinates[1]);
        second.new_zero_state_constraint(coordinates[0] + coordinates[1]);

        const auto result = recombine({first, second});
        ARIADNE_TESTING_EXPECT_EQUAL(result.number_of_parameters(), 4u);
        ARIADNE_TESTING_EXPECT_EQUAL(result.number_of_constraints(), 1u);
        const auto u = factory().create_coordinate(result.domain(), 0u);
        const auto ex = factory().create_coordinate(result.domain(), 1u);
        const auto ey = factory().create_coordinate(result.domain(), 2u);
        const auto et = factory().create_coordinate(result.domain(), 3u);
        expect_bounds(apply(result.state_function().get(0) + u - ex, result.domain()), 0, 0);
        expect_bounds(apply(result.state_function().get(1) - u - ey, result.domain()), 0, 0);
        expect_bounds(apply(result.time_function() - u - et, result.domain()), 0, 0);
        expect_bounds(apply(result.dwell_time_function(), result.domain()), 0, 0);

        // For every source parameter u in [0,1] choose the constant triple
        // (ex,ey,et)=(0,0,0) or (-1/4,1/4,1/4) respectively.
        // Both choices satisfy the output's guard equality and its bounds.
        expect_bounds(UpperIntervalType(result.domain()[1]), -0.25, 0);
        expect_bounds(UpperIntervalType(result.domain()[2]), 0, 0.25);
        expect_bounds(UpperIntervalType(result.domain()[3]), 0, 0.25);
        expect_bounds(UpperIntervalType(result.constraint(0).bounds()), 0, 0);
    }

    void test_unequal_parameter_dimensions() {
        Enclosure first(domain, EffectiveVectorMultivariateFunction{s, sqr(s)}, config);
        auto coordinates = EffectiveVectorMultivariateFunction::identity(2u);
        ExactBoxType rectangle{
            {     -1,      1},
            {-0.25_x, 0.25_x}
        };
        Enclosure second(rectangle,
                         EffectiveVectorMultivariateFunction{coordinates[0] + coordinates[1], sqr(coordinates[0]) + coordinates[1]}, config);
        const auto result = recombine({first, second});
        ARIADNE_TESTING_EXPECT_EQUAL(result.number_of_parameters(), 4u);
        const auto u = factory().create_coordinate(result.domain(), 0u);
        const auto ex = factory().create_coordinate(result.domain(), 2u);
        const auto ey = factory().create_coordinate(result.domain(), 3u);
        expect_bounds(apply(result.state_function().get(0) - (2 * u - 1 + ex), result.domain()), 0, 0);
        expect_bounds(apply(result.state_function().get(1) - (sqr(2 * u - 1) + ey), result.domain()), 0, 0);
        expect_bounds(UpperIntervalType(result.domain()[2]), -0.25, 0.25);
        expect_bounds(UpperIntervalType(result.domain()[3]), -0.25, 0.25);
    }

    void test_points_and_zero_dimensional_parameters() {
        ExactBoxType point_domain(0u);
        Enclosure first(point_domain, EffectiveVectorMultivariateFunction::constant(0u, Vector<Real>(1u, Real(1))), config);
        Enclosure second(point_domain, EffectiveVectorMultivariateFunction::constant(0u, Vector<Real>(1u, Real(2))), config);
        const auto result = recombine({first, second});
        ARIADNE_TESTING_EXPECT_EQUAL(result.number_of_parameters(), 1u);
        expect_bounds(apply(result.state_function().get(0), result.domain()), 1, 2);
        expect_bounds(apply(result.time_function(), result.domain()), 0, 0);
        expect_bounds(apply(result.dwell_time_function(), result.domain()), 0, 0);

        Enclosure degenerate(ExactBoxType({
                                 {0.25_x, 0.25_x}
        }),
                             config);
        Enclosure other(ExactBoxType({
                            {0.5_x, 0.5_x}
        }),
                        config);
        const auto degenerate_result = recombine({degenerate, other});
        expect_bounds(apply(degenerate_result.state_function().get(0), degenerate_result.domain()), 0.25, 0.5);
    }

    void test_uniform_errors_and_rounded_parameter_maps() {
        auto uncertain = factory().create(domain, EffectiveVectorMultivariateFunction{s, sqr(s)});
        uncertain[1] = uncertain.get(1) + FloatDPBounds(-0.125_x, 0.125_x, dp);
        Enclosure first(domain, uncertain, config);
        Enclosure second(domain, EffectiveVectorMultivariateFunction{s, sqr(s) + Real(1 / 4_q)}, config);
        const auto result = recombine({first, second});
        const auto difference = apply(result.state_function().get(1) - sqr(result.state_function().get(0)), result.domain());
        ARIADNE_TESTING_PROVE(difference.lower_bound().raw().get_d() <= -0.125);
        ARIADNE_TESTING_PROVE(difference.upper_bound().raw().get_d() >= 0.25);

        Enclosure rounded_first(ExactBoxType({
                                    {ExactDouble(0.1), ExactDouble(0.3)}
        }),
                                EffectiveVectorMultivariateFunction{sqr(s)}, config);
        Enclosure rounded_second(ExactBoxType({
                                     {ExactDouble(0.2), ExactDouble(0.4)}
        }),
                                 EffectiveVectorMultivariateFunction{sqr(s)}, config);
        const auto rounded_result = recombine({rounded_first, rounded_second});
        ARIADNE_TESTING_PROVE(!definitely(rounded_result.is_empty()));
        const auto bounds = apply(rounded_result.state_function().get(0), rounded_result.domain());
        ARIADNE_TESTING_PROVE(bounds.lower_bound().raw().get_d() <= 0.1 * 0.1);
        ARIADNE_TESTING_PROVE(bounds.upper_bound().raw().get_d() >= 0.4 * 0.4);
    }

    // Exercise exactly the domain-compatibility condition intentionally
    // bypassed by unchecked_compose: the *exact* affine parameter map lies
    // in its original non-dyadic box, although an outward model of that map
    // may spill slightly beyond the endpoint. The second source also has an
    // extra degenerate parameter; it must not change joint state/time coverage.
    void test_non_dyadic_normalisation_with_padded_parameters_and_clock() {
        const ExactBoxType first_domain{
            {ExactDouble(0.1), ExactDouble(0.3)}
        };
        const ExactBoxType second_domain{
            {ExactDouble(0.2), ExactDouble(0.4)},
            {ExactDouble(0.0), ExactDouble(0.0)}
        };
        const auto p = EffectiveVectorMultivariateFunction::identity(2u);
        Enclosure first(first_domain, EffectiveVectorMultivariateFunction{s, sqr(s)},
                        s, {}, config);
        Enclosure second(second_domain,
                         EffectiveVectorMultivariateFunction{p[0], sqr(p[0])},
                         p[0] + Real(1 / 4_q), {}, config);
        const auto first_before = description(first);
        const auto second_before = description(second);

        const auto result = recombine({first, second});
        ARIADNE_TESTING_PROVE(!definitely(result.is_empty()));
        ARIADNE_TESTING_PROVE(result.number_of_parameters() >= 2u);
        // These are necessary outward bounds on entire *source* curves,
        // not just numerically sampled points. The real inclusion witness
        // is the affine map plus residuals, proved in the design document.
        const auto joint_x = apply(result.state_function().get(0), result.domain());
        const auto joint_y = apply(result.state_function().get(1), result.domain());
        const auto joint_t = apply(result.time_function(), result.domain());
        ARIADNE_TESTING_PROVE(joint_x.lower_bound().raw().get_d() <= 0.1);
        ARIADNE_TESTING_PROVE(joint_x.upper_bound().raw().get_d() >= 0.4);
        ARIADNE_TESTING_PROVE(joint_y.lower_bound().raw().get_d() <= 0.01);
        ARIADNE_TESTING_PROVE(joint_y.upper_bound().raw().get_d() >= 0.16);
        ARIADNE_TESTING_PROVE(joint_t.lower_bound().raw().get_d() <= 0.1);
        ARIADNE_TESTING_PROVE(joint_t.upper_bound().raw().get_d() >= 0.65);
        expect_bounds(apply(result.dwell_time_function(), result.domain()), 0, 0);
        ARIADNE_TESTING_EXPECT_EQUAL(description(first), first_before);
        ARIADNE_TESTING_EXPECT_EQUAL(description(second), second_before);
    }

    void test_empty_singleton_and_duplicate_sources() {
        Enclosure first(domain, EffectiveVectorMultivariateFunction{s, sqr(s)}, config);
        Enclosure empty = first;
        empty.new_zero_parameter_constraint(EffectiveScalarMultivariateFunction::constant(1u, Real(1)));
        ARIADNE_TESTING_PROVE(definitely(recombine({empty, empty}).is_empty()));
        ARIADNE_TESTING_EXPECT_EQUAL(description(recombine({first})), description(first));
        ARIADNE_TESTING_EXPECT_EQUAL(description(recombine({empty, first})), description(first));
        const auto duplicates = recombine({first, first});
        ARIADNE_TESTING_EXPECT_EQUAL(duplicates.number_of_parameters(), 1u);
        expect_bounds(apply(duplicates.state_function().get(1) - sqr(duplicates.state_function().get(0)), duplicates.domain()), 0, 0);
    }

    void test_input_contracts_and_auxiliary_mapping() {
        Enclosure first(domain, config);
        ARIADNE_TESTING_EXPECT_EXCEPTION(recombine({}));
        ARIADNE_TESTING_EXPECT_EXCEPTION(recombine({Enclosure()}));
        ARIADNE_TESTING_EXPECT_EXCEPTION(recombine({first, Enclosure(config)}));
        ARIADNE_TESTING_EXPECT_EXCEPTION(recombine({
            first, Enclosure(ExactBoxType({{-1, 1}, {-1, 1}}
             ), config)
        }));
        first.set_auxiliary_mapping(EffectiveVectorMultivariateFunction{sqr(s)});
        Enclosure second(ExactBoxType({
                             {0, 2}
        }),
                         config);
        second.set_auxiliary_mapping(EffectiveVectorMultivariateFunction{sqr(s)});
        const auto result = recombine({first, second});
        ARIADNE_TESTING_EXPECT_EQUAL(result.auxiliary_mapping().result_size(), 1u);
        expect_bounds(apply(result.auxiliary_function().get(0) - sqr(result.state_function().get(0)), result.domain()), 0, 0);
        second.set_auxiliary_mapping(EffectiveVectorMultivariateFunction{s});
        ARIADNE_TESTING_EXPECT_EXCEPTION(recombine({first, second}));
    }
};

int main(int argc, char* argv[]) {
    ARIADNE_TESTING_SUITE("test_enclosure_recombination");
    ARIADNE_TESTING_ADD_TEST(TestEnclosureRecombination, test_handle_dispatch_clone_lifetime_and_context);
    ARIADNE_TESTING_ADD_TEST(TestEnclosureRecombination, test_reference_batch_provenance_and_empty_inputs);
    ARIADNE_TESTING_ADD_TEST(TestEnclosureRecombination, test_shared_recombination_configuration_and_acceptance);
    ARIADNE_TESTING_ADD_TEST(TestEnclosureRecombination, test_optional_profile_preserves_recombination_results);
    ARIADNE_TESTING_ADD_TEST(TestEnclosureRecombination, test_optional_per_source_profile_preserves_results);
    ARIADNE_TESTING_ADD_TEST(TestEnclosureRecombination, test_parallel_source_recombination_matches_reference);
    ARIADNE_TESTING_ADD_TEST(TestEnclosureRecombination, test_parallel_filter_across_batch_boundaries);
    ARIADNE_TESTING_ADD_TEST(TestEnclosureRecombination, test_radius_request_is_reported_without_losing_coverage);
    ARIADNE_TESTING_ADD_TEST(TestEnclosureRecombination, test_nonlinear_reference_and_full_source_coverage);
    ARIADNE_TESTING_ADD_TEST(TestEnclosureRecombination, test_disjoint_constraints_are_united_and_domains_contracted);
    ARIADNE_TESTING_ADD_TEST(TestEnclosureRecombination, test_fixed_image_components_preserve_predicates_and_variable_residuals);
    ARIADNE_TESTING_ADD_TEST(TestEnclosureRecombination, test_sparse_high_dimensional_graph_preserves_full_domain_witnesses);
    ARIADNE_TESTING_ADD_TEST(TestEnclosureRecombination, test_oblique_common_constraint_and_different_constraint_lists);
    ARIADNE_TESTING_ADD_TEST(TestEnclosureRecombination, test_constraints_reduce_residuals_without_reducing_the_box);
    ARIADNE_TESTING_ADD_TEST(TestEnclosureRecombination, test_clock_maps_and_continued_evolution);
    ARIADNE_TESTING_ADD_TEST(TestEnclosureRecombination, test_exact_joint_clock_and_state_coverage_witness);
    ARIADNE_TESTING_ADD_TEST(TestEnclosureRecombination, test_guard_constrained_joint_coverage_witness);
    ARIADNE_TESTING_ADD_TEST(TestEnclosureRecombination, test_unequal_parameter_dimensions);
    ARIADNE_TESTING_ADD_TEST(TestEnclosureRecombination, test_points_and_zero_dimensional_parameters);
    ARIADNE_TESTING_ADD_TEST(TestEnclosureRecombination, test_uniform_errors_and_rounded_parameter_maps);
    ARIADNE_TESTING_ADD_TEST(TestEnclosureRecombination, test_non_dyadic_normalisation_with_padded_parameters_and_clock);
    ARIADNE_TESTING_ADD_TEST(TestEnclosureRecombination, test_empty_singleton_and_duplicate_sources);
    ARIADNE_TESTING_ADD_TEST(TestEnclosureRecombination, test_input_contracts_and_auxiliary_mapping);
    return Ariadne::Testing::run_logging_suite(ariadne_test_suite, argc, argv);
}
