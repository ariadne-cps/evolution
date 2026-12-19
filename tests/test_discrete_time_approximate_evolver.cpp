/***************************************************************************
 *            test_discrete_time_approximate_evolver.cpp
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

/** @file tests/test_discrete_time_approximate_evolver.cpp
 *  @brief Check deterministic sampled tick trajectories, state labels and box sampling.
 */

#include <cmath>
#include <memory>
#include <type_traits>
#include <utility>
#include <vector>

#include "logging/test_runner.hpp"
#include "system/difference_algebraic_inclusion.hpp"

#include "ariadne-evolution.hpp"
#include "ariadne-testing.hpp"

using namespace Ariadne;

namespace {

using Evolver = DiscreteTimeEvolver<ApproximateTag>;
template<class E>
concept HasSetSemantics = requires(const E& e, const typename E::InitialType& pts,
                                   const typename E::TerminationType& n) {
    e.orbit(pts, n, Semantics::UPPER);
};
static_assert(!HasSetSemantics<Evolver>);
static_assert(std::is_same_v<typename EvolutionTraits<ApproximateTag, DifferenceAlgebraicEquation>::EvolverType,
                             Evolver>);

// Deliberately trajectory- and tick-dependent input choices. These are
// deterministic numerical samples, not UPPER/LOWER interpretations.
class AlternatingInputSampling final : public InputSamplingPolicy {
  public:
    AlternatingInputSampling* clone() const override {
        return new AlternatingInputSampling(*this);
    }
    Vector<FloatDPApproximation> sample(const ExactBoxType&, const InputSamplingContext& context) const override {
        const int sign = (context.step % 2u == 0u) ? 1 : -1;
        const int value = context.trajectory == 0u ? sign : -sign;
        return Vector<FloatDPApproximation>({FloatDPApproximation(value, dp)});
    }
};

// Record actual calls, including the terminal auxiliary sample. Clones share
// the observation log but do not change the deterministic sampling policy.
class RecordingInputSampling final : public InputSamplingPolicy {
  public:
    using Call = std::pair<SizeType, SizeType>;
    std::shared_ptr<std::vector<Call>> calls = std::make_shared<std::vector<Call>>();

    RecordingInputSampling* clone() const override {
        return new RecordingInputSampling(*this);
    }
    Vector<FloatDPApproximation> sample(const ExactBoxType&, const InputSamplingContext& context) const override {
        calls->emplace_back(context.trajectory, context.step);
        const int sign = context.step % 2u == 0u ? 1 : -1;
        return Vector<FloatDPApproximation>({FloatDPApproximation(context.trajectory == 0u ? sign : -sign, dp)});
    }
};

class OutsideInputSampling final : public InputSamplingPolicy {
  public:
    OutsideInputSampling* clone() const override { return new OutsideInputSampling(*this); }
    Vector<FloatDPApproximation> sample(const ExactBoxType&, const InputSamplingContext&) const override {
        return Vector<FloatDPApproximation>({FloatDPApproximation(2, dp)});
    }
};

class WrongDimensionInputSampling final : public InputSamplingPolicy {
  public:
    WrongDimensionInputSampling* clone() const override { return new WrongDimensionInputSampling(*this); }
    Vector<FloatDPApproximation> sample(const ExactBoxType&, const InputSamplingContext&) const override {
        return Vector<FloatDPApproximation>(0u, FloatDPApproximation(0, dp));
    }
};

class TestDiscreteTimeApproximateEvolver : public Testing::ContextFixture {
  public:
    using Testing::ContextFixture::ContextFixture;

    Void test_genealogical_sampled_inclusion() {
        static_assert(std::is_same_v<decltype(Evolver::StepResult::successors),
                                     std::vector<Evolver::Checkpoint>>);
        static_assert(std::is_same_v<decltype(Evolver::CommittedResult::successors),
                                     std::vector<EvolutionCheckpointId>>);
        const RealVariable x("x"), a("a"), u("u");
        const DifferenceAlgebraicInclusion inclusion(
            {next(x) = x + u}, {let(a) = x + u}, RealVariablesBox({-1 <= u <= 1}));
        RecordingInputSampling policy;
        Evolver evolver(inclusion, policy);
        const Evolver::ApproximatePointType point(
            RealSpace({x}), FloatDPApproximationPoint({0.0_x}, dp));
        const Evolver::InitialType initial{point, point};
        const auto expected_calls = std::vector<RecordingInputSampling::Call>{
            {0u, 0u},
            {1u, 0u},
            {0u, 1u},
            {0u, 2u},
            {1u, 1u},
            {1u, 2u}
        };
        const auto run = evolver.evolution_history(initial, Integer(2));
        ARIADNE_TESTING_PROVE(run.semantics() == Semantics::NONE);
        ARIADNE_TESTING_PROVE(run.time_domain_type() == TimeDomainType::DISCRETE);
        ARIADNE_TESTING_REQUIRE(run.forest.roots.size() == 2u);
        ARIADNE_TESTING_REQUIRE(policy.calls->size() == expected_calls.size());
        for (SizeType i = 0u; i != expected_calls.size(); ++i) {
            ARIADNE_TESTING_EXPECT_EQUAL(policy.calls->at(i).first, expected_calls[i].first);
            ARIADNE_TESTING_EXPECT_EQUAL(policy.calls->at(i).second, expected_calls[i].second);
        }
        auto projected = run.project_orbit();
        ARIADNE_TESTING_EXPECT_EQUAL(policy.calls->size(), expected_calls.size());
        ARIADNE_TESTING_PROVE(projected.semantics() == Semantics::NONE);
        ARIADNE_TESTING_REQUIRE(projected.curves().size() == 2u);
        ARIADNE_TESTING_PROVE(!projected.has_history());
        policy.calls->clear();
        auto retained = evolver.orbit(initial, Integer(2));
        ARIADNE_TESTING_PROVE(retained.has_history());
        ARIADNE_TESTING_PROVE(retained.semantics() == Semantics::NONE);
        ARIADNE_TESTING_PROVE(retained.time_domain_type() == TimeDomainType::DISCRETE);
        const auto native = retained.history().get<Evolver::EvolutionRun>();
        ARIADNE_TESTING_REQUIRE(native != nullptr);
        ARIADNE_TESTING_REQUIRE(native->forest.roots.size() == 2u);
        ARIADNE_TESTING_PROVE(retained.history().get<int>() == nullptr);
        const auto view = retained.history().genealogy();
        ARIADNE_TESTING_REQUIRE(view.has_value());
        view->validate_structure();
        ARIADNE_TESTING_REQUIRE(!view->roots().empty());
        const auto observed_root = view->roots().front();
        const auto observation = view->observation(observed_root);
        const auto& observed_work = native->forest.roots.at(observed_root.root_index).history.object(observed_root.native.trajectory).entries.front().work;
        ARIADNE_TESTING_PROVE(observation.state_kind == GenealogyStateKind::ORDINARY_SAMPLE);
        ARIADNE_TESTING_PROVE(observation.clock_kind == GenealogyClockKind::INTEGER_TICK);
        ARIADNE_TESTING_PROVE(observation.state.get<decltype(observed_work.point)>().get() == &observed_work.point);
        ARIADNE_TESTING_PROVE(observation.clock.get<Integer>().get() == &observed_work.index);
        const auto observed_local = view->local_result(observed_root);
        ARIADNE_TESTING_REQUIRE(observed_local.has_value());
        ARIADNE_TESTING_PROVE(observed_local->successor_count.has_value());
        ARIADNE_TESTING_PROVE(observed_local->contributions.empty());
        // Every public edge resolves the actual installed sample and its
        // clock, rather than a second copy embedded in its producer result.
        view->visit_checkpoints([&](const GenealogyCheckpoint& checkpoint) {
            const auto& tree = native->forest.roots.at(checkpoint.id.root_index).history;
            const auto& source = tree.object(checkpoint.id.native.trajectory).entries.at(checkpoint.id.native.entry);
            ARIADNE_TESTING_REQUIRE(source.result.has_value());
            const auto local = view->local_result(checkpoint.id);
            ARIADNE_TESTING_REQUIRE(local.has_value());
            ARIADNE_TESTING_PROVE(local->stop_reason == (source.work.index == Integer(2)
                                                             ? GenealogyStopReason::HORIZON
                                                             : GenealogyStopReason::NONE));
            const auto edges = view->successors(checkpoint.id);
            ARIADNE_TESTING_REQUIRE(edges.size() == source.result->successors.size());
            for (std::size_t ordinal = 0u; ordinal != edges.size(); ++ordinal) {
                const auto& edge = edges[ordinal];
                const auto target = source.result->successors[ordinal];
                ARIADNE_TESTING_PROVE(edge.operation == GenealogyOperation::PROGRESSION);
                ARIADNE_TESTING_EXPECT_EQUAL(edge.target.root_index, checkpoint.id.root_index);
                ARIADNE_TESTING_PROVE(edge.target.native == target);
                const auto& destination = tree.object(target.trajectory).entries.at(target.entry).work;
                const auto observed = view->observation(edge.target);
                ARIADNE_TESTING_PROVE(observed.state.get<decltype(destination.point)>().get() == &destination.point);
                ARIADNE_TESTING_PROVE(observed.clock.get<Integer>().get() == &destination.index);
                ARIADNE_TESTING_EXPECT_EQUAL(destination.index, source.work.index + Integer(1));
            }
        });
        const auto retained_copy = retained;
        ARIADNE_TESTING_PROVE(retained_copy.history().get<Evolver::EvolutionRun>() == native);
        ARIADNE_TESTING_PROVE(&retained_copy.curves() == &retained.curves());
        ARIADNE_TESTING_EXPECT_EQUAL(retained.curve(0u).size(), projected.curve(0u).size());
        ARIADNE_TESTING_EXPECT_EXCEPTION(retained.insert(FloatDP(3, dp), point, 0u));
        ARIADNE_TESTING_EXPECT_EQUAL(policy.calls->size(), expected_calls.size());
        retained = Evolver::OrbitType(initial, TimeDomainType::DISCRETE);
        ARIADNE_TESTING_PROVE(!retained.has_history());
        ARIADNE_TESTING_EXPECT_EQUAL(retained_copy.curve(0u).size(), 3u);
        ARIADNE_TESTING_EXPECT_EQUAL(native->forest.roots.size(), 2u);
        for (SizeType j = 0u; j != run.forest.roots.size(); ++j) {
            const auto& tree = run.forest.roots[j];
            const auto root = tree.history.root().value();
            const auto& entries = tree.history.object(root).entries;
            ARIADNE_TESTING_PROVE(tree.history.children(root).empty());
            ARIADNE_TESTING_PROVE(tree.history.metadata(root).complete());
            ARIADNE_TESTING_EXPECT_EQUAL(tree.history.metadata(root).pending_entries, 0u);
            ARIADNE_TESTING_REQUIRE(entries.size() == 3u && tree.publication_order.size() == 3u);
            ARIADNE_TESTING_PROVE(!entries[0u].origin.has_value());
            ARIADNE_TESTING_REQUIRE(projected.curve(j).size() == 3u);
            const auto& curve = projected.curve(j);
            auto actual = curve.begin();
            for (SizeType i = 0u; i != entries.size(); ++i) {
                const auto& entry = entries[i];
                ARIADNE_TESTING_EXPECT_EQUAL(entry.work.index, Integer(i));
                ARIADNE_TESTING_EXPECT_EQUAL(entry.work.sampling_step, i);
                ARIADNE_TESTING_EXPECT_EQUAL(entry.work.time.get_d(), double(i));
                ARIADNE_TESTING_REQUIRE(entry.work.inputs.size() == 1u);
                const double sign = (j == 0u) == (i % 2u == 0u) ? 1.0 : -1.0;
                ARIADNE_TESTING_EXPECT_EQUAL(entry.work.inputs[0u].raw().get_d(), sign);
                ARIADNE_TESTING_REQUIRE(entry.result.has_value());
                ARIADNE_TESTING_EXPECT_EQUAL(entry.result->successors.size(), i == 2u ? 0u : 1u);
                if (i + 1u != entries.size()) {
                    ARIADNE_TESTING_REQUIRE(entry.result->successors.size() == 1u);
                    const auto successor = entry.result->successors.front();
                    ARIADNE_TESTING_PROVE(successor == (EvolutionCheckpointId{root, i + 1u}));
                    ARIADNE_TESTING_PROVE(&tree.history.object(successor.trajectory).entries.at(successor.entry).work ==
                                          &entries[i + 1u].work);
                    ARIADNE_TESTING_PROVE(entry.result->genealogy_operation(0u) == GenealogyOperation::PROGRESSION);
                }
                ARIADNE_TESTING_PROVE(tree.publication_order[i].trajectory == root);
                ARIADNE_TESTING_EXPECT_EQUAL(tree.publication_order[i].entry, i);
                if (i != 0u) {
                    ARIADNE_TESTING_REQUIRE(entry.origin.has_value());
                    ARIADNE_TESTING_EXPECT_EQUAL(entry.origin->entry, i - 1u);
                    ARIADNE_TESTING_EXPECT_EQUAL(entry.origin->successor, 0u);
                }
                // The independent analytic path alternates +1/-1 input.
                // a[i] = x[i] + u[i], with the newly sampled input at i.
                const double initial_sign = j == 0u ? 1.0 : -1.0;
                ARIADNE_TESTING_EXPECT_EQUAL(actual->first.get_d(), static_cast<double>(i));
                ARIADNE_TESTING_EXPECT_EQUAL(actual->second[curve.space()[x]].raw().get_d(), i == 1u ? initial_sign : 0.0);
                ARIADNE_TESTING_EXPECT_EQUAL(actual->second[curve.space()[a]].raw().get_d(), i == 1u ? 0.0 : initial_sign);
                ARIADNE_TESTING_EXPECT_EQUAL(curve.space().dimension(), 2u);
                for (SizeType k = 0u; k != entry.work.point.space().dimension(); ++k)
                    ARIADNE_TESTING_EXPECT_EQUAL(actual->second[k].raw().get_d(), entry.work.point[k].raw().get_d());
                if (i + 1u != entries.size())
                    ++actual;
            }
        }

        policy.calls->clear();
        const auto zero = evolver.evolution_history(initial, Integer(0));
        ARIADNE_TESTING_EXPECT_EQUAL(policy.calls->size(), 2u);
        for (const auto& tree: zero.forest.roots) {
            const auto& entries = tree.history.object(tree.history.root().value()).entries;
            ARIADNE_TESTING_REQUIRE(entries.size() == 1u && entries[0u].result.has_value());
            ARIADNE_TESTING_PROVE(entries[0u].result->successors.empty());
        }
        policy.calls->clear();
        const auto empty = evolver.evolution_history(Evolver::InitialType{}, Integer(2));
        ARIADNE_TESTING_PROVE(empty.forest.roots.empty());
        ARIADNE_TESTING_EXPECT_EQUAL(empty.project_orbit().curves().size(), 0u);
        ARIADNE_TESTING_PROVE(policy.calls->empty());
        ARIADNE_TESTING_EXPECT_EXCEPTION(evolver.evolution_history(initial, Integer(-1)));
        OutsideInputSampling outside;
        Evolver invalid(inclusion, outside);
        ARIADNE_TESTING_EXPECT_EXCEPTION(invalid.evolution_history(initial, Integer(1)));
    }

    Void test_explicit_points_and_polymorphism() {
        const RealVariable x("x"), y("y"), z("z"), missing("missing");
        const DifferenceAlgebraicEquation map(
            {next(x) = x + 1, next(y) = y + x},
            {let(z) = x + 2 * y});
        Evolver evolver(map);
        std::unique_ptr<Evolver::Interface> sampled(evolver.clone());
        ARIADNE_TESTING_EXPECT_EQUAL(sampled->system().state_space(), RealSpace({x, y}));

        const Evolver::ApproximatePointType canonical(
            RealSpace({x, y}), FloatDPApproximationPoint({0.0_x, 2.0_x}, dp));
        const Evolver::ApproximatePointType reordered(
            RealSpace({y, x}), FloatDPApproximationPoint({2.0_x, 0.0_x}, dp));
        const Evolver::InitialType starts{canonical, reordered};

        auto result = sampled->orbit(starts, Integer(3));
        ARIADNE_TESTING_EXPECT_EQUAL(result.curves().size(), 2u);
        for (const auto& curve: result.curves()) {
            ARIADNE_TESTING_EXPECT_EQUAL(curve.size(), 4u);
            ARIADNE_TESTING_EXPECT_WITHIN(curve.end()->first.get_d(), 3.0, 1e-14);
            const auto& state = curve.end()->second;
            ARIADNE_TESTING_EXPECT_WITHIN(state[curve.space()[x]].raw().get_d(), 3.0, 1e-14);
            ARIADNE_TESTING_EXPECT_WITHIN(state[curve.space()[y]].raw().get_d(), 5.0, 1e-14);
            ARIADNE_TESTING_EXPECT_WITHIN(state[curve.space()[z]].raw().get_d(), 13.0, 1e-14);
        }

        const auto history = evolver.evolution_history(starts, Integer(3));
        ARIADNE_TESTING_REQUIRE(history.forest.roots.size() == 2u);
        auto projected = history.project_orbit();
        for (SizeType j = 0u; j != history.forest.roots.size(); ++j) {
            const auto& tree = history.forest.roots[j];
            const auto& entries = tree.history.object(tree.history.root().value()).entries;
            ARIADNE_TESTING_REQUIRE(entries.size() == 4u);
            for (const auto& entry: entries)
                ARIADNE_TESTING_EXPECT_EQUAL(entry.work.inputs.size(), 0u);
            ARIADNE_TESTING_EXPECT_EQUAL(projected.curve(j).size(), result.curve(j).size());
            const auto& actual = projected.curve(j).end()->second;
            const auto& expected = result.curve(j).end()->second;
            for (SizeType k = 0u; k != projected.curve(j).space().dimension(); ++k)
                ARIADNE_TESTING_EXPECT_EQUAL(actual[k].raw().get_d(), expected[k].raw().get_d());
        }

        auto zero = evolver.orbit(starts, Integer(0));
        ARIADNE_TESTING_EXPECT_EQUAL(zero.curves().size(), 2u);
        ARIADNE_TESTING_EXPECT_EQUAL(zero.curve(0u).size(), 1u);
        ARIADNE_TESTING_EXPECT_EQUAL(evolver.orbit(Evolver::InitialType{}, Integer(2)).curves().size(), 0u);
        ARIADNE_TESTING_EXPECT_EXCEPTION(evolver.orbit(starts, Integer(-1)));

        const Evolver::ApproximatePointType incompatible(
            RealSpace({missing, y}), FloatDPApproximationPoint({0.0_x, 2.0_x}, dp));
        ARIADNE_TESTING_EXPECT_EXCEPTION(evolver.orbit(Evolver::InitialType{incompatible}, Integer(1)));
    }

    Void test_paving_independent_sampling() {
        const RealVariable x("x"), y("y"), missing("missing");
        const DifferenceAlgebraicEquation map({next(x) = x, next(y) = y});
        Evolver evolver(map);
        const UpperBoxType box({
            {0, 1},
            {2, 4}
        });
        auto defaults = evolver.orbit(box, Integer(0));
        ARIADNE_TESTING_EXPECT_EQUAL(defaults.curves().size(), 1u);
        ARIADNE_TESTING_EXPECT_WITHIN(defaults.curve(0u).begin()->second[0u].raw().get_d(), 0.5, 1e-14);
        ARIADNE_TESTING_EXPECT_WITHIN(defaults.curve(0u).begin()->second[1u].raw().get_d(), 3.0, 1e-14);

        evolver.configuration().set_sampling_counts(SamplingCounts{
            {x, 3u},
            {y, 2u}
        });
        const auto history = evolver.evolution_history(box, Integer(1));
        ARIADNE_TESTING_EXPECT_EQUAL(history.forest.roots.size(), 6u);
        auto samples = evolver.orbit(box, Integer(1));
        ARIADNE_TESTING_EXPECT_EQUAL(samples.curves().size(), 6u);
        for (const auto& curve: samples.curves()) {
            ARIADNE_TESTING_EXPECT_EQUAL(curve.size(), 2u);
            const auto& point = curve.begin()->second;
            ARIADNE_TESTING_PROVE(point[0u].raw().get_d() >= 0.0);
            ARIADNE_TESTING_PROVE(point[0u].raw().get_d() <= 1.0);
            ARIADNE_TESTING_PROVE(point[1u].raw().get_d() >= 2.0);
            ARIADNE_TESTING_PROVE(point[1u].raw().get_d() <= 4.0);
        }

        const UpperBoxType flat({
            {0, 0},
            {2, 4}
        });
        auto flat_samples = evolver.orbit(flat, Integer(0));
        ARIADNE_TESTING_EXPECT_EQUAL(flat_samples.curves().size(), 2u);

        evolver.configuration().clear_sampling_counts();
        ARIADNE_TESTING_EXPECT_EQUAL(evolver.orbit(flat, Integer(0)).curves().size(), 1u);
        ARIADNE_TESTING_EXPECT_EXCEPTION(evolver.configuration().set_sampling_count(x, 0u));
        evolver.configuration().set_sampling_counts(SamplingCounts{
            {missing, 2u}
        });
        ARIADNE_TESTING_EXPECT_EXCEPTION(evolver.orbit(box, Integer(0)));
        evolver.configuration().clear_sampling_counts();
        ARIADNE_TESTING_EXPECT_EXCEPTION(evolver.orbit(UpperBoxType({
                                                           {0, 1}
        }),
                                                       Integer(0)));
    }

    Void test_bounded_input_inclusion_tick_sampling_and_auxiliaries() {
        const RealVariable x("x"), a("a"), u("u");
        const DifferenceAlgebraicInclusion inclusion(
            {next(x) = x + u}, {let(a) = x + u}, RealVariablesBox({-1 <= u <= 1}));
        AlternatingInputSampling policy;
        Evolver evolver(inclusion, policy);
        std::unique_ptr<Evolver::Interface> copy(evolver.clone());
        ARIADNE_TESTING_EXPECT_EQUAL(copy->system().state_space(), RealSpace({x}));
        ARIADNE_TESTING_PROVE(copy->system().has_inclusion());
        const Evolver::InitialType initial{
            Evolver::ApproximatePointType(RealSpace({x}), FloatDPApproximationPoint({0.0_x}, dp)),
            Evolver::ApproximatePointType(RealSpace({x}), FloatDPApproximationPoint({0.0_x}, dp))};
        auto orbit = copy->orbit(initial, Integer(2));
        ARIADNE_TESTING_EXPECT_EQUAL(orbit.curves().size(), 2u);
        for (SizeType j = 0u; j < 2u; ++j) {
            const auto& curve = orbit.curve(j);
            ARIADNE_TESTING_EXPECT_EQUAL(curve.size(), 3u);
            const double sign = j == 0u ? 1.0 : -1.0;
            ARIADNE_TESTING_EXPECT_WITHIN(curve.begin()->second[curve.space()[a]].raw().get_d(), sign, 1e-14);
            auto middle = curve.begin();
            ++middle;
            ARIADNE_TESTING_EXPECT_WITHIN(middle->first.get_d(), 1.0, 1e-14);
            ARIADNE_TESTING_EXPECT_WITHIN(middle->second[curve.space()[x]].raw().get_d(), sign, 1e-14);
            ARIADNE_TESTING_EXPECT_WITHIN(middle->second[curve.space()[a]].raw().get_d(), 0.0, 1e-14);
            const auto& last = curve.end()->second;
            ARIADNE_TESTING_EXPECT_WITHIN(last[curve.space()[x]].raw().get_d(), 0.0, 1e-14);
            ARIADNE_TESTING_EXPECT_WITHIN(last[curve.space()[a]].raw().get_d(), sign, 1e-14);
        }

        evolver.configuration().set_sampling_count(x, 3u);
        auto sampled = evolver.orbit(UpperBoxType({
                                         {0, 1}
        }),
                                     Integer(1));
        ARIADNE_TESTING_EXPECT_EQUAL(sampled.curves().size(), 3u);

        MidpointInputSampling midpoint;
        Evolver centred(inclusion, midpoint);
        auto centred_orbit = centred.orbit(Evolver::InitialType{initial.front()}, Integer(2));
        const auto& end = centred_orbit.curve(0u).end()->second;
        ARIADNE_TESTING_EXPECT_WITHIN(end[centred_orbit.curve(0u).space()[x]].raw().get_d(), 0.0, 1e-14);
        ARIADNE_TESTING_EXPECT_WITHIN(end[centred_orbit.curve(0u).space()[a]].raw().get_d(), 0.0, 1e-14);

        OutsideInputSampling outside;
        WrongDimensionInputSampling wrong_size;
        Evolver out_of_box(inclusion, outside);
        Evolver invalid_dimension(inclusion, wrong_size);
        ARIADNE_TESTING_EXPECT_EXCEPTION(out_of_box.orbit(initial, Integer(1)));
        ARIADNE_TESTING_EXPECT_EXCEPTION(invalid_dimension.orbit(initial, Integer(1)));
        // No samples are required when no initial trajectories exist.
        ARIADNE_TESTING_EXPECT_EQUAL(evolver.orbit(Evolver::InitialType{}, Integer(2)).curves().size(), 0u);
    }
};

} // namespace

int main(int argc, char** argv) {
    ARIADNE_TESTING_SUITE("test_discrete_time_approximate_evolver");
    ARIADNE_TESTING_ADD_TEST(TestDiscreteTimeApproximateEvolver, test_genealogical_sampled_inclusion);
    ARIADNE_TESTING_ADD_TEST(TestDiscreteTimeApproximateEvolver, test_explicit_points_and_polymorphism);
    ARIADNE_TESTING_ADD_TEST(TestDiscreteTimeApproximateEvolver, test_paving_independent_sampling);
    ARIADNE_TESTING_ADD_TEST(TestDiscreteTimeApproximateEvolver, test_bounded_input_inclusion_tick_sampling_and_auxiliaries);
    return Testing::run_logging_suite(ariadne_test_suite, argc, argv);
}
