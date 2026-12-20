/***************************************************************************
 *            test_continuous_time_evolver.cpp
 *
 *  Copyright  2006-21  Pieter Collins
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

/** @file tests/test_continuous_time_evolver.cpp
 *  @brief Test vector field evolver behavior and numerical invariants.
 */

#include <algorithm>
#include <fstream>
#include <iostream>
#include <sstream>
#include <utility>
#include <vector>

#include "../src/evolution_time.hpp"
#include "affine_series_test_integrator.hpp"
#include "algebra/algebra.hpp"
#include "algebra/matrix.hpp"
#include "algebra/vector.hpp"
#include "drawing/labelled_figure.hpp"
#include "evolution/continuous_time_evolver.hpp"
#include "evolution/continuous_trajectory_evidence.hpp"
#include "evolution/enclosure.hpp"
#include "evolution/genealogy_time_slice.hpp"
#include "evolution/orbit.hpp"
#include "function/constraint.hpp"
#include "function/function.hpp"
#include "function/taylor_function.hpp"
#include "geometry/box.hpp"
#include "integration/exponential_series_integrator.hpp"
#include "integration/integrator.hpp"
#include "integration/posterior_taylor_integrator.hpp"
#include "integration/validated_integration_request.hpp"
#include "log_verbosity_scope.hpp"
#include "logging/logging.hpp"
#include "logging/test_runner.hpp"
#include "numeric/rational.hpp"
#include "set/list_set.hpp"
#include "threading/thread_manager.hpp"
#include "utility/tuple.hpp"

#include "ariadne-integration.hpp"
#include "ariadne-testing.hpp"
#include "expression-set/expression_set.hpp"

using namespace Ariadne;
using namespace std;

template<class IVL1, class IVL2>
decltype(auto) subset(LabelledBox<IVL1> bx1, LabelledBox<IVL2> bx2) {
    return subset(bx1.euclidean_set(), bx2.euclidean_set());
}

class TestContinuousTimeEvolver : public Ariadne::Testing::ContextFixture {
  public:
    Void test_genealogical_unsplit_initial() {
        using Evolver = ContinuousTimeEvolver<ValidatedTag>;
        RealVariable x("x");
        const OrdinaryDifferentialAlgebraicEquation equation({dot(x) = 1});
        TaylorPicardIntegrator integrator(step_maximum_error = 1e-8);
        Evolver evolver(equation, integrator);
        evolver.configuration().set_maximum_enclosure_radius(0.75);
        evolver.configuration().set_maximum_step_size(0.125);
        evolver.configuration().set_enable_reconditioning(false);
        const auto initial = evolver.enclosure(ExactBoxType({
            {-1.0_x, 1.0_x}
        }));
        struct RestoreConcurrency {
            std::size_t previous = ThreadManager::instance().concurrency();
            ~RestoreConcurrency() { ThreadManager::instance().set_concurrency(previous); }
        } restore;
        for (std::size_t concurrency: {0u, 2u}) {
            ThreadManager::instance().set_concurrency(concurrency);
            const auto upper = evolver.evolution_history(initial, Real(0.125_x), Semantics::UPPER);
            const auto root = upper.history.root().value();
            ARIADNE_TESTING_PROVE(upper.history.children(root).empty());
            const auto& entries = upper.history.object(root).entries;
            ARIADNE_TESTING_REQUIRE(entries.size() == 2u);
            ARIADNE_TESTING_PROVE(upper.history.metadata(root).complete());
            ARIADNE_TESTING_EXPECT_EQUAL(entries[0u].work.first, Dyadic(0u));
            ARIADNE_TESTING_EXPECT_EQUAL(entries[1u].work.first, Dyadic(0.125_x));
            ARIADNE_TESTING_REQUIRE(entries[0u].result.has_value() && entries[1u].result.has_value());
            ARIADNE_TESTING_PROVE(entries[0u].result->kind == Evolver::StepKind::ADVANCE);
            ARIADNE_TESTING_REQUIRE(entries[0u].result->successors.size() == 1u);
            ARIADNE_TESTING_PROVE(entries[0u].result->successors.front() == (EvolutionCheckpointId{root, 1u}));
            ARIADNE_TESTING_PROVE(entries[1u].result->successors.empty());
            const auto projected = upper.project_orbit();
            ARIADNE_TESTING_PROVE(!projected.has_history());
            ARIADNE_TESTING_PROVE(projected.semantics() == Semantics::UPPER);
            ARIADNE_TESTING_PROVE(projected.time_domain_type() == TimeDomainType::CONTINUOUS);
            // x(t)=x(0)+t over the entire initial interval.
            using Bounds = std::vector<std::pair<double, double>>;
            const auto check_bounds = [&](const auto& collection, const Bounds& expected) {
                ARIADNE_TESTING_REQUIRE(collection.size() == expected.size());
                Bounds actual;
                for (const auto& enclosure: collection) {
                    const auto box = enclosure.euclidean_set().bounding_box();
                    actual.emplace_back(box[0u].lower_bound().raw().get_d(), box[0u].upper_bound().raw().get_d());
                }
                std::sort(actual.begin(), actual.end());
                for (std::size_t i = 0u; i != expected.size(); ++i) {
                    ARIADNE_TESTING_EXPECT_WITHIN(actual[i].first, expected[i].first, 1e-8);
                    ARIADNE_TESTING_EXPECT_WITHIN(actual[i].second, expected[i].second, 1e-8);
                }
            };
            check_bounds(projected.reach(), {
                                                {-1.0, 1.125}
            });
            const Bounds endpoints{
                {-0.875, 1.125}
            };
            check_bounds(projected.intermediate(), endpoints);
            check_bounds(projected.final(), endpoints);
            for (const auto& enclosure: projected.final())
                ARIADNE_TESTING_PROVE(subset(cast_exact_interval(enclosure.time_function().range()), ExactIntervalType(0.125_x, 0.125_x)));
        }

        const auto lower = evolver.evolution_history(initial, Real(0.125_x), Semantics::LOWER);
        const auto lower_root = lower.history.root().value();
        const auto& lower_entries = lower.history.object(lower_root).entries;
        ARIADNE_TESTING_REQUIRE(lower_entries.size() == 1u && lower_entries[0u].result.has_value());
        ARIADNE_TESTING_PROVE(lower.history.children(lower_root).empty());
        ARIADNE_TESTING_PROVE(lower_entries[0u].result->kind == Evolver::StepKind::LOWER_SIZE_LIMIT);
        ARIADNE_TESTING_PROVE(lower_entries[0u].result->genealogy_stop_reason() == GenealogyStopReason::LOWER_SIZE_LIMIT);
        ARIADNE_TESTING_PROVE(lower_entries[0u].result->successors.empty());
        const auto stopped = lower.project_orbit();
        ARIADNE_TESTING_PROVE(stopped.reach().empty());
        ARIADNE_TESTING_PROVE(stopped.intermediate().empty());
        ARIADNE_TESTING_PROVE(stopped.final().empty());

        const auto retained = evolver.orbit(initial, Real(0.125_x), Semantics::UPPER);
        ARIADNE_TESTING_PROVE(retained.has_history());
        const auto native = retained.history().get<Evolver::EvolutionRun>();
        ARIADNE_TESTING_REQUIRE(native != nullptr);
        ARIADNE_TESTING_PROVE(retained.history().get<int>() == nullptr);
        ARIADNE_TESTING_PROVE(retained.time_domain_type() == TimeDomainType::CONTINUOUS);
        ARIADNE_TESTING_PROVE(retained.semantics() == Semantics::UPPER);
        const auto copy = retained;
        ARIADNE_TESTING_PROVE(copy.history().get<Evolver::EvolutionRun>() == native);
        ARIADNE_TESTING_PROVE(&copy.final() == &retained.final());
        ARIADNE_TESTING_EXPECT_EQUAL(retained.final().size(), 1u);
        ARIADNE_TESTING_PROVE(native->history.children(native->history.root().value()).empty());
        const auto view = retained.history().genealogy();
        ARIADNE_TESTING_REQUIRE(view.has_value());
        view->validate_structure();
        const auto roots = view->roots();
        ARIADNE_TESTING_REQUIRE(roots.size() == 1u);
        ARIADNE_TESTING_REQUIRE(!view->roots().empty());
        const auto observed_root = view->roots().front();
        const auto observation = view->observation(observed_root);
        const auto& observed_work = native->history.object(observed_root.native.trajectory).entries.front().work;
        ARIADNE_TESTING_PROVE(observation.state_kind == GenealogyStateKind::ORDINARY_ENCLOSURE);
        ARIADNE_TESTING_PROVE(observation.clock_kind == GenealogyClockKind::DYADIC_EVOLUTION_TIME);
        ARIADNE_TESTING_PROVE(observation.state.get<decltype(observed_work.second)>().get() == &observed_work.second);
        ARIADNE_TESTING_PROVE(observation.clock.get<Dyadic>().get() == &observed_work.first);
        bool checked_reach_section = false;
        view->visit_checkpoints([&](const GenealogyCheckpoint& entry) {
            const auto local = view->local_result(entry.id);
            const auto& expected = (native->history).object(entry.id.native.trajectory).entries.at(entry.id.native.entry).result;
            ARIADNE_TESTING_PROVE(local.has_value() == expected.has_value());
            if (local) {
                ARIADNE_TESTING_REQUIRE(expected.has_value());
                ARIADNE_TESTING_PROVE(local->native.get<Evolver::CommittedResult>().get() == &*expected);
                ARIADNE_TESTING_PROVE(local->stop_reason == (expected->kind == Evolver::StepKind::HORIZON
                                                                 ? GenealogyStopReason::HORIZON
                                                                 : GenealogyStopReason::NONE));
                ARIADNE_TESTING_REQUIRE(local->successor_count.has_value());
                ARIADNE_TESTING_EXPECT_EQUAL(*local->successor_count, expected->successors.size());
                const auto outgoing = view->successors(entry.id);
                ARIADNE_TESTING_REQUIRE(outgoing.size() == expected->successors.size());
                for (const auto& edge: outgoing) {
                    ARIADNE_TESTING_REQUIRE(edge.successor_ordinal.has_value());
                    ARIADNE_TESTING_REQUIRE(*edge.successor_ordinal < expected->successors.size());
                    ARIADNE_TESTING_PROVE(edge.target.native == expected->successors[*edge.successor_ordinal]);
                    ARIADNE_TESTING_PROVE(edge.operation == expected->genealogy_operation(*edge.successor_ordinal));
                }
                ARIADNE_TESTING_EXPECT_EQUAL(local->contributions.size(), expected->contributions.size());
                for (std::size_t i = 0u; i != local->contributions.size(); ++i) {
                    const auto& output = local->contributions[i];
                    ARIADNE_TESTING_PROVE(output.kind == expected->contributions[i].kind);
                    ARIADNE_TESTING_PROVE(!output.discrete_tick);
                    ARIADNE_TESTING_PROVE(output.enclosure.get<LabelledEnclosure>().get() == &expected->contributions[i].enclosure);
                    ARIADNE_TESTING_PROVE(output.continuous_time_function.get<ValidatedScalarMultivariateFunctionPatch>().get() == &expected->contributions[i].enclosure.time_function());
                    if (output.kind == EvolutionSetKind::REACH && !checked_reach_section) {
                        const auto& original = expected->contributions[i].enclosure;
                        const auto constraint_count = original.number_of_constraints();
                        const auto section = outer_time_slice(output, 1 / 32_q, 3 / 32_q);
                        const auto* labelled = std::get_if<LabelledEnclosure>(&section);
                        ARIADNE_TESTING_REQUIRE(labelled != nullptr);
                        ARIADNE_TESTING_EXPECT_EQUAL(labelled->state_space(), original.state_space());
                        ARIADNE_TESTING_EXPECT_EQUAL(labelled->number_of_constraints(), constraint_count + 2u);
                        ARIADNE_TESTING_EXPECT_EQUAL(original.number_of_constraints(), constraint_count);
                        checked_reach_section = true;
                    }
                }
            }
        });
        ARIADNE_TESTING_PROVE(checked_reach_section);
        const auto outgoing = view->successors(roots.front());
        ARIADNE_TESTING_REQUIRE(outgoing.size() == 1u);
        ARIADNE_TESTING_PROVE(outgoing.front().kind == GenealogyEdgeKind::CONTINUATION);
        ARIADNE_TESTING_PROVE(outgoing.front().operation == GenealogyOperation::PROGRESSION);
    }

    Void test_initial_partition_precedes_propagation() {
        using Evolver = ContinuousTimeEvolver<ValidatedTag>;
        RealVariable x("x");
        const OrdinaryDifferentialAlgebraicEquation equation({dot(x) = 1});
        TaylorPicardIntegrator integrator(step_maximum_error = 1e-8);
        Evolver evolver(equation, integrator);
        evolver.configuration().set_maximum_step_size(0.125);
        evolver.configuration().set_enable_reconditioning(false);
        evolver.configuration().set_maximum_enclosure_radius(0.25);
        evolver.configuration().set_initial_subdivision_depth(1u);
        const auto initial = evolver.enclosure(ExactBoxType({
            {-1.0_x, 1.0_x}
        }));
        const auto orbit = evolver.orbit(initial, Real(0.25_x), Semantics::UPPER);
        const auto run = orbit.history().get<Evolver::EvolutionRun>();
        ARIADNE_TESTING_REQUIRE(run != nullptr);
        const auto root = run->history.root().value();
        const auto children = run->history.children(root);
        ARIADNE_TESTING_REQUIRE(children.size() == 2u);
        const auto& root_entries = run->history.object(root).entries;
        ARIADNE_TESTING_REQUIRE(root_entries.size() == 1u && root_entries.front().result.has_value());
        ARIADNE_TESTING_PROVE(root_entries.front().result->kind == Evolver::StepKind::INITIAL_SUBDIVISION);
        ARIADNE_TESTING_PROVE(root_entries.front().result->contributions.empty());
        const auto view = orbit.history().genealogy();
        ARIADNE_TESTING_REQUIRE(view.has_value() && view->roots().size() == 1u);
        const auto edges = view->successors(view->roots().front());
        ARIADNE_TESTING_REQUIRE(edges.size() == 2u);
        for (std::size_t i = 0u; i != children.size(); ++i) {
            const auto child = children[i];
            ARIADNE_TESTING_PROVE(edges[i].operation == GenealogyOperation::INITIAL_SUBDIVISION);
            ARIADNE_TESTING_PROVE(edges[i].target.native == (EvolutionCheckpointId{child, 0u}));
            ARIADNE_TESTING_PROVE(run->history.children(child).empty());
            const auto& branch = run->history.object(child).entries;
            ARIADNE_TESTING_REQUIRE(branch.size() >= 3u);
            ARIADNE_TESTING_EXPECT_EQUAL(branch.front().work.first, Dyadic(0u));
            ARIADNE_TESTING_EXPECT_EQUAL(branch.back().work.first, Dyadic(0.25_x));
            ARIADNE_TESTING_PROVE(run->history.metadata(child).complete());
        }
        ARIADNE_TESTING_REQUIRE(orbit.final().size() == 2u);
        for (std::size_t i = 0u; i != 2u; ++i) {
            const auto bounds = orbit.final()[i].euclidean_set().bounding_box()[0u];
            ARIADNE_TESTING_EXPECT_WITHIN(bounds.lower_bound().raw().get_d(), -0.75 + static_cast<double>(i), 1e-8);
            ARIADNE_TESTING_EXPECT_WITHIN(bounds.upper_bound().raw().get_d(), 0.25 + static_cast<double>(i), 1e-8);
        }
        const auto zero = evolver.orbit(initial, Real(0), Semantics::UPPER);
        ARIADNE_TESTING_EXPECT_EQUAL(zero.final().size(), 2u);
        const auto point = evolver.enclosure(ExactBoxType({
            {0, 0}
        }));
        const auto degenerate = evolver.orbit(point, Real(0), Semantics::UPPER);
        ARIADNE_TESTING_EXPECT_EQUAL(degenerate.final().size(), 1u);
        const auto lower_zero = evolver.orbit(initial, Real(0), Semantics::LOWER);
        ARIADNE_TESTING_EXPECT_EQUAL(lower_zero.final().size(), 2u);
        // Keep the genuine initial partition while allowing both exact
        // half-boxes to evolve under the independent LOWER size policy.
        evolver.configuration().set_maximum_enclosure_radius(1.0);
        const auto lower = evolver.orbit(initial, Real(0.25_x), Semantics::LOWER);
        ARIADNE_TESTING_REQUIRE(lower.final().size() == 2u);
        const auto lower_run = lower.history().get<Evolver::EvolutionRun>();
        ARIADNE_TESTING_REQUIRE(lower_run != nullptr);
        const auto lower_children = lower_run->history.children(lower_run->history.root().value());
        ARIADNE_TESTING_REQUIRE(lower_children.size() == 2u);
        for (std::size_t i = 0u; i != lower_children.size(); ++i) {
            ARIADNE_TESTING_PROVE(lower_run->history.children(lower_children[i]).empty());
            const auto& branch = lower_run->history.object(lower_children[i]).entries;
            ARIADNE_TESTING_EXPECT_EQUAL(branch.back().work.first, Dyadic(0.25_x));
            const auto bounds = lower.final()[i].euclidean_set().bounding_box()[0u];
            ARIADNE_TESTING_EXPECT_WITHIN(bounds.lower_bound().raw().get_d(), -0.75 + static_cast<double>(i), 1e-8);
            ARIADNE_TESTING_EXPECT_WITHIN(bounds.upper_bound().raw().get_d(), 0.25 + static_cast<double>(i), 1e-8);
        }
    }

    Void test_continuous_lower_trajectory_evidence() {
        RealVariable x("x");
        const OrdinaryDifferentialAlgebraicEquation equation({dot(x) = 1});
        TaylorPicardIntegrator integrator(step_maximum_error = 1e-8);
        ContinuousTimeEvolver<ValidatedTag> evolver(equation, integrator);
        auto& config = evolver.configuration();
        config.set_maximum_step_size(0.125);
        config.set_enable_reconditioning(false);
        const Rational horizon(1, 4);
        const auto initial = evolver.enclosure(ExactBoxType({
            {-1.0_x, 1.0_x}
        }));
        config.set_initial_subdivision_depth(1u);
        const auto lower = evolver.evolution_history(initial, Real(0.25_x), Semantics::LOWER);
        const auto candidates = continuous_lower_witness_candidates(lower, horizon);
        ARIADNE_TESTING_REQUIRE(candidates.size() == 2u);
        for (const auto& candidate: candidates) {
            const auto& seed = lower.history.object(candidate.seed.trajectory).entries.front().work.second;
            ARIADNE_TESTING_PROVE(continuous_witness_seed_feasible(lower, horizon, candidate, seed.parameter_domain()));
            ARIADNE_TESTING_PROVE(!continuous_witness_seed_feasible(lower, horizon, candidate, ExactBoxType({
                                                                                                   {2.0_x, 2.0_x}
            })));
            ARIADNE_TESTING_PROVE(!continuous_witness_seed_feasible(lower, Rational(1, 2), candidate, seed.parameter_domain()));
        }
        const auto upper = evolver.evolution_history(initial, Real(0.25_x), Semantics::UPPER);
        ARIADNE_TESTING_PROVE(continuous_lower_witness_candidates(upper, horizon).empty());
        auto malformed = evolver.evolution_history(initial, Real(0.25_x), Semantics::LOWER);
        const auto branch = malformed.history.children(malformed.history.root().value()).front();
        malformed.history.object(branch).entries.back().work.first = Dyadic(0.5_x);
        ARIADNE_TESTING_EXPECT_EQUAL(continuous_lower_witness_candidates(malformed, horizon).size(), 1u);

        // Widen clock errors without changing the underlying numerical
        // flow, states, exact relative durations or source feasibility.
        auto clock_uncertain_run = evolver.evolution_history(initial, Real(0.25_x), Semantics::LOWER);
        const auto widen = [](LabelledEnclosure& enclosure) {
            auto clock = dynamic_cast<const ValidatedScalarMultivariateTaylorFunctionModelDP&>(enclosure.time_function().reference());
            clock.set_error(FloatDPError(0x1p-20_x, dp));
            enclosure.set_time_function(ValidatedScalarMultivariateFunctionPatch(clock));
        };
        for (const auto node: clock_uncertain_run.history.children(clock_uncertain_run.history.root().value())) {
            auto& entries = clock_uncertain_run.history.object(node).entries;
            for (auto& entry: entries) {
                if (entry.work.first != Dyadic(0u))
                    widen(entry.work.second);
                for (auto& contribution: entry.result->contributions) {
                    if (contribution.kind != EvolutionSetKind::REACH)
                        widen(contribution.enclosure);
                }
            }
            const auto clock = EvolutionDetail::continuous_evidence_clock_range(entries.back().work.second);
            ARIADNE_TESTING_REQUIRE(clock.has_value());
            ARIADNE_TESTING_PROVE(clock->lower_bound() < clock->upper_bound());
        }
        const auto rounded_candidates = continuous_lower_witness_candidates(clock_uncertain_run, horizon);
        ARIADNE_TESTING_REQUIRE(rounded_candidates.size() == 2u);
        for (const auto& candidate: rounded_candidates) {
            const auto& seed = clock_uncertain_run.history.object(candidate.seed.trajectory).entries.front().work.second;
            ARIADNE_TESTING_PROVE(continuous_witness_seed_feasible(clock_uncertain_run, horizon, candidate, seed.parameter_domain()));
        }

        config.set_initial_subdivision_depth(0u);
        config.set_maximum_enclosure_radius(0.125);
        const auto stopped = evolver.evolution_history(initial, Real(0.25_x), Semantics::LOWER);
        ARIADNE_TESTING_PROVE(continuous_lower_witness_candidates(stopped, horizon).empty());
        const auto zero = evolver.evolution_history(initial, Real(0), Semantics::LOWER);
        const auto zero_candidates = continuous_lower_witness_candidates(zero, Rational(0));
        ARIADNE_TESTING_REQUIRE(zero_candidates.size() == 1u);
        ARIADNE_TESTING_PROVE(continuous_witness_seed_feasible(zero, Rational(0), zero_candidates.front(), initial.parameter_domain()));

        auto constrained = initial;
        const auto coordinate = EffectiveScalarMultivariateFunction::coordinate(1u, 0u);
        constrained.new_positive_state_constraint(coordinate - Real(1 / 4_q));
        constrained.new_negative_state_constraint(coordinate - Real(1 / 2_q));
        const auto constrained_run = evolver.evolution_history(constrained, Real(0), Semantics::LOWER);
        const auto constrained_candidates = continuous_lower_witness_candidates(constrained_run, Rational(0));
        ARIADNE_TESTING_REQUIRE(constrained_candidates.size() == 1u);
        const auto candidate = constrained_candidates.front();
        ARIADNE_TESTING_PROVE(!continuous_witness_seed_feasible(constrained_run, Rational(0), candidate, initial.parameter_domain()));
        ARIADNE_TESTING_PROVE(continuous_witness_seed_feasible(constrained_run, Rational(0), candidate, ExactBoxType({
                                                                                                            {0.375_x, 0.375_x}
        })));
    }

    Void test_ordinary_recombination_at_native_time() {
        using Evolver = ContinuousTimeEvolver<ValidatedTag>;
        RealVariable x("x");
        const OrdinaryDifferentialAlgebraicEquation equation({dot(x) = 1});
        TaylorPicardIntegrator integrator(step_maximum_error = 1e-8);
        Evolver evolver(equation, integrator);
        auto& config = evolver.configuration();
        config.set_maximum_step_size(0.125);
        config.set_enable_reconditioning(false);
        config.set_initial_subdivision_depth(1u);
        const auto initial = evolver.enclosure(ExactBoxType({
            {-1.0_x, 1.0_x}
        }));
        ARIADNE_TESTING_EXPECT_EQUAL(config.recombination_group_size(), 0u);
        ARIADNE_TESTING_EXPECT_EXCEPTION(config.set_recombination_group_size(1u));
        const auto separate = evolver.orbit(initial, Real(0.25_x), Semantics::UPPER);
        ARIADNE_TESTING_EXPECT_EQUAL(separate.final().size(), 2u);
        config.set_recombination_group_size(2u);
        const auto merged = evolver.orbit(initial, Real(0.25_x), Semantics::UPPER);
        const auto run = merged.history().get<Evolver::EvolutionRun>();
        ARIADNE_TESTING_REQUIRE(run != nullptr);
        const auto view = merged.history().genealogy();
        ARIADNE_TESTING_REQUIRE(view.has_value());
        view->validate_structure();
        std::size_t retired = 0u, replacements = 0u;
        view->visit_checkpoints([&](const GenealogyCheckpoint& entry) {
            const auto& work = run->history.object(entry.id.native.trajectory).entries.at(entry.id.native.entry).work;
            if (entry.status == GenealogyCheckpointStatus::RETIRED) {
                ++retired;
                ARIADNE_TESTING_EXPECT_EQUAL(work.first, Dyadic(0.125_x));
            }
            if (!entry.incoming.empty() && entry.incoming.front().operation == GenealogyOperation::RECOMBINATION) {
                ++replacements;
                ARIADNE_TESTING_EXPECT_EQUAL(work.first, Dyadic(0.125_x));
                ARIADNE_TESTING_PROVE(!work.previous_carried_step);
                ARIADNE_TESTING_PROVE(!work.step_history);
                ARIADNE_TESTING_PROVE(!work.controller);
                ARIADNE_TESTING_EXPECT_EQUAL(entry.incoming.size(), 2u);
            }
        });
        ARIADNE_TESTING_EXPECT_EQUAL(retired, 2u);
        ARIADNE_TESTING_EXPECT_EQUAL(replacements, 1u);
        ARIADNE_TESTING_REQUIRE(merged.final().size() == 1u);
        ARIADNE_TESTING_PROVE(subset(ExactBoxType({
                                         {-0.75_x, 1.25_x}
        }),
                                     cast_exact_box(merged.final()[0u].euclidean_set().bounding_box())));
        ARIADNE_TESTING_PROVE(subset(cast_exact_interval(merged.final()[0u].time_function().range()),
                                     ExactIntervalType(0.25_x, 0.25_x)));
        ARIADNE_TESTING_EXPECT_EQUAL(evolver.orbit(initial, Real(0), Semantics::UPPER).final().size(), 2u);
        ARIADNE_TESTING_EXPECT_EQUAL(evolver.orbit(initial, Real(0.125_x), Semantics::UPPER).final().size(), 2u);
        ARIADNE_TESTING_EXPECT_EQUAL(evolver.orbit(initial, Real(0.25_x), Semantics::LOWER).final().size(), 2u);
        config.set_recombination_context(EnclosureRecombinationContext(0.125_x));
        const auto rejected = evolver.orbit(initial, Real(0.25_x), Semantics::UPPER);
        ARIADNE_TESTING_EXPECT_EQUAL(rejected.final().size(), 2u);
        const auto rejected_view = rejected.history().genealogy();
        ARIADNE_TESTING_REQUIRE(rejected_view.has_value());
        rejected_view->validate_structure();
        rejected_view->visit_edges([&](const GenealogyEdge& edge) {
            ARIADNE_TESTING_PROVE(edge.operation != GenealogyOperation::RECOMBINATION);
        });
    }

    Void test_recombination_respects_independent_adaptive_clocks() {
        using Evolver = ContinuousTimeEvolver<ValidatedTag>;
        // The sign of the state identifies each original branch for x'=0.
        // Control accepted durations through a real validated solver, while
        // recording the actual unmodified requests from the evolution runner.
        class UnequalIntegrator : public GradedTaylorSeriesIntegrator {
          public:
            using Request = std::pair<StepSizeType, StepSizeType>;
            struct Requests {
                std::vector<Request> left, right;
            };
            std::shared_ptr<Requests> requests = std::make_shared<Requests>();
            StepSizeType right_cap;
            explicit UnequalIntegrator(StepSizeType cap)
                : GradedTaylorSeriesIntegrator(StepMaximumError(1e-8)), right_cap(cap) {}
            UnequalIntegrator* clone() const override { return new UnequalIntegrator(*this); }
            ValidatedIntegrationStep _unconditioned_step(const ValidatedIntegrationRequest& request) const override {
                const bool left = request.initial()[0u].upper_bound().get_d() < 0.25;
                auto& trace = left ? requests->left : requests->right;
                trace.emplace_back(request.initial_time(), request.time_step());
                const auto bound = left ? StepSizeType(0.125_x) : right_cap;
                const auto cap = request.time_step() < bound ? request.time_step() : bound;
                const auto* field = request.field_as<ValidatedVectorMultivariateFunction>();
                return GradedTaylorSeriesIntegrator::_unconditioned_step(
                    ValidatedIntegrationRequest(*field, request.initial(), suggest(cap), request.initial_time()));
            }
        };
        RealVariable x("x");
        const OrdinaryDifferentialAlgebraicEquation equation({dot(x) = 0});
        for (const bool meet: {false, true}) {
            UnequalIntegrator integrator(meet ? StepSizeType(0.375_x) : StepSizeType(0.3125_x));
            Evolver evolver(equation, integrator);
            auto& config = evolver.configuration();
            config.set_maximum_step_size(0.5);
            config.set_enable_reconditioning(false);
            config.set_initial_subdivision_depth(1u);
            const auto initial = evolver.enclosure(ExactBoxType({
                {-1.0_x, 1.0_x}
            }));
            const auto baseline = evolver.evolution_history(initial, Real(0.5_x), Semantics::UPPER);
            validate_evolution_history(baseline.history);
            ARIADNE_TESTING_REQUIRE(baseline.project_orbit().final().size() == 2u);
            const auto expected = *integrator.requests;
            ARIADNE_TESTING_REQUIRE(expected.left.size() == 4u && expected.right.size() == 2u);
            ARIADNE_TESTING_EXPECT_EQUAL(expected.left[1u].first, StepSizeType(0.125_x));
            ARIADNE_TESTING_EXPECT_EQUAL(expected.left[2u].first, StepSizeType(0.25_x));
            ARIADNE_TESTING_EXPECT_EQUAL(expected.left[3u].first, StepSizeType(0.375_x));
            ARIADNE_TESTING_EXPECT_EQUAL(expected.right[1u].first, integrator.right_cap);
            *integrator.requests = {};
            config.set_recombination_group_size(2u);
            const auto result = evolver.evolution_history(initial, Real(0.5_x), Semantics::UPPER);
            validate_evolution_history(result.history);
            const auto& actual = *integrator.requests;
            const auto check_requests = [&](const auto& observed, const auto& reference, std::size_t count) {
                ARIADNE_TESTING_REQUIRE(observed.size() >= count && reference.size() >= count);
                for (std::size_t i = 0u; i != count; ++i) {
                    ARIADNE_TESTING_EXPECT_EQUAL(observed[i].first, reference[i].first);
                    ARIADNE_TESTING_EXPECT_EQUAL(observed[i].second, reference[i].second);
                }
            };
            // Left's third step straddles the other branch's 5/16 clock
            // in the nonmeeting case. Its proposal must not be truncated.
            check_requests(actual.left, expected.left, meet ? 3u : 4u);
            check_requests(actual.right, expected.right, meet ? 1u : 2u);
            const auto root = result.history.root().value();
            const auto children = result.history.children(root);
            ARIADNE_TESTING_REQUIRE(children.size() == (meet ? 3u : 2u));
            std::size_t replacements = 0u;
            for (const auto child: children) {
                const auto& metadata = result.history.metadata(child);
                if (metadata.recombined_checkpoints.empty())
                    continue;
                ++replacements;
                ARIADNE_TESTING_REQUIRE(metadata.recombined_checkpoints.size() == 2u);
                const auto& replacement = result.history.object(child).entries.front().work;
                ARIADNE_TESTING_EXPECT_EQUAL(replacement.first, Dyadic(0.375_x));
                ARIADNE_TESTING_PROVE(!replacement.step_history);
                for (const auto source: metadata.recombined_checkpoints) {
                    const auto& trajectory = result.history.object(source.trajectory);
                    const auto& work = trajectory.entries.at(source.entry).work;
                    ARIADNE_TESTING_EXPECT_EQUAL(work.first, replacement.first);
                    ARIADNE_TESTING_PROVE(!trajectory.entries.at(source.entry).result);
                }
            }
            ARIADNE_TESTING_EXPECT_EQUAL(replacements, meet ? 1u : 0u);
            const auto projected = result.project_orbit();
            ARIADNE_TESTING_REQUIRE(projected.final().size() == (meet ? 1u : 2u));
            ARIADNE_TESTING_PROVE(subset(ExactBoxType({
                                             {-1.0_x, 1.0_x}
            }),
                                         cast_exact_box(projected.final().bounding_box().euclidean_set())));
            if (!meet) {
                ARIADNE_TESTING_EXPECT_EQUAL(actual.left.size(), expected.left.size());
                ARIADNE_TESTING_EXPECT_EQUAL(actual.right.size(), expected.right.size());
                ARIADNE_TESTING_EXPECT_EQUAL(projected.reach().size(), baseline.project_orbit().reach().size());
            }
        }
    }

    Void test_adaptive_history_does_not_inherit_subthreshold_steps() {
        const Dyadic cap(0.5_x);
        const Dyadic tiny(1, 30u);
        std::optional<AdaptiveStepProposal> history(AdaptiveStepProposal{cap});
        EvolutionDetail::observe_adaptive_step(history, cap, cap, tiny);
        ARIADNE_TESTING_PROVE(!history.has_value());
        // Small explicitly configured caps are still valid, and history is
        // meaningful for a caller deliberately working at that scale.
        history.emplace(tiny);
        EvolutionDetail::observe_adaptive_step(history, tiny, tiny, tiny / 2u);
        ARIADNE_TESTING_REQUIRE(history.has_value());
        ARIADNE_TESTING_EXPECT_EQUAL(history->propose(cap), tiny / 2u);
        // Ordinary shortened durations retain the original growth policy.
        history.emplace(cap);
        EvolutionDetail::observe_adaptive_step(history, cap, cap, Dyadic(0.125_x));
        ARIADNE_TESTING_REQUIRE(history.has_value());
        ARIADNE_TESTING_EXPECT_EQUAL(history->propose(cap), Dyadic(0.125_x));
    }

    Void test_adaptive_step_proposal_per_orbit() {
        // A solver whose local certificate is limited to 1/8, even when
        // offered a larger maximum. Observe the actual requests, not just
        // the accepted step count, which is identical for both policies.
        class LimitedIntegrator : public GradedTaylorSeriesIntegrator {
          public:
            std::shared_ptr<std::vector<StepSizeType>> proposals =
                std::make_shared<std::vector<StepSizeType>>();
            using GradedTaylorSeriesIntegrator::GradedTaylorSeriesIntegrator;
            LimitedIntegrator* clone() const override { return new LimitedIntegrator(*this); }
            ValidatedIntegrationStep _unconditioned_step(const ValidatedIntegrationRequest& request) const override {
                proposals->push_back(request.time_step());
                const auto cap = request.time_step() < StepSizeType(0.125_x)
                                   ? request.time_step()
                                   : StepSizeType(0.125_x);
                const auto* field = request.field_as<ValidatedVectorMultivariateFunction>();
                return GradedTaylorSeriesIntegrator::_unconditioned_step(
                    ValidatedIntegrationRequest(*field, request.initial(), suggest(cap), request.initial_time()));
            }
        };
        RealVariable x("x");
        const OrdinaryDifferentialAlgebraicEquation equation({dot(x) = 1});
        LimitedIntegrator integrator(StepMaximumError(1e-8));
        ContinuousTimeEvolver<ValidatedTag> evolver(equation, integrator);
        evolver.configuration().set_maximum_step_size(0.5);
        evolver.configuration().set_enable_reconditioning(false);
        ARIADNE_TESTING_PROVE(evolver.configuration().enable_adaptive_step_proposal());
        for (bool enabled: {true, false, true}) {
            integrator.proposals->clear();
            evolver.configuration().set_enable_adaptive_step_proposal(enabled);
            const auto result = evolver.orbit(evolver.enclosure(ExactBoxType({
                                                  {0, 0}
            })),
                                              Real(0.75_x), Semantics::UPPER);
            ARIADNE_TESTING_EXPECT_EQUAL(result.reach().size(), 6u);
            ARIADNE_TESTING_REQUIRE(integrator.proposals->size() == 6u);
            const std::vector<StepSizeType> expected_proposals = enabled
                                                                   ? std::vector<StepSizeType>{StepSizeType(0.5_x), StepSizeType(0.125_x), StepSizeType(0.125_x),
                                                                                               StepSizeType(0.125_x), StepSizeType(0.125_x), StepSizeType(0.125_x)}
                                                                   : std::vector<StepSizeType>{StepSizeType(0.5_x), StepSizeType(0.5_x), StepSizeType(0.5_x),
                                                                                               StepSizeType(0.375_x), StepSizeType(0.25_x), StepSizeType(0.125_x)};
            for (std::size_t i = 0u; i != expected_proposals.size(); ++i)
                ARIADNE_TESTING_EXPECT_EQUAL(integrator.proposals->at(i), expected_proposals[i]);
            ARIADNE_TESTING_REQUIRE(result.final().size() == 1u);
            ARIADNE_TESTING_PROVE(subset(cast_exact_interval(result.final()[0u].time_function().range()), ExactIntervalType(0.75_x, 0.75_x)));
            const auto run = result.history().get<ContinuousTimeEvolver<ValidatedTag>::EvolutionRun>();
            ARIADNE_TESTING_REQUIRE(run != nullptr);
            const auto root = run->history.root().value();
            const auto& entries = run->history.object(root).entries;
            ARIADNE_TESTING_REQUIRE(entries.size() == 7u);
            ARIADNE_TESTING_PROVE(run->history.children(root).empty());
            ARIADNE_TESTING_PROVE(run->history.metadata(root).complete());
            for (std::size_t i = 0u; i != entries.size(); ++i) {
                ARIADNE_TESTING_REQUIRE(entries[i].result.has_value());
                ARIADNE_TESTING_EXPECT_EQUAL(entries[i].work.first, StepSizeType(0.125_x) * i);
                if (i != 0u) {
                    ARIADNE_TESTING_REQUIRE(entries[i].origin.has_value());
                    ARIADNE_TESTING_EXPECT_EQUAL(entries[i].origin->entry, i - 1u);
                    ARIADNE_TESTING_PROVE(entries[i].work.step_history.has_value() == enabled);
                    ARIADNE_TESTING_REQUIRE(entries[i - 1u].result->successors.size() == 1u);
                    ARIADNE_TESTING_PROVE(entries[i - 1u].result->successors.front() == (EvolutionCheckpointId{root, i}));
                }
            }
            ARIADNE_TESTING_PROVE(entries.back().result->kind == ContinuousTimeEvolver<ValidatedTag>::StepKind::HORIZON);
            ARIADNE_TESTING_PROVE(entries.back().result->successors.empty());
            // Independent analytic tube and endpoint oracle for x'=1.
            ARIADNE_TESTING_REQUIRE(result.intermediate().size() == 6u);
            for (std::size_t i = 0u; i != 6u; ++i) {
                const double start_time = static_cast<double>(i) * 0.125;
                const double end_time = start_time + 0.125;
                const auto tube = result.reach()[i].euclidean_set().bounding_box();
                const auto endpoint = result.intermediate()[i].euclidean_set().bounding_box();
                ARIADNE_TESTING_EXPECT_WITHIN(tube[0u].lower_bound().raw().get_d(), start_time, 1e-8);
                ARIADNE_TESTING_EXPECT_WITHIN(tube[0u].upper_bound().raw().get_d(), end_time, 1e-8);
                ARIADNE_TESTING_EXPECT_WITHIN(endpoint[0u].lower_bound().raw().get_d(), end_time, 1e-8);
                ARIADNE_TESTING_EXPECT_WITHIN(endpoint[0u].upper_bound().raw().get_d(), end_time, 1e-8);
            }
            const auto final_box = result.final()[0u].euclidean_set().bounding_box();
            ARIADNE_TESTING_EXPECT_WITHIN(final_box[0u].lower_bound().raw().get_d(), 0.75, 1e-8);
            ARIADNE_TESTING_EXPECT_WITHIN(final_box[0u].upper_bound().raw().get_d(), 0.75, 1e-8);
            // A second call must start with a fresh proposal history.
            integrator.proposals->clear();
            const auto repeated = evolver.evolution_history(result.initial(), Real(0.75_x), Semantics::UPPER);
            ARIADNE_TESTING_REQUIRE(integrator.proposals->size() == expected_proposals.size());
            for (std::size_t i = 0u; i != expected_proposals.size(); ++i)
                ARIADNE_TESTING_EXPECT_EQUAL(integrator.proposals->at(i), expected_proposals[i]);
            std::ostringstream result_text, repeated_text;
            result_text << result;
            repeated_text << repeated.project_orbit();
            ARIADNE_TESTING_EXPECT_EQUAL(repeated_text.str(), result_text.str());
        }
    }

    Void test_directional_equation_carried_requests() {
        class DirectionalIntegrator : public TaylorSeriesIntegrator {
          public:
            using TaylorSeriesIntegrator::TaylorSeriesIntegrator;
            std::shared_ptr<std::vector<StepSizeType>> starts = std::make_shared<std::vector<StepSizeType>>();
            std::shared_ptr<std::vector<int>> carried = std::make_shared<std::vector<int>>();
            DirectionalIntegrator* clone() const override { return new DirectionalIntegrator(*this); }
            ValidatedIntegrationStep _unconditioned_step(const ValidatedIntegrationRequest& request) const override {
                starts->push_back(request.initial_time());
                carried->push_back(request.has_initial_mapping() ? 1 : 0);
                return TaylorSeriesIntegrator::_unconditioned_step(request);
            }
        };
        const RealVariable x("x");
        const OrdinaryDifferentialAlgebraicEquation equation({dot(x) = 1});
        DirectionalIntegrator solver(step_maximum_error = 1e-8, order = 8);
        solver.set_directional_directions(Matrix<FloatDPBounds>(1u, 1u, FloatDPBounds(1u, dp)));
        ContinuousTimeEvolver<ValidatedTag> evolver(equation, solver);
        evolver.configuration().set_maximum_step_size(0.125);
        evolver.configuration().set_enable_reconditioning(false);
        for (auto semantics: {Semantics::UPPER, Semantics::LOWER}) {
            solver.starts->clear();
            solver.carried->clear();
            const auto result = evolver.orbit(RealVariablesBox({Real(0) <= x <= Real(0.125_x)}), Real(0.3125_x), semantics);
            ARIADNE_TESTING_REQUIRE(solver.starts->size() == 3u && solver.carried->size() == 3u);
            for (SizeType i = 0u; i != 3u; ++i) {
                ARIADNE_TESTING_EXPECT_EQUAL(solver.starts->at(i), StepSizeType(0.125_x) * i);
                ARIADNE_TESTING_EXPECT_EQUAL(solver.carried->at(i), 1);
            }
            ARIADNE_TESTING_REQUIRE(result.final().size() == 1u);
            const auto& final = result.final()[0u];
            ARIADNE_TESTING_PROVE(subset(ExactBoxType({
                                             {0.3125_x, 0.4375_x}
            }),
                                         cast_exact_box(final.euclidean_set().bounding_box())));
            ARIADNE_TESTING_PROVE(subset(cast_exact_interval(final.time_function().range()), ExactIntervalType(0.3125_x, 0.3125_x)));
            solver.starts->clear();
            solver.carried->clear();
            const auto run = evolver.evolution_history(result.initial(), Real(0.3125_x), semantics);
            const auto& entries = run.history.object(run.history.root().value()).entries;
            ARIADNE_TESTING_REQUIRE(entries.size() == 4u);
            ARIADNE_TESTING_REQUIRE(solver.starts->size() == 3u && solver.carried->size() == 3u);
            ARIADNE_TESTING_PROVE(!entries[0u].work.previous_carried_step);
            for (std::size_t i = 1u; i != entries.size(); ++i) {
                ARIADNE_TESTING_PROVE(static_cast<bool>(entries[i].work.previous_carried_step));
                ARIADNE_TESTING_REQUIRE(entries[i - 1u].result.has_value());
                ARIADNE_TESTING_REQUIRE(entries[i - 1u].result->successors.size() == 1u);
                ARIADNE_TESTING_PROVE(entries[i - 1u].result->successors.front() ==
                                      (EvolutionCheckpointId{run.history.root().value(), i}));
                ARIADNE_TESTING_EXPECT_EQUAL(solver.carried->at(i - 1u), 1);
            }
            std::ostringstream result_text, projected_text;
            result_text << result;
            projected_text << run.project_orbit();
            ARIADNE_TESTING_EXPECT_EQUAL(projected_text.str(), result_text.str());
        }
    }

    Void test_coordinated_continuation() {
        // The known local radius forces a real controller retry, not an
        // artificial change to the expected orbit or to its duration cap.
        class RadiusIntegrator : public TaylorSeriesIntegrator {
          public:
            std::shared_ptr<std::vector<StepSizeType>> proposals =
                std::make_shared<std::vector<StepSizeType>>();
            RadiusIntegrator() : TaylorSeriesIntegrator(StepMaximumError(0.125), Order(8u)) {}
            RadiusIntegrator* clone() const override { return new RadiusIntegrator(*this); }

          protected:
            ValidatedIntegrationStep _unconditioned_step(const ValidatedIntegrationRequest& request) const override {
                using P = ValidatedVectorMultivariateTaylorFunctionModelDP;
                const auto duration = request.time_step();
                proposals->push_back(duration);
                const auto domain = product(request.initial(), IntervalDomainType(0u, duration));
                const auto coordinates = P::identity(domain, TrivialSweeper<FloatDP>(dp));
                P patch({coordinates[0u] + coordinates[2u], coordinates[1u] + coordinates[2u]});
                const auto radius = (FloatDPBounds(duration, dp) / FloatDPBounds(4u, dp)).upper_raw();
                patch.model(0u).set_error(P::ErrorType(radius));
                return validated_integration_step(FlowStepModelType{ValidatedVectorMultivariateFunctionPatch(patch)},
                                                  Interval<StepSizeType>(StepSizeType(0u), duration), request.initial_time());
            }
        };
        RealVariable x("x"), y("y");
        OrdinaryDifferentialAlgebraicEquation equation({dot(x) = 1, dot(y) = 1});
        RadiusIntegrator integrator;
        // The carried map needs graded threshold trials for the controlled
        // composition. Keep the synthetic local flow and its radius unchanged.
        const Sweeper<FloatDP> carried = GradedPolicySweeper<FloatDP>(
            dp, 6u, GradedSweepMode::Threshold, FloatDP(0x1p-30_x, dp));
        integrator.set_function_factory(ValidatedFunctionPatchFactory(make_taylor_function_patch_factory(carried)));
        integrator.set_remainder_policy(SymbolicRemainderPolicy(16u));
        ContinuousTimeEvolver<ValidatedTag> evolver(equation, integrator);
        const StepSizeType h(0.125_x), half(0.0625_x);
        const FloatDP budget(0.0234375_x, dp);
        const CoordinatedAccuracyConfiguration settings{
            CoordinatedAccuracyTargets{std::nullopt, std::vector<FloatDP>{budget, budget}},
            2u, false, CoordinatedDurationConfiguration{           h,                                   4u}
        };
        evolver.configuration().set_maximum_step_size(0.125);
        evolver.configuration().set_enable_reconditioning(false);
        evolver.configuration().set_coordinated_accuracy(settings);
        const auto initial = RealVariablesBox({Real(-0.125_x) <= x <= Real(0.125_x), Real(-0.125_x) <= y <= Real(0.125_x)});
        for (const auto semantics: {Semantics::UPPER, Semantics::LOWER}) {
            // Separate orbit calls must start with the full cap even when the
            // preceding orbit has accepted a shorter step.
            for (unsigned run = 0u; run != 2u; ++run) {
                integrator.proposals->clear();
                const auto orbit = evolver.orbit(initial, Real(0.1875_x), semantics);
                ARIADNE_TESTING_REQUIRE(integrator.proposals->size() == 4u);
                ARIADNE_TESTING_EXPECT_EQUAL(integrator.proposals->at(0u), h);
                for (SizeType i = 1u; i != 4u; ++i)
                    ARIADNE_TESTING_EXPECT_EQUAL(integrator.proposals->at(i), half);
                ARIADNE_TESTING_EXPECT_EQUAL(orbit.reach().size(), 3u);
                ARIADNE_TESTING_EXPECT_EQUAL(orbit.intermediate().size(), 3u);
                ARIADNE_TESTING_REQUIRE(orbit.final().size() == 1u);
                const auto& final = orbit.final()[0u];
                ARIADNE_TESTING_EXPECT_EQUAL(final.number_of_parameters(), 2u);
                const Vector<FloatDPBounds> point({FloatDPBounds(0.125_x, dp), FloatDPBounds(-0.125_x, dp)});
                const auto value = final.state_function()(point);
                ARIADNE_TESTING_PROVE(refines(FloatDPBounds(0.3125_x, dp), value[0u]));
                ARIADNE_TESTING_PROVE(refines(FloatDPBounds(0.0625_x, dp), value[1u]));
                ARIADNE_TESTING_PROVE(refines(value[1u], FloatDPBounds(0.0625_x, dp)));
                ARIADNE_TESTING_PROVE(subset(cast_exact_interval(final.time_function().range()), ExactIntervalType(0.1875_x, 0.1875_x)));
                ARIADNE_TESTING_PROVE(subset(cast_exact_interval(final.dwell_time_function().range()), ExactIntervalType(0.1875_x, 0.1875_x)));
            }
        }
        // The same local solver now triggers a genuine Ready decision
        // after each accepted half-step: 1/64 of newly inherited error
        // exceeds the physical threshold 1/128. The old history must not
        // pre-clip the fresh trial after the chart changes.
        evolver.configuration().set_enable_reconditioning(true);
        evolver.configuration().set_maximum_spacial_error(0.0078125);
        auto correlated = evolver.enclosure(ExactBoxType({
            {-0.125_x, 0.125_x},
            {-0.125_x, 0.125_x}
        }));
        const auto initial_domain = correlated.parameter_domain();
        correlated.set_time_function(evolver.function_factory().create_coordinate(initial_domain, 0u) + Real(2));
        correlated.new_positive_state_constraint(EffectiveScalarMultivariateFunction::coordinate(2u, 0u));
        for (const auto semantics: {Semantics::UPPER, Semantics::LOWER}) {
            integrator.proposals->clear();
            const auto reconditioned = evolver.orbit(correlated, Real(0.1875_x), semantics);
            ARIADNE_TESTING_REQUIRE(integrator.proposals->size() == 5u);
            ARIADNE_TESTING_EXPECT_EQUAL(integrator.proposals->at(0u), h);
            ARIADNE_TESTING_EXPECT_EQUAL(integrator.proposals->at(1u), half);
            ARIADNE_TESTING_EXPECT_EQUAL(integrator.proposals->at(2u), h);
            ARIADNE_TESTING_EXPECT_EQUAL(integrator.proposals->at(3u), half);
            ARIADNE_TESTING_EXPECT_EQUAL(integrator.proposals->at(4u), half);
            ARIADNE_TESTING_REQUIRE(reconditioned.reach().size() == 3u);
            ARIADNE_TESTING_REQUIRE(reconditioned.intermediate().size() == 3u);
            ARIADNE_TESTING_REQUIRE(reconditioned.final().size() == 1u);
            ARIADNE_TESTING_EXPECT_EQUAL(reconditioned.intermediate()[0u].number_of_parameters(), 2u);
            ARIADNE_TESTING_PROVE(reconditioned.intermediate()[1u].number_of_parameters() > 2u);
            const auto& exposed = reconditioned.final()[0u];
            ARIADNE_TESTING_PROVE(exposed.number_of_parameters() > reconditioned.intermediate()[1u].number_of_parameters());
            ARIADNE_TESTING_EXPECT_EQUAL(exposed.number_of_constraints(), correlated.number_of_constraints());
            for (SizeType i = 0u; i != 2u; ++i) {
                ARIADNE_TESTING_EXPECT_EQUAL(exposed.parameter_domain()[i], initial_domain[i]);
                ARIADNE_TESTING_EXPECT_EQUAL(exposed.variable_kinds()[i], correlated.variable_kinds()[i]);
            }
            for (SizeType i = 2u; i != exposed.number_of_parameters(); ++i) {
                ARIADNE_TESTING_EXPECT_EQUAL(exposed.parameter_domain()[i], ExactIntervalType(-1, 1));
                ARIADNE_TESTING_EXPECT_EQUAL(exposed.variable_kinds()[i], EnclosureVariableKind::ERROR);
            }
            Vector<FloatDPBounds> point(exposed.number_of_parameters(), FloatDPBounds(0u, dp));
            point[0u] = FloatDPBounds(0.125_x, dp);
            point[1u] = FloatDPBounds(-0.125_x, dp);
            const auto value = exposed.state_function()(point);
            ARIADNE_TESTING_PROVE(refines(FloatDPBounds(0.3125_x, dp), value[0u]));
            ARIADNE_TESTING_PROVE(refines(value[1u], FloatDPBounds(0.0625_x, dp)));
            ARIADNE_TESTING_PROVE(refines(FloatDPBounds(0.0625_x, dp), value[1u]));
            ARIADNE_TESTING_PROVE(refines(exposed.time_function()(point), FloatDPBounds(2.3125_x, dp)));
            ARIADNE_TESTING_PROVE(refines(FloatDPBounds(2.3125_x, dp), exposed.time_function()(point)));
            ARIADNE_TESTING_PROVE(refines(exposed.dwell_time_function()(point), FloatDPBounds(0.1875_x, dp)));
            ARIADNE_TESTING_PROVE(refines(FloatDPBounds(0.1875_x, dp), exposed.dwell_time_function()(point)));
            ARIADNE_TESTING_PROVE(refines(exposed.constraint_function()(point)[0u], FloatDPBounds(0.125_x, dp)));
            ARIADNE_TESTING_PROVE(refines(FloatDPBounds(0.125_x, dp), exposed.constraint_function()(point)[0u]));
        }
        evolver.configuration().set_enable_reconditioning(false);
        evolver.configuration().clear_coordinated_accuracy();
        ARIADNE_TESTING_PROVE(!evolver.configuration().coordinated_accuracy().has_value());
    }

    Void test_coordinated_autonomous_analytic_maps() {
        check_coordinated_autonomous_analytic_maps(false);
    }

    Void test_directional_coordinated_autonomous_maps() {
        check_coordinated_autonomous_analytic_maps(true);
    }

    Void test_interval_coordinated_autonomous_maps() {
        check_coordinated_autonomous_analytic_maps(true, false);
    }

    Void test_standalone_symbolic_autonomous_maps() {
        check_coordinated_autonomous_analytic_maps(false, true, false);
    }

    Void check_coordinated_autonomous_analytic_maps(bool directional, bool symbolic = true, bool coordinated = true) {
        RealVariable x("x"), y("y"), output("output");
        OrdinaryDifferentialAlgebraicEquation equation(
            List<DottedRealAssignment>{dot(x) = 1, dot(y) = x},
            List<RealAssignment>{let(output) = x + y});
        const std::vector<std::optional<AffinePreconditioningStrategy>> strategies{
            std::nullopt, AffinePreconditioningStrategy::TRANSLATE, AffinePreconditioningStrategy::QR};
        for (const auto strategy: strategies) {
            TaylorPicardIntegrator integrator(step_maximum_error = 1e-8);
            const Sweeper<FloatDP> carried = GradedPolicySweeper<FloatDP>(
                dp, 6u, GradedSweepMode::Threshold, FloatDP(0x1p-30_x, dp));
            integrator.set_function_factory(ValidatedFunctionPatchFactory(make_taylor_function_patch_factory(carried)));
            if (symbolic)
                integrator.set_remainder_policy(SymbolicRemainderPolicy(32u));
            else
                integrator.set_remainder_policy(IntervalRemainderPolicy{});
            if (directional)
                integrator.set_directional_directions(Matrix<FloatDPBounds>(1u, 2u, FloatDPBounds(1u, dp)));
            if (strategy)
                integrator.set_affine_preconditioning(*strategy, ExactDouble(1e-5));
            ContinuousTimeEvolver<ValidatedTag> evolver(equation, integrator);
            evolver.configuration().set_enable_reconditioning(false);
            evolver.configuration().set_maximum_step_size(0.0625);
            const FloatDP budget(0x1p-19_x, dp);
            const std::vector<FloatDP> targets{budget, budget};
            if (coordinated)
                evolver.configuration().set_coordinated_accuracy(
                    CoordinatedAccuracyConfiguration{
                        CoordinatedAccuracyTargets{targets, targets},
                        2u, false, std::nullopt
                });
            auto initial = evolver.enclosure(ExactBoxType({
                {-0.125_x, 0.125_x},
                {       0,       0}
            }));
            const auto domain = initial.parameter_domain();
            const auto& factory = evolver.function_factory();
            const auto initial_clock = factory.create_coordinate(domain, 0u) + Real(2);
            initial.set_time_function(initial_clock);
            initial.new_positive_state_constraint(EffectiveScalarMultivariateFunction::coordinate(2u, 0u));
            for (const auto semantics: {Semantics::UPPER, Semantics::LOWER}) {
                const auto orbit = evolver.orbit(initial, Real(0.125_x), semantics);
                ARIADNE_TESTING_REQUIRE(orbit.final().size() == 1u);
                ARIADNE_TESTING_EXPECT_EQUAL(orbit.reach().size(), 2u);
                const auto& final = orbit.final()[0u];
                ARIADNE_TESTING_EXPECT_EQUAL(final.parameter_domain(), domain);
                ARIADNE_TESTING_EXPECT_EQUAL(final.number_of_constraints(), initial.number_of_constraints());
                ARIADNE_TESTING_EXPECT_EQUAL(final.auxiliary_space(), RealSpace({output}));
                const Vector<FloatDPBounds> point({FloatDPBounds(0.125_x, dp), FloatDPBounds(0u, dp)});
                const auto value = final.state_function()(point);
                ARIADNE_TESTING_PROVE(refines(FloatDPBounds(0.25_x, dp), value[0u]));
                ARIADNE_TESTING_PROVE(refines(FloatDPBounds(0.0234375_x, dp), value[1u]));
                ARIADNE_TESTING_PROVE(refines(FloatDPBounds(0.2734375_x, dp), final.auxiliary_function()(point)[0u]));
                ARIADNE_TESTING_PROVE(refines(FloatDPBounds(2.25_x, dp), final.time_function()(point)));
                ARIADNE_TESTING_PROVE(refines(FloatDPBounds(0.125_x, dp), final.dwell_time_function()(point)));
                ARIADNE_TESTING_PROVE(refines(value[0u], FloatDPBounds(0.2499847412109375_x, 0.2500152587890625_x, dp)));
                ARIADNE_TESTING_PROVE(refines(value[1u], FloatDPBounds(0.0234222412109375_x, 0.0234527587890625_x, dp)));
            }
        }
    }

    Void test_coordinated_conditioned_maps() {
        // The same numerical continuation handles an autonomous fixed
        // parameter or an explicit clock, with the original correlations.
        RealVariable x("x"), p("p"), time("t");
        const auto declaration = RealVariablesBox({Real(0.875_x) <= p <= Real(1.125_x)});
        const std::vector<std::optional<AffinePreconditioningStrategy>> strategies{
            std::nullopt, AffinePreconditioningStrategy::TRANSLATE, AffinePreconditioningStrategy::QR};
        const Sweeper<FloatDP> carried = GradedPolicySweeper<FloatDP>(
            dp, 6u, GradedSweepMode::Threshold, FloatDP(0x1p-30_x, dp));
        const FloatDP budget(0x1p-19_x, dp);
        const std::vector<FloatDP> targets{budget};
        for (const bool timed: {false, true}) {
            const auto equation = timed
                                    ? OrdinaryDifferentialAlgebraicEquation({dot(x) = p + time}, declaration, time)
                                    : OrdinaryDifferentialAlgebraicEquation({dot(x) = p}, declaration);
            for (const auto strategy: strategies) {
                TaylorPicardIntegrator integrator(step_maximum_error = 1e-8);
                integrator.set_function_factory(ValidatedFunctionPatchFactory(make_taylor_function_patch_factory(carried)));
                integrator.set_remainder_policy(SymbolicRemainderPolicy(32u));
                if (strategy)
                    integrator.set_affine_preconditioning(*strategy, ExactDouble(1e-5));
                ContinuousTimeEvolver<ValidatedTag> evolver(equation, integrator);
                evolver.configuration().set_enable_reconditioning(true);
                evolver.configuration().set_maximum_reconditioning_parameters(1u);
                evolver.configuration().set_maximum_step_size(0.0625);
                evolver.configuration().set_coordinated_accuracy(
                    CoordinatedAccuracyConfiguration{
                        CoordinatedAccuracyTargets{targets, targets},
                        2u, false, std::nullopt
                });
                auto initial = evolver.enclosure(ExactBoxType({
                    {-0.125_x, 0.125_x}
                }));
                const auto domain = initial.parameter_domain();
                const auto& factory = evolver.function_factory();
                const auto coordinate = factory.create_coordinate(domain, 0u);
                initial.set_time_function(coordinate + Real(2));
                auto parameters = factory.create_zeros(1u, domain);
                parameters.set(0u, coordinate + Real(1));
                initial.bind_constant_parameters(RealSpace({
                                                     p
                }),
                                                 ExactBoxType({{0.875_x, 1.125_x}}), parameters);
                initial.new_positive_state_constraint(EffectiveScalarMultivariateFunction::coordinate(1u, 0u));
                // One unused coordinate makes the dimension cap exercise
                // actual abstraction, not just error-coordinate extension.
                initial.adjoin_parameters(ExactBoxType(1u, ExactIntervalType(-1, 1)), EnclosureVariableKind::ERROR);
                ARIADNE_TESTING_EXPECT_EQUAL(initial.number_of_parameters(), 2u);
                for (const auto semantics: {Semantics::UPPER, Semantics::LOWER}) {
                    const auto orbit = evolver.orbit(initial, Real(0.125_x), semantics);
                    ARIADNE_TESTING_REQUIRE(orbit.final().size() == 1u);
                    ARIADNE_TESTING_REQUIRE(orbit.reach().size() == 2u);
                    const auto& final = orbit.final()[0u];
                    ARIADNE_TESTING_EXPECT_EQUAL(final.parameter_domain(), domain);
                    ARIADNE_TESTING_EXPECT_EQUAL(final.number_of_constraints(), initial.number_of_constraints());
                    ARIADNE_TESTING_EXPECT_EQUAL(final.constant_parameter_space(), RealSpace({p}));
                    ARIADNE_TESTING_EXPECT_EQUAL(final.variable_kinds()[0u], EnclosureVariableKind::INITIAL);
                    const Vector<FloatDPBounds> point({FloatDPBounds(0.125_x, dp)});
                    const auto value = final.state_function()(point)[0u];
                    const auto expected = timed ? FloatDPBounds(0.5390625_x, dp) : FloatDPBounds(0.265625_x, dp);
                    const auto tolerance = FloatDPBounds(-0x1p-16_x, 0x1p-16_x, dp);
                    ARIADNE_TESTING_PROVE(refines(expected, value));
                    ARIADNE_TESTING_PROVE(refines(value, expected + tolerance));
                    ARIADNE_TESTING_PROVE(refines(FloatDPBounds(1.125_x, dp), final.constant_parameter_function(1u)(point)[0u]));
                    ARIADNE_TESTING_PROVE(refines(final.constant_parameter_function(1u)(point)[0u], FloatDPBounds(1.125_x, dp)));
                    ARIADNE_TESTING_PROVE(refines(FloatDPBounds(2.25_x, dp), final.time_function()(point)));
                    ARIADNE_TESTING_PROVE(refines(final.time_function()(point), FloatDPBounds(2.25_x, dp)));
                    ARIADNE_TESTING_PROVE(refines(FloatDPBounds(0.125_x, dp), final.dwell_time_function()(point)));
                    ARIADNE_TESTING_PROVE(refines(final.dwell_time_function()(point), FloatDPBounds(0.125_x, dp)));
                }
            }
        }
    }

    Void test_autonomous_constant_parameters_preserve_the_endpoint_map() {
        RealVariable x("x"), y("y"), p("p"), q("q");
        const OrdinaryDifferentialAlgebraicEquation equation(
            {dot(x) = p, dot(y) = q * x},
            RealVariablesBox({-1 <= p <= 1, 0.5_dec <= q <= 1}));
        TaylorPicardIntegrator integrator(step_maximum_error = 1e-8);
        ContinuousTimeEvolver<ValidatedTag> evolver(equation, integrator);
        evolver.configuration().set_enable_reconditioning(false);
        evolver.configuration().set_maximum_step_size(0.0625);
        const auto result = evolver.orbit(RealVariablesBox({x == 0, y == 0}),
                                          Real(0.09375_x), Semantics::UPPER);
        ARIADNE_TESTING_EXPECT_EQUAL(result.reach().size(), 2u);
        ARIADNE_TESTING_EXPECT_EQUAL(result.final().size(), 1u);
        const auto& final = result.final()[0u];
        ARIADNE_TESTING_EXPECT_EQUAL(final.state_dimension(), 2u);
        ARIADNE_TESTING_EXPECT_EQUAL(final.number_of_parameters(), 4u);
        const auto P = EffectiveScalarMultivariateFunction::coordinate(4u, 2u);
        const auto Q = EffectiveScalarMultivariateFunction::coordinate(4u, 3u);
        const EffectiveVectorMultivariateFunction expected = {
            P * Real(0.09375_x), P * Q * Real(0.00439453125_x)};
        ARIADNE_TESTING_EXPECT_LESS(norm(final.state_function() - expected), 1e-7_pr);
        // Evaluate opposite parameter choices in the SAME map. A box restart
        // or a swapped parameter order would lose this dependence.
        const Vector<FloatDPBounds> positive({FloatDPBounds(0, dp), FloatDPBounds(0, dp),
                                              FloatDPBounds(1, dp), FloatDPBounds(0.75_x, dp)});
        const Vector<FloatDPBounds> negative({FloatDPBounds(0, dp), FloatDPBounds(0, dp),
                                              FloatDPBounds(-1, dp), FloatDPBounds(0.75_x, dp)});
        const auto delta = final.state_function()(positive) - final.state_function()(negative);
        ARIADNE_TESTING_PROVE(refines(FloatDPBounds(0.1875_x, dp), delta[0u]));
        ARIADNE_TESTING_PROVE(refines(FloatDPBounds(0.006591796875_x, dp), delta[1u]));
        ARIADNE_TESTING_PROVE(refines(FloatDPBounds(0.09375_x, dp), final.time_function()(positive)));
    }

    Void test_constant_parameters_survive_reconditioning() {
        // Integral_0^H p*(2*t-H) dt = 0 for every FIXED p. Reselecting p
        // on the second step yields a much wider interval and fails this test.
        RealVariable x("x"), t("t"), p("p");
        const OrdinaryDifferentialAlgebraicEquation equation(
            {dot(x) = p * (2 * t - Real(0.09375_x))}, RealVariablesBox({-1 <= p <= 1}), t);
        TaylorPicardIntegrator integrator(step_maximum_error = 1e-8);
        ContinuousTimeEvolver<ValidatedTag> evolver(equation, integrator);
        evolver.configuration().set_maximum_step_size(0.0625);
        evolver.configuration().set_maximum_spacial_error(0x1p-18);
        evolver.configuration().set_maximum_enclosure_radius(0.0005);
        const ExactBoxType domain({
            {0.0_x, 0.0_x}
        });
        auto model = ValidatedVectorMultivariateTaylorFunctionModelDP::identity(
            domain, ThresholdSweeper<FloatDP>(dp, 1e-10));
        model[0u].set_error(FloatDPError(0x1p-16_x, dp));
        EnclosureConfiguration config(integrator.function_factory(), 1u);
        const LabelledEnclosure initial(Enclosure(domain, model, config), RealSpace({x}));
        const auto result = evolver.orbit(initial, Real(0.09375_x), Semantics::UPPER);
        ARIADNE_TESTING_EXPECT_EQUAL(result.final().size(), 1u);
        const auto final_box = cast_exact_box(result.final().bounding_box().euclidean_set());
        ARIADNE_TESTING_PROVE(subset(ExactBoxType({
                                         {-0x1p-16_x, 0x1p-16_x}
        }),
                                     final_box));
        ARIADNE_TESTING_PROVE(subset(final_box, ExactBoxType({
                                                    {-0x1p-15_x, 0x1p-15_x}
        })));
        for (const auto& final: result.final()) {
            ARIADNE_TESTING_EXPECT_EQUAL(final.state_dimension(), 1u);
            ARIADNE_TESTING_EXPECT_EQUAL(final.variable_kinds()[0u], EnclosureVariableKind::PARAMETER);
            ARIADNE_TESTING_EXPECT_EQUAL(final.variable_kinds()[1u], EnclosureVariableKind::ERROR);
            ARIADNE_TESTING_EXPECT_EQUAL(final.number_of_parameters(), 2u);
        }
    }

    using Ariadne::Testing::ContextFixture::ContextFixture;

  public:
    Void test_non_autonomous_two_step_orbit() {
        // The same numerical time coordinate must advance across consecutive
        // steps: x'=t, x(0)=0 has x(1/8)=1/128.
        RealVariable x("x"), t("t");
        const OrdinaryDifferentialAlgebraicEquation equation(
            {dot(x) = t}, RealVariablesBox{}, t);
        TaylorPicardIntegrator integrator(step_maximum_error = 1e-6);
        ContinuousTimeEvolver<ValidatedTag> evolver(equation, integrator);
        evolver.configuration().set_enable_reconditioning(false);
        evolver.configuration().set_maximum_step_size(0.0625);
        const auto result = evolver.orbit(RealVariablesBox({x == 0}),
                                          Real(0.125_x), Semantics::UPPER);
        ARIADNE_TESTING_PROVE(result.reach().size() >= 2u);
        ARIADNE_TESTING_PROVE(result.final().size() > 0u);
        const auto final_box = result.final().bounding_box().euclidean_set();
        // Test the certified box's outward-rounded binary endpoints as exact
        // values. Containment in an UpperBox is only upper semidecidable and
        // cannot prove this inclusion, even when the numerical bounds fit.
        const ExactBoxType exact_endpoint({
            {0.0078125_x, 0.0078125_x}
        });
        ARIADNE_TESTING_PROVE(subset(exact_endpoint, cast_exact_box(final_box)));
        const RealBox expected({
            {0.007_dec, 0.009_dec}
        });
        if (not definitely(subset(final_box, expected))) {
            // Diagnostic only: keep the tight numerical assertion unchanged.
            // Expose the certified range of each step to distinguish a
            // widened validated enclosure from a time-coordinate error.
            LOGGING_PRINTLN_AT(1, "[NonautonomousTwoStepOrbit] final=" << final_box
                                                                       << " reach_count=" << result.reach().size()
                                                                       << " intermediate_count=" << result.intermediate().size());
            SizeType i = 0u;
            for (const auto& stage: result.intermediate()) {
                if (i >= 8u) {
                    break;
                }
                LOGGING_PRINTLN_AT(1, "[NonautonomousTwoStepOrbit] endpoint=" << i
                                                                              << " box=" << stage.euclidean_set().bounding_box()
                                                                              << " absolute_time=" << stage.time_function().range());
                ++i;
            }
        }
        ARIADNE_TESTING_PROVE(subset(final_box, expected));
    }

    Void test_common_native_solver_orbits() {
        RealVariable x("x");
        const OrdinaryDifferentialAlgebraicEquation equation({dot(x) = 1});
        ExponentialSeriesIntegrator exponential(StepMaximumError(1e-8), SpacialOrder(4u),
                                                TemporalOrder(8u), 4096u, DEFAULT_MINIMUM_STEP_SIZE, TemporalOrder(1u), 1u);
        PosteriorTaylorIntegrator posterior(StepMaximumError(1e-8), SpacialOrder(2u), TemporalOrder(2u));
        const ValidatedFunctionPatchFactory factory(new TaylorFunctionFactory(ThresholdSweeper<FloatDP>(dp, 1e-12)));
        exponential.set_function_factory(factory);
        posterior.set_function_factory(factory);
        for (const IntegratorInterface* solver: {static_cast<const IntegratorInterface*>(&exponential),
                                                 static_cast<const IntegratorInterface*>(&posterior)}) {
            ContinuousTimeEvolver<ValidatedTag> evolver(equation, *solver);
            ARIADNE_TESTING_PROVE(evolver.function_factory().managed_pointer() == factory.managed_pointer());
            evolver.configuration().set_enable_reconditioning(false);
            evolver.configuration().set_maximum_step_size(0.0625);
            for (const auto semantics: {Semantics::UPPER, Semantics::LOWER}) {
                const auto orbit = evolver.orbit(RealVariablesBox({0 <= x <= 0.125_x}),
                                                 Real(0.125_x), semantics);
                ARIADNE_TESTING_PROVE(orbit.reach().size() >= 2u);
                ARIADNE_TESTING_EXPECT_EQUAL(orbit.final().size(), 1u);
                const auto& final = orbit.final()[0u];
                const auto final_box = cast_exact_box(final.euclidean_set().bounding_box());
                ARIADNE_TESTING_PROVE(subset(ExactBoxType{
                                                 {0.125_x, 0.25_x}
                },
                                             final_box));
                ARIADNE_TESTING_PROVE(subset(final_box, ExactBoxType{
                                                            {0.1240234375_x, 0.2509765625_x}
                }));
                ARIADNE_TESTING_EXPECT_EQUAL(final.number_of_parameters(), 1u);
                const Vector<FloatDPBounds> centre({FloatDPBounds(0.0625_x, dp)});
                ARIADNE_TESTING_PROVE(refines(FloatDPBounds(0.1875_x, dp), final.state_function()(centre)[0u]));
                ARIADNE_TESTING_PROVE(refines(FloatDPBounds(0.125_x, dp), final.time_function()(centre)));
            }
        }
    }

    Void test_binary64_step_limits() {
        using EvolutionDetail::limit_step_to_remaining_time;
        const Dyadic quarter(0.25_x), half(0.5_x);
        ARIADNE_TESTING_EXPECT_EQUAL(limit_step_to_remaining_time(half, quarter), quarter);
        ARIADNE_TESTING_EXPECT_EQUAL(limit_step_to_remaining_time(quarter, half), quarter);
        const Dyadic smallest(Integer(1), std::size_t(1074u));
        ARIADNE_TESTING_EXPECT_EQUAL(limit_step_to_remaining_time(half, smallest), smallest);
        const Dyadic unrepresentable(Integer(1), std::size_t(1100u));
        ARIADNE_TESTING_EXPECT_THROWS(std::runtime_error,
                                      limit_step_to_remaining_time(half, unrepresentable));
        const Dyadic between(Integer(9007199254740993ULL), std::size_t(54u));
        ARIADNE_TESTING_EXPECT_EQUAL(limit_step_to_remaining_time(Dyadic(1u), between), half);
    }

    Void test_lower_termination_diagnostics() {
        LogVerbosityScope logging(100u);
        test_growing_enclosure_without_splitting();
    }
    Void test_constrained_initial_and_tiny_horizon() {
        LogVerbosityScope logging(100u);
        RealVariable x("x");
        OrdinaryDifferentialAlgebraicEquation field(List<DottedRealAssignment>{dot(x) = 0});
        TaylorPicardIntegrator integrator(step_maximum_error = 1e-6);
        ContinuousTimeEvolver<ValidatedTag> evolver(field, integrator);
        evolver.configuration().set_enable_reconditioning(false);
        evolver.configuration().set_maximum_enclosure_radius(0.75);
        for (const auto& constraint: List<ContinuousPredicate>{x <= 0.25_dec, x >= 1.75_dec}) {
            RealExpressionBoundedConstraintSet initial({0 <= x <= 2}, {constraint});
            auto result = evolver.orbit(initial, Real(0), Semantics::UPPER);
            ARIADNE_TESTING_EXPECT_EQUAL(result.final().size(), 1u);
            ARIADNE_TESTING_EXPECT_EQUAL(result.reach().size(), 0u);
        }
        auto result = evolver.orbit(RealVariablesBox({0 <= x <= 0}),
                                    rec(pow(Real(2), 1100u)), Semantics::LOWER);
        ARIADNE_TESTING_EXPECT_EQUAL(result.final().size(), 1u);
        ARIADNE_TESTING_EXPECT_EQUAL(result.reach().size(), 0u);
    }
    Void test_components_and_preconditioned_orbits() {
        LogVerbosityScope logging(100u);
        RealVariable x("x"), other("other");
        OrdinaryDifferentialAlgebraicEquation field(List<DottedRealAssignment>{dot(x) = 1});
        for (auto mode: {AffinePreconditioningStrategy::TRANSLATE, AffinePreconditioningStrategy::QR}) {
            auto integrator = make_affine_series_test_integrator(step_maximum_error = 1e-6, mode);
            ContinuousTimeEvolver<ValidatedTag> evolver(field, integrator);
            evolver.configuration().set_maximum_step_size(0.03125);
            evolver.configuration().set_enable_reconditioning(false);
            auto initial = evolver.enclosure(ExactBoxType({
                {-0.03125_x, 0.03125_x}
            }));
            std::unique_ptr<ContinuousTimeEvolver<ValidatedTag>> clone(evolver.clone());
            const ContinuousTimeEvolver<ValidatedTag>& immutable = *clone;
            ARIADNE_TESTING_EXPECT_EQUAL(immutable.configuration().maximum_step_size(), 0.03125_x);
            auto result = immutable.orbit(initial, Real(1), Semantics::UPPER);
            ARIADNE_TESTING_PROVE(result.final().size() > 0u);
            auto box = result.final().bounding_box().euclidean_set();
            ARIADNE_TESTING_PROVE(subset(box, RealBox({
                                                  {0.96_dec, 1.04_dec}
            })));
            auto wrong = LabelledEnclosure(ExactBoxType({
                                               {-0.03125_x, 0.03125_x}
            }),
                                           RealSpace({other}), EnclosureConfiguration(integrator.function_factory()));
            ARIADNE_TESTING_EXPECT_EXCEPTION(evolver.orbit(wrong, Real(1), Semantics::UPPER));
        }
    }

    Void test_long_carried_preconditioned_orbit() {
        RealVariable x("x");
        OrdinaryDifferentialAlgebraicEquation field(List<DottedRealAssignment>{dot(x) = 0});
        auto integrator = make_affine_series_test_integrator(step_maximum_error = 1e-6);
        ContinuousTimeEvolver<ValidatedTag> evolver(field, integrator);
        evolver.configuration().set_maximum_step_size(1.0 / 2048.0);
        auto result = evolver.orbit(RealVariablesBox({0.9_dec <= x <= 1.1_dec}), Real(1), Semantics::UPPER);
        ARIADNE_TESTING_EXPECT_EQUAL(result.reach().size(), 2048u);
        ARIADNE_TESTING_PROVE(subset(result.final().bounding_box().euclidean_set(),
                                     RealBox({
                                         {0.89_dec, 1.11_dec}
        })));
    }

    Void test_single_trajectory() {
        typedef ContinuousTimeEvolver<ValidatedTag>::EnclosureType EnclosureType;

        // Set up the evolution parameters and grid
        Real time(2.0_dec);
        ExactDouble step_size(0.5_x);
        ExactDouble enclosure_radius(0.25_x);

        ThresholdSweeper<FloatDP> sweeper(DoublePrecision(), 1e-8_pr);

        // Set up the evaluators
        TaylorPicardIntegrator picard_integrator(step_maximum_error = 1e-7_pr, sweeper, lipschitz_tolerance = 0.5_x,
                                                 minimum_temporal_order = 0, maximum_temporal_order = 8);
        // Set up the evaluators
        GradedTaylorSeriesIntegrator series_integrator(step_maximum_error = 1e-7_pr, sweeper, lipschitz_tolerance = 0.5_x,
                                                       minimum_spacial_order = 1, minimum_temporal_order = 4,
                                                       maximum_spacial_order = 3, maximum_temporal_order = 8);

        IntegratorInterface& integrator = picard_integrator;

        ARIADNE_TESTING_NOTE(integrator);

        // Set up the vector field
        Real mu = Dyadic(0.5_x);
        RealVariable x("x"), v("v");

        OrdinaryDifferentialAlgebraicEquation vanderpol({dot(x) = v, dot(v) = mu * (1 - x * x) * v - x});
        ARIADNE_TESTING_NOTE(vanderpol);

        Semantics semantics = Semantics::LOWER;

        ContinuousTimeEvolver<ValidatedTag> evolver(vanderpol, integrator);
        evolver.configuration().set_maximum_enclosure_radius(enclosure_radius);
        evolver.configuration().set_maximum_step_size(step_size);
        ARIADNE_TESTING_NOTE(evolver.configuration());

        LabelledFigure fig(Axes2d(-2.25_dec <= x <= +2.25_dec, -2.25_dec <= v <= +2.25_dec));

        // Define the initial set
        RealExpressionBoundedConstraintSet initial_set({0.95_dec <= x <= 1.05_dec, 0.45_dec <= v <= 0.55_dec});
        Orbit<EnclosureType> flow_tube = evolver.orbit(initial_set, time, semantics);

        // The requested horizon is t=2. Reference integration of the initial
        // rectangle gives approximately x in [-0.15902,0.00873] and
        // v in [-1.51529,-1.39682]. Check tight validated enclosures,
        // not the obsolete bounds from evolution beyond t=2.
        LabelledBox<RealInterval> expected_final_flow_tube_bounding_box({
                                                                            x, v
        },
                                                                        {{-0.165_dec, 0.015_dec}, {-1.522_dec, -1.390_dec}});
        ARIADNE_TESTING_PROVE(subset(flow_tube.final().bounding_box(), expected_final_flow_tube_bounding_box));

        fig << line_style(true) << fill_colour(cyan) << flow_tube.reach();
        fig << fill_colour(magenta) << flow_tube.intermediate();
        fig << fill_colour(red) << flow_tube.final();

        // Define the initial point
        RealExpressionBoundedConstraintSet initial_point({1.0_dec <= x <= 1.0_dec, 0.5_dec <= v <= 0.5_dec});
        Orbit<EnclosureType> trajectory = evolver.orbit(initial_point, time, semantics);

        // For the point (1,0.5), independent integration to t=2 yields
        // approximately (-0.076261,-1.456835); keep a narrow regression box.
        LabelledBox<RealInterval> expected_final_trajectory_bounding_box({
                                                                             x, v
        },
                                                                         {{-0.081_dec, -0.071_dec}, {-1.462_dec, -1.452_dec}});
        ARIADNE_TESTING_PROVE(subset(trajectory.final().bounding_box(), expected_final_trajectory_bounding_box));

        fig << line_style(true) << fill_colour(blue) << trajectory.reach();

        fig.write("test_continuous_time_evolver-vdp");
    }

    Void test_failure() {
        // The system in this test is stiff and is expected to fail.

        RealVariable x("x"), y("y");

        // Set up the evolution parameters and grid
        Real time(0.5_dec);
        ExactDouble maximum_step_size(0.015625_pr);
        ExactDouble enclosure_radius(0.25_x);

        ThresholdSweeper<FloatDP> sweeper(DoublePrecision(), 1e-8_pr);

        // Set up the evaluators
        TaylorPicardIntegrator integrator(step_maximum_error = 1e-6_pr, sweeper, lipschitz_tolerance = 0.5_x,
                                          minimum_temporal_order = 0, maximum_temporal_order = 8);

        OrdinaryDifferentialAlgebraicEquation fail_vf({dot(x) = 1, dot(y) = y * y * 100});
        ContinuousTimeEvolver<ValidatedTag> evolver(fail_vf, integrator);
        evolver.configuration().set_maximum_enclosure_radius(enclosure_radius);
        evolver.configuration().set_maximum_step_size(maximum_step_size);
        //        evolver.configuration().set_minimum_step_size(minimum_step_size);

        RealVariablesBox initial_box({x == 0, y == 1});

        time = 1.5_dec;

        // Compute the reachable sets; expect failure as required step size becomes too small
        ARIADNE_TESTING_EXPECT_EXCEPTION(evolver.orbit(initial_box, time, Semantics::UPPER));
    }

    Void test_wide_initial_enclosure() {
        RealConstant mu("mu", 1.0_dec);
        RealVariable x("x"), y("y");

        OrdinaryDifferentialAlgebraicEquation dynamics({dot(x) = y, dot(y) = mu * y * (1 - sqr(x)) - x});

        StepMaximumError max_err = 1e-8;

        TaylorPicardIntegrator integrator(max_err);

        ContinuousTimeEvolver<ValidatedTag> evolver(dynamics, integrator);
        evolver.configuration().set_maximum_enclosure_radius(0.1);
        evolver.configuration().set_maximum_step_size(0.1);
        evolver.configuration().set_maximum_spacial_error(1e-5);

        Real x0(1.40_dec);
        Real y0(2.40_dec);
        Real eps_x0 = 15 / 100_q;
        Real eps_y0 = 5 / 100_q;

        RealExpressionBoundedConstraintSet initial_set({x0 - eps_x0 <= x <= x0 + eps_x0, y0 - eps_y0 <= y <= y0 + eps_y0});

        Real evolution_time(0.2_dec);

        auto evolution = evolver.orbit(initial_set, evolution_time, Semantics::UPPER);

        ARIADNE_TESTING_EXPECT_EQUAL(evolution.final().size(), 1u);
    }

    Void test_growing_enclosure_without_splitting() {
        RealVariable x("x"), y("y");

        OrdinaryDifferentialAlgebraicEquation dynamics({dot(x) = 1, dot(y) = sqr(x)});

        StepMaximumError max_err = 1e-8;

        TaylorPicardIntegrator integrator(max_err);

        ContinuousTimeEvolver<ValidatedTag> evolver(dynamics, integrator);
        evolver.configuration().set_maximum_enclosure_radius(0.1);
        evolver.configuration().set_maximum_step_size(0.1);
        evolver.configuration().set_maximum_spacial_error(1e-5);

        Real x0(1.40_dec);
        Real y0(2.40_dec);
        Real eps_x0 = 5 / 100_q;
        Real eps_y0 = 5 / 100_q;

        RealExpressionBoundedConstraintSet initial_set({x0 - eps_x0 <= x <= x0 + eps_x0, y0 - eps_y0 <= y <= y0 + eps_y0});

        Real evolution_time(3);

        auto orbit_upper = evolver.orbit(initial_set, evolution_time, Semantics::UPPER);

        LabelledFigure fig(Axes2d(1 <= x <= 5, 2 <= y <= 30));
        fig << orbit_upper.reach();
        fig.write("test_continuous_time_evolver-unsplit");

        auto orbit_lower = evolver.orbit(initial_set, evolution_time, Semantics::LOWER);

        ARIADNE_TESTING_EXPECT_EQUAL(orbit_upper.final().size(), 1u);
        ARIADNE_TESTING_PROVE(orbit_upper.reach().size() > orbit_lower.reach().size());
    }
};

int main(int argc, const char* argv[]) {
    ARIADNE_TESTING_SUITE("test_continuous_time_evolver");
    ARIADNE_TESTING_ADD_TEST(TestContinuousTimeEvolver, test_genealogical_unsplit_initial);
    ARIADNE_TESTING_ADD_TEST(TestContinuousTimeEvolver, test_initial_partition_precedes_propagation);
    ARIADNE_TESTING_ADD_TEST(TestContinuousTimeEvolver, test_continuous_lower_trajectory_evidence);
    ARIADNE_TESTING_ADD_TEST(TestContinuousTimeEvolver, test_ordinary_recombination_at_native_time);
    ARIADNE_TESTING_ADD_TEST(TestContinuousTimeEvolver, test_recombination_respects_independent_adaptive_clocks);
    ARIADNE_TESTING_ADD_TEST(TestContinuousTimeEvolver, test_adaptive_history_does_not_inherit_subthreshold_steps);
    ARIADNE_TESTING_ADD_TEST(TestContinuousTimeEvolver, test_adaptive_step_proposal_per_orbit);
    ARIADNE_TESTING_ADD_TEST(TestContinuousTimeEvolver, test_directional_equation_carried_requests);
    ARIADNE_TESTING_ADD_TEST(TestContinuousTimeEvolver, test_coordinated_continuation);
    ARIADNE_TESTING_ADD_TEST(TestContinuousTimeEvolver, test_coordinated_autonomous_analytic_maps);
    ARIADNE_TESTING_ADD_TEST(TestContinuousTimeEvolver, test_standalone_symbolic_autonomous_maps);
    ARIADNE_TESTING_ADD_TEST(TestContinuousTimeEvolver, test_directional_coordinated_autonomous_maps);
    ARIADNE_TESTING_ADD_TEST(TestContinuousTimeEvolver, test_interval_coordinated_autonomous_maps);
    ARIADNE_TESTING_ADD_TEST(TestContinuousTimeEvolver, test_coordinated_conditioned_maps);
    ARIADNE_TESTING_ADD_TEST(TestContinuousTimeEvolver, test_single_trajectory);
    ARIADNE_TESTING_ADD_TEST(TestContinuousTimeEvolver, test_failure);
    ARIADNE_TESTING_ADD_TEST(TestContinuousTimeEvolver, test_wide_initial_enclosure);
    ARIADNE_TESTING_ADD_TEST(TestContinuousTimeEvolver, test_growing_enclosure_without_splitting);
    ARIADNE_TESTING_ADD_TEST(TestContinuousTimeEvolver, test_components_and_preconditioned_orbits);
    ARIADNE_TESTING_ADD_TEST(TestContinuousTimeEvolver, test_long_carried_preconditioned_orbit);
    ARIADNE_TESTING_ADD_TEST(TestContinuousTimeEvolver, test_constrained_initial_and_tiny_horizon);
    ARIADNE_TESTING_ADD_TEST(TestContinuousTimeEvolver, test_binary64_step_limits);
    ARIADNE_TESTING_ADD_TEST(TestContinuousTimeEvolver, test_common_native_solver_orbits);
    ARIADNE_TESTING_ADD_TEST(TestContinuousTimeEvolver, test_non_autonomous_two_step_orbit);
    ARIADNE_TESTING_ADD_TEST(TestContinuousTimeEvolver, test_autonomous_constant_parameters_preserve_the_endpoint_map);
    ARIADNE_TESTING_ADD_TEST(TestContinuousTimeEvolver, test_constant_parameters_survive_reconditioning);
    ARIADNE_TESTING_ADD_TEST(TestContinuousTimeEvolver, test_lower_termination_diagnostics);
    return Ariadne::Testing::run_logging_suite(ariadne_test_suite, argc, argv);
}
