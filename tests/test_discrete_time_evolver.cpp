/***************************************************************************
 *            test_discrete_time_evolver.cpp
 *
 *  Copyright  2006-20  Pieter Collins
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

/** @file tests/test_discrete_time_evolver.cpp
 *  @brief Test difference equation evolver behavior and numerical invariants.
 */

#include <fstream>
#include <iostream>
#include <memory>
#include <sstream>
#include <utility>
#include <vector>

#include "algebra/algebra.hpp"
#include "algebra/differential.hpp"
#include "algebra/matrix.hpp"
#include "algebra/vector.hpp"
#include "drawing/labelled_figure.hpp"
#include "evolution/discrete_time_evolver.hpp"
#include "evolution/discrete_trajectory_evidence.hpp"
#include "evolution/enclosure.hpp"
#include "evolution/genealogy_time_slice.hpp"
#include "evolution/orbit.hpp"
#include "function/constraint.hpp"
#include "function/formula.hpp"
#include "function/function.hpp"
#include "function/taylor_function.hpp"
#include "function/taylor_model.hpp"
#include "geometry/box.hpp"
#include "log_verbosity_scope.hpp"
#include "logging/test_runner.hpp"
#include "numeric/rational.hpp"
#include "set/list_set.hpp"
#include "system/difference_algebraic_equation.hpp"
#include "utility/tuple.hpp"

#include "ariadne-testing.hpp"

using namespace Ariadne;
using namespace std;

class TestDiscreteTimeEvolver : public Ariadne::Testing::ContextFixture {
  public:
    using Ariadne::Testing::ContextFixture::ContextFixture;

  public:
    Void test_genealogical_execution() {
        const RealVariable x("x");
        const DifferenceAlgebraicEquation map(List<PrimedRealAssignment>{next(x) = x + 1});
        DiscreteTimeEvolver<ValidatedTag> evolver(map);
        const auto initial = evolver.enclosure(ExactBoxType({
            {-1.0_x, 1.0_x}
        }));
        using Bounds = std::vector<std::pair<double, double>>;
        const auto check_projection = [&](const DiscreteEvolutionRun& run, Semantics semantics,
                                          const Bounds& step_bounds, const Bounds& final_bounds) {
            const auto projected = run.project_orbit();
            ARIADNE_TESTING_PROVE(!projected.has_history());
            ARIADNE_TESTING_PROVE(projected.semantics() == semantics);
            ARIADNE_TESTING_PROVE(projected.time_domain_type() == TimeDomainType::DISCRETE);
            const auto check_collection = [&](const auto& collection, const Bounds& expected) {
                ARIADNE_TESTING_REQUIRE(collection.size() == expected.size());
                for (std::size_t i = 0u; i != expected.size(); ++i) {
                    const auto box = collection[i].euclidean_set().bounding_box();
                    ARIADNE_TESTING_EXPECT_WITHIN(box[0u].lower_bound().raw().get_d(), expected[i].first, 1e-12);
                    ARIADNE_TESTING_EXPECT_WITHIN(box[0u].upper_bound().raw().get_d(), expected[i].second, 1e-12);
                }
            };
            check_collection(projected.reach(), step_bounds);
            check_collection(projected.intermediate(), step_bounds);
            check_collection(projected.final(), final_bounds);
        };

        // Single trajectory, including a terminal computation at the last tick.
        const auto linear = evolver.evolution_history(initial, Integer(2), Semantics::UPPER);
        const auto root = linear.history.root().value();
        const auto& entries = linear.history.object(root).entries;
        ARIADNE_TESTING_REQUIRE(entries.size() == 3u);
        ARIADNE_TESTING_PROVE(linear.history.children(root).empty());
        ARIADNE_TESTING_PROVE(linear.history.metadata(root).complete());
        ARIADNE_TESTING_EXPECT_EQUAL(linear.history.metadata(root).pending_entries, 0u);
        ARIADNE_TESTING_PROVE(!entries[0u].origin.has_value());
        for (std::size_t i = 0u; i != entries.size(); ++i) {
            ARIADNE_TESTING_REQUIRE(entries[i].result.has_value());
            ARIADNE_TESTING_EXPECT_EQUAL(entries[i].work.tick, Integer(static_cast<int>(i)));
            if (i != 0u) {
                ARIADNE_TESTING_REQUIRE(entries[i].origin.has_value());
                ARIADNE_TESTING_EXPECT_EQUAL(entries[i].origin->entry, i - 1u);
                ARIADNE_TESTING_EXPECT_EQUAL(entries[i].origin->successor, 0u);
                const auto& successors = entries[i - 1u].result->successors;
                ARIADNE_TESTING_REQUIRE(successors.size() == 1u);
                ARIADNE_TESTING_PROVE(successors.front() == (EvolutionCheckpointId{root, i}));
            }
        }
        ARIADNE_TESTING_PROVE(entries.back().result->successors.empty());
        ARIADNE_TESTING_PROVE(entries[0u].result->kind == DiscreteEvolutionStepKind::ADVANCE);
        ARIADNE_TESTING_PROVE(entries[2u].result->kind == DiscreteEvolutionStepKind::HORIZON);
        check_projection(linear, Semantics::UPPER, {
                                                       {0.0, 2.0},
                                                       {1.0, 3.0}
        },
                         {{1.0, 3.0}});

        // A retained result owns its history; a conventional projection does not.
        ARIADNE_TESTING_PROVE(!linear.project_orbit().has_history());
        auto owned = evolver.orbit(initial, Integer(2), Semantics::UPPER);
        ARIADNE_TESTING_PROVE(owned.has_history());
        const auto handle = owned.history();
        const auto native = handle.get<DiscreteEvolutionRun>();
        ARIADNE_TESTING_REQUIRE(native != nullptr);
        ARIADNE_TESTING_PROVE(handle.get<int>() == nullptr);
        const auto view = handle.genealogy();
        ARIADNE_TESTING_REQUIRE(view.has_value());
        view->validate_structure();
        ARIADNE_TESTING_REQUIRE(!view->roots().empty());
        const auto observed_root = view->roots().front();
        const auto observation = view->observation(observed_root);
        const auto& observed_work = native->history.object(observed_root.native.trajectory).entries.front().work;
        ARIADNE_TESTING_PROVE(observation.state_kind == GenealogyStateKind::ORDINARY_ENCLOSURE);
        ARIADNE_TESTING_PROVE(observation.clock_kind == GenealogyClockKind::INTEGER_TICK);
        ARIADNE_TESTING_PROVE(observation.state.get<decltype(observed_work.enclosure)>().get() == &observed_work.enclosure);
        ARIADNE_TESTING_PROVE(observation.clock.get<Integer>().get() == &observed_work.tick);
        const auto native_root = native->history.root().value();
        ARIADNE_TESTING_EXPECT_EQUAL(native->history.object(native_root).entries.size(), 3u);
        view->visit_checkpoints([&](const GenealogyCheckpoint& entry) {
            const auto& native_entry = native->history.object(entry.id.native.trajectory).entries.at(entry.id.native.entry);
            const auto local = view->local_result(entry.id);
            ARIADNE_TESTING_REQUIRE(local.has_value());
            ARIADNE_TESTING_PROVE(local->native.get<DiscreteEvolutionCommittedResult>().get() == &*native_entry.result);
            ARIADNE_TESTING_PROVE(local->stop_reason == (native_entry.result->kind == DiscreteEvolutionStepKind::HORIZON
                                                             ? GenealogyStopReason::HORIZON
                                                             : GenealogyStopReason::NONE));
            ARIADNE_TESTING_REQUIRE(local->successor_count.has_value());
            ARIADNE_TESTING_EXPECT_EQUAL(*local->successor_count, native_entry.result->successors.size());
            const auto edges = view->successors(entry.id);
            ARIADNE_TESTING_REQUIRE(edges.size() == native_entry.result->successors.size());
            for (std::size_t i = 0u; i != edges.size(); ++i) {
                ARIADNE_TESTING_PROVE(edges[i].target.native == native_entry.result->successors[i]);
                ARIADNE_TESTING_PROVE(edges[i].operation == GenealogyOperation::PROGRESSION);
            }
            ARIADNE_TESTING_REQUIRE(native_entry.result->contribution_tick.has_value());
            const Integer expected_tick = native_entry.result->kind == DiscreteEvolutionStepKind::HORIZON
                                            ? native_entry.work.tick
                                            : native_entry.work.tick + Integer(1);
            ARIADNE_TESTING_REQUIRE(!local->contributions.empty());
            for (const auto& contribution: local->contributions) {
                const auto tick = contribution.discrete_tick.get<Integer>();
                ARIADNE_TESTING_REQUIRE(tick != nullptr);
                ARIADNE_TESTING_PROVE(tick.get() == &*native_entry.result->contribution_tick);
                ARIADNE_TESTING_EXPECT_EQUAL(*tick, expected_tick);
                ARIADNE_TESTING_PROVE(!contribution.continuous_time_function);
                ARIADNE_TESTING_EXPECT_EXCEPTION(outer_time_slice(contribution, Rational(0), Rational(1)));
            }
        });
        const auto copy = owned;
        ARIADNE_TESTING_PROVE(copy.history().get<DiscreteEvolutionRun>() == native);
        ARIADNE_TESTING_PROVE(&copy.reach() == &owned.reach());
        ARIADNE_TESTING_EXPECT_EQUAL(owned.final().size(), 1u);
        ARIADNE_TESTING_EXPECT_EXCEPTION(owned.adjoin_reach(initial));
        ARIADNE_TESTING_EXPECT_EXCEPTION(owned.adjoin_final(owned.final()));
        ARIADNE_TESTING_EXPECT_EQUAL(owned.final().size(), 1u);
        std::ostringstream owned_text, reference_text;
        owned_text << owned;
        reference_text << linear.project_orbit();
        ARIADNE_TESTING_EXPECT_EQUAL(owned_text.str(), reference_text.str());
        owned = linear.project_orbit();
        ARIADNE_TESTING_PROVE(!owned.has_history());
        ARIADNE_TESTING_EXPECT_EQUAL(native->history.object(native_root).entries.size(), 3u);
        ARIADNE_TESTING_EXPECT_EQUAL(copy.final().size(), 1u);

        // A wide UPPER source remains a single sequence, even above the LOWER size limit.
        evolver.configuration().set_maximum_enclosure_radius(0.75);
        const auto wide = evolver.evolution_history(initial, Integer(1), Semantics::UPPER);
        const auto parent = wide.history.root().value();
        ARIADNE_TESTING_PROVE(wide.history.children(parent).empty());
        const auto& path = wide.history.object(parent).entries;
        ARIADNE_TESTING_REQUIRE(path.size() == 2u);
        ARIADNE_TESTING_REQUIRE(path[0u].result.has_value() && path[1u].result.has_value());
        ARIADNE_TESTING_PROVE(path[0u].result->kind == DiscreteEvolutionStepKind::ADVANCE);
        ARIADNE_TESTING_REQUIRE(path[0u].result->successors.size() == 1u);
        ARIADNE_TESTING_PROVE(path[0u].result->successors.front() == (EvolutionCheckpointId{parent, 1u}));
        ARIADNE_TESTING_PROVE(path[1u].result->kind == DiscreteEvolutionStepKind::HORIZON);
        ARIADNE_TESTING_EXPECT_EQUAL(wide.publication_order.size(), 2u);
        check_projection(wide, Semantics::UPPER, {
                                                     {0.0, 2.0}
        },
                         {{0.0, 2.0}});

        // LOWER termination is computational completion, not horizon coverage.
        evolver.configuration().set_enable_premature_termination(true);
        const auto stopped = evolver.evolution_history(initial, Integer(1), Semantics::LOWER);
        const auto stopped_root = stopped.history.root().value();
        const auto& stopped_entries = stopped.history.object(stopped_root).entries;
        ARIADNE_TESTING_REQUIRE(stopped_entries.size() == 1u);
        ARIADNE_TESTING_REQUIRE(stopped_entries[0u].result.has_value());
        ARIADNE_TESTING_PROVE(stopped_entries[0u].result->kind == DiscreteEvolutionStepKind::LOWER_SIZE_LIMIT);
        ARIADNE_TESTING_PROVE(stopped_entries[0u].result->genealogy_stop_reason() == GenealogyStopReason::LOWER_SIZE_LIMIT);
        ARIADNE_TESTING_PROVE(stopped.history.metadata(stopped_root).complete());
        ARIADNE_TESTING_PROVE(stopped.project_orbit().final().empty());
        check_projection(stopped, Semantics::LOWER, {}, {});

        const auto zero = evolver.evolution_history(initial, Integer(0), Semantics::LOWER);
        ARIADNE_TESTING_EXPECT_EQUAL(zero.project_orbit().final().size(), 1u);
        check_projection(zero, Semantics::LOWER, {
        },
                         {{-1.0, 1.0}});

        // Explicit initial partition, never a propagation split.
        evolver.configuration().set_initial_subdivision_depth(1u);
        const auto partitioned = evolver.evolution_history(initial, Integer(2), Semantics::UPPER);
        const auto partition_root = partitioned.history.root().value();
        const auto children = partitioned.history.children(partition_root);
        ARIADNE_TESTING_REQUIRE(children.size() == 2u);
        const auto& admission = partitioned.history.object(partition_root).entries;
        ARIADNE_TESTING_REQUIRE(admission.size() == 1u && admission.front().result.has_value());
        ARIADNE_TESTING_PROVE(admission.front().result->kind == DiscreteEvolutionStepKind::INITIAL_SUBDIVISION);
        ARIADNE_TESTING_PROVE(admission.front().result->contributions.empty());
        ARIADNE_TESTING_REQUIRE(admission.front().result->successors.size() == 2u);
        for (std::size_t i = 0u; i != children.size(); ++i) {
            const auto child = children[i];
            ARIADNE_TESTING_PROVE(admission.front().result->successors[i] == (EvolutionCheckpointId{child, 0u}));
            ARIADNE_TESTING_PROVE(admission.front().result->genealogy_operation(i) == GenealogyOperation::INITIAL_SUBDIVISION);
            ARIADNE_TESTING_PROVE(partitioned.history.children(child).empty());
            const auto& branch = partitioned.history.object(child).entries;
            ARIADNE_TESTING_REQUIRE(branch.size() == 3u);
            ARIADNE_TESTING_EXPECT_EQUAL(branch.front().work.tick, Integer(0));
            ARIADNE_TESTING_EXPECT_EQUAL(branch.back().work.tick, Integer(2));
            ARIADNE_TESTING_PROVE(partitioned.history.metadata(child).complete());
        }
        check_projection(partitioned, Semantics::UPPER, {
                                                            {0.0, 1.0},
                                                            {1.0, 2.0},
                                                            {1.0, 2.0},
                                                            {2.0, 3.0}
        },
                         {{1.0, 2.0}, {2.0, 3.0}});
        const auto at_initial = evolver.evolution_history(initial, Integer(0), Semantics::UPPER);
        check_projection(at_initial, Semantics::UPPER, {
        },
                         {{-1.0, 0.0}, {0.0, 1.0}});
        // The actual initial box has admissible states on both halves.
        // LOWER uses the same initial partition, including at zero horizon.
        const auto lower_initial = evolver.evolution_history(initial, Integer(0), Semantics::LOWER);
        ARIADNE_TESTING_EXPECT_EQUAL(lower_initial.history.children(lower_initial.history.root().value()).size(), 2u);
        check_projection(lower_initial, Semantics::LOWER, {
        },
                         {{-1.0, 0.0}, {0.0, 1.0}});
        const auto lower_partitioned = evolver.evolution_history(initial, Integer(1), Semantics::LOWER);
        ARIADNE_TESTING_EXPECT_EQUAL(lower_partitioned.history.children(lower_partitioned.history.root().value()).size(), 2u);
        check_projection(lower_partitioned, Semantics::LOWER, {
                                                                  {0.0, 1.0},
                                                                  {1.0, 2.0}
        },
                         {{0.0, 1.0}, {1.0, 2.0}});
    }

    Void test_discrete_horizon_evidence() {
        const RealVariable x("x");
        const DifferenceAlgebraicEquation map(List<PrimedRealAssignment>{next(x) = x + 1});
        DiscreteTimeEvolver<ValidatedTag> evolver(map);
        const auto initial = evolver.enclosure(ExactBoxType({
            {-1.0_x, 1.0_x}
        }));
        auto& config = evolver.configuration();

        const auto linear = evolver.evolution_history(initial, Integer(2), Semantics::UPPER);
        auto evidence = discrete_horizon_evidence(linear, Integer(2));
        ARIADNE_TESTING_PROVE(evidence.all_recorded_branches_reach_horizon);
        ARIADNE_TESTING_PROVE(evidence.upper_coverage_under_source_contract);
        ARIADNE_TESTING_PROVE(evidence.lower_candidates.empty());
        ARIADNE_TESTING_PROVE(!discrete_horizon_evidence(linear, Integer(1)).upper_coverage_under_source_contract);
        ARIADNE_TESTING_PROVE(!discrete_horizon_evidence(linear, Integer(3)).upper_coverage_under_source_contract);
        ARIADNE_TESTING_EXPECT_EXCEPTION(discrete_horizon_evidence(linear, Integer(-1)));

        config.set_initial_subdivision_depth(1u);
        config.set_recombination_group_size(2u);
        const auto merged = evolver.evolution_history(initial, Integer(2), Semantics::UPPER);
        ARIADNE_TESTING_REQUIRE(merged.project_orbit().final().size() == 1u);
        evidence = discrete_horizon_evidence(merged, Integer(2));
        ARIADNE_TESTING_PROVE(evidence.upper_coverage_under_source_contract);
        ARIADNE_TESTING_PROVE(evidence.lower_candidates.empty());

        const auto lower = evolver.evolution_history(initial, Integer(2), Semantics::LOWER);
        evidence = discrete_horizon_evidence(lower, Integer(2));
        ARIADNE_TESTING_PROVE(evidence.all_recorded_branches_reach_horizon);
        ARIADNE_TESTING_PROVE(!evidence.upper_coverage_under_source_contract);
        ARIADNE_TESTING_REQUIRE(evidence.lower_candidates.size() == 2u);
        for (const auto& candidate: evidence.lower_candidates) {
            ARIADNE_TESTING_PROVE(candidate.seed.trajectory == candidate.terminal.trajectory);
            ARIADNE_TESTING_EXPECT_EQUAL(candidate.seed.entry, 0u);
            ARIADNE_TESTING_EXPECT_EQUAL(candidate.terminal.entry, 2u);
        }
        // Corrupt a single terminal clock without changing structural provenance.
        auto malformed = evolver.evolution_history(initial, Integer(2), Semantics::LOWER);
        const auto branch = malformed.history.children(malformed.history.root().value()).front();
        malformed.history.object(branch).entries.back().work.tick = Integer(3);
        validate_evolution_history(malformed.history);
        evidence = discrete_horizon_evidence(malformed, Integer(2));
        ARIADNE_TESTING_PROVE(!evidence.all_recorded_branches_reach_horizon);
        ARIADNE_TESTING_EXPECT_EQUAL(evidence.lower_candidates.size(), 1u);

        config.set_initial_subdivision_depth(0u);
        config.set_enable_premature_termination(true);
        config.set_maximum_enclosure_radius(0.125);
        const auto stopped = evolver.evolution_history(initial, Integer(2), Semantics::LOWER);
        evidence = discrete_horizon_evidence(stopped, Integer(2));
        ARIADNE_TESTING_PROVE(!evidence.all_recorded_branches_reach_horizon);
        ARIADNE_TESTING_PROVE(evidence.lower_candidates.empty());

        const auto zero = evolver.evolution_history(initial, Integer(0), Semantics::LOWER);
        evidence = discrete_horizon_evidence(zero, Integer(0));
        ARIADNE_TESTING_REQUIRE(evidence.lower_candidates.size() == 1u);
        ARIADNE_TESTING_PROVE(evidence.lower_candidates.front().seed == evidence.lower_candidates.front().terminal);

        // A callback with identical topology and output roles still has
        // NONE semantics: the scheduling policy is not a numerical guarantee.
        const auto opaque = run_discrete_evolution_history(initial, Semantics::UPPER,
                                                           [](const DiscreteEvolutionCheckpoint& work) -> DiscreteEvolutionStepResult {
                                                               return {DiscreteEvolutionStepKind::HORIZON, {{work.enclosure, EvolutionSetKind::FINAL}}, {}, work.tick};
                                                           });
        ARIADNE_TESTING_PROVE(opaque.semantics == Semantics::NONE);
        ARIADNE_TESTING_PROVE(opaque.project_orbit().semantics() == Semantics::NONE);
        evidence = discrete_horizon_evidence(opaque, Integer(0));
        ARIADNE_TESTING_PROVE(evidence.all_recorded_branches_reach_horizon);
        ARIADNE_TESTING_PROVE(!evidence.upper_coverage_under_source_contract);
        ARIADNE_TESTING_PROVE(evidence.lower_candidates.empty());
        const auto opaque_lower = run_discrete_evolution_history(initial, Semantics::LOWER,
                                                                 [](const DiscreteEvolutionCheckpoint& work) -> DiscreteEvolutionStepResult {
                                                                     return {DiscreteEvolutionStepKind::HORIZON, {{work.enclosure, EvolutionSetKind::FINAL}}, {}, work.tick};
                                                                 });
        ARIADNE_TESTING_PROVE(opaque_lower.semantics == Semantics::NONE);
        ARIADNE_TESTING_PROVE(discrete_horizon_evidence(opaque_lower, Integer(0)).lower_candidates.empty());
        ARIADNE_TESTING_PROVE(linear.semantics == Semantics::UPPER);
        ARIADNE_TESTING_PROVE(linear.project_orbit().semantics() == Semantics::UPPER);
        ARIADNE_TESTING_PROVE(lower.semantics == Semantics::LOWER);
        ARIADNE_TESTING_PROVE(lower.project_orbit().semantics() == Semantics::LOWER);
    }

    Void test_common_parameter_witness() {
        const RealVariable x("x");
        const DifferenceAlgebraicEquation equation(List<PrimedRealAssignment>{next(x) = -x});
        DiscreteTimeEvolver<ValidatedTag> evolver(equation);
        auto initial = evolver.enclosure(ExactBoxType({
            {-1.0_x, 1.0_x}
        }));
        const auto coordinate = EffectiveScalarMultivariateFunction::coordinate(1u, 0u);
        initial.new_positive_state_constraint(coordinate - Real(1 / 4_q));
        initial.new_negative_state_constraint(coordinate - Real(1 / 2_q));
        const auto run = evolver.evolution_history(initial, Integer(2), Semantics::LOWER);
        const auto evidence = discrete_horizon_evidence(run, Integer(2));
        ARIADNE_TESTING_REQUIRE(evidence.lower_candidates.size() == 1u);
        const auto candidate = evidence.lower_candidates.front();
        const ExactBoxType witness({
            {0.375_x, 0.375_x}
        });
        const auto boxes = discrete_witness_parameter_boxes(run, Integer(2), candidate, witness);
        ARIADNE_TESTING_REQUIRE(boxes.has_value() && boxes->size() == 3u);
        for (const auto& box: *boxes)
            ARIADNE_TESTING_PROVE(same(box, witness));
        const auto ranges = discrete_witness_ranges(run, Integer(2), candidate, witness, coordinate);
        ARIADNE_TESTING_REQUIRE(ranges.has_value() && ranges->size() == 3u);
        ARIADNE_TESTING_PROVE(ranges->at(0u).lower_bound().raw().get_d() > 0.0);
        ARIADNE_TESTING_PROVE(ranges->at(1u).upper_bound().raw().get_d() < 0.0);
        ARIADNE_TESTING_PROVE(ranges->at(2u).lower_bound().raw().get_d() > 0.0);
        ARIADNE_TESTING_PROVE(!discrete_witness_parameter_boxes(
            run, Integer(2), candidate, ExactBoxType({
                                            {0.0_x, 0.0_x}
        })));
        ARIADNE_TESTING_PROVE(!discrete_witness_parameter_boxes(
            run, Integer(2), candidate, ExactBoxType({
                                            {0.375_x, 0.75_x}
        })));
        ARIADNE_TESTING_PROVE(!discrete_witness_parameter_boxes(
            run, Integer(2), candidate, ExactBoxType({
                                            {0.375_x, 0.125_x}
        })));
        ARIADNE_TESTING_PROVE(!discrete_witness_parameter_boxes(run, Integer(1), candidate, witness));
        ARIADNE_TESTING_PROVE(!discrete_witness_parameter_boxes(run, Integer(2), candidate, ExactBoxType(0u)));

        // Each tick of x'=-x permits a positive state in its outer
        // image, but the same nonzero initial choice cannot be
        // positive at both ticks. Never select independent witnesses.
        const auto unconstrained = evolver.enclosure(ExactBoxType({
            {-1.0_x, 1.0_x}
        }));
        const auto free_run = evolver.evolution_history(unconstrained, Integer(1), Semantics::LOWER);
        const auto free_evidence = discrete_horizon_evidence(free_run, Integer(1));
        ARIADNE_TESTING_REQUIRE(free_evidence.lower_candidates.size() == 1u);
        for (const auto& point: {
                 ExactBoxType({{-0.5_x, -0.5_x}}
                 ), ExactBoxType({  {0.5_x, 0.5_x}}
                 )
        }) {
            const auto trace = discrete_witness_ranges(free_run, Integer(1),
                                                       free_evidence.lower_candidates.front(), point, coordinate);
            ARIADNE_TESTING_REQUIRE(trace.has_value() && trace->size() == 2u);
            ARIADNE_TESTING_PROVE(trace->at(0u).upper_bound().raw().get_d() < 0.0 ||
                                  trace->at(1u).upper_bound().raw().get_d() < 0.0);
        }
    }

    Void test_upper_recombination_between_ticks() {
        const RealVariable x("x");
        const DifferenceAlgebraicEquation map(List<PrimedRealAssignment>{next(x) = x + 1});
        DiscreteTimeEvolver<ValidatedTag> evolver(map);
        const auto initial = evolver.enclosure(ExactBoxType({
            {-1.0_x, 1.0_x}
        }));
        auto& config = evolver.configuration();
        config.set_initial_subdivision_depth(1u);
        ARIADNE_TESTING_EXPECT_EQUAL(config.recombination_group_size(), 0u);
        ARIADNE_TESTING_EXPECT_EXCEPTION(config.set_recombination_group_size(1u));
        const auto separate = evolver.orbit(initial, Integer(2), Semantics::UPPER);
        ARIADNE_TESTING_EXPECT_EQUAL(separate.final().size(), 2u);
        config.set_recombination_group_size(2u);
        const auto merged = evolver.orbit(initial, Integer(2), Semantics::UPPER);
        const auto view = merged.history().genealogy();
        ARIADNE_TESTING_REQUIRE(view.has_value());
        view->validate_structure();
        std::size_t retired = 0u, replacement_edges = 0u;
        view->visit_checkpoints([&](const GenealogyCheckpoint& entry) {
            if (entry.status == GenealogyCheckpointStatus::RETIRED) {
                ++retired;
                const auto tick = view->observation(entry.id).clock.get<Integer>();
                ARIADNE_TESTING_REQUIRE(tick != nullptr);
                ARIADNE_TESTING_EXPECT_EQUAL(*tick, Integer(1));
            }
        });
        view->visit_edges([&](const GenealogyEdge& edge) {
            if (edge.operation == GenealogyOperation::RECOMBINATION) {
                ++replacement_edges;
                const auto tick = view->observation(edge.target).clock.get<Integer>();
                ARIADNE_TESTING_REQUIRE(tick != nullptr);
                ARIADNE_TESTING_EXPECT_EQUAL(*tick, Integer(1));
            }
        });
        ARIADNE_TESTING_EXPECT_EQUAL(retired, 2u);
        ARIADNE_TESTING_EXPECT_EQUAL(replacement_edges, 2u);
        ARIADNE_TESTING_EXPECT_EQUAL(merged.reach().size(), 3u);
        ARIADNE_TESTING_REQUIRE(merged.final().size() == 1u);
        const auto bounds = merged.final()[0u].euclidean_set().bounding_box()[0u];
        ARIADNE_TESTING_PROVE(bounds.lower_bound().raw().get_d() <= 1.0);
        ARIADNE_TESTING_PROVE(bounds.upper_bound().raw().get_d() >= 3.0);

        // No numerical step is invented at initial admission or at the horizon.
        ARIADNE_TESTING_EXPECT_EQUAL(evolver.orbit(initial, Integer(0), Semantics::UPPER).final().size(), 2u);
        ARIADNE_TESTING_EXPECT_EQUAL(evolver.orbit(initial, Integer(1), Semantics::UPPER).final().size(), 2u);
        ARIADNE_TESTING_EXPECT_EQUAL(evolver.orbit(initial, Integer(2), Semantics::LOWER).final().size(), 2u);
        config.set_recombination_context(EnclosureRecombinationContext(0.125_x));
        const auto rejected = evolver.orbit(initial, Integer(2), Semantics::UPPER);
        ARIADNE_TESTING_EXPECT_EQUAL(rejected.final().size(), 2u);
        const auto rejected_view = rejected.history().genealogy();
        ARIADNE_TESTING_REQUIRE(rejected_view.has_value());
        rejected_view->validate_structure();
        rejected_view->visit_edges([&](const GenealogyEdge& edge) {
            ARIADNE_TESTING_PROVE(edge.operation != GenealogyOperation::RECOMBINATION);
        });
    }

    Void test_stopping_policies() {
        RealVariable x("x"), other("other");
        DifferenceAlgebraicEquation map(List<PrimedRealAssignment>{next(x) = x + 1});
        DiscreteTimeEvolver<ValidatedTag> evolver(map);
        auto initial = evolver.enclosure(ExactBoxType({
            {-1.0_x, 1.0_x}
        }));
        std::unique_ptr<DiscreteTimeEvolver<ValidatedTag>> clone(evolver.clone());
        const auto& const_evolver = *clone;
        ARIADNE_TESTING_EXPECT_EQUAL(const_evolver.configuration().maximum_enclosure_radius(), 100.0);
        ARIADNE_TESTING_EXPECT_EQUAL(clone->system().state_space(), RealSpace({x}));
        auto zero = evolver.orbit(initial, Integer(0), Semantics::LOWER);
        ARIADNE_TESTING_EXPECT_EQUAL(zero.final().size(), 1u);
        ARIADNE_TESTING_EXPECT_EQUAL(zero.reach().size(), 0u);
        ARIADNE_TESTING_EXPECT_EQUAL(zero.intermediate().size(), 0u);
        evolver.configuration().set_maximum_enclosure_radius(0.5);
        evolver.configuration().set_enable_premature_termination(true);
        auto stopped = evolver.orbit(initial, Integer(1), Semantics::LOWER);
        ARIADNE_TESTING_EXPECT_EQUAL(stopped.final().size(), 0u);
        ARIADNE_TESTING_EXPECT_EQUAL(stopped.reach().size(), 0u);
        evolver.configuration().set_maximum_enclosure_radius(2.0);
        auto small = evolver.orbit(initial, Integer(1), Semantics::LOWER);
        ARIADNE_TESTING_EXPECT_EQUAL(small.final().size(), 1u);
        evolver.configuration().set_maximum_enclosure_radius(0.5);
        evolver.configuration().set_enable_premature_termination(false);
        {
            LogVerbosityScope diagnostics(100u);
            auto continued = evolver.orbit(initial, Integer(2), Semantics::LOWER);
            ARIADNE_TESTING_EXPECT_EQUAL(continued.final().size(), 1u);
            ARIADNE_TESTING_EXPECT_EQUAL(continued.reach().size(), 2u);
            ARIADNE_TESTING_EXPECT_EQUAL(continued.intermediate().size(), 2u);
            ARIADNE_TESTING_PROVE(definitely(continued.final()[0].euclidean_set().subset(ExactBoxType({
                {ExactDouble(0.99), ExactDouble(3.01)}
            }))));
        }
        auto unsplit = evolver.orbit(initial, Integer(1), Semantics::UPPER);
        ARIADNE_TESTING_EXPECT_EQUAL(unsplit.final().size(), 1u);
        auto incompatible = LabelledEnclosure(initial.euclidean_set(), RealSpace({other}));
        ARIADNE_TESTING_EXPECT_EXCEPTION(evolver.orbit(incompatible, Integer(1), Semantics::UPPER));
    }

    Void test_lower_witness_and_upper_unsplit() {
        const RealVariable x("x");
        const DifferenceAlgebraicEquation translation(List<PrimedRealAssignment>{next(x) = x + 1});
        DiscreteTimeEvolver<ValidatedTag> evolver(translation);
        const auto initial = evolver.enclosure(ExactBoxType({
            {-1.0_x, 1.0_x}
        }));
        evolver.configuration().set_enable_premature_termination(false);
        evolver.configuration().set_maximum_enclosure_radius(0.75);

        // Ariadne LOWER is witness-preserving, not INNER: for x0=0,
        // x_n=n must remain inside every propagated unsplit enclosure.
        // A subdivision would not guarantee a witness in *each* child.
        const auto lower = evolver.orbit(initial, Integer(2), Semantics::LOWER);
        ARIADNE_TESTING_EXPECT_EQUAL(lower.final().size(), 1u);
        ARIADNE_TESTING_EXPECT_EQUAL(lower.reach().size(), 2u);
        ARIADNE_TESTING_EXPECT_EQUAL(lower.intermediate().size(), 2u);
        const auto dwell = lower.final()[0u].euclidean_set().dwell_time_function().range();
        ARIADNE_TESTING_EXPECT_EQUAL(dwell.lower_bound().raw().get_d(), 2.0);
        ARIADNE_TESTING_EXPECT_EQUAL(dwell.upper_bound().raw().get_d(), 2.0);
        const auto final_bounds = lower.final()[0u].euclidean_set().bounding_box()[0u];
        ARIADNE_TESTING_PROVE(final_bounds.lower_bound().raw().get_d() <= 2.0);
        ARIADNE_TESTING_PROVE(final_bounds.upper_bound().raw().get_d() >= 2.0);

        // The size limit cannot split either paradigm's source.
        const auto upper = evolver.orbit(initial, Integer(1), Semantics::UPPER);
        ARIADNE_TESTING_EXPECT_EQUAL(upper.final().size(), 1u);

        // Nonlinear image: a point witness survives even when the computed
        // enclosure is wider than the exact reachable set.
        const DifferenceAlgebraicEquation quadratic(List<PrimedRealAssignment>{next(x) = x * x});
        DiscreteTimeEvolver<ValidatedTag> nonlinear(quadratic);
        nonlinear.configuration().set_enable_premature_termination(false);
        nonlinear.configuration().set_maximum_enclosure_radius(0.75);
        const auto nonlinear_lower = nonlinear.orbit(
            nonlinear.enclosure(ExactBoxType({
                {-1.0_x, 1.0_x}
        })),
            Integer(1), Semantics::LOWER);
        ARIADNE_TESTING_EXPECT_EQUAL(nonlinear_lower.final().size(), 1u);
        const auto quadratic_bounds =
            nonlinear_lower.final()[0u].euclidean_set().bounding_box()[0u];
        ARIADNE_TESTING_PROVE(quadratic_bounds.lower_bound().raw().get_d() <= 0.0);
        ARIADNE_TESTING_PROVE(quadratic_bounds.upper_bound().raw().get_d() >= 0.0);
    }

    Void test_lower_constrained_source_matches_continuous_admission() {
        const RealVariable x("x");
        const DifferenceAlgebraicEquation equation(
            List<PrimedRealAssignment>{next(x) = x + 1});
        DiscreteTimeEvolver<ValidatedTag> evolver(equation);
        // Retain the vector function owning the indexed component:
        // indexing a temporary may leave a borrowed function reference dangling.
        const auto identity = EffectiveVectorMultivariateFunction::identity(1u);
        ARIADNE_TESTING_EXPECT_EQUAL(identity.result_size(), 1u);
        const auto coordinate = identity[0u];
        auto initial = evolver.enclosure(ExactBoxType({
            {-1.0_x, 1.0_x}
        }));

        // This feasible constrained set has a witness x0=3/8, but none
        // of the centre or endpoint candidate values from the former
        // discrete-only witness search satisfies both constraints.
        // It must be accepted under the same initial-source contract
        // as the ordinary continuous validated LOWER evolver.
        initial.new_positive_state_constraint(coordinate - Real(1 / 4_q));
        initial.new_negative_state_constraint(coordinate - Real(1 / 2_q));

        const auto zero = evolver.orbit(initial, Integer(0), Semantics::LOWER);
        ARIADNE_TESTING_EXPECT_EQUAL(zero.final().size(), 1u);

        const auto evolved = evolver.orbit(initial, Integer(1), Semantics::LOWER);
        ARIADNE_TESTING_EXPECT_EQUAL(evolved.reach().size(), 1u);
        ARIADNE_TESTING_EXPECT_EQUAL(evolved.final().size(), 1u);
        ARIADNE_TESTING_EXPECT_EQUAL(evolved.final()[0u].euclidean_set().number_of_constraints(), 2u);
        const auto bounds = evolved.final()[0u].euclidean_set().bounding_box()[0u];
        ARIADNE_TESTING_PROVE(bounds.lower_bound().raw().get_d() <= 1.375);
        ARIADNE_TESTING_PROVE(bounds.upper_bound().raw().get_d() >= 1.375);
    }

    Void test_upper_initial_auxiliary_outputs_and_resume() {
        const RealVariable x("x"), a("a"), other("other");
        const DifferenceAlgebraicEquation equation(
            List<PrimedRealAssignment>{next(x) = x / 2}, List<RealAssignment>{let(a) = 3 * x});
        DiscreteTimeEvolver<ValidatedTag> evolver(equation);
        const ExactBoxType box({
            {0, 1}
        });
        for (Nat entry: {0u, 1u, 2u}) {
            const auto source = entry == 0u ? evolver.enclosure(box)
                                            : LabelledEnclosure(box, RealSpace({x}), EnclosureConfiguration(evolver.function_factory()));
            const auto source_domain = source.parameter_domain();
            const auto zero = entry == 2u
                                ? evolver.orbit(RealExpressionBoundedConstraintSet({0 <= x <= 1}, {}), Integer(0), Semantics::UPPER)
                                : evolver.orbit(source, Integer(0), Semantics::UPPER);
            ARIADNE_TESTING_REQUIRE(zero.final().size() == 1u);
            ARIADNE_TESTING_EXPECT_EQUAL(zero.initial().auxiliary_space(), RealSpace({a}));
            ARIADNE_TESTING_REQUIRE(zero.final()[0u].auxiliary_space() == RealSpace({a}));
            const auto first = evolver.orbit(zero.final()[0u], Integer(1), Semantics::UPPER);
            ARIADNE_TESTING_REQUIRE(first.final().size() == 1u);
            const auto resumed = evolver.orbit(first.final()[0u], Integer(1), Semantics::UPPER);
            ARIADNE_TESTING_REQUIRE(resumed.final().size() == 1u);
            for (const auto& final: {zero.final()[0u], first.final()[0u], resumed.final()[0u]}) {
                ARIADNE_TESTING_EXPECT_EQUAL(final.auxiliary_space(), RealSpace({a}));
                ARIADNE_TESTING_EXPECT_EQUAL(final.state_dimension(), 1u);
                const auto residual = final.auxiliary_function()[0u] - 3 * final.state_function()[0u];
                ARIADNE_TESTING_PROVE(subset(cast_exact_interval(residual.range()), ExactIntervalType(-0x1p-24_x, 0x1p-24_x)));
            }
            ARIADNE_TESTING_PROVE(subset(ExactBoxType({
                                             {0, 0.25_x}
            }),
                                         cast_exact_box(resumed.final()[0u].state_function().range())));
            ARIADNE_TESTING_EXPECT_EQUAL(source.parameter_domain(), source_domain);
        }
        auto incompatible = LabelledEnclosure(box, RealSpace({x}), EnclosureConfiguration(evolver.function_factory()));
        incompatible.set_auxiliary(RealSpace({other}), equation.auxiliary_function());
        ARIADNE_TESTING_EXPECT_EXCEPTION(evolver.orbit(incompatible, Integer(0), Semantics::UPPER));
    }

    Void test_evolve() {
        typedef DoublePrecision PR;
        DoublePrecision pr;

        // Set up the map field
        // The Henon map \f$(x,y)\mapsto(a-x^2+by,x)
        Real a = 1.3_dec;
        Real b = 0.3_dec;
        RealVariable x("x"), y("y");
        DifferenceAlgebraicEquation henon({next(x) = a - x * x + b * y, next(y) = x});
        ARIADNE_TESTING_NOTE(henon);

        // Define the initial set
        RealExpressionBoundedConstraintSet initial_set({0.4_dec <= x <= 0.7_dec, 0.9_dec <= y <= 1.1_dec});

        ARIADNE_TESTING_NOTE(initial_set);

        // Function evaluation sanity check
        Vector<FloatApproximation<PR>> p({a, b}, pr);
        Vector<FloatApproximation<PR>> xa({0.5_x, 0.25_x}, pr);
        Vector<FloatApproximation<PR>> hxa = {p[0] - xa[0] * xa[0] + xa[1] * p[1], xa[0]};
        // Approximate equality is three-valued, even when the stored values
        // are identical. Check each computed representation explicitly.
        const auto evaluated = henon.update_function().evaluate(xa);
        ARIADNE_TESTING_REQUIRE(evaluated.size() == hxa.size());
        for (SizeType i = 0; i < hxa.size(); ++i) {
            ARIADNE_TESTING_EXPECT_SAME(evaluated[i], hxa[i]);
        }
        Matrix<FloatApproximation<PR>> dhxa = {
            {-2 * xa[0],      p[1]},
            { {1.0, pr}, {0.0, pr}}
        };
        const auto jacobian = henon.update_function().jacobian(xa);
        ARIADNE_TESTING_REQUIRE(jacobian.row_size() == dhxa.row_size());
        ARIADNE_TESTING_REQUIRE(jacobian.column_size() == dhxa.column_size());
        for (SizeType i = 0; i < dhxa.row_size(); ++i) {
            for (SizeType j = 0; j < dhxa.column_size(); ++j) {
                ARIADNE_TESTING_EXPECT_SAME(jacobian.at(i, j), dhxa.at(i, j));
            }
        }

        // Set up the evolution parameters and grid
        DifferenceAlgebraicEquation::TimeType time(6);

        // Set up the evaluators
        DiscreteTimeEvolver<ValidatedTag> evolver(henon);
        evolver.configuration().set_maximum_enclosure_radius(0.25);

        ARIADNE_TESTING_NOTE(evolver.configuration());

        // Compute the orbit
        auto orbit = evolver.orbit(initial_set, time, Semantics::UPPER);

        auto initial_enclosure = LabelledEnclosure(cast_exact_box(initial_set.euclidean_set(henon.state_space()).bounding_box()),
                                                   henon.state_space(), EnclosureConfiguration(evolver.function_factory()));

        // Print the initial, evolve and reach sets
        LabelledFigure fig(Axes2d(-10 <= x <= 10, -10 <= y <= 10));
        fig << line_style(true) << fill_colour(cyan) << orbit.reach();
        fig << fill_colour(yellow) << orbit.final();
        fig << fill_colour(blue) << initial_enclosure;
        fig.write("test_discrete_time_evolver_xy");

        LabelledFigure fig2(Axes2d(0 <= TimeVariable() <= 10, -10 <= y <= 10));
        fig2 << orbit.reach();
        fig2.write("test_discrete_time_evolver_ty");
    }

    Void test_wide_nonlinear_enclosure() {
        Real a = 1.3_dec;
        Real b = 0.3_dec;
        RealVariable x("x"), y("y");
        DifferenceAlgebraicEquation henon({next(x) = a - x * x + b * y, next(y) = x});

        RealExpressionBoundedConstraintSet initial_set({0.4_dec <= x <= 0.7_dec, 0.9_dec <= y <= 1.1_dec});

        DifferenceAlgebraicEquation::TimeType time(6);

        DiscreteTimeEvolver<ValidatedTag> evolver(henon);
        evolver.configuration().set_maximum_enclosure_radius(0.1);

        auto orbit = evolver.orbit(initial_set, time, Semantics::UPPER);

        ARIADNE_TESTING_EXPECT_EQUAL(orbit.final().size(), 1u);

        LabelledFigure fig(Axes2d(-10 <= x <= 10, -10 <= y <= 10));
        fig << line_style(true) << fill_colour(cyan) << orbit.reach();
        fig << fill_colour(yellow) << orbit.final();
        fig.write("test_discrete_time_evolver_xy_unsplit");
    }
};

int main(int argc, const char* argv[]) {
    ARIADNE_TESTING_SUITE("test_discrete_time_evolver");
    ARIADNE_TESTING_ADD_TEST(TestDiscreteTimeEvolver, test_genealogical_execution);
    ARIADNE_TESTING_ADD_TEST(TestDiscreteTimeEvolver, test_discrete_horizon_evidence);
    ARIADNE_TESTING_ADD_TEST(TestDiscreteTimeEvolver, test_common_parameter_witness);
    ARIADNE_TESTING_ADD_TEST(TestDiscreteTimeEvolver, test_upper_recombination_between_ticks);
    ARIADNE_TESTING_ADD_TEST(TestDiscreteTimeEvolver, test_stopping_policies);
    ARIADNE_TESTING_ADD_TEST(TestDiscreteTimeEvolver, test_lower_witness_and_upper_unsplit);
    ARIADNE_TESTING_ADD_TEST(TestDiscreteTimeEvolver, test_lower_constrained_source_matches_continuous_admission);
    ARIADNE_TESTING_ADD_TEST(TestDiscreteTimeEvolver, test_upper_initial_auxiliary_outputs_and_resume);
    ARIADNE_TESTING_ADD_TEST(TestDiscreteTimeEvolver, test_evolve);
    ARIADNE_TESTING_ADD_TEST(TestDiscreteTimeEvolver, test_wide_nonlinear_enclosure);
    return Ariadne::Testing::run_logging_suite(ariadne_test_suite, argc, argv);
}
