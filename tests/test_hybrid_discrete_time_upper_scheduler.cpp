/***************************************************************************
 *            test_hybrid_discrete_time_upper_scheduler.cpp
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

/** @file tests/test_hybrid_discrete_time_upper_scheduler.cpp
 *  @brief Finite-horizon, branching, blocked and budget UPPER regressions.
 */

#include <stdexcept>

#include "evolution/hybrid_discrete_time_upper_scheduler.hpp"
#include "evolution/hybrid_set.hpp"
#include "function/taylor_function.hpp"
#include "logging/test_runner.hpp"
#include "numeric/rational.hpp"
#include "system/discrete_time_hybrid_automaton.hpp"

#include "ariadne-testing.hpp"

using namespace Ariadne;

class TestHybridDiscreteTimeUpperScheduler : public Ariadne::Testing::ContextFixture {
  public:
    using ContextFixture::ContextFixture;
    using Kind = HybridDiscreteTimeBranchKind;
    using Terminal = HybridDiscreteTimeUpperTerminalKind;

    static EnclosureConfiguration configuration() {
        return EnclosureConfiguration(TaylorFunctionFactory(ThresholdSweeper<FloatDP>(dp, 1e-8)));
    }

    static HybridEnclosure initial(DiscreteLocation location) {
        const RealVariable x("x");
        return HybridEnclosure(HybridExactBox(location, RealSpace({
                                                            x
        }),
                                              ExactBoxType({{0.0_x, 1.0_x}})),
                               configuration());
    }

    Void test_horizon_and_linear_provenance() {
        const RealVariable x("x");
        const DiscreteLocation mode(1);
        DiscreteTimeHybridAutomaton system;
        system.new_mode(mode, DifferenceAlgebraicEquation(
                                  List<PrimedRealAssignment>{next(x) = x + 1}));
        const auto source = initial(mode);
        const auto zero = HybridDiscreteTimeUpperScheduler::evolve(
            system, source, Integer(0), Integer(0), 1u);
        ARIADNE_TESTING_EXPECT_EQUAL(zero.nodes.size(), 1u);
        ARIADNE_TESTING_EXPECT_EQUAL(zero.terminals.size(), 1u);
        ARIADNE_TESTING_PROVE(zero.terminals[0u].kind == Terminal::HORIZON);
        ARIADNE_TESTING_PROVE(!zero.nodes[0u].parent.has_value());

        const auto full = HybridDiscreteTimeUpperScheduler::evolve(
            system, source, Integer(0), Integer(3), 4u);
        ARIADNE_TESTING_EXPECT_EQUAL(full.nodes.size(), 4u);
        ARIADNE_TESTING_EXPECT_EQUAL(full.terminals.size(), 1u);
        ARIADNE_TESTING_PROVE(full.terminals[0u].kind == Terminal::HORIZON);
        ARIADNE_TESTING_EXPECT_EQUAL(full.terminals[0u].node_index, 3u);
        for (SizeType j = 1u; j < 4u; ++j) {
            ARIADNE_TESTING_EXPECT_EQUAL(full.nodes[j].index, Integer(j));
            ARIADNE_TESTING_PROVE(full.nodes[j].parent.has_value());
            ARIADNE_TESTING_EXPECT_EQUAL(*full.nodes[j].parent, j - 1u);
            ARIADNE_TESTING_PROVE(full.nodes[j].incoming_branch.has_value());
            ARIADNE_TESTING_PROVE(full.nodes[j].incoming_branch->kind == Kind::PROGRESSION);
            ARIADNE_TESTING_PROVE(full.nodes[j].incoming_branch->certain);
            ARIADNE_TESTING_EXPECT_EQUAL(
                full.nodes[j].enclosure.time_range().lower_bound().raw().get_d(), double(j));
        }
        ARIADNE_TESTING_REQUIRE(full.genealogy != nullptr);
        const auto& run = *full.genealogy;
        const auto root = run.history.root().value();
        const auto& entries = run.history.object(root).entries;
        ARIADNE_TESTING_REQUIRE(entries.size() == 4u);
        ARIADNE_TESTING_PROVE(run.semantics == Semantics::UPPER);
        ARIADNE_TESTING_PROVE(run.history.children(root).empty());
        ARIADNE_TESTING_PROVE(run.history.metadata(root).complete());
        ARIADNE_TESTING_REQUIRE(run.publication_order.size() == 4u);
        for (SizeType i = 0u; i != entries.size(); ++i) {
            ARIADNE_TESTING_EXPECT_EQUAL(entries[i].work.index, full.nodes[i].index);
            ARIADNE_TESTING_PROVE(run.publication_order[i].trajectory == root);
            ARIADNE_TESTING_EXPECT_EQUAL(run.publication_order[i].entry, i);
            ARIADNE_TESTING_REQUIRE(entries[i].result.has_value());
            if (i != 0u) {
                ARIADNE_TESTING_REQUIRE(entries[i].origin.has_value());
                ARIADNE_TESTING_EXPECT_EQUAL(entries[i].origin->entry, i - 1u);
                ARIADNE_TESTING_EXPECT_EQUAL(entries[i].origin->successor, 0u);
            }
        }
        ARIADNE_TESTING_PROVE(entries.back().result->kind == HybridDiscreteEvolutionStepKind::HORIZON);
        const auto projected_history = run.project_orbit();
        ARIADNE_TESTING_EXPECT_EQUAL(projected_history.reach().size(), 3u);
        ARIADNE_TESTING_EXPECT_EQUAL(projected_history.intermediate().size(), 2u);
        ARIADNE_TESTING_EXPECT_EQUAL(projected_history.final().size(), 1u);
        ARIADNE_TESTING_EXPECT_EQUAL(source.time_range().lower_bound().raw().get_d(), 0.0);
    }

    Void test_branch_tree_and_horizon() {
        const RealVariable x("x");
        const DiscreteLocation mode(1), target(2);
        const DiscreteEvent event("choice");
        DiscreteTimeHybridAutomaton system;
        system.new_mode(mode, DifferenceAlgebraicEquation(
                                  List<PrimedRealAssignment>{next(x) = x + 1}));
        system.new_mode(target, DifferenceAlgebraicEquation(
                                    List<PrimedRealAssignment>{next(x) = x}));
        system.new_permissive_transition(mode, event, target, {next(x) = x + 3},
                                         x >= 0, x <= 2);
        const auto full = HybridDiscreteTimeUpperScheduler::evolve(
            system, initial(mode), Integer(0), Integer(1), 3u);
        ARIADNE_TESTING_EXPECT_EQUAL(full.nodes.size(), 3u);
        ARIADNE_TESTING_EXPECT_EQUAL(full.terminals.size(), 2u);
        ARIADNE_TESTING_PROVE(full.terminals[0u].kind == Terminal::HORIZON);
        ARIADNE_TESTING_PROVE(full.terminals[1u].kind == Terminal::HORIZON);
        ARIADNE_TESTING_PROVE(full.nodes[1u].parent.has_value());
        ARIADNE_TESTING_PROVE(full.nodes[2u].parent.has_value());
        ARIADNE_TESTING_EXPECT_EQUAL(*full.nodes[1u].parent, 0u);
        ARIADNE_TESTING_EXPECT_EQUAL(*full.nodes[2u].parent, 0u);
        ARIADNE_TESTING_PROVE(full.nodes[1u].incoming_branch.has_value());
        ARIADNE_TESTING_PROVE(full.nodes[1u].incoming_branch->kind == Kind::TRANSITION);
        ARIADNE_TESTING_PROVE(full.nodes[1u].incoming_branch->event.has_value());
        ARIADNE_TESTING_PROVE(*full.nodes[1u].incoming_branch->event == event);
        ARIADNE_TESTING_PROVE(full.nodes[1u].enclosure.location() == target);
        ARIADNE_TESTING_PROVE(full.nodes[2u].incoming_branch->kind == Kind::PROGRESSION);
        ARIADNE_TESTING_PROVE(full.nodes[2u].enclosure.location() == mode);
        ARIADNE_TESTING_EXPECT_EQUAL(full.nodes[1u].enclosure.previous_events().size(), 1u);
        ARIADNE_TESTING_EXPECT_EQUAL(full.nodes[2u].enclosure.previous_events().size(), 0u);
        ARIADNE_TESTING_REQUIRE(full.genealogy != nullptr);
        const auto& run = *full.genealogy;
        const auto root = run.history.root().value();
        const auto children = run.history.children(root);
        ARIADNE_TESTING_REQUIRE(children.size() == 2u);
        ARIADNE_TESTING_REQUIRE(run.publication_order.size() == 3u);
        for (SizeType i = 0u; i != children.size(); ++i) {
            const auto& metadata = run.history.metadata(children[i]);
            ARIADNE_TESTING_REQUIRE(metadata.origin.has_value());
            ARIADNE_TESTING_EXPECT_EQUAL(metadata.origin->entry, 0u);
            ARIADNE_TESTING_EXPECT_EQUAL(metadata.origin->successor, i);
            ARIADNE_TESTING_PROVE(metadata.complete());
            const auto& entry = run.history.object(children[i]).entries.at(0u);
            ARIADNE_TESTING_REQUIRE(entry.work.incoming_branch.has_value());
            ARIADNE_TESTING_PROVE(entry.work.incoming_branch->kind == full.nodes[i + 1u].incoming_branch->kind);
            ARIADNE_TESTING_PROVE(entry.work.enclosure.location() == full.nodes[i + 1u].enclosure.location());
            ARIADNE_TESTING_REQUIRE(entry.result.has_value());
            ARIADNE_TESTING_PROVE(entry.result->kind == HybridDiscreteEvolutionStepKind::HORIZON);
            ARIADNE_TESTING_PROVE(run.publication_order[i + 1u].trajectory == children[i]);
        }
        const auto history_orbit = run.project_orbit();
        ARIADNE_TESTING_EXPECT_EQUAL(history_orbit.reach().size(), 2u);
        ARIADNE_TESTING_EXPECT_EQUAL(history_orbit.final().size(), 2u);
        for (SizeType i = 0u; i != 2u; ++i) {
            ARIADNE_TESTING_PROVE(history_orbit.final()[i].location() == full.nodes[i + 1u].enclosure.location());
            ARIADNE_TESTING_EXPECT_EQUAL(cast_exact_box(history_orbit.final()[i].state_bounding_box()),
                                         cast_exact_box(full.nodes[i + 1u].enclosure.state_bounding_box()));
        }
        const auto projected = HybridDiscreteTimeUpperScheduler::project_orbit(full);
        ARIADNE_TESTING_PROVE(projected.orbit.semantics() == Semantics::UPPER);
        ARIADNE_TESTING_EXPECT_EQUAL(projected.orbit.reach().size(), 2u);
        ARIADNE_TESTING_EXPECT_EQUAL(projected.orbit.intermediate().size(), 0u);
        ARIADNE_TESTING_EXPECT_EQUAL(projected.orbit.final().size(), 2u);
        ARIADNE_TESTING_EXPECT_EQUAL(projected.blocked.size(), 0u);
    }

    Void test_blocked_and_budget_contract() {
        const RealVariable x("x");
        const DiscreteLocation mode(1), target(2);
        const DiscreteEvent event("blocked");
        DiscreteTimeHybridAutomaton blocked;
        blocked.new_mode(mode, DifferenceAlgebraicEquation(
                                   List<PrimedRealAssignment>{next(x) = x}));
        blocked.new_mode(target, DifferenceAlgebraicEquation(
                                     List<PrimedRealAssignment>{next(x) = x}));
        blocked.new_permissive_transition(mode, event, target, {next(x) = x},
                                          x >= 2, x <= -1);
        const auto result = HybridDiscreteTimeUpperScheduler::evolve(
            blocked, initial(mode), Integer(0), Integer(2), 1u);
        ARIADNE_TESTING_EXPECT_EQUAL(result.nodes.size(), 1u);
        ARIADNE_TESTING_EXPECT_EQUAL(result.terminals.size(), 1u);
        ARIADNE_TESTING_PROVE(result.terminals[0u].kind == Terminal::BLOCKED);
        ARIADNE_TESTING_REQUIRE(result.genealogy != nullptr);
        const auto& run = *result.genealogy;
        const auto root = run.history.root().value();
        const auto& entry = run.history.object(root).entries.at(0u);
        ARIADNE_TESTING_REQUIRE(entry.result.has_value());
        ARIADNE_TESTING_PROVE(entry.result->kind == HybridDiscreteEvolutionStepKind::BLOCKED);
        ARIADNE_TESTING_PROVE(run.history.metadata(root).complete());
        ARIADNE_TESTING_EXPECT_EQUAL(run.project_orbit().final().size(), 0u);

        DiscreteTimeHybridAutomaton unblocked;
        unblocked.new_mode(mode, DifferenceAlgebraicEquation(
                                     List<PrimedRealAssignment>{next(x) = x}));
        ARIADNE_TESTING_EXPECT_THROWS(std::length_error,
                                      HybridDiscreteTimeUpperScheduler::evolve(
                                          unblocked, initial(mode), Integer(0), Integer(2), 2u));
        ARIADNE_TESTING_EXPECT_THROWS(std::invalid_argument,
                                      HybridDiscreteTimeUpperScheduler::evolve(
                                          unblocked, initial(mode), Integer(2), Integer(1), 5u));
        ARIADNE_TESTING_EXPECT_THROWS(std::invalid_argument,
                                      HybridDiscreteTimeUpperScheduler::evolve(
                                          unblocked, initial(mode), Integer(0), Integer(2), 0u));
    }

    Void test_time_index_matches_entire_enclosure() {
        const RealVariable x("x");
        const DiscreteLocation mode(1);
        DiscreteTimeHybridAutomaton system;
        system.new_mode(mode, DifferenceAlgebraicEquation(
                                  List<PrimedRealAssignment>{next(x) = x + 1}));

        const auto source = initial(mode);
        // This also applies to a zero-length exploration: it must not silently
        // certify a mismatched initial state as a horizon terminal.
        ARIADNE_TESTING_EXPECT_THROWS(std::invalid_argument,
                                      HybridDiscreteTimeUpperScheduler::evolve(
                                          system, source, Integer(1), Integer(1), 1u));

        HybridEnclosure shifted = source;
        shifted.set_time_function(shifted.time_function() + StepSizeType(2, 0u));
        ARIADNE_TESTING_EXPECT_THROWS(std::invalid_argument,
                                      HybridDiscreteTimeUpperScheduler::evolve(
                                          system, shifted, Integer(0), Integer(2), 3u));
        const auto resumed = HybridDiscreteTimeUpperScheduler::evolve(
            system, shifted, Integer(2), Integer(4), 3u);
        ARIADNE_TESTING_EXPECT_EQUAL(resumed.nodes.size(), 3u);
        ARIADNE_TESTING_EXPECT_EQUAL(resumed.nodes[2u].index, Integer(4));
        ARIADNE_TESTING_EXPECT_EQUAL(
            resumed.nodes[2u].enclosure.time_range().lower_bound().raw().get_d(), 4.0);

        // A clock range containing the requested index is not sufficient.
        HybridEnclosure uncertain = source;
        uncertain.set_time_function(uncertain.state_function()[0u]);
        ARIADNE_TESTING_EXPECT_THROWS(std::invalid_argument,
                                      HybridDiscreteTimeUpperScheduler::evolve(
                                          system, uncertain, Integer(0), Integer(0), 1u));
    }

    Void test_orbit_projection_and_blocked_terminal() {
        const RealVariable x("x");
        const DiscreteLocation mode(1), target(2);
        const DiscreteEvent event("blocked");
        DiscreteTimeHybridAutomaton live;
        live.new_mode(mode, DifferenceAlgebraicEquation(
                                List<PrimedRealAssignment>{next(x) = x + 1}));

        const auto source = initial(mode);
        const auto zero = HybridDiscreteTimeUpperScheduler::evolve(
            live, source, Integer(0), Integer(0), 1u);
        const auto zero_projected = HybridDiscreteTimeUpperScheduler::project_orbit(zero);
        ARIADNE_TESTING_EXPECT_EQUAL(zero_projected.orbit.reach().size(), 0u);
        ARIADNE_TESTING_EXPECT_EQUAL(zero_projected.orbit.intermediate().size(), 0u);
        ARIADNE_TESTING_EXPECT_EQUAL(zero_projected.orbit.final().size(), 1u);
        ARIADNE_TESTING_EXPECT_EQUAL(zero_projected.blocked.size(), 0u);

        const auto full = HybridDiscreteTimeUpperScheduler::evolve(
            live, source, Integer(0), Integer(2), 3u);
        const auto projected = HybridDiscreteTimeUpperScheduler::project_orbit(full);
        ARIADNE_TESTING_PROVE(projected.orbit.semantics() == Semantics::UPPER);
        ARIADNE_TESTING_EXPECT_EQUAL(projected.orbit.reach().size(), 2u);
        ARIADNE_TESTING_EXPECT_EQUAL(projected.orbit.intermediate().size(), 1u);
        ARIADNE_TESTING_EXPECT_EQUAL(projected.orbit.final().size(), 1u);
        ARIADNE_TESTING_EXPECT_EQUAL(projected.blocked.size(), 0u);
        ARIADNE_TESTING_EXPECT_EQUAL(
            projected.orbit.final().front().time_range().lower_bound().raw().get_d(), 2.0);

        DiscreteTimeHybridAutomaton blocked;
        blocked.new_mode(mode, DifferenceAlgebraicEquation(
                                   List<PrimedRealAssignment>{next(x) = x}));
        blocked.new_mode(target, DifferenceAlgebraicEquation(
                                     List<PrimedRealAssignment>{next(x) = x}));
        blocked.new_permissive_transition(mode, event, target, {next(x) = x},
                                          x >= 2, x <= -1);
        const auto stopped = HybridDiscreteTimeUpperScheduler::evolve(
            blocked, source, Integer(0), Integer(2), 1u);
        const auto stopped_projected = HybridDiscreteTimeUpperScheduler::project_orbit(stopped);
        ARIADNE_TESTING_EXPECT_EQUAL(stopped_projected.orbit.reach().size(), 0u);
        ARIADNE_TESTING_EXPECT_EQUAL(stopped_projected.orbit.final().size(), 0u);
        ARIADNE_TESTING_EXPECT_EQUAL(stopped_projected.blocked.size(), 1u);
        ARIADNE_TESTING_EXPECT_EQUAL(
            stopped_projected.blocked.front().time_range().lower_bound().raw().get_d(), 0.0);
    }

    Void test_validated_event_free_inclusion_orbit() {
        const RealVariable x("x"), u("u");
        const DiscreteLocation mode(1);
        DiscreteTimeHybridAutomaton system;
        system.new_mode(mode, DifferenceAlgebraicInclusion(
                                  List<PrimedRealAssignment>{next(x) = x + u},
                                  RealVariablesBox({-1 <= u <= 1})));
        const auto result = HybridDiscreteTimeUpperScheduler::evolve(
            system, initial(mode), Integer(0), Integer(2), 3u);
        ARIADNE_TESTING_EXPECT_EQUAL(result.nodes.size(), 3u);
        ARIADNE_TESTING_EXPECT_EQUAL(result.terminals.size(), 1u);
        ARIADNE_TESTING_EXPECT_EQUAL(result.nodes[2u].index, Integer(2));
        ARIADNE_TESTING_EXPECT_EQUAL(
            result.nodes[2u].enclosure.continuous_set().number_of_parameters(), 3u);
        ARIADNE_TESTING_EXPECT_EQUAL(
            result.nodes[2u].enclosure.continuous_set().variable_kinds()[2u],
            EnclosureVariableKind::INPUT);
        const auto orbit = HybridDiscreteTimeUpperScheduler::project_orbit(result);
        ARIADNE_TESTING_EXPECT_EQUAL(orbit.orbit.final().size(), 1u);
        ARIADNE_TESTING_EXPECT_EQUAL(orbit.orbit.reach().size(), 2u);
    }

    Void test_state_guarded_inclusion_fanout_and_orbit() {
        const RealVariable x("x"), u("u");
        const DiscreteLocation mode(1), target(2);
        const DiscreteEvent event("choice");
        DiscreteTimeHybridAutomaton system;
        system.new_mode(mode, DifferenceAlgebraicInclusion(
                                  List<PrimedRealAssignment>{next(x) = x + u},
                                  RealVariablesBox({-1 <= u <= 1})));
        system.new_mode(target, DifferenceAlgebraicEquation(
                                    List<PrimedRealAssignment>{next(x) = x}));
        system.new_permissive_transition(mode, event, target,
                                         {next(x) = x + 10}, x >= 1 / 2_q, x <= 1 / 4_q);
        const auto result = HybridDiscreteTimeUpperScheduler::evolve(
            system, initial(mode), Integer(0), Integer(1), 3u);
        ARIADNE_TESTING_EXPECT_EQUAL(result.nodes.size(), 3u);
        ARIADNE_TESTING_EXPECT_EQUAL(result.terminals.size(), 2u);
        ARIADNE_TESTING_PROVE(result.nodes[1u].enclosure.location() == target);
        ARIADNE_TESTING_PROVE(result.nodes[2u].enclosure.location() == mode);
        ARIADNE_TESTING_PROVE(result.nodes[1u].incoming_branch.has_value());
        ARIADNE_TESTING_PROVE(result.nodes[1u].incoming_branch->event.has_value());
        ARIADNE_TESTING_PROVE(*result.nodes[1u].incoming_branch->event == event);
        ARIADNE_TESTING_EXPECT_EQUAL(result.nodes[1u].enclosure.continuous_set().number_of_parameters(), 1u);
        ARIADNE_TESTING_EXPECT_EQUAL(result.nodes[2u].enclosure.continuous_set().number_of_parameters(), 2u);
        const auto projected = HybridDiscreteTimeUpperScheduler::project_orbit(result);
        ARIADNE_TESTING_EXPECT_EQUAL(projected.orbit.final().size(), 2u);
        ARIADNE_TESTING_EXPECT_EQUAL(projected.blocked.size(), 0u);
    }

    Void test_inclusion_target_reset_then_independent_input_progression() {
        const RealVariable x("x"), u("u"), v("v");
        const DiscreteLocation source(1), destination(2);
        const DiscreteEvent jump("to_inclusion");
        DiscreteTimeHybridAutomaton system;
        system.new_mode(source, DifferenceAlgebraicInclusion(
                                    // A source progression leaves the guard region before tick 1,
                                    // so only the target branch can reach the target at tick 2.
                                    List<PrimedRealAssignment>{next(x) = x + u - 10},
                                    RealVariablesBox({-1 <= u <= 1})));
        system.new_mode(destination, DifferenceAlgebraicInclusion(
                                         List<PrimedRealAssignment>{next(x) = x + v},
                                         RealVariablesBox({-2 <= v <= 2})));
        system.new_urgent_transition(source, jump, destination,
                                     {next(x) = x + 10}, x >= 1 / 2_q);

        // Closed pre-state restriction retains both possible alternatives.
        // The arrival state uses no fresh input; its subsequent progression
        // universally ranges over a new independent target input.
        const auto result = HybridDiscreteTimeUpperScheduler::evolve(
            system, initial(source), Integer(0), Integer(2), 6u);
        ARIADNE_TESTING_EXPECT_EQUAL(result.nodes.size(), 5u);
        ARIADNE_TESTING_PROVE(result.nodes[1u].enclosure.location() == destination);
        ARIADNE_TESTING_PROVE(result.nodes[2u].enclosure.location() == source);
        ARIADNE_TESTING_EXPECT_EQUAL(
            result.nodes[1u].enclosure.continuous_set().number_of_parameters(), 1u);
        ARIADNE_TESTING_EXPECT_EQUAL(
            result.nodes[2u].enclosure.continuous_set().number_of_parameters(), 2u);
        ARIADNE_TESTING_PROVE(result.nodes[1u].incoming_branch.has_value());
        ARIADNE_TESTING_PROVE(result.nodes[1u].incoming_branch->event.has_value());
        ARIADNE_TESTING_PROVE(*result.nodes[1u].incoming_branch->event == jump);

        SizeType target_steps = 0u;
        for (const auto& node: result.nodes) {
            if (node.index == Integer(2) && node.enclosure.location() == destination) {
                ++target_steps;
                ARIADNE_TESTING_EXPECT_EQUAL(
                    node.enclosure.continuous_set().number_of_parameters(), 2u);
                ARIADNE_TESTING_EXPECT_EQUAL(
                    node.enclosure.continuous_set().variable_kinds().back(),
                    EnclosureVariableKind::INPUT);
            }
        }
        ARIADNE_TESTING_EXPECT_EQUAL(target_steps, 1u);
        const auto orbit = HybridDiscreteTimeUpperScheduler::project_orbit(result);
        ARIADNE_TESTING_EXPECT_EQUAL(orbit.orbit.final().size(), 2u);
        ARIADNE_TESTING_EXPECT_EQUAL(orbit.blocked.size(), 0u);
    }

    Void test_inclusion_auxiliary_current_input_and_guard() {
        const RealVariable x("x"), u("u"), a("a");
        const DiscreteLocation mode(1), target(2);
        DiscreteTimeHybridAutomaton system;
        system.new_mode(mode, DifferenceAlgebraicInclusion(
                                  List<PrimedRealAssignment>{next(x) = x + u},
                                  List<RealAssignment>{let(a) = x + u},
                                  RealVariablesBox({-1 <= u <= 1})));
        // The initial output a[0]=x[0]+u[0] exists even at horizon zero.
        const auto zero = HybridDiscreteTimeUpperScheduler::evolve(
            system, initial(mode), Integer(0), Integer(0), 10u);
        ARIADNE_TESTING_EXPECT_EQUAL(zero.nodes.size(), 1u);
        ARIADNE_TESTING_EXPECT_EQUAL(zero.nodes[0u].enclosure.auxiliary_space(), RealSpace({a}));
        ARIADNE_TESTING_EXPECT_EQUAL(
            zero.nodes[0u].enclosure.continuous_set().number_of_parameters(), 2u);
        ARIADNE_TESTING_EXPECT_EQUAL(zero.terminals.size(), 1u);

        const auto progressed = HybridDiscreteTimeUpperScheduler::evolve(
            system, initial(mode), Integer(0), Integer(1), 10u);
        ARIADNE_TESTING_EXPECT_EQUAL(progressed.nodes.size(), 2u);
        ARIADNE_TESTING_EXPECT_EQUAL(
            progressed.nodes[1u].enclosure.continuous_set().number_of_parameters(), 3u);
        ARIADNE_TESTING_EXPECT_EQUAL(
            progressed.nodes[1u].enclosure.auxiliary_space(), RealSpace({a}));
        ARIADNE_TESTING_EXPECT_EQUAL(
            progressed.nodes[1u].enclosure.continuous_set().variable_kinds()[2u],
            EnclosureVariableKind::INPUT);

        // The correlated auxiliary guard a=x+u is now supported.
        // At zero horizon the current input exists; at one tick both
        // closed UPPER alternatives must remain present.
        const DiscreteEvent event("auxiliary_guard");
        system.new_mode(target, DifferenceAlgebraicEquation(
                                    List<PrimedRealAssignment>{next(x) = x}));
        system.new_urgent_transition(mode, event, target,
                                     {next(x) = a}, a >= 0);
        const auto with_event_zero = HybridDiscreteTimeUpperScheduler::evolve(
            system, initial(mode), Integer(0), Integer(0), 10u);
        ARIADNE_TESTING_EXPECT_EQUAL(with_event_zero.nodes.size(), 1u);
        ARIADNE_TESTING_EXPECT_EQUAL(
            with_event_zero.nodes[0u].enclosure.continuous_set().number_of_parameters(), 2u);
        const auto with_event = HybridDiscreteTimeUpperScheduler::evolve(
            system, initial(mode), Integer(0), Integer(1), 10u);
        ARIADNE_TESTING_EXPECT_EQUAL(with_event.nodes.size(), 3u);
        ARIADNE_TESTING_EXPECT_EQUAL(with_event.terminals.size(), 2u);
        ARIADNE_TESTING_PROVE(with_event.nodes[1u].enclosure.location() == target);
        ARIADNE_TESTING_PROVE(with_event.nodes[2u].enclosure.location() == mode);
        ARIADNE_TESTING_EXPECT_EQUAL(
            with_event.nodes[1u].enclosure.continuous_set().number_of_parameters(), 2u);
        ARIADNE_TESTING_EXPECT_EQUAL(
            with_event.nodes[2u].enclosure.continuous_set().number_of_parameters(), 3u);
        ARIADNE_TESTING_EXPECT_EQUAL(
            with_event.nodes[1u].enclosure.number_of_constraints(), 1u);
        ARIADNE_TESTING_EXPECT_EQUAL(
            with_event.nodes[2u].enclosure.number_of_constraints(), 1u);
    }
};

int main(int argc, char** argv) {
    ARIADNE_TESTING_SUITE("test_hybrid_discrete_time_upper_scheduler");
    ARIADNE_TESTING_ADD_TEST(TestHybridDiscreteTimeUpperScheduler, test_horizon_and_linear_provenance);
    ARIADNE_TESTING_ADD_TEST(TestHybridDiscreteTimeUpperScheduler, test_branch_tree_and_horizon);
    ARIADNE_TESTING_ADD_TEST(TestHybridDiscreteTimeUpperScheduler, test_blocked_and_budget_contract);
    ARIADNE_TESTING_ADD_TEST(TestHybridDiscreteTimeUpperScheduler, test_time_index_matches_entire_enclosure);
    ARIADNE_TESTING_ADD_TEST(TestHybridDiscreteTimeUpperScheduler, test_orbit_projection_and_blocked_terminal);
    ARIADNE_TESTING_ADD_TEST(TestHybridDiscreteTimeUpperScheduler, test_validated_event_free_inclusion_orbit);
    ARIADNE_TESTING_ADD_TEST(TestHybridDiscreteTimeUpperScheduler, test_state_guarded_inclusion_fanout_and_orbit);
    ARIADNE_TESTING_ADD_TEST(TestHybridDiscreteTimeUpperScheduler, test_inclusion_target_reset_then_independent_input_progression);
    ARIADNE_TESTING_ADD_TEST(TestHybridDiscreteTimeUpperScheduler, test_inclusion_auxiliary_current_input_and_guard);
    return Ariadne::Testing::run_logging_suite(ariadne_test_suite, argc, argv);
}
