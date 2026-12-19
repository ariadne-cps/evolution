/***************************************************************************
 *            tests/test_hybrid_discrete_time_evolver.cpp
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

/** @file tests/test_hybrid_discrete_time_evolver.cpp
 *  @brief Public validated discrete hybrid evolver contracts.
 */

#include <algorithm>
#include <memory>
#include <stdexcept>
#include <type_traits>

#include "evolution/discrete_time_inclusion_evolver.hpp"
#include "evolution/hybrid_discrete_time_evolver.hpp"
#include "evolution/hybrid_discrete_trajectory_evidence.hpp"
#include "evolution/hybrid_set.hpp"
#include "evolution/traits.hpp"
#include "function/taylor_function.hpp"
#include "logging/test_runner.hpp"
#include "numeric/rational.hpp"
#include "system/discrete_time_hybrid_automaton.hpp"

#include "ariadne-testing.hpp"

using namespace Ariadne;
using Evolver = HybridDiscreteTimeEvolver<ValidatedTag>;
using Termination = HybridDiscreteTimeTerminationCriterion;
static_assert(std::is_base_of_v<Evolver::Interface, Evolver>);
static_assert(std::is_same_v<Evolver::ResultType, Orbit<HybridEnclosure>>);
static_assert(std::is_same_v<EvolutionTraits<ValidatedTag, DiscreteTimeHybridAutomatonInterface>::EvolverType, Evolver>);
template<class T>
concept CompleteType = requires { sizeof(T); };
static_assert(!CompleteType<HybridDiscreteTimeEvolver<ApproximateTag>>);

class TestHybridDiscreteTimeEvolver : public Ariadne::Testing::ContextFixture {
  public:
    using ContextFixture::ContextFixture;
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

    // Test-only selection of an UPPER candidate, never a LOWER witness.
    static HybridEnclosure final_at(const Orbit<HybridEnclosure>& orbit, DiscreteLocation mode) {
        for (const auto& final: orbit.final()) {
            if (final.location() == mode)
                return final;
        }
        throw std::runtime_error("Expected orbit final location is missing");
    }

    static HybridEnclosure point_source(DiscreteLocation mode, const ExactBoxType& box) {
        const RealVariable x("x");
        return HybridEnclosure(HybridExactBox(mode, RealSpace({x}), box), configuration());
    }

    /** @brief Check canonical destinations against the uniform genealogy and native branch records. */
    Void check_committed_successors(const Orbit<HybridEnclosure>& orbit) {
        const auto run = orbit.history().get<HybridDiscreteEvolutionRun>();
        ARIADNE_TESTING_REQUIRE(run != nullptr);
        const auto view = orbit.history().genealogy();
        ARIADNE_TESTING_REQUIRE(view.has_value());
        view->validate_structure();
        view->visit_checkpoints([&](const GenealogyCheckpoint& entry) {
            const auto& current = run->history.object(entry.id.native.trajectory).entries.at(entry.id.native.entry);
            ARIADNE_TESTING_REQUIRE(current.result.has_value());
            const auto local = view->local_result(entry.id);
            ARIADNE_TESTING_REQUIRE(local.has_value());
            ARIADNE_TESTING_PROVE(local->native.get<HybridDiscreteEvolutionCommittedResult>().get() == &*current.result);
            ARIADNE_TESTING_REQUIRE(local->successor_count.has_value());
            ARIADNE_TESTING_EXPECT_EQUAL(*local->successor_count, current.result->successors.size());
            const auto outgoing = view->successors(entry.id);
            ARIADNE_TESTING_REQUIRE(outgoing.size() == current.result->successors.size());
            for (const auto& edge: outgoing) {
                ARIADNE_TESTING_REQUIRE(edge.successor_ordinal.has_value());
                const auto ordinal = *edge.successor_ordinal;
                ARIADNE_TESTING_REQUIRE(ordinal < current.result->successors.size());
                const auto target = current.result->successors[ordinal];
                ARIADNE_TESTING_PROVE(edge.target.native == target);
                const auto& destination = run->history.object(target.trajectory).entries.at(target.entry).work;
                const auto observation = view->observation(edge.target);
                ARIADNE_TESTING_PROVE(observation.native_checkpoint.get<HybridDiscreteEvolutionCheckpoint>().get() == &destination);
                if (current.result->kind == HybridDiscreteEvolutionStepKind::INITIAL_SUBDIVISION) {
                    ARIADNE_TESTING_PROVE(edge.operation == GenealogyOperation::INITIAL_SUBDIVISION);
                    ARIADNE_TESTING_PROVE(!destination.incoming_branch.has_value());
                    ARIADNE_TESTING_EXPECT_EQUAL(destination.index, current.work.index);
                    continue;
                }
                ARIADNE_TESTING_REQUIRE(destination.incoming_branch.has_value());
                ARIADNE_TESTING_EXPECT_EQUAL(destination.index, current.work.index + Integer(1));
                const auto& branch = *destination.incoming_branch;
                if (branch.kind == HybridDiscreteTimeBranchKind::TRANSITION) {
                    ARIADNE_TESTING_PROVE(edge.operation == GenealogyOperation::TRANSITION);
                    ARIADNE_TESTING_PROVE(branch.event.has_value());
                } else {
                    ARIADNE_TESTING_PROVE(branch.kind == HybridDiscreteTimeBranchKind::PROGRESSION);
                    ARIADNE_TESTING_PROVE(edge.operation == GenealogyOperation::PROGRESSION);
                    ARIADNE_TESTING_PROVE(!branch.event.has_value());
                }
            }
        });
    }

    Void expect_uncertified_root(const Evolver& evolver, const HybridEnclosure& source,
                                 const Termination& termination) {
        const auto tree = evolver.explore_lower(source, termination);
        ARIADNE_TESTING_REQUIRE(tree.nodes.size() == 1u);
        ARIADNE_TESTING_REQUIRE(tree.terminals.size() == 1u);
        ARIADNE_TESTING_EXPECT_EQUAL(tree.terminals.front().node_index, 0u);
        ARIADNE_TESTING_PROVE(tree.terminals.front().kind ==
                              HybridDiscreteTimeLowerTerminalKind::UNCERTIFIED);
        ARIADNE_TESTING_REQUIRE(tree.genealogy != nullptr);
        const auto& run = *tree.genealogy;
        const auto root = run.history.root().value();
        const auto& entry = run.history.object(root).entries.at(0u);
        ARIADNE_TESTING_REQUIRE(entry.result.has_value());
        ARIADNE_TESTING_PROVE(run.semantics == Semantics::LOWER);
        ARIADNE_TESTING_PROVE(entry.result->kind == HybridDiscreteEvolutionStepKind::UNCERTIFIED);
        ARIADNE_TESTING_PROVE(entry.result->successors.empty());
        ARIADNE_TESTING_PROVE(run.history.metadata(root).complete());
        ARIADNE_TESTING_EXPECT_EQUAL(run.project_orbit().final().size(), 0u);
        const auto lower = evolver.orbit(source, termination, Semantics::LOWER);
        ARIADNE_TESTING_PROVE(lower.semantics() == Semantics::LOWER);
        ARIADNE_TESTING_PROVE(lower.has_history());
        check_committed_successors(lower);
        const auto view = lower.history().genealogy();
        ARIADNE_TESTING_REQUIRE(view.has_value());
        const auto local = view->local_result(view->roots().front());
        ARIADNE_TESTING_REQUIRE(local.has_value());
        ARIADNE_TESTING_PROVE(local->stop_reason == GenealogyStopReason::UNCERTIFIED);
        const auto retained = lower.history().get<HybridDiscreteEvolutionRun>();
        ARIADNE_TESTING_REQUIRE(retained != nullptr);
        ARIADNE_TESTING_PROVE(retained->semantics == Semantics::LOWER);
        ARIADNE_TESTING_PROVE(retained->history.object(retained->history.root().value()).entries.at(0u).result->kind == HybridDiscreteEvolutionStepKind::UNCERTIFIED);
        ARIADNE_TESTING_EXPECT_EQUAL(lower.reach().size(), 0u);
        ARIADNE_TESTING_EXPECT_EQUAL(lower.final().size(), 0u);
    }

    Void test_orbit_and_branches() {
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
        Evolver evolver(system);
        const auto source = initial(mode);
        const auto orbit = evolver.orbit(source, Termination(Integer(0), Integer(1)), Semantics::UPPER);
        ARIADNE_TESTING_EXPECT_EQUAL(orbit.reach().size(), 2u);
        ARIADNE_TESTING_EXPECT_EQUAL(orbit.intermediate().size(), 0u);
        ARIADNE_TESTING_EXPECT_EQUAL(orbit.final().size(), 2u);
        const auto tree = evolver.explore(source, Termination(Integer(0), Integer(1)), Semantics::UPPER);
        ARIADNE_TESTING_EXPECT_EQUAL(tree.nodes.size(), 3u);
        ARIADNE_TESTING_PROVE(tree.nodes[1u].incoming_branch.has_value());
        ARIADNE_TESTING_PROVE(tree.nodes[1u].incoming_branch->event.has_value());
        ARIADNE_TESTING_PROVE(*tree.nodes[1u].incoming_branch->event == event);
        check_committed_successors(orbit);
        ARIADNE_TESTING_EXPECT_EQUAL(
            evolver.orbit_with_blocked(source, Termination(Integer(0), Integer(1)),
                                       Semantics::UPPER)
                .blocked.size(),
            0u);
        ARIADNE_TESTING_EXPECT_EQUAL(source.time_range().lower_bound().raw().get_d(), 0.0);
    }

    Void test_native_hybrid_discrete_path_evidence() {
        const RealVariable x("x");
        const DiscreteLocation mode(1), target(2);
        const DiscreteEvent event("choice");
        DiscreteTimeHybridAutomaton system;
        system.new_mode(mode, DifferenceAlgebraicEquation(List<PrimedRealAssignment>{next(x) = x + 1}));
        system.new_mode(target, DifferenceAlgebraicEquation(List<PrimedRealAssignment>{next(x) = x}));
        system.new_permissive_transition(mode, event, target, {next(x) = x + 3}, x >= -1, x <= 2);
        Evolver evolver(system);
        evolver.configuration().set_initial_subdivision_depth(1u);
        const Termination termination(Integer(0), Integer(1));
        for (const auto semantics: {Semantics::UPPER, Semantics::LOWER}) {
            const auto orbit = evolver.orbit(initial(mode), termination, semantics);
            const auto run = orbit.history().get<HybridDiscreteEvolutionRun>();
            ARIADNE_TESTING_REQUIRE(run != nullptr);
            std::vector<HybridDiscretePath> paths;
            const bool complete = visit_hybrid_discrete_paths(*run, Integer(1), [&](const HybridDiscretePath& path) {
                paths.push_back(path);
                return true;
            });
            ARIADNE_TESTING_PROVE(complete == (semantics == Semantics::UPPER));
            ARIADNE_TESTING_REQUIRE(paths.size() == 4u);
            SizeType resets = 0u;
            for (const auto& path: paths) {
                ARIADNE_TESTING_REQUIRE(path.size() == 2u);
                const auto& seed = run->history.object(path.front().trajectory).entries.at(path.front().entry).work;
                const auto& end = run->history.object(path.back().trajectory).entries.at(path.back().entry).work;
                ARIADNE_TESTING_EXPECT_EQUAL(seed.index, Integer(0));
                ARIADNE_TESTING_EXPECT_EQUAL(end.index, Integer(1));
                ARIADNE_TESTING_PROVE(!seed.incoming_branch);
                ARIADNE_TESTING_REQUIRE(end.incoming_branch.has_value());
                if (end.incoming_branch->event)
                    ++resets;
                ARIADNE_TESTING_PROVE(hybrid_discrete_witness_seed_feasible(*run, Integer(1), path, seed.enclosure.parameter_domain()) == (semantics == Semantics::LOWER));
                ARIADNE_TESTING_PROVE(!hybrid_discrete_witness_seed_feasible(*run, Integer(1), path, ExactBoxType({
                                                                                                         {2.0_x, 2.0_x}
                })));
            }
            ARIADNE_TESTING_EXPECT_EQUAL(resets, 2u);
            SizeType visited = 0u;
            ARIADNE_TESTING_PROVE(!visit_hybrid_discrete_paths(*run, Integer(1), [&](const HybridDiscretePath&) {
                ++visited;
                return false;
            }));
            ARIADNE_TESTING_EXPECT_EQUAL(visited, 1u);
            ARIADNE_TESTING_PROVE(!visit_hybrid_discrete_paths(*run, Integer(2), [](const HybridDiscretePath&) { return true; }));
        }

        DiscreteTimeHybridAutomaton guarded;
        guarded.new_mode(mode, DifferenceAlgebraicEquation(List<PrimedRealAssignment>{next(x) = x + 1}));
        guarded.new_mode(target, DifferenceAlgebraicEquation(List<PrimedRealAssignment>{next(x) = x}));
        guarded.new_urgent_transition(mode, event, target, {next(x) = x + 3}, x >= 5 / 8_q);
        Evolver uncertain(guarded);
        const auto stopped = uncertain.orbit(initial(mode), termination, Semantics::LOWER);
        const auto stopped_run = stopped.history().get<HybridDiscreteEvolutionRun>();
        ARIADNE_TESTING_REQUIRE(stopped_run != nullptr);
        SizeType count = 0u;
        visit_hybrid_discrete_paths(*stopped_run, Integer(1), [&](const HybridDiscretePath&) { ++count; return true; });
        ARIADNE_TESTING_EXPECT_EQUAL(count, 0u);
        uncertain.configuration().set_initial_subdivision_depth(2u);
        const auto split = uncertain.orbit(initial(mode), termination, Semantics::LOWER);
        const auto split_run = split.history().get<HybridDiscreteEvolutionRun>();
        ARIADNE_TESTING_REQUIRE(split_run != nullptr);
        visit_hybrid_discrete_paths(*split_run, Integer(1), [&](const HybridDiscretePath&) { ++count; return true; });
        ARIADNE_TESTING_EXPECT_EQUAL(count, 3u);
    }

    Void test_horizon_and_blocked() {
        const RealVariable x("x");
        const DiscreteLocation mode(1), target(2);
        const DiscreteEvent event("blocked");
        DiscreteTimeHybridAutomaton linear;
        linear.new_mode(mode, DifferenceAlgebraicEquation(
                                  List<PrimedRealAssignment>{next(x) = x + 1}));
        Evolver evolver(linear);
        const auto zero = evolver.orbit(initial(mode), Termination(Integer(0), Integer(0)), Semantics::UPPER);
        ARIADNE_TESTING_PROVE(zero.time_domain_type() == evolver.time_domain_type());
        ARIADNE_TESTING_PROVE(zero.semantics() == Semantics::UPPER);
        ARIADNE_TESTING_PROVE(zero.has_history());
        check_committed_successors(zero);
        const auto retained = zero.history().get<HybridDiscreteEvolutionRun>();
        ARIADNE_TESTING_REQUIRE(retained != nullptr);
        const auto view = zero.history().genealogy();
        ARIADNE_TESTING_REQUIRE(view.has_value());
        ARIADNE_TESTING_REQUIRE(!view->roots().empty());
        const auto observed_root = view->roots().front();
        const auto observation = view->observation(observed_root);
        const auto& observed_work = retained->history.object(observed_root.native.trajectory).entries.front().work;
        ARIADNE_TESTING_PROVE(observation.state_kind == GenealogyStateKind::HYBRID_ENCLOSURE);
        ARIADNE_TESTING_PROVE(observation.clock_kind == GenealogyClockKind::INTEGER_TICK);
        ARIADNE_TESTING_PROVE(observation.state.get<decltype(observed_work.enclosure)>().get() == &observed_work.enclosure);
        ARIADNE_TESTING_PROVE(observation.clock.get<Integer>().get() == &observed_work.index);
        const auto copy = zero;
        ARIADNE_TESTING_PROVE(copy.history().get<HybridDiscreteEvolutionRun>() == retained);
        ARIADNE_TESTING_PROVE(&copy.final() == &zero.final());
        auto read_only = zero;
        ARIADNE_TESTING_EXPECT_EXCEPTION(read_only.adjoin_final(zero.final()));
        ARIADNE_TESTING_PROVE(!Orbit<HybridEnclosure>().has_history());
        ARIADNE_TESTING_PROVE(Orbit<HybridEnclosure>().semantics() == Semantics::NONE);
        ARIADNE_TESTING_PROVE(Orbit<HybridEnclosure>(initial(mode)).semantics() == Semantics::NONE);
        ARIADNE_TESTING_EXPECT_EQUAL(zero.reach().size(), 0u);
        ARIADNE_TESTING_EXPECT_EQUAL(zero.final().size(), 1u);
        const auto orbit = evolver.orbit(initial(mode), Termination(Integer(0), Integer(3)), Semantics::UPPER);
        ARIADNE_TESTING_EXPECT_EQUAL(orbit.reach().size(), 3u);
        ARIADNE_TESTING_EXPECT_EQUAL(orbit.intermediate().size(), 2u);
        ARIADNE_TESTING_EXPECT_EQUAL(orbit.final().size(), 1u);
        ARIADNE_TESTING_EXPECT_EQUAL(orbit.final().front().time_range().lower_bound().raw().get_d(), 3.0);

        DiscreteTimeHybridAutomaton blocked;
        blocked.new_mode(mode, DifferenceAlgebraicEquation(
                                   List<PrimedRealAssignment>{next(x) = x}));
        blocked.new_mode(target, DifferenceAlgebraicEquation(
                                     List<PrimedRealAssignment>{next(x) = x}));
        blocked.new_permissive_transition(mode, event, target, {next(x) = x}, x >= 2, x <= -1);
        Evolver stopped(blocked);
        const auto projected = stopped.orbit_with_blocked(
            initial(mode), Termination(Integer(0), Integer(2)), Semantics::UPPER);
        ARIADNE_TESTING_EXPECT_EQUAL(projected.orbit.final().size(), 0u);
        ARIADNE_TESTING_EXPECT_EQUAL(projected.blocked.size(), 1u);
        ARIADNE_TESTING_EXPECT_EQUAL(
            projected.blocked.front().time_range().lower_bound().raw().get_d(), 0.0);
    }

    Void test_resume_clone_and_budget() {
        const RealVariable x("x");
        const DiscreteLocation mode(1);
        DiscreteTimeHybridAutomaton system;
        system.new_mode(mode, DifferenceAlgebraicEquation(
                                  List<PrimedRealAssignment>{next(x) = x + 1}));
        Evolver evolver(system);
        evolver.configuration().set_maximum_nodes(3u);
        std::unique_ptr<Evolver::Interface> copy(evolver.clone());
        HybridEnclosure shifted = initial(mode);
        shifted.set_time_function(shifted.time_function() + StepSizeType(2, 0u));
        const auto resumed = copy->orbit(shifted, Termination(Integer(2), Integer(4)), Semantics::UPPER);
        ARIADNE_TESTING_EXPECT_EQUAL(resumed.final().size(), 1u);
        ARIADNE_TESTING_EXPECT_EQUAL(resumed.final().front().time_range().lower_bound().raw().get_d(), 4.0);
        check_committed_successors(resumed);
        const auto view = resumed.history().genealogy();
        ARIADNE_TESTING_REQUIRE(view.has_value());
        std::size_t outputs = 0u;
        view->visit_checkpoints([&](const GenealogyCheckpoint& entry) {
            const auto observation = view->observation(entry.id);
            const auto source_tick = observation.clock.get<Integer>();
            ARIADNE_TESTING_REQUIRE(source_tick != nullptr);
            const auto local = view->local_result(entry.id);
            ARIADNE_TESTING_REQUIRE(local.has_value());
            for (const auto& contribution: local->contributions) {
                const auto tick = contribution.discrete_tick.get<Integer>();
                ARIADNE_TESTING_REQUIRE(tick != nullptr);
                ARIADNE_TESTING_EXPECT_EQUAL(*tick, *source_tick);
                ARIADNE_TESTING_PROVE(!contribution.continuous_time_function);
                ++outputs;
            }
        });
        ARIADNE_TESTING_EXPECT_EQUAL(outputs, 4u);
        // The shared traversal must retain the same absolute indices,
        // horizon projection and node accounting under both semantics.
        const auto lower = evolver.explore_lower(shifted, Termination(Integer(2), Integer(4)));
        const auto upper = evolver.explore(shifted, Termination(Integer(2), Integer(4)), Semantics::UPPER);
        ARIADNE_TESTING_REQUIRE(lower.nodes.size() == 3u);
        ARIADNE_TESTING_EXPECT_EQUAL(lower.nodes.size(), upper.nodes.size());
        for (SizeType i = 0u; i < lower.nodes.size(); ++i) {
            ARIADNE_TESTING_EXPECT_EQUAL(lower.nodes[i].index, upper.nodes[i].index);
            ARIADNE_TESTING_EXPECT_EQUAL(lower.nodes[i].parent.has_value(), upper.nodes[i].parent.has_value());
            if (lower.nodes[i].parent) {
                ARIADNE_TESTING_REQUIRE(upper.nodes[i].parent.has_value());
                ARIADNE_TESTING_EXPECT_EQUAL(*lower.nodes[i].parent, *upper.nodes[i].parent);
            }
            ARIADNE_TESTING_EXPECT_EQUAL(lower.nodes[i].enclosure.location(), upper.nodes[i].enclosure.location());
            ARIADNE_TESTING_PROVE(definitely(subset(
                cast_exact_box(lower.nodes[i].enclosure.state_bounding_box()),
                cast_exact_box(upper.nodes[i].enclosure.state_bounding_box()))));
            ARIADNE_TESTING_PROVE(definitely(subset(
                cast_exact_box(upper.nodes[i].enclosure.state_bounding_box()),
                cast_exact_box(lower.nodes[i].enclosure.state_bounding_box()))));
        }
        const auto lower_orbit = evolver.orbit(shifted, Termination(Integer(2), Integer(4)), Semantics::LOWER);
        ARIADNE_TESTING_EXPECT_EQUAL(lower_orbit.reach().size(), resumed.reach().size());
        ARIADNE_TESTING_EXPECT_EQUAL(lower_orbit.intermediate().size(), resumed.intermediate().size());
        ARIADNE_TESTING_EXPECT_EQUAL(lower_orbit.final().size(), resumed.final().size());
        evolver.configuration().set_maximum_nodes(2u);
        ARIADNE_TESTING_EXPECT_THROWS(std::length_error,
                                      evolver.orbit(shifted, Termination(Integer(2), Integer(4)), Semantics::LOWER));
        ARIADNE_TESTING_EXPECT_THROWS(std::length_error,
                                      evolver.orbit(shifted, Termination(Integer(2), Integer(4)), Semantics::UPPER));
        ARIADNE_TESTING_EXPECT_EQUAL(
            copy->orbit(shifted, Termination(Integer(2), Integer(4)), Semantics::UPPER).final().size(), 1u);
    }

    Void test_ordinary_and_hybrid_joint_input_resume() {
        const RealVariable x("x"), u("u"), a("a");
        const DiscreteLocation mode(1);
        const DifferenceAlgebraicInclusion inclusion(
            List<PrimedRealAssignment>{next(x) = x + a},
            List<RealAssignment>{let(a) = x + u},
            RealVariablesBox({-1 <= u <= 1}));
        DiscreteTimeInclusionEvolver ordinary(inclusion);
        DiscreteTimeHybridAutomaton system;
        system.new_mode(mode, inclusion);
        Evolver hybrid(system);

        // A caller-supplied joint source is a real initial set, not a
        // witness chosen by either evolver. In addition to restricting
        // the already-bound u[0], correlate it with x[0] by u[0]<=x[0].
        const auto initial = ordinary.enclosure(ExactBoxType({
            {0.0_x, 1.0_x}
        }));
        const auto prepared = ordinary.orbit(initial, Integer(0), Semantics::UPPER);
        ARIADNE_TESTING_REQUIRE(prepared.final().size() == 1u);
        auto seed = prepared.final()[0u];
        const ExactBoxType joint_domain({
            { 0.0_x, 1.0_x},
            {0.25_x, 0.5_x}
        });
        seed.restrict(joint_domain);
        const auto& factory = seed.configuration().function_factory();
        const auto x0 = factory.create_coordinate(joint_domain, 0u);
        const auto u0 = factory.create_coordinate(joint_domain, 1u);
        seed.new_negative_parameter_constraint(u0 - x0);
        const HybridEnclosure hybrid_seed(mode, seed);

        for (const auto semantics: {Semantics::UPPER, Semantics::LOWER}) {
            const auto o = ordinary.orbit(seed, Integer(1), semantics);
            const auto h = hybrid.orbit(hybrid_seed,
                                        Termination(Integer(0), Integer(1)), semantics);
            ARIADNE_TESTING_REQUIRE(o.final().size() == 1u);
            ARIADNE_TESTING_REQUIRE(h.final().size() == 1u);
            ARIADNE_TESTING_EXPECT_EQUAL(o.initial().parameter_domain(), joint_domain);
            ARIADNE_TESTING_EXPECT_EQUAL(h.initial().parameter_domain(), joint_domain);
            const Enclosure& ordinary_final = o.final()[0u].euclidean_set();
            const Enclosure& hybrid_final = h.final()[0u].continuous_set();
            for (const Enclosure* result: {&ordinary_final, &hybrid_final}) {
                ARIADNE_TESTING_REQUIRE(result->number_of_parameters() == 3u);
                ARIADNE_TESTING_EXPECT_EQUAL(result->number_of_constraints(), 1u);
                const auto domain = result->parameter_domain();
                ARIADNE_TESTING_EXPECT_EQUAL(domain[0u], joint_domain[0u]);
                ARIADNE_TESTING_EXPECT_EQUAL(domain[1u], joint_domain[1u]);
                ARIADNE_TESTING_PROVE(domain[2u].lower_bound().raw().get_d() == -1.0);
                ARIADNE_TESTING_PROVE(domain[2u].upper_bound().raw().get_d() == 1.0);
                ARIADNE_TESTING_PROVE(result->variable_kinds()[1u] == EnclosureVariableKind::INPUT);
                ARIADNE_TESTING_PROVE(result->variable_kinds()[2u] == EnclosureVariableKind::INPUT);
                const auto& f = result->configuration().function_factory();
                const auto p = f.create_coordinate(domain, 0u);
                const auto old_input = f.create_coordinate(domain, 1u);
                const auto new_input = f.create_coordinate(domain, 2u);
                const auto state_error = (result->state_function()[0u] - (2 * p + old_input)).range();
                ARIADNE_TESTING_PROVE(state_error.lower_bound().raw().get_d() >= -1e-6);
                ARIADNE_TESTING_PROVE(state_error.upper_bound().raw().get_d() <= 1e-6);
                const auto auxiliary = result->auxiliary_function();
                const auto aux_error = (auxiliary[0u] - result->state_function()[0u] - new_input).range();
                ARIADNE_TESTING_PROVE(aux_error.lower_bound().raw().get_d() >= -1e-6);
                ARIADNE_TESTING_PROVE(aux_error.upper_bound().raw().get_d() <= 1e-6);
                // The exact joint witness (x,u)=(1/2,1/4) is legal.
                const auto bounds = result->bounding_box()[0u];
                ARIADNE_TESTING_PROVE(bounds.lower_bound().raw().get_d() <= 1.25);
                ARIADNE_TESTING_PROVE(bounds.upper_bound().raw().get_d() >= 1.25);
            }
            // An input outside the declared box is a malformed binding,
            // not a reason to clip the caller's state/input source.
            auto invalid = initial;
            invalid.adjoin_parameters(ExactBoxType({
                                          {-2.0_x, 1.0_x}
            }),
                                      EnclosureVariableKind::INPUT);
            invalid.set_auxiliary(RealSpace({a}), inclusion.auxiliary_function(),
                                  EnclosureFunctionArguments::STATE_INPUTS, 1u);
            const HybridEnclosure invalid_hybrid(mode, invalid);
            ARIADNE_TESTING_EXPECT_THROWS(std::invalid_argument,
                                          ordinary.orbit(invalid, Integer(0), semantics));
            ARIADNE_TESTING_EXPECT_THROWS(std::invalid_argument,
                                          hybrid.orbit(invalid_hybrid, Termination(Integer(0), Integer(0)), semantics));
        }
        ARIADNE_TESTING_EXPECT_EQUAL(seed.parameter_domain(), joint_domain);
        ARIADNE_TESTING_EXPECT_EQUAL(seed.number_of_constraints(), 1u);
        ARIADNE_TESTING_EXPECT_EQUAL(hybrid_seed.parameter_domain(), joint_domain);
        ARIADNE_TESTING_EXPECT_EQUAL(hybrid_seed.number_of_constraints(), 1u);
    }

    Void test_mixed_mode_dwell_time_and_prestate_index() {
        const RealVariable x("x"), u("u"), a("a");
        const DiscreteLocation equation(1), inclusion(2);
        const DiscreteEvent enter("enter"), leave("leave");
        DiscreteTimeHybridAutomaton system;
        system.new_mode(equation, DifferenceAlgebraicEquation(
                                      List<PrimedRealAssignment>{next(x) = x + 1}));
        system.new_mode(inclusion, DifferenceAlgebraicInclusion(
                                       List<PrimedRealAssignment>{next(x) = a + 4},
                                       List<RealAssignment>{let(a) = x + u},
                                       RealVariablesBox({-1 <= u <= 1})));
        system.new_urgent_transition(equation, enter, inclusion,
                                     {next(x) = x - 2}, x >= 3 / 2_q);
        system.new_urgent_transition(inclusion, leave, equation,
                                     {next(x) = 0 * x}, x >= 11 / 2_q);
        Evolver evolver(system);
        const auto source = point_source(equation, ExactBoxType({
                                                       {0.0_x, 0.0_x}
        }));

        // At index 2 the equation guard has become true, but only the
        // next tick performs the reset. Similarly the inclusion guard
        // is uniformly true at index 5. Reset arrivals at 3 and 6
        // start a new dwell clock; both progressions advance it.
        const double dwell[] = {0, 1, 2, 0, 1, 2, 0, 1};
        const double lower[] = {0, 1, 2, 0, 3, 6, 0, 1};
        const double upper[] = {0, 1, 2, 0, 5, 10, 0, 1};
        for (const auto semantics: {Semantics::UPPER, Semantics::LOWER}) {
            const auto orbit = evolver.orbit(
                source, Termination(Integer(0), Integer(7)), semantics);
            ARIADNE_TESTING_REQUIRE(orbit.reach().size() == 7u);
            ARIADNE_TESTING_REQUIRE(orbit.final().size() == 1u);
            for (SizeType i = 1u; i <= 7u; ++i) {
                const auto& node = orbit.reach()[i - 1u];
                const double tick = static_cast<double>(i);
                ARIADNE_TESTING_EXPECT_EQUAL(node.time_range().lower_bound().raw().get_d(), tick);
                ARIADNE_TESTING_EXPECT_EQUAL(node.time_range().upper_bound().raw().get_d(), tick);
                ARIADNE_TESTING_EXPECT_EQUAL(node.dwell_time_range().lower_bound().raw().get_d(), dwell[i]);
                ARIADNE_TESTING_EXPECT_EQUAL(node.dwell_time_range().upper_bound().raw().get_d(), dwell[i]);
                const bool in_inclusion = i >= 3u && i <= 5u;
                ARIADNE_TESTING_PROVE(node.location() == (in_inclusion ? inclusion : equation));
                const SizeType event_count = i < 3u ? 0u : (i < 6u ? 1u : 2u);
                ARIADNE_TESTING_REQUIRE(node.previous_events().size() == event_count);
                if (event_count >= 1u)
                    ARIADNE_TESTING_PROVE(node.previous_events()[0u] == enter);
                if (event_count == 2u)
                    ARIADNE_TESTING_PROVE(node.previous_events()[1u] == leave);
                const auto bounds = node.state_bounding_box()[0u];
                ARIADNE_TESTING_PROVE(bounds.lower_bound().raw().get_d() <= lower[i]);
                ARIADNE_TESTING_PROVE(bounds.upper_bound().raw().get_d() >= upper[i]);
                const auto& continuous = node.continuous_set();
                const SizeType input_count = i < 3u ? 0u : (i < 6u ? i - 2u : 3u);
                ARIADNE_TESTING_REQUIRE(continuous.number_of_parameters() == 1u + input_count);
                const auto domain = continuous.parameter_domain();
                for (SizeType j = 1u; j <= input_count; ++j) {
                    ARIADNE_TESTING_PROVE(continuous.variable_kinds()[j] == EnclosureVariableKind::INPUT);
                    ARIADNE_TESTING_PROVE(domain[j].lower_bound().raw().get_d() <= -1.0);
                    ARIADNE_TESTING_PROVE(domain[j].upper_bound().raw().get_d() >= 1.0);
                }
            }

            // Resume with nonzero absolute and dwell time. In particular
            // the next inclusion step must not restart either clock.
            const auto resumed = evolver.orbit(
                orbit.reach()[3u], Termination(Integer(4), Integer(7)), semantics);
            ARIADNE_TESTING_REQUIRE(resumed.reach().size() == 3u);
            ARIADNE_TESTING_REQUIRE(resumed.final().size() == 1u);
            for (SizeType i = 0u; i < resumed.reach().size(); ++i) {
                const auto& node = resumed.reach()[i];
                const double tick = static_cast<double>(i + 5u);
                ARIADNE_TESTING_EXPECT_EQUAL(node.time_range().lower_bound().raw().get_d(), tick);
                ARIADNE_TESTING_EXPECT_EQUAL(node.time_range().upper_bound().raw().get_d(), tick);
                ARIADNE_TESTING_EXPECT_EQUAL(node.dwell_time_range().lower_bound().raw().get_d(), dwell[i + 5u]);
                ARIADNE_TESTING_EXPECT_EQUAL(node.dwell_time_range().upper_bound().raw().get_d(), dwell[i + 5u]);
            }
        }
        ARIADNE_TESTING_EXPECT_EQUAL(source.time_range().lower_bound().raw().get_d(), 0.0);
        ARIADNE_TESTING_EXPECT_EQUAL(source.dwell_time_range().lower_bound().raw().get_d(), 0.0);
        ARIADNE_TESTING_PROVE(source.previous_events().empty());
    }

    Void test_lower_exploration_tree_and_orbit_projection() {
        const RealVariable x("x"), u("u");
        const DiscreteLocation mode(1), target(2);
        const DiscreteEvent optional("optional_branch");
        DiscreteTimeHybridAutomaton system;
        system.new_mode(mode, DifferenceAlgebraicInclusion(
                                  List<PrimedRealAssignment>{next(x) = x + u},
                                  RealVariablesBox({-1 <= u <= 1})));
        system.new_mode(target, DifferenceAlgebraicEquation(
                                    List<PrimedRealAssignment>{next(x) = x}));
        // Both alternatives are legal for the complete source, so both
        // must appear as children of the very same initial enclosure.
        system.new_permissive_transition(mode, optional, target,
                                         {next(x) = x + 3}, x >= -1, x <= 2);
        Evolver evolver(system);
        const auto source = initial(mode);
        const auto tree = evolver.explore_lower(
            source, Termination(Integer(0), Integer(1)));
        ARIADNE_TESTING_EXPECT_EQUAL(tree.nodes.size(), 3u);
        ARIADNE_TESTING_EXPECT_EQUAL(tree.terminals.size(), 2u);
        ARIADNE_TESTING_EXPECT_EQUAL(tree.nodes[0u].index, Integer(0));
        ARIADNE_TESTING_PROVE(!tree.nodes[0u].parent.has_value());
        ARIADNE_TESTING_PROVE(!tree.nodes[0u].incoming_branch.has_value());
        bool saw_reset = false;
        bool saw_progression = false;
        for (SizeType i = 1u; i != tree.nodes.size(); ++i) {
            const auto& node = tree.nodes[i];
            ARIADNE_TESTING_EXPECT_EQUAL(node.index, Integer(1));
            ARIADNE_TESTING_REQUIRE(node.parent.has_value());
            ARIADNE_TESTING_EXPECT_EQUAL(*node.parent, 0u);
            ARIADNE_TESTING_REQUIRE(node.incoming_branch.has_value());
            ARIADNE_TESTING_PROVE(node.incoming_branch->certain);
            if (node.enclosure.location() == target) {
                saw_reset = true;
                ARIADNE_TESTING_REQUIRE(node.incoming_branch->event.has_value());
                ARIADNE_TESTING_PROVE(*node.incoming_branch->event == optional);
                ARIADNE_TESTING_REQUIRE(node.enclosure.previous_events().size() == 1u);
                ARIADNE_TESTING_PROVE(node.enclosure.previous_events()[0u] == optional);
                ARIADNE_TESTING_EXPECT_EQUAL(
                    node.enclosure.continuous_set().number_of_parameters(), 1u);
            } else if (node.enclosure.location() == mode) {
                saw_progression = true;
                ARIADNE_TESTING_PROVE(!node.incoming_branch->event.has_value());
                ARIADNE_TESTING_EXPECT_EQUAL(node.enclosure.previous_events().size(), 0u);
                ARIADNE_TESTING_EXPECT_EQUAL(
                    node.enclosure.continuous_set().number_of_parameters(), 2u);
                ARIADNE_TESTING_PROVE(
                    node.enclosure.continuous_set().variable_kinds()[1u] ==
                    EnclosureVariableKind::INPUT);
                const auto box = node.enclosure.continuous_set().parameter_domain()[1u];
                ARIADNE_TESTING_PROVE(box.lower_bound().raw().get_d() <= -1.0);
                ARIADNE_TESTING_PROVE(box.upper_bound().raw().get_d() >= 1.0);
            } else {
                ARIADNE_TESTING_REQUIRE(false);
            }
        }
        ARIADNE_TESTING_PROVE(saw_reset && saw_progression);
        ARIADNE_TESTING_REQUIRE(tree.genealogy != nullptr);
        const auto& run = *tree.genealogy;
        const auto root = run.history.root().value();
        const auto children = run.history.children(root);
        ARIADNE_TESTING_REQUIRE(children.size() == 2u);
        const auto& root_result = run.history.object(root).entries.at(0u).result;
        ARIADNE_TESTING_REQUIRE(root_result.has_value());
        ARIADNE_TESTING_REQUIRE(root_result->successors.size() == children.size());
        for (SizeType i = 0u; i != children.size(); ++i) {
            ARIADNE_TESTING_PROVE(root_result->successors[i] == (EvolutionCheckpointId{children[i], 0u}));
            const auto& metadata = run.history.metadata(children[i]);
            ARIADNE_TESTING_REQUIRE(metadata.origin.has_value());
            ARIADNE_TESTING_EXPECT_EQUAL(metadata.origin->successor, i);
            const auto& entry = run.history.object(children[i]).entries.at(0u);
            ARIADNE_TESTING_REQUIRE(entry.work.incoming_branch.has_value());
            ARIADNE_TESTING_PROVE(entry.work.incoming_branch->certain);
            ARIADNE_TESTING_PROVE(entry.work.enclosure.location() == tree.nodes[i + 1u].enclosure.location());
            ARIADNE_TESTING_REQUIRE(entry.result.has_value());
            ARIADNE_TESTING_PROVE(entry.result->kind == HybridDiscreteEvolutionStepKind::HORIZON);
            ARIADNE_TESTING_PROVE(entry.result->successors.empty());
        }
        const auto history_orbit = run.project_orbit();
        ARIADNE_TESTING_PROVE(history_orbit.semantics() == Semantics::LOWER);
        ARIADNE_TESTING_EXPECT_EQUAL(history_orbit.final().size(), 2u);
        for (const auto& terminal: tree.terminals)
            ARIADNE_TESTING_PROVE(
                terminal.kind == HybridDiscreteTimeLowerTerminalKind::HORIZON);
        const auto orbit = evolver.orbit(
            source, Termination(Integer(0), Integer(1)), Semantics::LOWER);
        ARIADNE_TESTING_EXPECT_EQUAL(orbit.reach().size(), 2u);
        ARIADNE_TESTING_EXPECT_EQUAL(orbit.final().size(), 2u);
        check_committed_successors(orbit);
        ARIADNE_TESTING_EXPECT_EQUAL(source.previous_events().size(), 0u);

        // An unresolved urgent boundary has no proven LOWER alternative,
        // but its tree is diagnostic rather than an invented final state.
        DiscreteTimeHybridAutomaton unknown;
        unknown.new_mode(mode, DifferenceAlgebraicEquation(
                                   List<PrimedRealAssignment>{next(x) = x + 1}));
        unknown.new_mode(target, DifferenceAlgebraicEquation(
                                     List<PrimedRealAssignment>{next(x) = x}));
        unknown.new_urgent_transition(mode, optional, target,
                                      {next(x) = x}, x >= 1 / 2_q);
        Evolver uncertain(unknown);
        const auto blocked = uncertain.explore_lower(
            source, Termination(Integer(0), Integer(1)));
        ARIADNE_TESTING_EXPECT_EQUAL(blocked.nodes.size(), 1u);
        ARIADNE_TESTING_EXPECT_EQUAL(blocked.terminals.size(), 1u);
        ARIADNE_TESTING_PROVE(
            blocked.terminals[0u].kind == HybridDiscreteTimeLowerTerminalKind::UNCERTIFIED);
        ARIADNE_TESTING_EXPECT_EQUAL(blocked.terminals[0u].node_index, 0u);
        ARIADNE_TESTING_EXPECT_EQUAL((uncertain.orbit(source, Termination(Integer(0), Integer(1)), Semantics::LOWER)).final().size(), 0u);

        // Zero horizon requires no guard decision, even for a source
        // whose one-step continuation cannot be certified.
        const auto zero = uncertain.explore_lower(
            source, Termination(Integer(0), Integer(0)));
        ARIADNE_TESTING_EXPECT_EQUAL(zero.nodes.size(), 1u);
        ARIADNE_TESTING_EXPECT_EQUAL(zero.terminals.size(), 1u);
        ARIADNE_TESTING_PROVE(
            zero.terminals[0u].kind == HybridDiscreteTimeLowerTerminalKind::HORIZON);

        evolver.configuration().set_maximum_nodes(2u);
        ARIADNE_TESTING_EXPECT_THROWS(
            std::length_error,
            evolver.explore_lower(source, Termination(Integer(0), Integer(1))));
    }

    Void test_public_event_free_inclusion_upper() {
        const RealVariable x("x"), u("u");
        const DiscreteLocation mode(1);
        DiscreteTimeHybridAutomaton system;
        system.new_mode(mode, DifferenceAlgebraicInclusion(
                                  List<PrimedRealAssignment>{next(x) = x + u},
                                  RealVariablesBox({-1 <= u <= 1})));
        Evolver evolver(system);
        const auto orbit = evolver.orbit(
            initial(mode), Termination(Integer(0), Integer(2)), Semantics::UPPER);
        ARIADNE_TESTING_EXPECT_EQUAL(orbit.reach().size(), 2u);
        ARIADNE_TESTING_EXPECT_EQUAL(orbit.final().size(), 1u);
        ARIADNE_TESTING_EXPECT_EQUAL(
            orbit.final().front().continuous_set().number_of_parameters(), 3u);
        ARIADNE_TESTING_EXPECT_EQUAL(
            orbit.final().front().time_range().lower_bound().raw().get_d(), 2.0);
        const auto lower = evolver.orbit(
            initial(mode), Termination(Integer(0), Integer(2)), Semantics::LOWER);
        ARIADNE_TESTING_REQUIRE(lower.final().size() == 1u);
        ARIADNE_TESTING_EXPECT_EQUAL(lower.reach().size(), 2u);
        const auto& lf = lower.final().front();
        ARIADNE_TESTING_EXPECT_EQUAL(lf.continuous_set().number_of_parameters(), 3u);
        ARIADNE_TESTING_EXPECT_EQUAL(lf.number_of_constraints(), 0u);
        ARIADNE_TESTING_EXPECT_EQUAL(lf.previous_events().size(), 0u);
        const auto full_domain = lf.continuous_set().parameter_domain();
        for (SizeType i = 1u; i != 3u; ++i) {
            ARIADNE_TESTING_EXPECT_EQUAL(lf.continuous_set().variable_kinds()[i],
                                         EnclosureVariableKind::INPUT);
            ARIADNE_TESTING_PROVE(full_domain[i].lower_bound().raw().get_d() <= -1.0);
            ARIADNE_TESTING_PROVE(full_domain[i].upper_bound().raw().get_d() >= 1.0);
        }
        const auto bounds = lf.state_bounding_box()[0u];
        ARIADNE_TESTING_PROVE(bounds.lower_bound().raw().get_d() <= -2.0);
        ARIADNE_TESTING_PROVE(bounds.upper_bound().raw().get_d() >= 3.0);
        const auto zero = evolver.orbit(
            initial(mode), Termination(Integer(0), Integer(0)), Semantics::LOWER);
        ARIADNE_TESTING_EXPECT_EQUAL(zero.final().size(), 1u);
        ARIADNE_TESTING_EXPECT_EQUAL(
            zero.initial().continuous_set().number_of_parameters(), 1u);
    }

    Void test_public_guarded_inclusion_upper_orbit() {
        const RealVariable x("x"), u("u");
        const DiscreteLocation mode(1), target(2);
        const DiscreteEvent event("choice");
        DiscreteTimeHybridAutomaton system;
        system.new_mode(mode, DifferenceAlgebraicInclusion(
                                  List<PrimedRealAssignment>{next(x) = x + u},
                                  RealVariablesBox({-1 <= u <= 1})));
        system.new_mode(target, DifferenceAlgebraicEquation(
                                    List<PrimedRealAssignment>{next(x) = x}));
        system.new_urgent_transition(mode, event, target,
                                     {next(x) = x + 10}, x >= 1 / 2_q);
        Evolver evolver(system);
        const auto source = initial(mode);
        const auto orbit = evolver.orbit(source, Termination(Integer(0), Integer(1)),
                                         Semantics::UPPER);
        ARIADNE_TESTING_EXPECT_EQUAL(orbit.reach().size(), 2u);
        ARIADNE_TESTING_EXPECT_EQUAL(orbit.final().size(), 2u);
        const auto tree = evolver.explore(source, Termination(Integer(0), Integer(1)),
                                          Semantics::UPPER);
        ARIADNE_TESTING_EXPECT_EQUAL(tree.nodes.size(), 3u);
        ARIADNE_TESTING_PROVE(tree.nodes[1u].incoming_branch.has_value());
        ARIADNE_TESTING_PROVE(tree.nodes[1u].incoming_branch->event.has_value());
        ARIADNE_TESTING_EXPECT_EQUAL(
            tree.nodes[2u].enclosure.continuous_set().number_of_parameters(), 2u);
        ARIADNE_TESTING_EXPECT_EQUAL((evolver.orbit(source, Termination(Integer(0), Integer(1)), Semantics::LOWER)).final().size(), 0u);
    }

    Void test_public_transition_into_inclusion_and_continue_upper() {
        const RealVariable x("x"), u("u");
        const DiscreteLocation source(1), destination(2);
        const DiscreteEvent jump("to_inclusion");
        DiscreteTimeHybridAutomaton automaton;
        automaton.new_mode(source, DifferenceAlgebraicEquation(
                                       List<PrimedRealAssignment>{next(x) = x}));
        automaton.new_mode(destination, DifferenceAlgebraicInclusion(
                                            List<PrimedRealAssignment>{next(x) = x + u},
                                            RealVariablesBox({-1 <= u <= 1})));
        automaton.new_urgent_transition(source, jump, destination,
                                        {next(x) = x + 10}, x >= -1);
        Evolver evolver(automaton);
        const auto history = evolver.explore(
            initial(source), Termination(Integer(0), Integer(2)), Semantics::UPPER);
        ARIADNE_TESTING_EXPECT_EQUAL(history.nodes.size(), 3u);
        ARIADNE_TESTING_PROVE(history.nodes[1u].enclosure.location() == destination);
        ARIADNE_TESTING_EXPECT_EQUAL(
            history.nodes[1u].enclosure.continuous_set().number_of_parameters(), 1u);
        ARIADNE_TESTING_EXPECT_EQUAL(
            history.nodes[2u].enclosure.continuous_set().number_of_parameters(), 2u);
        ARIADNE_TESTING_EXPECT_EQUAL(
            history.nodes[2u].enclosure.continuous_set().variable_kinds().back(),
            EnclosureVariableKind::INPUT);
        ARIADNE_TESTING_EXPECT_EQUAL(
            history.nodes[2u].enclosure.time_range().lower_bound().raw().get_d(), 2.0);
        ARIADNE_TESTING_PROVE(history.nodes[1u].incoming_branch.has_value());
        ARIADNE_TESTING_PROVE(history.nodes[1u].incoming_branch->event.has_value());
        ARIADNE_TESTING_PROVE(*history.nodes[1u].incoming_branch->event == jump);
        const auto orbit = evolver.orbit(
            initial(source), Termination(Integer(0), Integer(2)), Semantics::UPPER);
        ARIADNE_TESTING_EXPECT_EQUAL(orbit.final().size(), 1u);
        ARIADNE_TESTING_PROVE(orbit.final().front().location() == destination);

        const auto lower = evolver.orbit(
            initial(source), Termination(Integer(0), Integer(2)), Semantics::LOWER);
        ARIADNE_TESTING_REQUIRE(lower.final().size() == 1u);
        const auto& lf = lower.final().front();
        ARIADNE_TESTING_PROVE(lf.location() == destination);
        ARIADNE_TESTING_EXPECT_EQUAL(lf.continuous_set().number_of_parameters(), 2u);
        ARIADNE_TESTING_EXPECT_EQUAL(lf.number_of_constraints(), 0u);
        ARIADNE_TESTING_REQUIRE(lf.previous_events().size() == 1u);
        ARIADNE_TESTING_PROVE(lf.previous_events()[0u] == jump);
        const auto bounds = lf.state_bounding_box()[0u];
        ARIADNE_TESTING_PROVE(bounds.lower_bound().raw().get_d() <= 9.0);
        ARIADNE_TESTING_PROVE(bounds.upper_bound().raw().get_d() >= 12.0);
    }

    Void test_event_free_input_auxiliary_upper_orbit() {
        const RealVariable x("x"), u("u"), a("a");
        const DiscreteLocation mode(1);
        DiscreteTimeHybridAutomaton system;
        system.new_mode(mode, DifferenceAlgebraicInclusion(
                                  List<PrimedRealAssignment>{next(x) = x + a},
                                  List<RealAssignment>{let(a) = x + u},
                                  RealVariablesBox({-1 <= u <= 1})));
        Evolver evolver(system);
        const auto source = initial(mode);
        const auto zero = evolver.orbit(source,
                                        Termination(Integer(0), Integer(0)), Semantics::UPPER);
        ARIADNE_TESTING_EXPECT_EQUAL(zero.initial().auxiliary_space(), RealSpace({a}));
        ARIADNE_TESTING_EXPECT_EQUAL(zero.initial().continuous_set().number_of_parameters(), 2u);
        ARIADNE_TESTING_EXPECT_EQUAL(zero.final().size(), 1u);
        ARIADNE_TESTING_EXPECT_EQUAL(zero.reach().size(), 0u);

        const auto history = evolver.explore(source,
                                             Termination(Integer(0), Integer(2)), Semantics::UPPER);
        ARIADNE_TESTING_EXPECT_EQUAL(history.nodes.size(), 3u);
        ARIADNE_TESTING_EXPECT_EQUAL(history.nodes[1u].enclosure.auxiliary_space(), RealSpace({a}));
        const auto& final = history.nodes[2u].enclosure;
        ARIADNE_TESTING_EXPECT_EQUAL(final.continuous_set().number_of_parameters(), 4u);
        ARIADNE_TESTING_EXPECT_EQUAL(final.auxiliary_space(), RealSpace({a}));
        ARIADNE_TESTING_EXPECT_EQUAL(final.time_range().lower_bound().raw().get_d(), 2.0);
        const auto extent = final.state_bounding_box()[0u];
        ARIADNE_TESTING_PROVE(extent.lower_bound().raw().get_d() <= -3.0);
        ARIADNE_TESTING_PROVE(extent.upper_bound().raw().get_d() >= 3.0);
        ARIADNE_TESTING_EXPECT_EQUAL(source.continuous_set().number_of_parameters(), 1u);

        const auto continued = evolver.orbit(final,
                                             Termination(Integer(2), Integer(3)), Semantics::UPPER);
        ARIADNE_TESTING_EXPECT_EQUAL(continued.final().size(), 1u);
        ARIADNE_TESTING_EXPECT_EQUAL(continued.final().front().continuous_set().number_of_parameters(), 5u);
        ARIADNE_TESTING_EXPECT_EQUAL(continued.final().front().auxiliary_space(), RealSpace({a}));

        const auto lower_zero = evolver.orbit(source,
                                              Termination(Integer(0), Integer(0)), Semantics::LOWER);
        ARIADNE_TESTING_EXPECT_EQUAL(lower_zero.initial().auxiliary_space(), RealSpace({a}));
        ARIADNE_TESTING_EXPECT_EQUAL(
            lower_zero.initial().continuous_set().number_of_parameters(), 2u);
        ARIADNE_TESTING_EXPECT_EQUAL(lower_zero.initial().number_of_constraints(), 0u);
        const auto lower = evolver.orbit(source,
                                         Termination(Integer(0), Integer(2)), Semantics::LOWER);
        ARIADNE_TESTING_REQUIRE(lower.final().size() == 1u);
        const auto& lf = lower.final().front();
        ARIADNE_TESTING_EXPECT_EQUAL(lf.continuous_set().number_of_parameters(), 4u);
        ARIADNE_TESTING_EXPECT_EQUAL(lf.auxiliary_space(), RealSpace({a}));
        ARIADNE_TESTING_EXPECT_EQUAL(lf.number_of_constraints(), 0u);
        const auto bounds = lf.state_bounding_box()[0u];
        ARIADNE_TESTING_PROVE(bounds.lower_bound().raw().get_d() <= -3.0);
        ARIADNE_TESTING_PROVE(bounds.upper_bound().raw().get_d() >= 7.0);
        const auto resumed = evolver.orbit(lf,
                                           Termination(Integer(2), Integer(3)), Semantics::LOWER);
        ARIADNE_TESTING_REQUIRE(resumed.final().size() == 1u);
        ARIADNE_TESTING_EXPECT_EQUAL(
            resumed.final().front().continuous_set().number_of_parameters(), 5u);
        ARIADNE_TESTING_EXPECT_EQUAL(resumed.final().front().number_of_constraints(), 0u);
        ARIADNE_TESTING_EXPECT_EQUAL(source.auxiliary_space().dimension(), 0u);
    }

    Void test_state_only_event_from_auxiliary_inclusion_upper() {
        const RealVariable x("x"), u("u"), a("a");
        const DiscreteLocation source_mode(1), target_mode(2);
        const DiscreteEvent event("state_guard");
        DiscreteTimeHybridAutomaton system;
        system.new_mode(source_mode, DifferenceAlgebraicInclusion(
                                         List<PrimedRealAssignment>{next(x) = x + a},
                                         List<RealAssignment>{let(a) = x + u},
                                         RealVariablesBox({-1 <= u <= 1})));
        system.new_mode(target_mode, DifferenceAlgebraicEquation(
                                         List<PrimedRealAssignment>{next(x) = x}));
        // The event depends on x alone. Its predicate and reset must not
        // be evaluated using an unconstrained or sampled auxiliary a.
        system.new_permissive_transition(source_mode, event, target_mode,
                                         {next(x) = x + 3}, x >= 0, x <= 1);
        Evolver evolver(system);
        const HybridEnclosure original = initial(source_mode);
        const auto history = evolver.explore(original,
                                             Termination(Integer(0), Integer(1)), Semantics::UPPER);
        ARIADNE_TESTING_EXPECT_EQUAL(history.nodes.size(), 3u);
        ARIADNE_TESTING_EXPECT_EQUAL(history.nodes[0u].enclosure.auxiliary_space(), RealSpace({a}));
        ARIADNE_TESTING_EXPECT_EQUAL(history.nodes[0u].enclosure.continuous_set().number_of_parameters(), 2u);

        SizeType reset_count = 0u, progress_count = 0u;
        for (SizeType i = 1u; i != history.nodes.size(); ++i) {
            const auto& successor = history.nodes[i].enclosure;
            ARIADNE_TESTING_EXPECT_EQUAL(successor.time_range().lower_bound().raw().get_d(), 1.0);
            if (successor.location() == target_mode) {
                ++reset_count;
                ARIADNE_TESTING_EXPECT_EQUAL(successor.auxiliary_space().dimension(), 0u);
                ARIADNE_TESTING_EXPECT_EQUAL(successor.continuous_set().number_of_parameters(), 2u);
                ARIADNE_TESTING_EXPECT_EQUAL(successor.previous_events().size(), 1u);
                ARIADNE_TESTING_PROVE(successor.previous_events()[0u] == event);
            } else {
                ++progress_count;
                ARIADNE_TESTING_PROVE(successor.location() == source_mode);
                ARIADNE_TESTING_EXPECT_EQUAL(successor.auxiliary_space(), RealSpace({a}));
                ARIADNE_TESTING_EXPECT_EQUAL(successor.continuous_set().number_of_parameters(), 3u);
                const auto box = successor.state_bounding_box()[0u];
                ARIADNE_TESTING_PROVE(box.lower_bound().raw().get_d() <= -1.0);
                ARIADNE_TESTING_PROVE(box.upper_bound().raw().get_d() >= 1.0);
            }
        }
        ARIADNE_TESTING_EXPECT_EQUAL(reset_count, 1u);
        ARIADNE_TESTING_EXPECT_EQUAL(progress_count, 1u);
        ARIADNE_TESTING_EXPECT_EQUAL(original.continuous_set().number_of_parameters(), 1u);
        ARIADNE_TESTING_EXPECT_EQUAL(original.auxiliary_space().dimension(), 0u);
        const auto orb = evolver.orbit(original,
                                       Termination(Integer(0), Integer(1)), Semantics::UPPER);
        ARIADNE_TESTING_EXPECT_EQUAL(orb.final().size(), 2u);
    }

    Void test_public_reset_into_inclusion_with_auxiliary_and_continue() {
        const RealVariable x("x"), u("u"), a("a");
        const DiscreteLocation source_mode(1), target_mode(2);
        const DiscreteEvent jump("arrival_input");
        DiscreteTimeHybridAutomaton automaton;
        automaton.new_mode(source_mode, DifferenceAlgebraicEquation(
                                            List<PrimedRealAssignment>{next(x) = x}));
        automaton.new_mode(target_mode, DifferenceAlgebraicInclusion(
                                            List<PrimedRealAssignment>{next(x) = x + a},
                                            List<RealAssignment>{let(a) = x + u},
                                            RealVariablesBox({-1 <= u <= 1})));
        // Strictly enabled on the entire initial x in [0,1], so
        // this horizon has one transition branch and one continuation.
        automaton.new_urgent_transition(source_mode, jump, target_mode,
                                        {next(x) = x + 3}, x >= -1);
        Evolver evolver(automaton);
        const HybridEnclosure source = initial(source_mode);
        const auto history = evolver.explore(source,
                                             Termination(Integer(0), Integer(2)), Semantics::UPPER);
        ARIADNE_TESTING_EXPECT_EQUAL(history.nodes.size(), 3u);
        ARIADNE_TESTING_PROVE(history.nodes[1u].enclosure.location() == target_mode);
        ARIADNE_TESTING_EXPECT_EQUAL(
            history.nodes[1u].enclosure.continuous_set().number_of_parameters(), 2u);
        ARIADNE_TESTING_EXPECT_EQUAL(
            history.nodes[1u].enclosure.auxiliary_space(), RealSpace({a}));
        ARIADNE_TESTING_EXPECT_EQUAL(
            history.nodes[1u].enclosure.continuous_set().variable_kinds()[1u],
            EnclosureVariableKind::INPUT);
        ARIADNE_TESTING_PROVE(history.nodes[1u].incoming_branch.has_value());
        ARIADNE_TESTING_PROVE(history.nodes[1u].incoming_branch->event.has_value());
        ARIADNE_TESTING_PROVE(*history.nodes[1u].incoming_branch->event == jump);
        const auto& final = history.nodes[2u].enclosure;
        ARIADNE_TESTING_PROVE(final.location() == target_mode);
        ARIADNE_TESTING_EXPECT_EQUAL(final.continuous_set().number_of_parameters(), 3u);
        ARIADNE_TESTING_EXPECT_EQUAL(final.auxiliary_space(), RealSpace({a}));
        ARIADNE_TESTING_EXPECT_EQUAL(
            final.continuous_set().variable_kinds()[2u], EnclosureVariableKind::INPUT);
        ARIADNE_TESTING_EXPECT_EQUAL(
            final.time_range().lower_bound().raw().get_d(), 2.0);
        const auto bounds = final.state_bounding_box()[0u];
        // Source x[0] in [0,1], reset x[1]=x[0]+3 in [3,4],
        // then x[2]=2*x[1]+u[1] covers the entire [5,9].
        ARIADNE_TESTING_PROVE(bounds.lower_bound().raw().get_d() <= 5.0);
        ARIADNE_TESTING_PROVE(bounds.upper_bound().raw().get_d() >= 9.0);
        const auto result = evolver.orbit(source,
                                          Termination(Integer(0), Integer(2)), Semantics::UPPER);
        ARIADNE_TESTING_EXPECT_EQUAL(result.final().size(), 1u);
        ARIADNE_TESTING_EXPECT_EQUAL(source.continuous_set().number_of_parameters(), 1u);
        ARIADNE_TESTING_EXPECT_EQUAL(source.auxiliary_space().dimension(), 0u);

        const auto lower = evolver.orbit(source,
                                         Termination(Integer(0), Integer(2)), Semantics::LOWER);
        ARIADNE_TESTING_REQUIRE(lower.final().size() == 1u);
        const auto& lf = lower.final().front();
        ARIADNE_TESTING_PROVE(lf.location() == target_mode);
        ARIADNE_TESTING_EXPECT_EQUAL(lf.auxiliary_space(), RealSpace({a}));
        ARIADNE_TESTING_EXPECT_EQUAL(lf.continuous_set().number_of_parameters(), 3u);
        ARIADNE_TESTING_EXPECT_EQUAL(lf.number_of_constraints(), 0u);
        ARIADNE_TESTING_REQUIRE(lf.previous_events().size() == 1u);
        ARIADNE_TESTING_PROVE(lf.previous_events()[0u] == jump);
        const auto lower_bounds = lf.state_bounding_box()[0u];
        ARIADNE_TESTING_PROVE(lower_bounds.lower_bound().raw().get_d() <= 5.0);
        ARIADNE_TESTING_PROVE(lower_bounds.upper_bound().raw().get_d() >= 9.0);
    }

    Void test_lower_inclusion_preserves_full_input_without_splitting() {
        const RealVariable x("x"), u("u"), a("a");
        const DiscreteLocation source_mode(1), target_mode(2);
        const DiscreteEvent event("state_only_guard");
        DiscreteTimeHybridAutomaton system;
        system.new_mode(source_mode, DifferenceAlgebraicInclusion(
                                         List<PrimedRealAssignment>{next(x) = x + a},
                                         List<RealAssignment>{let(a) = x + u},
                                         RealVariablesBox({-1 <= u <= 1})));
        system.new_mode(target_mode, DifferenceAlgebraicEquation(
                                         List<PrimedRealAssignment>{next(x) = x}));
        system.new_urgent_transition(source_mode, event, target_mode,
                                     {next(x) = x + a + 3}, x >= 1 / 2_q);
        Evolver evolver(system);

        // The complete-source guard is unresolved at its boundary.
        // The old fiber candidate is not a general LOWER certificate.
        // Retain its full input, restriction and provenance checks in UPPER.
        const HybridEnclosure undecided_reset(HybridExactBox(
                                                  source_mode, RealSpace({
                                                                   x
        }),
                                                  ExactBoxType({{0.5_x, 1.0_x}})),
                                              configuration());
        expect_uncertified_root(evolver, undecided_reset, Termination(Integer(0), Integer(1)));
        const auto certified_reset = evolver.orbit(
            undecided_reset, Termination(Integer(0), Integer(1)), Semantics::UPPER);
        const auto certified_reset_final = final_at(certified_reset, target_mode);
        ARIADNE_TESTING_PROVE(certified_reset_final.location() == target_mode);
        ARIADNE_TESTING_REQUIRE(certified_reset_final.previous_events().size() == 1u);
        ARIADNE_TESTING_PROVE(certified_reset_final.previous_events()[0u] == event);
        ARIADNE_TESTING_EXPECT_EQUAL(certified_reset_final.number_of_constraints(), 1u);
        ARIADNE_TESTING_EXPECT_EQUAL(certified_reset_final.continuous_set().number_of_parameters(), 2u);
        ARIADNE_TESTING_PROVE(
            certified_reset_final.continuous_set().variable_kinds()[1u] == EnclosureVariableKind::INPUT);
        const auto certified_reset_input = certified_reset_final.continuous_set().parameter_domain()[1u];
        ARIADNE_TESTING_PROVE(certified_reset_input.lower_bound().raw().get_d() <= -1.0);
        ARIADNE_TESTING_PROVE(certified_reset_input.upper_bound().raw().get_d() >= 1.0);
        const auto certified_reset_bounds = certified_reset_final.state_bounding_box()[0u];
        ARIADNE_TESTING_PROVE(certified_reset_bounds.lower_bound().raw().get_d() <= 3.5);
        ARIADNE_TESTING_PROVE(certified_reset_bounds.upper_bound().raw().get_d() >= 5.5);

        // Likewise the possible UPPER progression retains the original
        // current input and an independent arrival input.
        const HybridEnclosure undecided_progression(HybridExactBox(
                                                        source_mode, RealSpace({
                                                                         x
        }),
                                                        ExactBoxType({{0.0_x, 0.5_x}})),
                                                    configuration());
        expect_uncertified_root(evolver, undecided_progression, Termination(Integer(0), Integer(1)));
        const auto certified_progression = evolver.orbit(
            undecided_progression, Termination(Integer(0), Integer(1)), Semantics::UPPER);
        const auto certified_progression_final = final_at(certified_progression, source_mode);
        ARIADNE_TESTING_PROVE(certified_progression_final.location() == source_mode);
        ARIADNE_TESTING_EXPECT_EQUAL(certified_progression_final.previous_events().size(), 0u);
        ARIADNE_TESTING_EXPECT_EQUAL(certified_progression_final.number_of_constraints(), 1u);
        ARIADNE_TESTING_EXPECT_EQUAL(certified_progression_final.continuous_set().number_of_parameters(), 3u);
        const auto certified_progression_domain = certified_progression_final.continuous_set().parameter_domain();
        for (SizeType i = 1u; i != 3u; ++i) {
            ARIADNE_TESTING_PROVE(
                certified_progression_final.continuous_set().variable_kinds()[i] == EnclosureVariableKind::INPUT);
            ARIADNE_TESTING_PROVE(certified_progression_domain[i].lower_bound().raw().get_d() <= -1.0);
            ARIADNE_TESTING_PROVE(certified_progression_domain[i].upper_bound().raw().get_d() >= 1.0);
        }
        const auto certified_progression_bounds = certified_progression_final.state_bounding_box()[0u];
        ARIADNE_TESTING_PROVE(certified_progression_bounds.lower_bound().raw().get_d() <= -0.5);
        ARIADNE_TESTING_PROVE(certified_progression_bounds.upper_bound().raw().get_d() >= 1.5);
        ARIADNE_TESTING_EXPECT_EQUAL(undecided_reset.number_of_constraints(), 0u);
        ARIADNE_TESTING_EXPECT_EQUAL(undecided_progression.number_of_constraints(), 0u);
        // Caller-supplied uniformly guard-true/false whole sources
        // still preserve every input value and the unchanged map.
        const HybridEnclosure reset_source(HybridExactBox(
                                               source_mode, RealSpace({
                                                                x
        }),
                                               ExactBoxType({{0.75_x, 1.0_x}})),
                                           configuration());
        const auto reset_orbit = evolver.orbit(
            reset_source, Termination(Integer(0), Integer(1)), Semantics::LOWER);
        ARIADNE_TESTING_REQUIRE(reset_orbit.final().size() == 1u);
        const auto& reset_final = reset_orbit.final().front();
        ARIADNE_TESTING_PROVE(reset_final.location() == target_mode);
        ARIADNE_TESTING_REQUIRE(reset_final.previous_events().size() == 1u);
        ARIADNE_TESTING_PROVE(reset_final.previous_events()[0u] == event);
        ARIADNE_TESTING_EXPECT_EQUAL(reset_final.continuous_set().number_of_parameters(), 2u);
        ARIADNE_TESTING_EXPECT_EQUAL(
            reset_final.continuous_set().variable_kinds()[1u], EnclosureVariableKind::INPUT);
        ARIADNE_TESTING_EXPECT_EQUAL(reset_final.number_of_constraints(), 0u);
        const auto reset_input = reset_final.continuous_set().parameter_domain()[1u];
        ARIADNE_TESTING_PROVE(reset_input.lower_bound().raw().get_d() <= -1.0);
        ARIADNE_TESTING_PROVE(reset_input.upper_bound().raw().get_d() >= 1.0);
        // With x=7/8 and u=-1 or +1, the same refined reset contains
        // both 3.75 and 5.75; no input value was selected.
        const auto reset_bounds = reset_final.state_bounding_box()[0u];
        ARIADNE_TESTING_PROVE(reset_bounds.lower_bound().raw().get_d() <= 3.75);
        ARIADNE_TESTING_PROVE(reset_bounds.upper_bound().raw().get_d() >= 5.75);
        ARIADNE_TESTING_EXPECT_EQUAL(reset_source.number_of_constraints(), 0u);
        ARIADNE_TESTING_EXPECT_EQUAL(
            reset_source.continuous_set().number_of_parameters(), 1u);

        // On the other state side, a strictly negative guard certifies
        // progression for the SAME entire input box at the next tick.
        const HybridEnclosure progression_source(HybridExactBox(
                                                     source_mode, RealSpace({
                                                                      x
        }),
                                                     ExactBoxType({{0.0_x, 0.25_x}})),
                                                 configuration());
        const auto progression_orbit = evolver.orbit(
            progression_source, Termination(Integer(0), Integer(1)), Semantics::LOWER);
        ARIADNE_TESTING_REQUIRE(progression_orbit.final().size() == 1u);
        const auto& progression_final = progression_orbit.final().front();
        ARIADNE_TESTING_PROVE(progression_final.location() == source_mode);
        ARIADNE_TESTING_EXPECT_EQUAL(progression_final.previous_events().size(), 0u);
        ARIADNE_TESTING_EXPECT_EQUAL(
            progression_final.continuous_set().number_of_parameters(), 3u);
        ARIADNE_TESTING_EXPECT_EQUAL(progression_final.number_of_constraints(), 0u);
        const auto progression_input =
            progression_final.continuous_set().parameter_domain()[1u];
        ARIADNE_TESTING_PROVE(progression_input.lower_bound().raw().get_d() <= -1.0);
        ARIADNE_TESTING_PROVE(progression_input.upper_bound().raw().get_d() >= 1.0);
        const auto progression_bounds = progression_final.state_bounding_box()[0u];
        // At x=1/8 and both extreme inputs, 2*x+u is -3/4 or 5/4.
        ARIADNE_TESTING_PROVE(progression_bounds.lower_bound().raw().get_d() <= -0.75);
        ARIADNE_TESTING_PROVE(progression_bounds.upper_bound().raw().get_d() >= 1.25);
        ARIADNE_TESTING_EXPECT_EQUAL(progression_source.number_of_constraints(), 0u);
        ARIADNE_TESTING_EXPECT_EQUAL(
            progression_source.continuous_set().number_of_parameters(), 1u);
    }

    Void test_lower_uniform_auxiliary_guard_over_full_input_box() {
        const RealVariable x("x"), u("u"), a("a");
        const DiscreteLocation source_mode(1), target_mode(2);
        const DiscreteEvent event("uniform_auxiliary_guard");
        DiscreteTimeHybridAutomaton system;
        system.new_mode(source_mode, DifferenceAlgebraicInclusion(
                                         List<PrimedRealAssignment>{next(x) = x + a},
                                         List<RealAssignment>{let(a) = x + u},
                                         RealVariablesBox({-1 <= u <= 1})));
        system.new_mode(target_mode, DifferenceAlgebraicEquation(
                                         List<PrimedRealAssignment>{next(x) = x}));
        system.new_urgent_transition(source_mode, event, target_mode,
                                     {next(x) = x + a + 3}, a >= -2);
        Evolver evolver(system);
        const auto source = initial(source_mode);
        const auto lower = evolver.orbit(
            source, Termination(Integer(0), Integer(1)), Semantics::LOWER);
        ARIADNE_TESTING_REQUIRE(lower.final().size() == 1u);
        const auto& lf = lower.final().front();
        ARIADNE_TESTING_PROVE(lf.location() == target_mode);
        ARIADNE_TESTING_EXPECT_EQUAL(lf.continuous_set().number_of_parameters(), 2u);
        ARIADNE_TESTING_EXPECT_EQUAL(lf.number_of_constraints(), 0u);
        ARIADNE_TESTING_REQUIRE(lf.previous_events().size() == 1u);
        ARIADNE_TESTING_PROVE(lf.previous_events()[0u] == event);
        const auto domain = lf.continuous_set().parameter_domain();
        ARIADNE_TESTING_PROVE(domain[1u].lower_bound().raw().get_d() <= -1.0);
        ARIADNE_TESTING_PROVE(domain[1u].upper_bound().raw().get_d() >= 1.0);
        const auto bounds = lf.state_bounding_box()[0u];
        // Correlated reset x'=x+a+3 = 2*x+u+3, over [2,6].
        ARIADNE_TESTING_PROVE(bounds.lower_bound().raw().get_d() <= 2.0);
        ARIADNE_TESTING_PROVE(bounds.upper_bound().raw().get_d() >= 6.0);
        ARIADNE_TESTING_EXPECT_EQUAL(source.auxiliary_space().dimension(), 0u);
        ARIADNE_TESTING_EXPECT_EQUAL(source.continuous_set().number_of_parameters(), 1u);

        DiscreteTimeHybridAutomaton ambiguous;
        ambiguous.new_mode(source_mode, DifferenceAlgebraicInclusion(
                                            List<PrimedRealAssignment>{next(x) = x + a},
                                            List<RealAssignment>{let(a) = x + u},
                                            RealVariablesBox({-1 <= u <= 1})));
        ambiguous.new_mode(target_mode, DifferenceAlgebraicEquation(
                                            List<PrimedRealAssignment>{next(x) = x}));
        ambiguous.new_urgent_transition(source_mode, event, target_mode,
                                        {next(x) = x + a + 3}, a >= 0);
        Evolver undecided(ambiguous);
        // A varying guard is not a licence to sample u or prefer a branch.
        ARIADNE_TESTING_EXPECT_EQUAL((undecided.orbit(source, Termination(Integer(0), Integer(1)),
                                                      Semantics::LOWER))
                                         .final()
                                         .size(),
                                     0u);

        // The SAME guard may be optional: with a uniformly safe
        // progression invariant, LOWER ignores PERMISSIVE reset and
        // applies x'=x+a to ALL x and ALL u in [-1,1].
        DiscreteTimeHybridAutomaton optional_model;
        optional_model.new_mode(source_mode, DifferenceAlgebraicInclusion(
                                                 List<PrimedRealAssignment>{next(x) = x + a},
                                                 List<RealAssignment>{let(a) = x + u},
                                                 RealVariablesBox({-1 <= u <= 1})));
        optional_model.new_mode(target_mode, DifferenceAlgebraicEquation(
                                                 List<PrimedRealAssignment>{next(x) = x}));
        optional_model.new_permissive_transition(source_mode, event, target_mode,
                                                 {next(x) = x + a + 3}, a >= 0, a <= 3);
        Evolver optional_evolver(optional_model);
        const auto optional_orbit = optional_evolver.orbit(
            source, Termination(Integer(0), Integer(1)), Semantics::LOWER);
        ARIADNE_TESTING_REQUIRE(optional_orbit.final().size() == 1u);
        const auto& optional_final = optional_orbit.final().front();
        ARIADNE_TESTING_PROVE(optional_final.location() == source_mode);
        ARIADNE_TESTING_EXPECT_EQUAL(optional_final.previous_events().size(), 0u);
        ARIADNE_TESTING_EXPECT_EQUAL(
            optional_final.continuous_set().number_of_parameters(), 3u);
        ARIADNE_TESTING_EXPECT_EQUAL(optional_final.number_of_constraints(), 0u);
        const auto optional_input = optional_final.continuous_set().parameter_domain()[1u];
        ARIADNE_TESTING_PROVE(optional_input.lower_bound().raw().get_d() <= -1.0);
        ARIADNE_TESTING_PROVE(optional_input.upper_bound().raw().get_d() >= 1.0);
        const auto optional_bounds = optional_final.state_bounding_box()[0u];
        ARIADNE_TESTING_PROVE(optional_bounds.lower_bound().raw().get_d() <= -1.0);
        ARIADNE_TESTING_PROVE(optional_bounds.upper_bound().raw().get_d() >= 3.0);

        // Both an optional reset and progression can be certain for
        // every x and u. Preserve BOTH complete-input alternatives.
        DiscreteTimeHybridAutomaton both_model;
        both_model.new_mode(source_mode, DifferenceAlgebraicInclusion(
                                             List<PrimedRealAssignment>{next(x) = x + a},
                                             List<RealAssignment>{let(a) = x + u},
                                             RealVariablesBox({-1 <= u <= 1})));
        both_model.new_mode(target_mode, DifferenceAlgebraicEquation(
                                             List<PrimedRealAssignment>{next(x) = x}));
        both_model.new_permissive_transition(source_mode, event, target_mode,
                                             {next(x) = x + a + 3}, a >= -2, a <= 3);
        Evolver all_choices(both_model);
        const auto two_branches = all_choices.orbit(source,
                                                    Termination(Integer(0), Integer(1)), Semantics::LOWER);
        ARIADNE_TESTING_REQUIRE(two_branches.final().size() == 2u);
        bool saw_input_progression = false;
        bool saw_input_reset = false;
        for (const auto& branch_final: two_branches.final()) {
            ARIADNE_TESTING_EXPECT_EQUAL(branch_final.number_of_constraints(), 0u);
            const auto branch_input =
                branch_final.continuous_set().parameter_domain()[1u];
            ARIADNE_TESTING_PROVE(branch_input.lower_bound().raw().get_d() <= -1.0);
            ARIADNE_TESTING_PROVE(branch_input.upper_bound().raw().get_d() >= 1.0);
            const auto branch_bounds = branch_final.state_bounding_box()[0u];
            if (branch_final.location() == source_mode) {
                saw_input_progression = true;
                ARIADNE_TESTING_EXPECT_EQUAL(branch_final.previous_events().size(), 0u);
                ARIADNE_TESTING_EXPECT_EQUAL(
                    branch_final.continuous_set().number_of_parameters(), 3u);
                ARIADNE_TESTING_PROVE(branch_bounds.lower_bound().raw().get_d() <= -1.0);
                ARIADNE_TESTING_PROVE(branch_bounds.upper_bound().raw().get_d() >= 3.0);
            } else if (branch_final.location() == target_mode) {
                saw_input_reset = true;
                ARIADNE_TESTING_REQUIRE(branch_final.previous_events().size() == 1u);
                ARIADNE_TESTING_PROVE(branch_final.previous_events()[0u] == event);
                ARIADNE_TESTING_EXPECT_EQUAL(
                    branch_final.continuous_set().number_of_parameters(), 2u);
                ARIADNE_TESTING_PROVE(branch_bounds.lower_bound().raw().get_d() <= 2.0);
                ARIADNE_TESTING_PROVE(branch_bounds.upper_bound().raw().get_d() >= 6.0);
            } else {
                ARIADNE_TESTING_REQUIRE(false);
            }
        }
        ARIADNE_TESTING_PROVE(saw_input_progression && saw_input_reset);

        // With a guard true for ALL x and u, the optional reset is
        // valid even when progression has an uncertain invariant.
        // No state/input value is selected to make the guard pass.
        DiscreteTimeHybridAutomaton optional_reset_model;
        optional_reset_model.new_mode(source_mode, DifferenceAlgebraicInclusion(
                                                       List<PrimedRealAssignment>{next(x) = x + a},
                                                       List<RealAssignment>{let(a) = x + u},
                                                       RealVariablesBox({-1 <= u <= 1})));
        optional_reset_model.new_mode(target_mode, DifferenceAlgebraicEquation(
                                                       List<PrimedRealAssignment>{next(x) = x}));
        optional_reset_model.new_permissive_transition(source_mode, event, target_mode,
                                                       {next(x) = x + a + 3}, a >= -2, a <= 0);
        Evolver optional_reset_evolver(optional_reset_model);
        const auto optional_reset = optional_reset_evolver.orbit(
            source, Termination(Integer(0), Integer(1)), Semantics::LOWER);
        ARIADNE_TESTING_REQUIRE(optional_reset.final().size() == 1u);
        const auto& optional_reset_final = optional_reset.final().front();
        ARIADNE_TESTING_PROVE(optional_reset_final.location() == target_mode);
        ARIADNE_TESTING_REQUIRE(optional_reset_final.previous_events().size() == 1u);
        ARIADNE_TESTING_PROVE(optional_reset_final.previous_events()[0u] == event);
        ARIADNE_TESTING_EXPECT_EQUAL(
            optional_reset_final.continuous_set().number_of_parameters(), 2u);
        ARIADNE_TESTING_EXPECT_EQUAL(optional_reset_final.number_of_constraints(), 0u);
        const auto full_input =
            optional_reset_final.continuous_set().parameter_domain()[1u];
        ARIADNE_TESTING_PROVE(full_input.lower_bound().raw().get_d() <= -1.0);
        ARIADNE_TESTING_PROVE(full_input.upper_bound().raw().get_d() >= 1.0);
        const auto optional_reset_bounds =
            optional_reset_final.state_bounding_box()[0u];
        ARIADNE_TESTING_PROVE(
            optional_reset_bounds.lower_bound().raw().get_d() <= 2.0);
        ARIADNE_TESTING_PROVE(
            optional_reset_bounds.upper_bound().raw().get_d() >= 6.0);
    }

    Void test_initial_partition_certifies_only_admissible_guard_branches() {
        const RealVariable x("x");
        const DiscreteLocation source_mode(1), target_mode(2);
        const DiscreteEvent event("initial_partition_guard");
        DiscreteTimeHybridAutomaton system;
        system.new_mode(source_mode, DifferenceAlgebraicEquation(
                                         List<PrimedRealAssignment>{next(x) = x + 1}));
        system.new_mode(target_mode, DifferenceAlgebraicEquation(
                                         List<PrimedRealAssignment>{next(x) = x}));
        // The guard is strictly separated from three of the four initial
        // quarter-boxes and undecided on [1/2,3/4].
        system.new_urgent_transition(source_mode, event, target_mode,
                                     {next(x) = x + 3}, x >= 5 / 8_q);
        Evolver evolver(system);
        const auto source = initial(source_mode);
        const Termination termination(Integer(0), Integer(1));
        ARIADNE_TESTING_EXPECT_EQUAL(evolver.orbit(source, termination, Semantics::LOWER).final().size(), 0u);

        evolver.configuration().set_initial_subdivision_depth(2u);
        const auto exploration = evolver.explore_lower(source, termination);
        std::size_t uncertified = 0u;
        for (const auto& terminal: exploration.terminals) {
            if (terminal.kind != HybridDiscreteTimeLowerTerminalKind::UNCERTIFIED)
                continue;
            ++uncertified;
            const auto& node = exploration.nodes.at(terminal.node_index);
            ARIADNE_TESTING_EXPECT_EQUAL(node.index, Integer(0));
            ARIADNE_TESTING_PROVE(!node.incoming_branch.has_value());
            const auto box = node.enclosure.state_bounding_box();
            ARIADNE_TESTING_EXPECT_WITHIN(box[0u].lower_bound().raw().get_d(), 0.5, 1e-12);
            ARIADNE_TESTING_EXPECT_WITHIN(box[0u].upper_bound().raw().get_d(), 0.75, 1e-12);
        }
        ARIADNE_TESTING_EXPECT_EQUAL(uncertified, 1u);
        const auto lower = evolver.orbit(source, termination, Semantics::LOWER);
        check_committed_successors(lower);
        ARIADNE_TESTING_REQUIRE(lower.final().size() == 3u);
        std::vector<std::pair<double, double>> progression_bounds;
        std::size_t resets = 0u;
        for (const auto& endpoint: lower.final()) {
            const auto box = endpoint.state_bounding_box();
            if (endpoint.location() == source_mode) {
                ARIADNE_TESTING_PROVE(endpoint.previous_events().empty());
                progression_bounds.emplace_back(box[0u].lower_bound().raw().get_d(),
                                                box[0u].upper_bound().raw().get_d());
            } else {
                ++resets;
                ARIADNE_TESTING_PROVE(endpoint.location() == target_mode);
                ARIADNE_TESTING_REQUIRE(endpoint.previous_events().size() == 1u);
                ARIADNE_TESTING_PROVE(endpoint.previous_events()[0u] == event);
                ARIADNE_TESTING_EXPECT_WITHIN(box[0u].lower_bound().raw().get_d(), 3.75, 1e-12);
                ARIADNE_TESTING_EXPECT_WITHIN(box[0u].upper_bound().raw().get_d(), 4.0, 1e-12);
                // Restarting an already reached post-reset enclosure must
                // not turn it into a fresh independently partitioned source.
                ARIADNE_TESTING_EXPECT_EXCEPTION(
                    evolver.orbit(endpoint, Termination(Integer(1), Integer(2)), Semantics::LOWER));
            }
        }
        ARIADNE_TESTING_EXPECT_EQUAL(resets, 1u);
        ARIADNE_TESTING_REQUIRE(progression_bounds.size() == 2u);
        std::sort(progression_bounds.begin(), progression_bounds.end());
        for (std::size_t i = 0u; i != progression_bounds.size(); ++i) {
            const double left = 1.0 + 0.25 * static_cast<double>(i);
            ARIADNE_TESTING_EXPECT_WITHIN(progression_bounds[i].first, left, 1e-12);
            ARIADNE_TESTING_EXPECT_WITHIN(progression_bounds[i].second, left + 0.25, 1e-12);
        }

        // UPPER must additionally retain both possible outcomes of the
        // undecided quarter, rather than silently dropping it.
        const auto upper = evolver.orbit(source, termination, Semantics::UPPER);
        check_committed_successors(upper);
        ARIADNE_TESTING_REQUIRE(upper.final().size() == 5u);
        std::size_t upper_resets = 0u;
        for (const auto& endpoint: upper.final())
            if (endpoint.location() == target_mode)
                ++upper_resets;
        ARIADNE_TESTING_EXPECT_EQUAL(upper_resets, 2u);
    }

    Void test_initial_partition_uses_no_tick_and_preserves_budget() {
        const RealVariable x("x");
        const DiscreteLocation mode(1);
        DiscreteTimeHybridAutomaton system;
        system.new_mode(mode, DifferenceAlgebraicEquation(List<PrimedRealAssignment>{next(x) = x + 1}));
        Evolver evolver(system);
        const auto source = initial(mode);
        ARIADNE_TESTING_EXPECT_EQUAL(evolver.configuration().initial_subdivision_depth(), 0u);
        evolver.configuration().set_initial_subdivision_depth(2u);
        const std::unique_ptr<Evolver> copy(evolver.clone());
        ARIADNE_TESTING_EXPECT_EQUAL(copy->configuration().initial_subdivision_depth(), 2u);
        for (const auto semantics: {Semantics::UPPER, Semantics::LOWER}) {
            const auto zero = evolver.orbit(source, Termination(Integer(0), Integer(0)), semantics);
            ARIADNE_TESTING_EXPECT_EQUAL(zero.reach().size(), 0u);
            ARIADNE_TESTING_EXPECT_EQUAL(zero.intermediate().size(), 0u);
            ARIADNE_TESTING_REQUIRE(zero.final().size() == 4u);
            check_committed_successors(zero);
            const auto orbit = evolver.orbit(source, Termination(Integer(0), Integer(2)), semantics);
            ARIADNE_TESTING_EXPECT_EQUAL(orbit.reach().size(), 8u);
            ARIADNE_TESTING_EXPECT_EQUAL(orbit.intermediate().size(), 4u);
            ARIADNE_TESTING_REQUIRE(orbit.final().size() == 4u);
            check_committed_successors(orbit);
            for (std::size_t i = 0u; i != 4u; ++i) {
                const auto& endpoint = orbit.final()[i];
                ARIADNE_TESTING_PROVE(endpoint.previous_events().empty());
                ARIADNE_TESTING_EXPECT_WITHIN(endpoint.time_range().lower_bound().raw().get_d(), 2.0, 1e-12);
                const auto bounds = endpoint.state_bounding_box()[0u];
                ARIADNE_TESTING_EXPECT_WITHIN(bounds.lower_bound().raw().get_d(), 2.0 + 0.25 * static_cast<double>(i), 1e-12);
                ARIADNE_TESTING_EXPECT_WITHIN(bounds.upper_bound().raw().get_d(), 2.25 + 0.25 * static_cast<double>(i), 1e-12);
            }
            const auto run = orbit.history().get<HybridDiscreteEvolutionRun>();
            ARIADNE_TESTING_REQUIRE(run != nullptr);
            ARIADNE_TESTING_EXPECT_EQUAL(run->history.size(), 7u);
            ARIADNE_TESTING_EXPECT_EQUAL(run->publication_order.size(), 15u);
        }
        // The indexed UPPER projection retains the same results without
        // presenting partition nodes as reach or intermediate outputs.
        const auto explored = evolver.explore(source, Termination(Integer(0), Integer(2)), Semantics::UPPER);
        ARIADNE_TESTING_EXPECT_EQUAL(explored.nodes.size(), 15u);
        const auto projected = HybridDiscreteTimeUpperScheduler::project_orbit(explored);
        ARIADNE_TESTING_EXPECT_EQUAL(projected.orbit.reach().size(), 8u);
        ARIADNE_TESTING_EXPECT_EQUAL(projected.orbit.intermediate().size(), 4u);
        ARIADNE_TESTING_EXPECT_EQUAL(projected.orbit.final().size(), 4u);
        ARIADNE_TESTING_EXPECT_EQUAL(projected.blocked.size(), 0u);
        // Seven initial checkpoints are required, even for zero horizon.
        evolver.configuration().set_maximum_nodes(6u);
        for (const auto semantics: {Semantics::UPPER, Semantics::LOWER})
            ARIADNE_TESTING_EXPECT_EXCEPTION(evolver.orbit(source, Termination(Integer(0), Integer(0)), semantics));
        evolver.configuration().set_maximum_nodes(7u);
        for (const auto semantics: {Semantics::UPPER, Semantics::LOWER}) {
            ARIADNE_TESTING_EXPECT_EQUAL(evolver.orbit(source, Termination(Integer(0), Integer(0)), semantics).final().size(), 4u);
            ARIADNE_TESTING_EXPECT_EXCEPTION(evolver.orbit(source, Termination(Integer(0), Integer(1)), semantics));
        }
    }

    Void test_lower_event_free_equation_witness() {
        const RealVariable x("x"), a("a");
        const DiscreteLocation mode(1);
        DiscreteTimeHybridAutomaton system;
        system.new_mode(mode, DifferenceAlgebraicEquation(
                                  List<PrimedRealAssignment>{next(x) = x + 1},
                                  List<RealAssignment>{let(a) = 2 * x}));
        Evolver evolver(system);
        const auto source = initial(mode);
        // A nonempty unconstrained ExactBox is a constructive existential
        // certificate, even though Enclosure::is_empty() may be UNKNOWN.
        ARIADNE_TESTING_EXPECT_EQUAL(source.continuous_set().number_of_constraints(), 0u);
        ARIADNE_TESTING_PROVE(
            definitely(!source.continuous_set().parameter_domain().is_empty()));

        // LOWER preserves a feasible initial witness; it is not an
        // INNER inclusion of all states and must never subdivide.
        const auto zero = evolver.orbit(
            source, Termination(Integer(0), Integer(0)), Semantics::LOWER);
        ARIADNE_TESTING_EXPECT_EQUAL(zero.reach().size(), 0u);
        ARIADNE_TESTING_EXPECT_EQUAL(zero.final().size(), 1u);
        ARIADNE_TESTING_EXPECT_EQUAL(zero.initial().auxiliary_space(), RealSpace({a}));
        ARIADNE_TESTING_EXPECT_EQUAL(source.auxiliary_space().dimension(), 0u);

        const auto lower = evolver.orbit(
            source, Termination(Integer(0), Integer(3)), Semantics::LOWER);
        ARIADNE_TESTING_EXPECT_EQUAL(lower.reach().size(), 3u);
        ARIADNE_TESTING_EXPECT_EQUAL(lower.intermediate().size(), 2u);
        ARIADNE_TESTING_EXPECT_EQUAL(lower.final().size(), 1u);
        const auto& final = lower.final().front();
        ARIADNE_TESTING_PROVE(final.location() == mode);
        ARIADNE_TESTING_EXPECT_EQUAL(final.auxiliary_space(), RealSpace({a}));
        ARIADNE_TESTING_EXPECT_EQUAL(final.time_range().lower_bound().raw().get_d(), 3.0);
        const auto bounds = final.state_bounding_box()[0u];
        // Initial x[0] in [0,1] and x[n]=x[0]+n: x[0]=1/2 is
        // a concrete witness with x[3]=3.5.
        ARIADNE_TESTING_PROVE(bounds.lower_bound().raw().get_d() <= 3.5);
        ARIADNE_TESTING_PROVE(bounds.upper_bound().raw().get_d() >= 3.5);
        ARIADNE_TESTING_EXPECT_EQUAL(source.time_range().lower_bound().raw().get_d(), 0.0);
        ARIADNE_TESTING_EXPECT_EQUAL(source.auxiliary_space().dimension(), 0u);

        // Absolute integer clock is part of the contract on resume.
        auto resumed = final;
        const auto resumed_orbit = evolver.orbit(
            resumed, Termination(Integer(3), Integer(4)), Semantics::LOWER);
        ARIADNE_TESTING_EXPECT_EQUAL(resumed_orbit.final().size(), 1u);
        ARIADNE_TESTING_EXPECT_EQUAL(
            resumed_orbit.final().front().time_range().lower_bound().raw().get_d(), 4.0);

        evolver.configuration().set_maximum_nodes(2u);
        ARIADNE_TESTING_EXPECT_THROWS(std::length_error,
                                      evolver.orbit(source, Termination(Integer(0), Integer(3)), Semantics::LOWER));
        const auto short_orbit = evolver.orbit(
            source, Termination(Integer(0), Integer(1)), Semantics::LOWER);
        ARIADNE_TESTING_EXPECT_EQUAL(short_orbit.final().size(), 1u);
    }

    Void test_lower_constrained_point_witness() {
        const RealVariable x("x");
        const DiscreteLocation mode(1);
        DiscreteTimeHybridAutomaton system;
        system.new_mode(mode, DifferenceAlgebraicEquation(
                                  List<PrimedRealAssignment>{next(x) = x + 1}));
        Evolver evolver(system);

        // Not all x in [0,1] satisfy these constraints, but x=1/2
        // does. The validated midpoint certificate must admit LOWER
        // without dropping the original constraints or choosing a
        // different existential semantics from the ordinary evolver.
        auto feasible = initial(mode);
        Enclosure constrained = feasible.continuous_set();
        const auto coordinate = EffectiveScalarMultivariateFunction::coordinate(1u, 0u);
        constrained.new_positive_state_constraint(coordinate - Real(1 / 4_q));
        constrained.new_negative_state_constraint(coordinate - Real(3 / 4_q));
        feasible.replace_continuous_set(constrained);
        ARIADNE_TESTING_EXPECT_EQUAL(feasible.number_of_constraints(), 2u);
        const auto zero = evolver.orbit(
            feasible, Termination(Integer(0), Integer(0)), Semantics::LOWER);
        ARIADNE_TESTING_EXPECT_EQUAL(zero.final().size(), 1u);
        ARIADNE_TESTING_EXPECT_EQUAL(zero.initial().number_of_constraints(), 2u);

        const auto reached = evolver.orbit(
            feasible, Termination(Integer(0), Integer(2)), Semantics::LOWER);
        ARIADNE_TESTING_EXPECT_EQUAL(reached.final().size(), 1u);
        ARIADNE_TESTING_EXPECT_EQUAL(reached.final().front().number_of_constraints(), 2u);
        const auto bounds = reached.final().front().state_bounding_box()[0u];
        // Starting at the certified x[0]=1/2 gives x[2]=2.5.
        ARIADNE_TESTING_PROVE(bounds.lower_bound().raw().get_d() <= 2.5);
        ARIADNE_TESTING_PROVE(bounds.upper_bound().raw().get_d() >= 2.5);
        ARIADNE_TESTING_EXPECT_EQUAL(feasible.number_of_constraints(), 2u);
        ARIADNE_TESTING_EXPECT_EQUAL(
            feasible.time_range().lower_bound().raw().get_d(), 0.0);

        // An impossible constraint is not an admissible LOWER source.
        auto impossible = initial(mode);
        Enclosure contradiction = impossible.continuous_set();
        contradiction.new_positive_state_constraint(coordinate - Real(2));
        impossible.replace_continuous_set(contradiction);
        // Infeasible caller constraints must remain in the model,
        // not cause a mandatory satisfiability check at orbit entry.
        // Once resolved, both the zero- and one-tick enclosures are empty.
        const auto impossible_zero = evolver.orbit(
            impossible, Termination(Integer(0), Integer(0)), Semantics::LOWER);
        ARIADNE_TESTING_REQUIRE(impossible_zero.final().size() == 1u);
        ARIADNE_TESTING_EXPECT_EQUAL(impossible_zero.final().front().number_of_constraints(), 1u);
        ARIADNE_TESTING_PROVE(definitely(impossible_zero.final().front().is_empty()));
        const auto impossible_one = evolver.orbit(
            impossible, Termination(Integer(0), Integer(1)), Semantics::LOWER);
        ARIADNE_TESTING_REQUIRE(impossible_one.final().size() == 1u);
        ARIADNE_TESTING_EXPECT_EQUAL(impossible_one.final().front().number_of_constraints(), 1u);
        ARIADNE_TESTING_PROVE(definitely(impossible_one.final().front().is_empty()));
        ARIADNE_TESTING_EXPECT_EQUAL(impossible.number_of_constraints(), 1u);
    }

    Void test_lower_forced_urgent_jump_and_disabled_progression() {
        const RealVariable x("x");
        const DiscreteLocation source_mode(1), target_mode(2);
        const DiscreteEvent event("forced_urgent");
        DiscreteTimeHybridAutomaton system;
        system.new_mode(source_mode, DifferenceAlgebraicEquation(
                                         List<PrimedRealAssignment>{next(x) = x + 1}));
        system.new_mode(target_mode, DifferenceAlgebraicEquation(
                                         List<PrimedRealAssignment>{next(x) = x + 1}));
        // A strictly positive guard is uniformly true on x[0] in [0,1].
        // This urgent reset is forced, so every initial witness follows it.
        system.new_urgent_transition(source_mode, event, target_mode,
                                     {next(x) = x + 3}, x >= -1);
        Evolver evolver(system);
        const auto source = initial(source_mode);
        const auto lower = evolver.orbit(source,
                                         Termination(Integer(0), Integer(2)), Semantics::LOWER);
        ARIADNE_TESTING_EXPECT_EQUAL(lower.reach().size(), 2u);
        ARIADNE_TESTING_EXPECT_EQUAL(lower.intermediate().size(), 1u);
        ARIADNE_TESTING_EXPECT_EQUAL(lower.final().size(), 1u);
        const auto& jumped = lower.reach().front();
        ARIADNE_TESTING_PROVE(jumped.location() == target_mode);
        ARIADNE_TESTING_EXPECT_EQUAL(jumped.previous_events().size(), 1u);
        ARIADNE_TESTING_PROVE(jumped.previous_events()[0u] == event);
        const auto& final = lower.final().front();
        ARIADNE_TESTING_PROVE(final.location() == target_mode);
        ARIADNE_TESTING_EXPECT_EQUAL(final.previous_events().size(), 1u);
        ARIADNE_TESTING_EXPECT_EQUAL(final.time_range().lower_bound().raw().get_d(), 2.0);
        const auto bounds = final.state_bounding_box()[0u];
        ARIADNE_TESTING_PROVE(bounds.lower_bound().raw().get_d() <= 4.5);
        ARIADNE_TESTING_PROVE(bounds.upper_bound().raw().get_d() >= 4.5);
        ARIADNE_TESTING_PROVE(source.location() == source_mode);
        ARIADNE_TESTING_EXPECT_EQUAL(source.previous_events().size(), 0u);

        // When the same urgent guard is uniformly false, only the
        // original mode's deterministic progression is possible.
        DiscreteTimeHybridAutomaton disabled;
        disabled.new_mode(source_mode, DifferenceAlgebraicEquation(
                                           List<PrimedRealAssignment>{next(x) = x + 1}));
        disabled.new_mode(target_mode, DifferenceAlgebraicEquation(
                                           List<PrimedRealAssignment>{next(x) = x}));
        disabled.new_urgent_transition(source_mode, event, target_mode,
                                       {next(x) = x + 3}, x >= 2);
        Evolver no_jump(disabled);
        const auto progressed = no_jump.orbit(source,
                                              Termination(Integer(0), Integer(1)), Semantics::LOWER);
        ARIADNE_TESTING_EXPECT_EQUAL(progressed.final().size(), 1u);
        const auto& survivor = progressed.final().front();
        ARIADNE_TESTING_PROVE(survivor.location() == source_mode);
        ARIADNE_TESTING_EXPECT_EQUAL(survivor.previous_events().size(), 0u);
        const auto step_bounds = survivor.state_bounding_box()[0u];
        ARIADNE_TESTING_PROVE(step_bounds.lower_bound().raw().get_d() <= 1.5);
        ARIADNE_TESTING_PROVE(step_bounds.upper_bound().raw().get_d() >= 1.5);
    }

    Void test_lower_rejects_unaggregated_guard_splitting() {
        const RealVariable x("x");
        const DiscreteLocation source_mode(1), target_mode(2);
        const DiscreteEvent event("undecided");
        DiscreteTimeHybridAutomaton system;
        system.new_mode(source_mode, DifferenceAlgebraicEquation(
                                         List<PrimedRealAssignment>{next(x) = x + 1}));
        system.new_mode(target_mode, DifferenceAlgebraicEquation(
                                         List<PrimedRealAssignment>{next(x) = x}));
        system.new_urgent_transition(source_mode, event, target_mode,
                                     {next(x) = x + 3}, x >= 1 / 2_q);
        Evolver evolver(system);
        const auto source = initial(source_mode);

        // An ambiguous whole source cannot be replaced by an
        // independently selected child of its outer LOWER enclosure.
        ARIADNE_TESTING_EXPECT_EQUAL((evolver.orbit(source, Termination(Integer(0), Integer(1)),
                                                    Semantics::LOWER))
                                         .final()
                                         .size(),
                                     0u);

        // The caller provides a uniformly guard-positive source,
        // with reachable reset witness x[0]=7/8. No split is made.
        const HybridEnclosure reset_source(HybridExactBox(
                                               source_mode, RealSpace({
                                                                x
        }),
                                               ExactBoxType({{0.75_x, 1.0_x}})),
                                           configuration());
        const auto lower = evolver.orbit(
            reset_source, Termination(Integer(0), Integer(1)), Semantics::LOWER);
        ARIADNE_TESTING_EXPECT_EQUAL(lower.final().size(), 1u);
        ARIADNE_TESTING_PROVE(lower.final().front().location() == target_mode);
        ARIADNE_TESTING_EXPECT_EQUAL(lower.final().front().previous_events().size(), 1u);
        // Verify the forced reset by both event-name and identity checks.
        const auto& reset_final = lower.final().front();
        const auto& recorded_events = reset_final.previous_events();
        ARIADNE_TESTING_REQUIRE(recorded_events.size() == 1u);
        ARIADNE_TESTING_REQUIRE(recorded_events[0u].name() == event.name());
        ARIADNE_TESTING_PROVE(lower.final().front().previous_events()[0u] == event);
        // The complete LOWER reset branch must still own a
        // one-dimensional validated reset map and a nonempty parameter
        // domain. Do not bypass its public bounding_box() operation.
        ARIADNE_TESTING_REQUIRE(reset_final.state_dimension() == 1u);
        ARIADNE_TESTING_REQUIRE(
            reset_final.continuous_set().state_function().result_size() == 1u);
        ARIADNE_TESTING_REQUIRE(
            definitely(!reset_final.continuous_set().reduced_domain().is_empty()));
        const auto reset_box = reset_final.state_bounding_box();
        ARIADNE_TESTING_REQUIRE(reset_box.dimension() == 1u);
        const auto bounds = reset_box[0u];
        ARIADNE_TESTING_PROVE(bounds.lower_bound().raw().get_d() <= 3.875);
        ARIADNE_TESTING_PROVE(bounds.upper_bound().raw().get_d() >= 3.875);
        ARIADNE_TESTING_EXPECT_EQUAL(source.previous_events().size(), 0u);
        ARIADNE_TESTING_EXPECT_EQUAL(source.continuous_set().number_of_parameters(), 1u);
        ARIADNE_TESTING_EXPECT_EQUAL(reset_source.previous_events().size(), 0u);
        ARIADNE_TESTING_EXPECT_EQUAL(reset_source.number_of_constraints(), 0u);
        ARIADNE_TESTING_EXPECT_EQUAL(
            evolver.orbit(source, Termination(Integer(0), Integer(0)),
                          Semantics::LOWER)
                .final()
                .size(),
            1u);

        // The caller-supplied guard-negative source preserves
        // the event-free progression witness
        // x[0]=1/8 -> x[1]=9/8.
        const HybridEnclosure progression_source(HybridExactBox(
                                                     source_mode, RealSpace({
                                                                      x
        }),
                                                     ExactBoxType({{0.0_x, 0.25_x}})),
                                                 configuration());
        const auto progression = evolver.orbit(
            progression_source, Termination(Integer(0), Integer(1)), Semantics::LOWER);
        ARIADNE_TESTING_REQUIRE(progression.final().size() == 1u);
        const auto& progression_final = progression.final().front();
        ARIADNE_TESTING_PROVE(progression_final.location() == source_mode);
        ARIADNE_TESTING_EXPECT_EQUAL(progression_final.previous_events().size(), 0u);
        ARIADNE_TESTING_EXPECT_EQUAL(progression_final.number_of_constraints(), 0u);
        const auto progression_box = progression_final.state_bounding_box();
        ARIADNE_TESTING_REQUIRE(progression_box.dimension() == 1u);
        ARIADNE_TESTING_PROVE(
            progression_box[0u].lower_bound().raw().get_d() <= 1.125);
        ARIADNE_TESTING_PROVE(
            progression_box[0u].upper_bound().raw().get_d() >= 1.125);
        ARIADNE_TESTING_EXPECT_EQUAL(progression_source.number_of_constraints(), 0u);

        // Keep the caller's constraint unchanged; do not add a
        // synthetic subbox restriction to resolve the event.
        auto constrained = reset_source;
        Enclosure restricted = constrained.continuous_set();
        const auto coordinate = EffectiveScalarMultivariateFunction::coordinate(1u, 0u);
        restricted.new_positive_state_constraint(coordinate - Real(3 / 4_q));
        constrained.replace_continuous_set(restricted);
        const auto feasible = evolver.orbit(
            constrained, Termination(Integer(0), Integer(1)), Semantics::LOWER);
        ARIADNE_TESTING_EXPECT_EQUAL(feasible.final().size(), 1u);
        ARIADNE_TESTING_PROVE(feasible.final().front().location() == target_mode);
        // Only the caller's original x>=3/4 constraint survives.
        ARIADNE_TESTING_EXPECT_EQUAL(
            feasible.final().front().number_of_constraints(), 1u);
        ARIADNE_TESTING_EXPECT_EQUAL(constrained.number_of_constraints(), 1u);
        const auto feasible_box = feasible.final().front().state_bounding_box();
        ARIADNE_TESTING_REQUIRE(feasible_box.dimension() == 1u);
        ARIADNE_TESTING_PROVE(feasible_box[0u].lower_bound().raw().get_d() <= 3.875);
        ARIADNE_TESTING_PROVE(feasible_box[0u].upper_bound().raw().get_d() >= 3.875);

        // A guard-boundary singleton cannot be treated as a
        // uniformly decided transition without inventing evidence.
        const HybridEnclosure boundary(HybridExactBox(
                                           source_mode, RealSpace({
                                                            x
        }),
                                           ExactBoxType({{0.5_x, 0.5_x}})),
                                       configuration());
        ARIADNE_TESTING_EXPECT_EQUAL((evolver.orbit(boundary, Termination(Integer(0), Integer(1)),
                                                    Semantics::LOWER))
                                         .final()
                                         .size(),
                                     0u);
    }

    Void test_lower_preserves_unsplit_multidimensional_source() {
        const RealVariable x("x"), y("y");
        const DiscreteLocation source_mode(1), target_mode(2);
        const DiscreteEvent event("guard_on_y");
        DiscreteTimeHybridAutomaton system;
        system.new_mode(source_mode, DifferenceAlgebraicEquation(
                                         List<PrimedRealAssignment>{next(x) = x + 1, next(y) = y}));
        system.new_mode(target_mode, DifferenceAlgebraicEquation(
                                         List<PrimedRealAssignment>{next(x) = x, next(y) = y}));
        system.new_urgent_transition(source_mode, event, target_mode,
                                     {next(x) = x + 3, next(y) = y}, y >= 1 / 2_q);
        Evolver evolver(system);

        // A second coordinate with an undecided guard cannot be
        // isolated as an independent LOWER child.
        const HybridEnclosure ambiguous(HybridExactBox(
                                            source_mode, RealSpace({
                                                             x, y
        }),
                                            ExactBoxType({{0.0_x, 1.0_x}, {0.0_x, 1.0_x}})),
                                        configuration());
        ARIADNE_TESTING_EXPECT_EQUAL((evolver.orbit(ambiguous, Termination(Integer(0), Integer(1)),
                                                    Semantics::LOWER))
                                         .final()
                                         .size(),
                                     0u);
        // Uniformly decided whole sources remain supported.
        const HybridEnclosure reset_source(HybridExactBox(
                                               source_mode, RealSpace({
                                                                x, y
        }),
                                               ExactBoxType({{0.0_x, 1.0_x}, {0.75_x, 1.0_x}})),
                                           configuration());
        const auto reset_orbit = evolver.orbit(
            reset_source, Termination(Integer(0), Integer(1)), Semantics::LOWER);
        ARIADNE_TESTING_REQUIRE(reset_orbit.final().size() == 1u);
        const auto& reset_final = reset_orbit.final().front();
        ARIADNE_TESTING_PROVE(reset_final.location() == target_mode);
        ARIADNE_TESTING_REQUIRE(reset_final.previous_events().size() == 1u);
        ARIADNE_TESTING_PROVE(reset_final.previous_events()[0u] == event);
        ARIADNE_TESTING_EXPECT_EQUAL(reset_final.number_of_constraints(), 0u);
        ARIADNE_TESTING_EXPECT_EQUAL(reset_final.state_dimension(), 2u);
        ARIADNE_TESTING_EXPECT_EQUAL(
            reset_final.time_range().lower_bound().raw().get_d(), 1.0);
        const auto reset_bounds = reset_final.state_bounding_box();
        ARIADNE_TESTING_REQUIRE(reset_bounds.dimension() == 2u);
        ARIADNE_TESTING_PROVE(reset_bounds[0u].lower_bound().raw().get_d() <= 3.5);
        ARIADNE_TESTING_PROVE(reset_bounds[0u].upper_bound().raw().get_d() >= 3.5);
        ARIADNE_TESTING_PROVE(reset_bounds[1u].lower_bound().raw().get_d() <= 0.875);
        ARIADNE_TESTING_PROVE(reset_bounds[1u].upper_bound().raw().get_d() >= 0.875);
        ARIADNE_TESTING_EXPECT_EQUAL(reset_source.number_of_constraints(), 0u);
        ARIADNE_TESTING_EXPECT_EQUAL(reset_source.previous_events().size(), 0u);

        // On the other side, the only certifiable branch is progression:
        // (x,y)=(1/2,1/8) -> (3/2,1/8), with no recorded event.
        const HybridEnclosure progression_source(HybridExactBox(
                                                     source_mode, RealSpace({
                                                                      x, y
        }),
                                                     ExactBoxType({{0.0_x, 1.0_x}, {0.0_x, 0.25_x}})),
                                                 configuration());
        const auto progression_orbit = evolver.orbit(
            progression_source, Termination(Integer(0), Integer(1)), Semantics::LOWER);
        ARIADNE_TESTING_REQUIRE(progression_orbit.final().size() == 1u);
        const auto& progression_final = progression_orbit.final().front();
        ARIADNE_TESTING_PROVE(progression_final.location() == source_mode);
        ARIADNE_TESTING_EXPECT_EQUAL(progression_final.previous_events().size(), 0u);
        ARIADNE_TESTING_EXPECT_EQUAL(progression_final.number_of_constraints(), 0u);
        ARIADNE_TESTING_EXPECT_EQUAL(
            progression_final.time_range().lower_bound().raw().get_d(), 1.0);
        const auto progression_bounds = progression_final.state_bounding_box();
        ARIADNE_TESTING_REQUIRE(progression_bounds.dimension() == 2u);
        ARIADNE_TESTING_PROVE(progression_bounds[0u].lower_bound().raw().get_d() <= 1.5);
        ARIADNE_TESTING_PROVE(progression_bounds[0u].upper_bound().raw().get_d() >= 1.5);
        ARIADNE_TESTING_PROVE(progression_bounds[1u].lower_bound().raw().get_d() <= 0.125);
        ARIADNE_TESTING_PROVE(progression_bounds[1u].upper_bound().raw().get_d() >= 0.125);
        ARIADNE_TESTING_EXPECT_EQUAL(progression_source.number_of_constraints(), 0u);

        // The boundary singleton is feasible but cannot force either
        // branch under strict three-valued predicate certification.
        const HybridEnclosure boundary(HybridExactBox(
                                           source_mode, RealSpace({
                                                            x, y
        }),
                                           ExactBoxType({{0.0_x, 1.0_x}, {0.5_x, 0.5_x}})),
                                       configuration());
        ARIADNE_TESTING_EXPECT_EQUAL((evolver.orbit(boundary, Termination(Integer(0), Integer(1)),
                                                    Semantics::LOWER))
                                         .final()
                                         .size(),
                                     0u);
    }

    Void test_lower_unique_permissive_branch() {
        const RealVariable x("x");
        const DiscreteLocation source_mode(1), target_mode(2);
        const DiscreteEvent event("permissive_choice");
        DiscreteTimeHybridAutomaton system;
        system.new_mode(source_mode, DifferenceAlgebraicEquation(
                                         List<PrimedRealAssignment>{next(x) = x + 1}));
        system.new_mode(target_mode, DifferenceAlgebraicEquation(
                                         List<PrimedRealAssignment>{next(x) = x + 1}));

        // Explicit invariant FALSE means progression is prohibited,
        // while guard TRUE forces the reset despite PERMISSIVE kind.
        system.new_permissive_transition(source_mode, event, target_mode,
                                         {next(x) = x + 3}, x >= -1, x <= -1);
        Evolver jump(system);
        const auto reset = jump.orbit(initial(source_mode),
                                      Termination(Integer(0), Integer(2)), Semantics::LOWER);
        ARIADNE_TESTING_EXPECT_EQUAL(reset.final().size(), 1u);
        ARIADNE_TESTING_EXPECT_EQUAL(reset.reach().size(), 2u);
        const auto& image = reset.reach().front();
        ARIADNE_TESTING_PROVE(image.location() == target_mode);
        ARIADNE_TESTING_EXPECT_EQUAL(image.previous_events().size(), 1u);
        ARIADNE_TESTING_PROVE(image.previous_events()[0u] == event);
        const auto bounds = reset.final().front().state_bounding_box()[0u];
        ARIADNE_TESTING_PROVE(bounds.lower_bound().raw().get_d() <= 4.5);
        ARIADNE_TESTING_PROVE(bounds.upper_bound().raw().get_d() >= 4.5);

        // Guard FALSE with progression invariant TRUE yields only
        // the deterministic state update, with no false event.
        DiscreteTimeHybridAutomaton progress;
        progress.new_mode(source_mode, DifferenceAlgebraicEquation(
                                           List<PrimedRealAssignment>{next(x) = x + 1}));
        progress.new_mode(target_mode, DifferenceAlgebraicEquation(
                                           List<PrimedRealAssignment>{next(x) = x}));
        progress.new_permissive_transition(source_mode, event, target_mode,
                                           {next(x) = x + 3}, x >= 2, x <= 2);
        Evolver no_jump(progress);
        const auto progressed = no_jump.orbit(initial(source_mode),
                                              Termination(Integer(0), Integer(1)), Semantics::LOWER);
        ARIADNE_TESTING_EXPECT_EQUAL(progressed.final().size(), 1u);
        ARIADNE_TESTING_PROVE(progressed.final().front().location() == source_mode);
        ARIADNE_TESTING_EXPECT_EQUAL(progressed.final().front().previous_events().size(), 0u);

        // With a PERMISSIVE reset and a certain progression invariant,
        // ignoring the optional jump is an admissible LOWER continuation.
        // Continuous hybrid LOWER already follows this exact rule.
        DiscreteTimeHybridAutomaton ambiguous;
        ambiguous.new_mode(source_mode, DifferenceAlgebraicEquation(
                                            List<PrimedRealAssignment>{next(x) = x + 1}));
        ambiguous.new_mode(target_mode, DifferenceAlgebraicEquation(
                                            List<PrimedRealAssignment>{next(x) = x}));
        ambiguous.new_permissive_transition(source_mode, event, target_mode,
                                            {next(x) = x + 3}, x >= -1, x <= 2);
        Evolver undecided(ambiguous);
        const auto optional = undecided.orbit(initial(source_mode),
                                              Termination(Integer(0), Integer(1)), Semantics::LOWER);
        ARIADNE_TESTING_REQUIRE(optional.final().size() == 2u);
        ARIADNE_TESTING_EXPECT_EQUAL(optional.reach().size(), 2u);
        bool found_progression = false;
        bool found_reset = false;
        for (const auto& branch_final: optional.final()) {
            ARIADNE_TESTING_EXPECT_EQUAL(branch_final.number_of_constraints(), 0u);
            const auto branch_bounds = branch_final.state_bounding_box()[0u];
            if (branch_final.location() == source_mode) {
                found_progression = true;
                ARIADNE_TESTING_EXPECT_EQUAL(branch_final.previous_events().size(), 0u);
                ARIADNE_TESTING_PROVE(branch_bounds.lower_bound().raw().get_d() <= 1.0);
                ARIADNE_TESTING_PROVE(branch_bounds.upper_bound().raw().get_d() >= 2.0);
            } else if (branch_final.location() == target_mode) {
                found_reset = true;
                ARIADNE_TESTING_REQUIRE(branch_final.previous_events().size() == 1u);
                ARIADNE_TESTING_PROVE(branch_final.previous_events()[0u] == event);
                ARIADNE_TESTING_PROVE(branch_bounds.lower_bound().raw().get_d() <= 3.0);
                ARIADNE_TESTING_PROVE(branch_bounds.upper_bound().raw().get_d() >= 4.0);
            } else {
                ARIADNE_TESTING_REQUIRE(false);
            }
        }
        ARIADNE_TESTING_PROVE(found_progression && found_reset);

        // A separate system keeps both alternatives certain for TWO
        // ticks; the lower frontier must retain all three descendants.
        DiscreteTimeHybridAutomaton persistent;
        persistent.new_mode(source_mode, DifferenceAlgebraicEquation(
                                             List<PrimedRealAssignment>{next(x) = x + 1}));
        persistent.new_mode(target_mode, DifferenceAlgebraicEquation(
                                             List<PrimedRealAssignment>{next(x) = x}));
        persistent.new_permissive_transition(source_mode, event, target_mode,
                                             {next(x) = x + 3}, x >= -1, x <= 5);
        Evolver repeated(persistent);
        const auto two_ticks = repeated.orbit(initial(source_mode),
                                              Termination(Integer(0), Integer(2)), Semantics::LOWER);
        ARIADNE_TESTING_REQUIRE(two_ticks.final().size() == 3u);
        ARIADNE_TESTING_EXPECT_EQUAL(two_ticks.reach().size(), 5u);
        ARIADNE_TESTING_EXPECT_EQUAL(two_ticks.intermediate().size(), 2u);
        SizeType source_finals = 0u;
        SizeType target_finals = 0u;
        for (const auto& final: two_ticks.final()) {
            if (final.location() == source_mode)
                ++source_finals;
            if (final.location() == target_mode)
                ++target_finals;
            ARIADNE_TESTING_EXPECT_EQUAL(
                final.time_range().lower_bound().raw().get_d(), 2.0);
        }
        ARIADNE_TESTING_EXPECT_EQUAL(source_finals, 1u);
        ARIADNE_TESTING_EXPECT_EQUAL(target_finals, 2u);

        Evolver bounded_budget(ambiguous);
        bounded_budget.configuration().set_maximum_nodes(2u);
        ARIADNE_TESTING_EXPECT_THROWS(std::length_error,
                                      bounded_budget.orbit(initial(source_mode),
                                                           Termination(Integer(0), Integer(1)), Semantics::LOWER));

        // A varying optional guard does not prevent certain progression.
        // Even if the reset is only POSSIBLE, skipping it is permitted.
        DiscreteTimeHybridAutomaton varying;
        varying.new_mode(source_mode, DifferenceAlgebraicEquation(
                                          List<PrimedRealAssignment>{next(x) = x + 1}));
        varying.new_mode(target_mode, DifferenceAlgebraicEquation(
                                          List<PrimedRealAssignment>{next(x) = x}));
        varying.new_permissive_transition(source_mode, event, target_mode,
                                          {next(x) = x + 3}, x >= 1 / 2_q, x <= 2);
        Evolver varying_guard(varying);
        const auto optional_unknown = varying_guard.orbit(initial(source_mode),
                                                          Termination(Integer(0), Integer(1)), Semantics::LOWER);
        ARIADNE_TESTING_REQUIRE(optional_unknown.final().size() == 1u);
        ARIADNE_TESTING_PROVE(optional_unknown.final().front().location() == source_mode);
        ARIADNE_TESTING_EXPECT_EQUAL(
            optional_unknown.final().front().previous_events().size(), 0u);
        const auto varying_bounds =
            optional_unknown.final().front().state_bounding_box()[0u];
        ARIADNE_TESTING_PROVE(varying_bounds.lower_bound().raw().get_d() <= 1.0);
        ARIADNE_TESTING_PROVE(varying_bounds.upper_bound().raw().get_d() >= 2.0);

        // A PERMISSIVE guard TRUE on all x in [0,1] permits a
        // reset even when the separate progression invariant is UNKNOWN.
        // The original whole source is reset without selecting a child.
        DiscreteTimeHybridAutomaton certain_reset;
        certain_reset.new_mode(source_mode, DifferenceAlgebraicEquation(
                                                List<PrimedRealAssignment>{next(x) = x + 1}));
        certain_reset.new_mode(target_mode, DifferenceAlgebraicEquation(
                                                List<PrimedRealAssignment>{next(x) = x}));
        certain_reset.new_permissive_transition(source_mode, event, target_mode,
                                                {next(x) = x + 3}, x >= -1, x <= 1 / 2_q);
        Evolver optional_jump(certain_reset);
        const auto taken = optional_jump.orbit(initial(source_mode),
                                               Termination(Integer(0), Integer(1)), Semantics::LOWER);
        ARIADNE_TESTING_REQUIRE(taken.final().size() == 1u);
        const auto& taken_final = taken.final().front();
        ARIADNE_TESTING_PROVE(taken_final.location() == target_mode);
        ARIADNE_TESTING_REQUIRE(taken_final.previous_events().size() == 1u);
        ARIADNE_TESTING_PROVE(taken_final.previous_events()[0u] == event);
        ARIADNE_TESTING_EXPECT_EQUAL(taken_final.number_of_constraints(), 0u);
        const auto taken_bounds = taken_final.state_bounding_box()[0u];
        ARIADNE_TESTING_PROVE(taken_bounds.lower_bound().raw().get_d() <= 3.0);
        ARIADNE_TESTING_PROVE(taken_bounds.upper_bound().raw().get_d() >= 4.0);

        // When both the guard and the progression invariant are
        // unresolved, neither branch is uniformly known to be valid.
        DiscreteTimeHybridAutomaton uncertain_invariant;
        uncertain_invariant.new_mode(source_mode, DifferenceAlgebraicEquation(
                                                      List<PrimedRealAssignment>{next(x) = x + 1}));
        uncertain_invariant.new_mode(target_mode, DifferenceAlgebraicEquation(
                                                      List<PrimedRealAssignment>{next(x) = x}));
        uncertain_invariant.new_permissive_transition(source_mode, event, target_mode,
                                                      {next(x) = x + 3}, x >= 1 / 2_q, x <= 1 / 2_q);
        Evolver blocked(uncertain_invariant);
        ARIADNE_TESTING_EXPECT_EQUAL((blocked.orbit(initial(source_mode),
                                                    Termination(Integer(0), Integer(1)), Semantics::LOWER))
                                         .final()
                                         .size(),
                                     0u);
    }

    Void test_lower_unique_branch_across_competing_events() {
        const RealVariable x("x");
        const DiscreteLocation source_mode(1), target_mode(2);
        const DiscreteEvent disabled("disabled"), forced("forced");
        DiscreteTimeHybridAutomaton system;
        system.new_mode(source_mode, DifferenceAlgebraicEquation(
                                         List<PrimedRealAssignment>{next(x) = x + 1}));
        system.new_mode(target_mode, DifferenceAlgebraicEquation(
                                         List<PrimedRealAssignment>{next(x) = x}));
        system.new_urgent_transition(source_mode, disabled, target_mode,
                                     {next(x) = x + 100}, x >= 2);
        system.new_urgent_transition(source_mode, forced, target_mode,
                                     {next(x) = x + 3}, x >= -1);
        Evolver evolver(system);
        const auto lower = evolver.orbit(initial(source_mode),
                                         Termination(Integer(0), Integer(1)), Semantics::LOWER);
        ARIADNE_TESTING_EXPECT_EQUAL(lower.final().size(), 1u);
        ARIADNE_TESTING_PROVE(lower.final().front().location() == target_mode);
        ARIADNE_TESTING_EXPECT_EQUAL(lower.final().front().previous_events().size(), 1u);
        ARIADNE_TESTING_PROVE(lower.final().front().previous_events()[0u] == forced);

        // Both uniformly true URGENT guards are distinct admissible
        // resets. Aggregate BOTH; URGENT suppresses progression.
        DiscreteTimeHybridAutomaton competing;
        competing.new_mode(source_mode, DifferenceAlgebraicEquation(
                                            List<PrimedRealAssignment>{next(x) = x + 1}));
        competing.new_mode(target_mode, DifferenceAlgebraicEquation(
                                            List<PrimedRealAssignment>{next(x) = x}));
        competing.new_urgent_transition(source_mode, disabled, target_mode,
                                        {next(x) = x + 100}, x >= -1);
        competing.new_urgent_transition(source_mode, forced, target_mode,
                                        {next(x) = x + 3}, x >= -1);
        Evolver multiple_resets(competing);
        const auto both = multiple_resets.orbit(initial(source_mode),
                                                Termination(Integer(0), Integer(1)), Semantics::LOWER);
        ARIADNE_TESTING_REQUIRE(both.final().size() == 2u);
        ARIADNE_TESTING_EXPECT_EQUAL(both.reach().size(), 2u);
        bool saw_first = false;
        bool saw_second = false;
        for (const auto& branch_final: both.final()) {
            ARIADNE_TESTING_PROVE(branch_final.location() == target_mode);
            ARIADNE_TESTING_REQUIRE(branch_final.previous_events().size() == 1u);
            const auto& recorded = branch_final.previous_events()[0u];
            const auto event_bounds = branch_final.state_bounding_box()[0u];
            if (recorded == disabled) {
                saw_first = true;
                ARIADNE_TESTING_PROVE(event_bounds.lower_bound().raw().get_d() <= 100.5);
                ARIADNE_TESTING_PROVE(event_bounds.upper_bound().raw().get_d() >= 100.5);
            } else if (recorded == forced) {
                saw_second = true;
                ARIADNE_TESTING_PROVE(event_bounds.lower_bound().raw().get_d() <= 3.5);
                ARIADNE_TESTING_PROVE(event_bounds.upper_bound().raw().get_d() >= 3.5);
            } else {
                ARIADNE_TESTING_REQUIRE(false);
            }
        }
        ARIADNE_TESTING_PROVE(saw_first && saw_second);
    }

    Void test_lower_carried_parameter_witness() {
        const RealVariable x("x");
        const DiscreteLocation source_mode(1), target_mode(2);
        const DiscreteEvent event("carried_witness");

        // The guard is unresolved on x in [0,1]. Preserve the old
        // candidate's original domain and reset checks in UPPER, and
        // explicitly supply x=1/2 as a genuine LOWER initial state.
        DiscreteTimeHybridAutomaton reset_system;
        reset_system.new_mode(source_mode, DifferenceAlgebraicEquation(
                                               List<PrimedRealAssignment>{next(x) = x + 1}));
        reset_system.new_mode(target_mode, DifferenceAlgebraicEquation(
                                               List<PrimedRealAssignment>{next(x) = x + 1}));
        reset_system.new_urgent_transition(source_mode, event, target_mode,
                                           {next(x) = x + 3}, x >= 1 / 4_q);
        Evolver reset_evolver(reset_system);
        const auto source = initial(source_mode);
        const auto point = point_source(source_mode, ExactBoxType({
                                                         {0.5_x, 0.5_x}
        }));
        expect_uncertified_root(reset_evolver, source, Termination(Integer(0), Integer(2)));
        const auto reset_prefix = reset_evolver.orbit(
            source, Termination(Integer(0), Integer(1)), Semantics::UPPER);
        const auto reset = reset_evolver.orbit(
            final_at(reset_prefix, target_mode), Termination(Integer(1), Integer(2)), Semantics::UPPER);
        ARIADNE_TESTING_REQUIRE(reset.final().size() == 1u);
        const auto& reset_final = reset.final().front();
        const auto lower_reset = reset_evolver.orbit(
            point, Termination(Integer(0), Integer(2)), Semantics::LOWER);
        ARIADNE_TESTING_REQUIRE(lower_reset.final().size() == 1u);
        ARIADNE_TESTING_PROVE(lower_reset.final().front().location() == target_mode);
        ARIADNE_TESTING_EXPECT_EQUAL(lower_reset.final().front().number_of_constraints(), 0u);
        ARIADNE_TESTING_REQUIRE(lower_reset.final().front().previous_events().size() == 1u);
        ARIADNE_TESTING_PROVE(lower_reset.final().front().previous_events()[0u] == event);
        const auto lower_reset_bounds = lower_reset.final().front().state_bounding_box()[0u];
        ARIADNE_TESTING_PROVE(lower_reset_bounds.lower_bound().raw().get_d() <= 4.5);
        ARIADNE_TESTING_PROVE(lower_reset_bounds.upper_bound().raw().get_d() >= 4.5);
        ARIADNE_TESTING_PROVE(reset_final.location() == target_mode);
        ARIADNE_TESTING_REQUIRE(reset_final.previous_events().size() == 1u);
        ARIADNE_TESTING_PROVE(reset_final.previous_events()[0u] == event);
        ARIADNE_TESTING_EXPECT_EQUAL(reset_final.number_of_constraints(), 1u);
        ARIADNE_TESTING_EXPECT_EQUAL(
            reset_final.continuous_set().number_of_parameters(), 1u);
        const auto reset_domain = reset_final.continuous_set().parameter_domain();
        ARIADNE_TESTING_PROVE(reset_domain[0u].lower_bound() <= 0.0_x);
        ARIADNE_TESTING_PROVE(reset_domain[0u].upper_bound() >= 1.0_x);
        const auto reset_bounds = reset_final.state_bounding_box()[0u];
        ARIADNE_TESTING_PROVE(reset_bounds.lower_bound().raw().get_d() <= 4.5);
        ARIADNE_TESTING_PROVE(reset_bounds.upper_bound().raw().get_d() >= 4.5);

        // The same explicitly supplied point can certify strict progression.
        DiscreteTimeHybridAutomaton progression_system;
        progression_system.new_mode(source_mode, DifferenceAlgebraicEquation(
                                                     List<PrimedRealAssignment>{next(x) = x + 1}));
        progression_system.new_mode(target_mode, DifferenceAlgebraicEquation(
                                                     List<PrimedRealAssignment>{next(x) = x}));
        progression_system.new_urgent_transition(source_mode, event, target_mode,
                                                 {next(x) = x + 3}, x >= 3 / 4_q);
        Evolver progression_evolver(progression_system);
        expect_uncertified_root(progression_evolver, source, Termination(Integer(0), Integer(1)));
        const auto progression = progression_evolver.orbit(
            source, Termination(Integer(0), Integer(1)), Semantics::UPPER);
        const auto progression_final = final_at(progression, source_mode);
        const auto lower_progression = progression_evolver.orbit(
            point, Termination(Integer(0), Integer(1)), Semantics::LOWER);
        ARIADNE_TESTING_REQUIRE(lower_progression.final().size() == 1u);
        ARIADNE_TESTING_PROVE(lower_progression.final().front().location() == source_mode);
        ARIADNE_TESTING_EXPECT_EQUAL(lower_progression.final().front().previous_events().size(), 0u);
        const auto lower_progression_bounds = lower_progression.final().front().state_bounding_box()[0u];
        ARIADNE_TESTING_PROVE(lower_progression_bounds.lower_bound().raw().get_d() <= 1.5);
        ARIADNE_TESTING_PROVE(lower_progression_bounds.upper_bound().raw().get_d() >= 1.5);
        ARIADNE_TESTING_PROVE(progression_final.location() == source_mode);
        ARIADNE_TESTING_EXPECT_EQUAL(progression_final.previous_events().size(), 0u);
        ARIADNE_TESTING_EXPECT_EQUAL(progression_final.number_of_constraints(), 1u);
        const auto progression_bounds = progression_final.state_bounding_box()[0u];
        ARIADNE_TESTING_PROVE(progression_bounds.lower_bound().raw().get_d() <= 1.5);
        ARIADNE_TESTING_PROVE(progression_bounds.upper_bound().raw().get_d() >= 1.5);

        // A PERMISSIVE transition and its invariant may both hold at the
        // same reachable point. Both alternatives are valid LOWER branches.
        DiscreteTimeHybridAutomaton permissive_system;
        permissive_system.new_mode(source_mode, DifferenceAlgebraicEquation(
                                                    List<PrimedRealAssignment>{next(x) = x + 1}));
        permissive_system.new_mode(target_mode, DifferenceAlgebraicEquation(
                                                    List<PrimedRealAssignment>{next(x) = x}));
        permissive_system.new_permissive_transition(
            source_mode, event, target_mode, {next(x) = x + 3},
            x >= 1 / 4_q, x <= 3 / 4_q);
        Evolver permissive_evolver(permissive_system);
        expect_uncertified_root(permissive_evolver, source, Termination(Integer(0), Integer(1)));
        const auto lower_alternatives = permissive_evolver.orbit(
            point, Termination(Integer(0), Integer(1)), Semantics::LOWER);
        ARIADNE_TESTING_REQUIRE(lower_alternatives.final().size() == 2u);
        ARIADNE_TESTING_PROVE(final_at(lower_alternatives, source_mode).previous_events().empty());
        ARIADNE_TESTING_REQUIRE(final_at(lower_alternatives, target_mode).previous_events().size() == 1u);
        const auto alternatives = permissive_evolver.orbit(
            source, Termination(Integer(0), Integer(1)), Semantics::UPPER);
        ARIADNE_TESTING_EXPECT_EQUAL(alternatives.final().size(), 2u);
        for (const auto& alternative: alternatives.final()) {
            ARIADNE_TESTING_EXPECT_EQUAL(alternative.number_of_constraints(), 1u);
            ARIADNE_TESTING_EXPECT_EQUAL(
                alternative.continuous_set().number_of_parameters(), 1u);
        }

        // Even an equation source may carry independent INPUT history.
        // Keep its complete domain in UPPER; LOWER requires whole-source
        // evidence, not a selected input or physical midpoint.
        HybridEnclosure input_history = initial(source_mode);
        Enclosure input_set = input_history.continuous_set();
        input_set.adjoin_parameters(ExactBoxType({
                                        {-1.0_x, 1.0_x}
        }),
                                    EnclosureVariableKind::INPUT);
        input_history.replace_continuous_set(input_set);
        expect_uncertified_root(reset_evolver, input_history, Termination(Integer(0), Integer(1)));
        const auto input_orbit = reset_evolver.orbit(
            input_history, Termination(Integer(0), Integer(1)), Semantics::UPPER);
        const auto input_final = final_at(input_orbit, target_mode);
        HybridEnclosure point_with_input = point;
        Enclosure point_set = point.continuous_set();
        point_set.adjoin_parameters(ExactBoxType({
                                        {-1.0_x, 1.0_x}
        }),
                                    EnclosureVariableKind::INPUT);
        point_with_input.replace_continuous_set(point_set);
        const auto lower_input = reset_evolver.orbit(
            point_with_input, Termination(Integer(0), Integer(1)), Semantics::LOWER);
        ARIADNE_TESTING_REQUIRE(lower_input.final().size() == 1u);
        const auto& lower_input_final = lower_input.final().front();
        ARIADNE_TESTING_PROVE(lower_input_final.location() == target_mode);
        ARIADNE_TESTING_EXPECT_EQUAL(lower_input_final.continuous_set().number_of_parameters(), 2u);
        const auto lower_input_domain = lower_input_final.continuous_set().parameter_domain()[1u];
        ARIADNE_TESTING_PROVE(lower_input_domain.lower_bound().raw().get_d() <= -1.0);
        ARIADNE_TESTING_PROVE(lower_input_domain.upper_bound().raw().get_d() >= 1.0);
        ARIADNE_TESTING_PROVE(input_final.location() == target_mode);
        ARIADNE_TESTING_REQUIRE(input_final.previous_events().size() == 1u);
        ARIADNE_TESTING_PROVE(input_final.previous_events()[0u] == event);
        ARIADNE_TESTING_EXPECT_EQUAL(input_final.number_of_constraints(), 1u);
        ARIADNE_TESTING_EXPECT_EQUAL(input_final.continuous_set().number_of_parameters(), 2u);
        ARIADNE_TESTING_PROVE(
            input_final.continuous_set().variable_kinds()[1u] == EnclosureVariableKind::INPUT);
        const auto preserved_input = input_final.continuous_set().parameter_domain()[1u];
        ARIADNE_TESTING_PROVE(preserved_input.lower_bound().raw().get_d() <= -1.0);
        ARIADNE_TESTING_PROVE(preserved_input.upper_bound().raw().get_d() >= 1.0);
        const auto input_bounds = input_final.state_bounding_box()[0u];
        ARIADNE_TESTING_PROVE(input_bounds.lower_bound().raw().get_d() <= 3.5);
        ARIADNE_TESTING_PROVE(input_bounds.upper_bound().raw().get_d() >= 3.5);
        ARIADNE_TESTING_EXPECT_EQUAL(input_history.number_of_constraints(), 0u);

        // An ERROR coordinate is likewise an outer-enclosure coordinate,
        // not a certified physical witness that may be fixed to its midpoint.
        HybridEnclosure error_history = initial(source_mode);
        Enclosure error_set = error_history.continuous_set();
        error_set.adjoin_parameters(ExactBoxType({
                                        {-1.0_x, 1.0_x}
        }),
                                    EnclosureVariableKind::ERROR);
        error_history.replace_continuous_set(error_set);
        ARIADNE_TESTING_EXPECT_EQUAL((reset_evolver.orbit(error_history,
                                                          Termination(Integer(0), Integer(1)), Semantics::LOWER))
                                         .final()
                                         .size(),
                                     0u);
    }

    Void test_lower_resume_preserves_physical_witness() {
        const RealVariable x("x");
        const DiscreteLocation mode(1), urgent_target(2), optional_target(3);
        const DiscreteEvent urgent("urgent"), optional("optional");
        DiscreteTimeHybridAutomaton system;
        system.new_mode(mode, DifferenceAlgebraicEquation(
                                  List<PrimedRealAssignment>{next(x) = x}));
        system.new_mode(urgent_target, DifferenceAlgebraicEquation(
                                           List<PrimedRealAssignment>{next(x) = x}));
        system.new_mode(optional_target, DifferenceAlgebraicEquation(
                                             List<PrimedRealAssignment>{next(x) = x}));
        const auto g = (x - 1) * (x - 1) * (x - 4) * (x - 4) * (x - 1 / 2_q);
        system.new_urgent_transition(mode, urgent, urgent_target,
                                     {next(x) = x}, g >= 0);
        system.new_permissive_transition(mode, optional, optional_target,
                                         {next(x) = x}, x >= 3 / 4_q, x >= -2);
        Evolver evolver(system);
        // The actual legal progression histories satisfy -2<=x<1/2.
        // The closed UPPER restriction also retains x=1 and x=4, at
        // which the urgent guard is zero and progression is illegal.
        // [-2,4] has original midpoint 1: even the stable-domain fiber
        // can select this spurious history from a caller-supplied chart.
        // [-4,4] retains the previous contraction regression.
        for (const auto& box: {
                 ExactBoxType({{-4.0_x, 4.0_x}}
                 ),
                 ExactBoxType({{-2.0_x, 4.0_x}}
                 )
        }) {
            const auto source = point_source(mode, box);
            expect_uncertified_root(evolver, source, Termination(Integer(0), Integer(2)));
            const auto prefix = evolver.orbit(
                source, Termination(Integer(0), Integer(1)), Semantics::UPPER);
            HybridEnclosure resumed = final_at(prefix, mode);
            ARIADNE_TESTING_EXPECT_EQUAL(resumed.number_of_constraints(), 2u);
            resumed.reduce();
            ARIADNE_TESTING_EXPECT_EQUAL(resumed.parameter_domain(), source.parameter_domain());
            const auto reduced = resumed.continuous_set().reduced_domain();
            ARIADNE_TESTING_PROVE(reduced[0u].lower_bound() >= -2.125_x);
            ARIADNE_TESTING_PROVE(reduced[0u].upper_bound() >= 4.0_x);

            // There are real progression histories in this enclosure,
            // but no legal late reset with x>=3/4. The closed UPPER
            // candidate cannot certify a LOWER branch or horizon.
            expect_uncertified_root(evolver, resumed, Termination(Integer(1), Integer(2)));
            const auto upper = evolver.orbit(
                resumed, Termination(Integer(1), Integer(2)), Semantics::UPPER);
            const auto possible = final_at(upper, optional_target);
            ARIADNE_TESTING_REQUIRE(possible.previous_events().size() == 1u);
            ARIADNE_TESTING_PROVE(possible.previous_events()[0u] == optional);
        }

        // Preserve the genuine x=0 legal progression, supplied as a
        // whole initial state, in uninterrupted and resumed LOWER.
        const auto point = point_source(mode, ExactBoxType({
                                                  {0.0_x, 0.0_x}
        }));
        const auto prefix = evolver.orbit(
            point, Termination(Integer(0), Integer(1)), Semantics::LOWER);
        ARIADNE_TESTING_REQUIRE(prefix.final().size() == 1u);
        auto resumed = prefix.final().front();
        resumed.reduce();
        const auto uninterrupted = evolver.orbit(
            point, Termination(Integer(0), Integer(2)), Semantics::LOWER);
        const auto continued = evolver.orbit(
            resumed, Termination(Integer(1), Integer(2)), Semantics::LOWER);
        for (const auto& result: {uninterrupted, continued}) {
            ARIADNE_TESTING_REQUIRE(result.final().size() == 1u);
            const auto& final = result.final().front();
            ARIADNE_TESTING_PROVE(final.location() == mode);
            ARIADNE_TESTING_PROVE(final.previous_events().empty());
            ARIADNE_TESTING_EXPECT_EQUAL(final.parameter_domain(), point.parameter_domain());
            const auto bounds = final.state_bounding_box()[0u];
            ARIADNE_TESTING_PROVE(bounds.lower_bound().raw().get_d() <= 0.0);
            ARIADNE_TESTING_PROVE(bounds.upper_bound().raw().get_d() >= 0.0);
        }
    }

    Void test_lower_inclusion_full_input_fiber_certificate() {
        const RealVariable x("x"), u("u"), v("v"), a("a"), b("b");
        const DiscreteLocation source_mode(1), target_mode(2);
        const DiscreteEvent event("input_fiber");
        DiscreteTimeHybridAutomaton system;
        system.new_mode(source_mode, DifferenceAlgebraicInclusion(
                                         List<PrimedRealAssignment>{next(x) = x + a},
                                         List<RealAssignment>{let(a) = x + u},
                                         RealVariablesBox({-1 <= u <= 1})));
        system.new_mode(target_mode, DifferenceAlgebraicInclusion(
                                         List<PrimedRealAssignment>{next(x) = x + b},
                                         List<RealAssignment>{let(b) = x + v},
                                         RealVariablesBox({-1 <= v <= 1})));
        // Uncertain on all x in [0,1] and u in [-1,1], but strictly true
        // for x[0]=1/2 and EVERY u[0], including both endpoints.
        system.new_urgent_transition(source_mode, event, target_mode,
                                     {next(x) = a + 3}, a >= -3 / 4_q);
        Evolver evolver(system);
        const auto source = initial(source_mode);
        expect_uncertified_root(evolver, source, Termination(Integer(0), Integer(2)));
        const auto orbit = evolver.orbit(
            source, Termination(Integer(0), Integer(2)), Semantics::UPPER);
        const auto final = final_at(orbit, target_mode);
        const auto lower = evolver.orbit(
            point_source(source_mode, ExactBoxType({
                                          {0.5_x, 0.5_x}
        })),
            Termination(Integer(0), Integer(2)), Semantics::LOWER);
        ARIADNE_TESTING_REQUIRE(lower.final().size() == 1u);
        ARIADNE_TESTING_EXPECT_EQUAL(lower.reach().size(), 2u);
        const auto& lower_final = lower.final().front();
        ARIADNE_TESTING_PROVE(lower_final.location() == target_mode);
        ARIADNE_TESTING_REQUIRE(lower_final.previous_events().size() == 1u);
        ARIADNE_TESTING_PROVE(lower_final.previous_events()[0u] == event);
        ARIADNE_TESTING_EXPECT_EQUAL(lower_final.number_of_constraints(), 0u);
        ARIADNE_TESTING_REQUIRE(lower_final.continuous_set().number_of_parameters() == 4u);
        for (SizeType i = 1u; i != 4u; ++i) {
            ARIADNE_TESTING_PROVE(lower_final.continuous_set().variable_kinds()[i] == EnclosureVariableKind::INPUT);
            const auto input = lower_final.continuous_set().parameter_domain()[i];
            ARIADNE_TESTING_PROVE(input.lower_bound().raw().get_d() <= -1.0);
            ARIADNE_TESTING_PROVE(input.upper_bound().raw().get_d() >= 1.0);
        }
        const auto lower_bounds = lower_final.state_bounding_box()[0u];
        ARIADNE_TESTING_PROVE(lower_bounds.lower_bound().raw().get_d() <= 4.0);
        ARIADNE_TESTING_PROVE(lower_bounds.upper_bound().raw().get_d() >= 10.0);
        ARIADNE_TESTING_PROVE(final.location() == target_mode);
        ARIADNE_TESTING_REQUIRE(final.previous_events().size() == 1u);
        ARIADNE_TESTING_PROVE(final.previous_events()[0u] == event);
        ARIADNE_TESTING_EXPECT_EQUAL(final.number_of_constraints(), 1u);
        ARIADNE_TESTING_EXPECT_EQUAL(final.continuous_set().number_of_parameters(), 4u);
        ARIADNE_TESTING_PROVE(final.auxiliary_space() == RealSpace({b}));
        const auto& kinds = final.continuous_set().variable_kinds();
        const auto domain = final.continuous_set().parameter_domain();
        for (SizeType i = 1u; i != 4u; ++i) {
            ARIADNE_TESTING_PROVE(kinds[i] == EnclosureVariableKind::INPUT);
            ARIADNE_TESTING_PROVE(domain[i].lower_bound().raw().get_d() <= -1.0);
            ARIADNE_TESTING_PROVE(domain[i].upper_bound().raw().get_d() >= 1.0);
        }
        // At the *same* reachable initial state x[0]=1/2, the complete
        // independent input extremes (u[0],v[1])=(-1,-1),(1,1) give
        // x[2]=4 and x[2]=10. The arrival input v[2] is independent.
        const auto bounds = final.state_bounding_box()[0u];
        ARIADNE_TESTING_PROVE(bounds.lower_bound().raw().get_d() <= 4.0);
        ARIADNE_TESTING_PROVE(bounds.upper_bound().raw().get_d() >= 10.0);
        ARIADNE_TESTING_PROVE(
            final.time_range().lower_bound().raw().get_d() >= 2.0);

        // A candidate physical midpoint cannot decide an input-dependent
        // urgent guard when some admissible input makes it false.
        DiscreteTimeHybridAutomaton uncertain;
        uncertain.new_mode(source_mode, DifferenceAlgebraicInclusion(
                                            List<PrimedRealAssignment>{next(x) = x + a},
                                            List<RealAssignment>{let(a) = x + u},
                                            RealVariablesBox({-1 <= u <= 1})));
        uncertain.new_mode(target_mode, DifferenceAlgebraicEquation(
                                            List<PrimedRealAssignment>{next(x) = x}));
        uncertain.new_urgent_transition(source_mode, event, target_mode,
                                        {next(x) = x + 3}, a >= 0);
        Evolver blocked(uncertain);
        ARIADNE_TESTING_EXPECT_EQUAL((blocked.orbit(initial(source_mode),
                                                    Termination(Integer(0), Integer(1)), Semantics::LOWER))
                                         .final()
                                         .size(),
                                     0u);
    }

    Void test_lower_inclusion_carried_input_history() {
        const RealVariable x("x"), u("u");
        const DiscreteLocation source_mode(1), target_mode(2);
        const DiscreteEvent event("historical_input");
        DiscreteTimeHybridAutomaton system;
        system.new_mode(source_mode, DifferenceAlgebraicInclusion(
                                         List<PrimedRealAssignment>{next(x) = x + u + 2},
                                         RealVariablesBox({-1 <= u <= 1})));
        system.new_mode(target_mode, DifferenceAlgebraicEquation(
                                         List<PrimedRealAssignment>{next(x) = x}));
        // At tick 0 this guard is uniformly false for x[0] in [-2,-1].
        // After the original update, x[1] spans [-1,2], so its truth is
        // unknown globally. For the initial physical x[0]=-3/2,
        // x[1]=1/2+u[0]>=-1/2 for EVERY historical u[0].
        system.new_urgent_transition(source_mode, event, target_mode,
                                     {next(x) = x + 3}, x >= -3 / 4_q);
        Evolver evolver(system);
        const HybridEnclosure source(HybridExactBox(
                                         source_mode, RealSpace({
                                                          x
        }),
                                         ExactBoxType({{-2.0_x, -1.0_x}})),
                                     configuration());
        const auto lower_tree = evolver.explore_lower(source, Termination(Integer(0), Integer(2)));
        ARIADNE_TESTING_REQUIRE(lower_tree.nodes.size() == 2u);
        ARIADNE_TESTING_REQUIRE(lower_tree.terminals.size() == 1u);
        ARIADNE_TESTING_PROVE(lower_tree.terminals.front().kind == HybridDiscreteTimeLowerTerminalKind::UNCERTIFIED);
        ARIADNE_TESTING_EXPECT_EQUAL(lower_tree.terminals.front().node_index, 1u);
        ARIADNE_TESTING_EXPECT_EQUAL(lower_tree.nodes[1u].index, Integer(1));
        ARIADNE_TESTING_REQUIRE(lower_tree.genealogy != nullptr);
        const auto& run = *lower_tree.genealogy;
        const auto root = run.history.root().value();
        const auto& entries = run.history.object(root).entries;
        ARIADNE_TESTING_REQUIRE(entries.size() == 2u);
        ARIADNE_TESTING_REQUIRE(entries[1u].result.has_value());
        ARIADNE_TESTING_PROVE(entries[1u].result->kind == HybridDiscreteEvolutionStepKind::UNCERTIFIED);
        ARIADNE_TESTING_EXPECT_EQUAL(entries[1u].work.enclosure.continuous_set().number_of_parameters(), 2u);
        ARIADNE_TESTING_PROVE(entries[1u].work.enclosure.continuous_set().variable_kinds()[1u] == EnclosureVariableKind::INPUT);
        ARIADNE_TESTING_EXPECT_EQUAL(run.project_orbit().reach().size(), 1u);
        ARIADNE_TESTING_EXPECT_EQUAL(run.project_orbit().final().size(), 0u);
        const auto lower_prefix = evolver.orbit(source, Termination(Integer(0), Integer(2)), Semantics::LOWER);
        ARIADNE_TESTING_EXPECT_EQUAL(lower_prefix.reach().size(), 1u);
        ARIADNE_TESTING_EXPECT_EQUAL(lower_prefix.final().size(), 0u);
        const auto orbit = evolver.orbit(
            source, Termination(Integer(0), Integer(2)), Semantics::UPPER);
        const auto final = final_at(orbit, target_mode);
        const auto lower = evolver.orbit(
            point_source(source_mode, ExactBoxType({
                                          {-1.5_x, -1.5_x}
        })),
            Termination(Integer(0), Integer(2)), Semantics::LOWER);
        ARIADNE_TESTING_REQUIRE(lower.final().size() == 1u);
        const auto& lower_final = lower.final().front();
        ARIADNE_TESTING_PROVE(lower_final.location() == target_mode);
        ARIADNE_TESTING_REQUIRE(lower_final.previous_events().size() == 1u);
        ARIADNE_TESTING_PROVE(lower_final.previous_events()[0u] == event);
        ARIADNE_TESTING_EXPECT_EQUAL(lower_final.number_of_constraints(), 0u);
        ARIADNE_TESTING_REQUIRE(lower_final.continuous_set().number_of_parameters() == 2u);
        const auto lower_history = lower_final.continuous_set().parameter_domain()[1u];
        ARIADNE_TESTING_PROVE(lower_history.lower_bound().raw().get_d() <= -1.0);
        ARIADNE_TESTING_PROVE(lower_history.upper_bound().raw().get_d() >= 1.0);
        const auto lower_bounds = lower_final.state_bounding_box()[0u];
        ARIADNE_TESTING_PROVE(lower_bounds.lower_bound().raw().get_d() <= 2.5);
        ARIADNE_TESTING_PROVE(lower_bounds.upper_bound().raw().get_d() >= 4.5);
        ARIADNE_TESTING_PROVE(final.location() == target_mode);
        ARIADNE_TESTING_REQUIRE(final.previous_events().size() == 1u);
        ARIADNE_TESTING_PROVE(final.previous_events()[0u] == event);
        ARIADNE_TESTING_EXPECT_EQUAL(final.number_of_constraints(), 2u);
        ARIADNE_TESTING_EXPECT_EQUAL(final.continuous_set().number_of_parameters(), 2u);
        ARIADNE_TESTING_PROVE(
            final.continuous_set().variable_kinds()[1u] == EnclosureVariableKind::INPUT);
        const auto history = final.continuous_set().parameter_domain()[1u];
        ARIADNE_TESTING_PROVE(history.lower_bound().raw().get_d() <= -1.0);
        ARIADNE_TESTING_PROVE(history.upper_bound().raw().get_d() >= 1.0);
        const auto bounds = final.state_bounding_box()[0u];
        ARIADNE_TESTING_PROVE(bounds.lower_bound().raw().get_d() <= 2.5);
        ARIADNE_TESTING_PROVE(bounds.upper_bound().raw().get_d() >= 4.5);
        ARIADNE_TESTING_PROVE(
            final.time_range().lower_bound().raw().get_d() >= 2.0);
        ARIADNE_TESTING_EXPECT_EQUAL(source.number_of_constraints(), 0u);
    }

    Void test_lower_excludes_unproved_branches() {
        const RealVariable x("x"), u("u");
        const DiscreteLocation mode(1), target(2);
        const DiscreteEvent event("conditional_jump");
        DiscreteTimeHybridAutomaton with_event;
        with_event.new_mode(mode, DifferenceAlgebraicEquation(
                                      List<PrimedRealAssignment>{next(x) = x + 1}));
        with_event.new_mode(target, DifferenceAlgebraicEquation(
                                        List<PrimedRealAssignment>{next(x) = x}));
        with_event.new_permissive_transition(mode, event, target,
                                             {next(x) = x + 1}, x >= 0, x <= 2);
        Evolver guarded(with_event);
        // Zero horizon requires an initial witness but no event decision.
        ARIADNE_TESTING_EXPECT_EQUAL(
            guarded.orbit(initial(mode), Termination(Integer(0), Integer(0)),
                          Semantics::LOWER)
                .final()
                .size(),
            1u);
        // Progression is certain on the whole source. The unresolved
        // optional reset remains in UPPER, not in LOWER.
        const auto lower_optional = guarded.orbit(
            initial(mode), Termination(Integer(0), Integer(1)), Semantics::LOWER);
        ARIADNE_TESTING_REQUIRE(lower_optional.final().size() == 1u);
        const auto& lower_progression = lower_optional.final().front();
        ARIADNE_TESTING_PROVE(lower_progression.location() == mode);
        ARIADNE_TESTING_EXPECT_EQUAL(lower_progression.number_of_constraints(), 0u);
        ARIADNE_TESTING_PROVE(lower_progression.previous_events().empty());
        const auto lower_progression_bounds = lower_progression.state_bounding_box()[0u];
        ARIADNE_TESTING_PROVE(lower_progression_bounds.lower_bound().raw().get_d() <= 1.0);
        ARIADNE_TESTING_PROVE(lower_progression_bounds.upper_bound().raw().get_d() >= 2.0);
        const auto point = guarded.orbit(
            point_source(mode, ExactBoxType({
                                   {0.5_x, 0.5_x}
        })),
            Termination(Integer(0), Integer(1)), Semantics::LOWER);
        ARIADNE_TESTING_REQUIRE(point.final().size() == 2u);
        ARIADNE_TESTING_REQUIRE(final_at(point, target).previous_events().size() == 1u);
        const auto optional = guarded.orbit(
            initial(mode), Termination(Integer(0), Integer(1)), Semantics::UPPER);
        ARIADNE_TESTING_REQUIRE(optional.final().size() == 2u);
        bool saw_progression = false;
        bool saw_reset = false;
        for (const auto& final: optional.final()) {
            const auto bounds = final.state_bounding_box()[0u];
            if (final.location() == mode) {
                saw_progression = true;
                ARIADNE_TESTING_EXPECT_EQUAL(final.previous_events().size(), 0u);
                ARIADNE_TESTING_EXPECT_EQUAL(final.number_of_constraints(), 1u);
                ARIADNE_TESTING_PROVE(bounds.lower_bound().raw().get_d() <= 1.0);
                ARIADNE_TESTING_PROVE(bounds.upper_bound().raw().get_d() >= 2.0);
            } else {
                saw_reset = true;
                ARIADNE_TESTING_PROVE(final.location() == target);
                ARIADNE_TESTING_REQUIRE(final.previous_events().size() == 1u);
                ARIADNE_TESTING_PROVE(final.previous_events()[0u] == event);
                ARIADNE_TESTING_EXPECT_EQUAL(final.number_of_constraints(), 1u);
                ARIADNE_TESTING_PROVE(bounds.lower_bound().raw().get_d() <= 1.5);
                ARIADNE_TESTING_PROVE(bounds.upper_bound().raw().get_d() >= 1.5);
            }
        }
        ARIADNE_TESTING_PROVE(saw_progression && saw_reset);

        DiscreteTimeHybridAutomaton inclusion;
        inclusion.new_mode(mode, DifferenceAlgebraicInclusion(
                                     List<PrimedRealAssignment>{next(x) = x + u},
                                     RealVariablesBox({-1 <= u <= 1})));
        Evolver inclusion_evolver(inclusion);
        ARIADNE_TESTING_EXPECT_EQUAL(
            inclusion_evolver.orbit(initial(mode), Termination(Integer(0), Integer(0)),
                                    Semantics::LOWER)
                .final()
                .size(),
            1u);
        const auto lower = inclusion_evolver.orbit(
            initial(mode), Termination(Integer(0), Integer(1)), Semantics::LOWER);
        ARIADNE_TESTING_REQUIRE(lower.final().size() == 1u);
        ARIADNE_TESTING_EXPECT_EQUAL(
            lower.final().front().continuous_set().number_of_parameters(), 2u);
        ARIADNE_TESTING_EXPECT_EQUAL(lower.final().front().number_of_constraints(), 0u);

        DiscreteTimeHybridAutomaton deterministic;
        deterministic.new_mode(mode, DifferenceAlgebraicEquation(
                                         List<PrimedRealAssignment>{next(x) = x + 1}));
        Evolver no_jump(deterministic);
        ARIADNE_TESTING_EXPECT_THROWS(std::invalid_argument,
                                      no_jump.orbit(initial(mode), Termination(Integer(1), Integer(1)),
                                                    Semantics::LOWER));
    }

    Void test_upper_competing_auxiliary_inclusions_cover_the_complete_tree() {
        const RealVariable x("x"), a("a"), u("u"), v("v"), w("w");
        const DiscreteLocation source_mode(1), urgent_mode(2), optional_mode(3);
        const DiscreteEvent urgent("urgent"), optional("optional");
        DiscreteTimeHybridAutomaton system;
        system.new_mode(source_mode, DifferenceAlgebraicInclusion(
                                         List<PrimedRealAssignment>{next(x) = x + a},
                                         List<RealAssignment>{let(a) = x + u}, RealVariablesBox({-1 <= u <= 1})));
        system.new_mode(urgent_mode, DifferenceAlgebraicInclusion(
                                         List<PrimedRealAssignment>{next(x) = x + a},
                                         List<RealAssignment>{let(a) = x + v}, RealVariablesBox({-1 <= v <= 1})));
        system.new_mode(optional_mode, DifferenceAlgebraicInclusion(
                                           List<PrimedRealAssignment>{next(x) = x + a},
                                           List<RealAssignment>{let(a) = x + w}, RealVariablesBox({-1 <= w <= 1})));
        system.new_urgent_transition(source_mode, urgent, urgent_mode,
                                     {next(x) = a + 2}, a >= 0);
        system.new_permissive_transition(source_mode, optional, optional_mode,
                                         {next(x) = 2 * a - 3}, a <= 1 / 2_q, a <= 1);
        Evolver evolver(system);
        const auto source = initial(source_mode);
        const auto source_domain = source.continuous_set().parameter_domain();
        const auto zero = evolver.orbit(source, Termination(Integer(0), Integer(0)), Semantics::UPPER);
        ARIADNE_TESTING_REQUIRE(zero.final().size() == 1u);
        ARIADNE_TESTING_EXPECT_EQUAL(zero.final()[0u].continuous_set().number_of_parameters(), 2u);
        const auto history = evolver.explore(source, Termination(Integer(0), Integer(2)), Semantics::UPPER);
        ARIADNE_TESTING_EXPECT_EQUAL(history.nodes.size(), 9u);
        ARIADNE_TESTING_REQUIRE(history.terminals.size() == 5u);
        bool seen[5] = {false, false, false, false, false};
        for (const auto& terminal: history.terminals) {
            ARIADNE_TESTING_EXPECT_EQUAL(terminal.kind, HybridDiscreteTimeUpperTerminalKind::HORIZON);
            const auto& node = history.nodes[terminal.node_index];
            const auto& final = node.enclosure;
            ARIADNE_TESTING_REQUIRE(node.parent.has_value());
            ARIADNE_TESTING_REQUIRE(node.incoming_branch.has_value());
            ARIADNE_TESTING_PROVE(*node.parent < terminal.node_index);
            ARIADNE_TESTING_EXPECT_EQUAL(node.index, Integer(2));
            ARIADNE_TESTING_PROVE(subset(cast_exact_interval(final.time_range()), ExactIntervalType(2, 2)));
            const auto& continuous = final.continuous_set();
            ARIADNE_TESTING_REQUIRE(continuous.number_of_parameters() == 4u);
            const auto& domain = continuous.parameter_domain();
            const auto factory = continuous.configuration().function_factory();
            const auto x0 = factory.create_coordinate(domain, 0u);
            const auto input0 = factory.create_coordinate(domain, 1u);
            const auto input1 = factory.create_coordinate(domain, 2u);
            const auto current_input = factory.create_coordinate(domain, 3u);
            SizeType input_count = 0u;
            for (const auto kind: continuous.variable_kinds())
                if (kind == EnclosureVariableKind::INPUT)
                    ++input_count;
            ARIADNE_TESTING_EXPECT_EQUAL(input_count, 3u);
            ARIADNE_TESTING_PROVE(subset(ExactIntervalType(-1, 1), domain[3u]));
            const auto auxiliary_residual = final.auxiliary_function()[0u] - final.state_function()[0u] - current_input;
            ARIADNE_TESTING_PROVE(subset(cast_exact_interval(auxiliary_residual.range()), ExactIntervalType(-0x1p-24_x, 0x1p-24_x)));
            auto expected = 0 * x0;
            ExactIntervalType extrema(0, 0);
            SizeType slot = 0u;
            if (final.location() == source_mode) {
                expected = 4 * x0 + 2 * input0 + input1;
                extrema = ExactIntervalType(-3, 1);
                ARIADNE_TESTING_PROVE(final.previous_events().empty());
            } else {
                ARIADNE_TESTING_REQUIRE(final.previous_events().size() == 1u);
                const bool late_reset = node.incoming_branch->kind == HybridDiscreteTimeBranchKind::TRANSITION;
                if (final.location() == urgent_mode) {
                    slot = late_reset ? 2u : 1u;
                    expected = late_reset ? 2 * x0 + input0 + input1 + 2 : 2 * x0 + 2 * input0 + input1 + 4;
                    extrema = late_reset ? ExactIntervalType(2, 4) : ExactIntervalType(3, 9);
                    ARIADNE_TESTING_EXPECT_EQUAL(final.previous_events()[0u], urgent);
                } else {
                    ARIADNE_TESTING_EXPECT_EQUAL(final.location(), optional_mode);
                    slot = late_reset ? 4u : 3u;
                    expected = late_reset ? 4 * x0 + 2 * input0 + 2 * input1 - 3 : 4 * x0 + 4 * input0 + input1 - 6;
                    extrema = late_reset ? ExactIntervalType(-7, -2) : ExactIntervalType(-11, -3);
                    ARIADNE_TESTING_EXPECT_EQUAL(final.previous_events()[0u], optional);
                }
                ARIADNE_TESTING_PROVE(subset(cast_exact_interval(final.dwell_time_range()),
                                             late_reset ? ExactIntervalType(0, 0) : ExactIntervalType(1, 1)));
            }
            seen[slot] = true;
            const auto residual = final.state_function()[0u] - expected;
            ARIADNE_TESTING_PROVE(subset(cast_exact_interval(residual.range()), ExactIntervalType(-0x1p-24_x, 0x1p-24_x)));
            ARIADNE_TESTING_PROVE(subset(extrema, cast_exact_interval(final.state_bounding_box()[0u])));
        }
        for (bool branch: seen)
            ARIADNE_TESTING_PROVE(branch);
        const auto projected = evolver.orbit_with_blocked(source, Termination(Integer(0), Integer(2)), Semantics::UPPER);
        ARIADNE_TESTING_EXPECT_EQUAL(projected.orbit.final().size(), 5u);
        ARIADNE_TESTING_EXPECT_EQUAL(projected.orbit.reach().size(), 8u);
        ARIADNE_TESTING_EXPECT_EQUAL(projected.orbit.intermediate().size(), 3u);
        ARIADNE_TESTING_EXPECT_EQUAL(projected.blocked.size(), 0u);
        evolver.configuration().set_maximum_nodes(8u);
        ARIADNE_TESTING_EXPECT_THROWS(std::length_error,
                                      evolver.explore(source, Termination(Integer(0), Integer(2)), Semantics::UPPER));
        ARIADNE_TESTING_EXPECT_EQUAL(source.continuous_set().parameter_domain(), source_domain);
        ARIADNE_TESTING_EXPECT_EQUAL(source.auxiliary_space().dimension(), 0u);
    }

    Void test_upper_equation_auxiliaries_are_prepared_at_initial_index() {
        const RealVariable x("x"), a("a"), other("other");
        const DiscreteLocation mode(1);
        DiscreteTimeHybridAutomaton system;
        system.new_mode(mode, DifferenceAlgebraicEquation(
                                  List<PrimedRealAssignment>{next(x) = x / 2}, List<RealAssignment>{let(a) = 3 * x}));
        Evolver evolver(system);
        const auto source = initial(mode);
        const auto zero = evolver.orbit(source, Termination(Integer(0), Integer(0)), Semantics::UPPER);
        ARIADNE_TESTING_REQUIRE(zero.final().size() == 1u);
        ARIADNE_TESTING_REQUIRE(zero.final()[0u].auxiliary_space() == RealSpace({a}));
        ARIADNE_TESTING_EXPECT_EQUAL(zero.initial().auxiliary_space(), RealSpace({a}));
        const auto first = evolver.orbit(source, Termination(Integer(0), Integer(1)), Semantics::UPPER);
        ARIADNE_TESTING_REQUIRE(first.final().size() == 1u);
        const auto resumed = evolver.orbit(first.final()[0u], Termination(Integer(1), Integer(2)), Semantics::UPPER);
        ARIADNE_TESTING_REQUIRE(resumed.final().size() == 1u);
        for (const auto& final: {zero.final()[0u], first.final()[0u], resumed.final()[0u]}) {
            ARIADNE_TESTING_EXPECT_EQUAL(final.auxiliary_space(), RealSpace({a}));
            const auto residual = final.auxiliary_function()[0u] - 3 * final.state_function()[0u];
            ARIADNE_TESTING_PROVE(subset(cast_exact_interval(residual.range()), ExactIntervalType(-0x1p-24_x, 0x1p-24_x)));
        }
        ARIADNE_TESTING_PROVE(subset(ExactIntervalType(0, 0.25_x), cast_exact_interval(resumed.final()[0u].state_bounding_box()[0u])));
        auto incompatible = source;
        incompatible.set_auxiliary(RealSpace({other}).variables(), system.equation(mode).auxiliary_function());
        ARIADNE_TESTING_EXPECT_THROWS(std::invalid_argument,
                                      evolver.orbit(incompatible, Termination(Integer(0), Integer(0)), Semantics::UPPER));
        ARIADNE_TESTING_EXPECT_EQUAL(source.auxiliary_space().dimension(), 0u);
    }

    Void test_rejections() {
        const RealVariable x("x"), u("u");
        const DiscreteLocation mode(1);
        DiscreteTimeHybridAutomaton system;
        system.new_mode(mode, DifferenceAlgebraicEquation(
                                  List<PrimedRealAssignment>{next(x) = x}));
        Evolver evolver(system);
        ARIADNE_TESTING_EXPECT_THROWS(std::invalid_argument,
                                      evolver.configuration().set_maximum_nodes(0u));
        ARIADNE_TESTING_EXPECT_THROWS(std::invalid_argument,
                                      Termination(Integer(2), Integer(1)));
        ARIADNE_TESTING_EXPECT_EQUAL(
            evolver.orbit(initial(mode), Termination(Integer(0), Integer(0)),
                          Semantics::LOWER)
                .final()
                .size(),
            1u);
        ARIADNE_TESTING_EXPECT_THROWS(std::invalid_argument,
                                      evolver.orbit(initial(mode), Termination(Integer(1), Integer(1)), Semantics::UPPER));
        DiscreteTimeHybridAutomaton inclusion;
        const RealVariable a("a");
        inclusion.new_mode(mode, DifferenceAlgebraicInclusion(
                                     List<PrimedRealAssignment>{next(x) = x + u},
                                     List<RealAssignment>{let(a) = x + u},
                                     RealVariablesBox({-1 <= u <= 1})));
        const DiscreteLocation target(2);
        const DiscreteEvent event("auxiliary_guard");
        inclusion.new_mode(target, DifferenceAlgebraicEquation(
                                       List<PrimedRealAssignment>{next(x) = x}));
        inclusion.new_urgent_transition(mode, event, target, {next(x) = x}, a >= 0);
        Evolver validated(inclusion);
        const auto source = initial(mode);
        const auto tree = validated.explore(
            source, Termination(Integer(0), Integer(1)), Semantics::UPPER);
        // a=x+u spans negative and positive values. The urgent guard
        // must retain BOTH the reset and the complementary progression.
        ARIADNE_TESTING_EXPECT_EQUAL(tree.nodes.size(), 3u);
        ARIADNE_TESTING_EXPECT_EQUAL(tree.nodes[0u].enclosure.auxiliary_space(), RealSpace({a}));
        ARIADNE_TESTING_EXPECT_EQUAL(
            tree.nodes[0u].enclosure.continuous_set().number_of_parameters(), 2u);
        ARIADNE_TESTING_EXPECT_EQUAL(tree.nodes[1u].enclosure.number_of_constraints(), 1u);
        ARIADNE_TESTING_EXPECT_EQUAL(tree.nodes[2u].enclosure.number_of_constraints(), 1u);
        ARIADNE_TESTING_EXPECT_EQUAL(tree.nodes[1u].enclosure.continuous_set().number_of_parameters(), 2u);
        ARIADNE_TESTING_EXPECT_EQUAL(tree.nodes[2u].enclosure.continuous_set().number_of_parameters(), 3u);
        const auto orbit = validated.orbit(
            source, Termination(Integer(0), Integer(1)), Semantics::UPPER);
        ARIADNE_TESTING_EXPECT_EQUAL(orbit.final().size(), 2u);
        ARIADNE_TESTING_EXPECT_EQUAL(source.auxiliary_space().dimension(), 0u);
    }
};

int main(int argc, char** argv) {
    ARIADNE_TESTING_SUITE("test_hybrid_discrete_time_evolver");
    ARIADNE_TESTING_ADD_TEST(TestHybridDiscreteTimeEvolver, test_orbit_and_branches);
    ARIADNE_TESTING_ADD_TEST(TestHybridDiscreteTimeEvolver, test_native_hybrid_discrete_path_evidence);
    ARIADNE_TESTING_ADD_TEST(TestHybridDiscreteTimeEvolver, test_horizon_and_blocked);
    ARIADNE_TESTING_ADD_TEST(TestHybridDiscreteTimeEvolver, test_resume_clone_and_budget);
    ARIADNE_TESTING_ADD_TEST(TestHybridDiscreteTimeEvolver, test_ordinary_and_hybrid_joint_input_resume);
    ARIADNE_TESTING_ADD_TEST(TestHybridDiscreteTimeEvolver, test_mixed_mode_dwell_time_and_prestate_index);
    ARIADNE_TESTING_ADD_TEST(TestHybridDiscreteTimeEvolver, test_lower_exploration_tree_and_orbit_projection);
    ARIADNE_TESTING_ADD_TEST(TestHybridDiscreteTimeEvolver, test_public_event_free_inclusion_upper);
    ARIADNE_TESTING_ADD_TEST(TestHybridDiscreteTimeEvolver, test_public_guarded_inclusion_upper_orbit);
    ARIADNE_TESTING_ADD_TEST(TestHybridDiscreteTimeEvolver, test_public_transition_into_inclusion_and_continue_upper);
    ARIADNE_TESTING_ADD_TEST(TestHybridDiscreteTimeEvolver, test_event_free_input_auxiliary_upper_orbit);
    ARIADNE_TESTING_ADD_TEST(TestHybridDiscreteTimeEvolver, test_state_only_event_from_auxiliary_inclusion_upper);
    ARIADNE_TESTING_ADD_TEST(TestHybridDiscreteTimeEvolver, test_public_reset_into_inclusion_with_auxiliary_and_continue);
    ARIADNE_TESTING_ADD_TEST(TestHybridDiscreteTimeEvolver, test_lower_inclusion_preserves_full_input_without_splitting);
    ARIADNE_TESTING_ADD_TEST(TestHybridDiscreteTimeEvolver, test_lower_uniform_auxiliary_guard_over_full_input_box);
    ARIADNE_TESTING_ADD_TEST(TestHybridDiscreteTimeEvolver, test_initial_partition_certifies_only_admissible_guard_branches);
    ARIADNE_TESTING_ADD_TEST(TestHybridDiscreteTimeEvolver, test_initial_partition_uses_no_tick_and_preserves_budget);
    ARIADNE_TESTING_ADD_TEST(TestHybridDiscreteTimeEvolver, test_lower_event_free_equation_witness);
    ARIADNE_TESTING_ADD_TEST(TestHybridDiscreteTimeEvolver, test_lower_constrained_point_witness);
    ARIADNE_TESTING_ADD_TEST(TestHybridDiscreteTimeEvolver, test_lower_forced_urgent_jump_and_disabled_progression);
    ARIADNE_TESTING_ADD_TEST(TestHybridDiscreteTimeEvolver, test_lower_rejects_unaggregated_guard_splitting);
    ARIADNE_TESTING_ADD_TEST(TestHybridDiscreteTimeEvolver, test_lower_preserves_unsplit_multidimensional_source);
    ARIADNE_TESTING_ADD_TEST(TestHybridDiscreteTimeEvolver, test_lower_unique_permissive_branch);
    ARIADNE_TESTING_ADD_TEST(TestHybridDiscreteTimeEvolver, test_lower_carried_parameter_witness);
    ARIADNE_TESTING_ADD_TEST(TestHybridDiscreteTimeEvolver, test_lower_resume_preserves_physical_witness);
    ARIADNE_TESTING_ADD_TEST(TestHybridDiscreteTimeEvolver, test_lower_inclusion_full_input_fiber_certificate);
    ARIADNE_TESTING_ADD_TEST(TestHybridDiscreteTimeEvolver, test_lower_inclusion_carried_input_history);
    ARIADNE_TESTING_ADD_TEST(TestHybridDiscreteTimeEvolver, test_lower_unique_branch_across_competing_events);
    ARIADNE_TESTING_ADD_TEST(TestHybridDiscreteTimeEvolver, test_lower_excludes_unproved_branches);
    ARIADNE_TESTING_ADD_TEST(TestHybridDiscreteTimeEvolver, test_upper_competing_auxiliary_inclusions_cover_the_complete_tree);
    ARIADNE_TESTING_ADD_TEST(TestHybridDiscreteTimeEvolver, test_upper_equation_auxiliaries_are_prepared_at_initial_index);
    ARIADNE_TESTING_ADD_TEST(TestHybridDiscreteTimeEvolver, test_rejections);
    return Ariadne::Testing::run_logging_suite(ariadne_test_suite, argc, argv);
}
