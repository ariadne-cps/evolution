/***************************************************************************
 *            test_hybrid_discrete_time_approximate_evolver.cpp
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

/** @file test_hybrid_discrete_time_approximate_evolver.cpp
 *  @brief Real branch histories for simultaneous discrete hybrid events.
 */

// Keep the concrete evolver header first to detect missing direct dependencies.
#include <memory>
#include <stdexcept>
#include <type_traits>
#include <utility>
#include <vector>

#include "evolution/hybrid_discrete_time_approximate_evolver.hpp"
#include "logging/test_runner.hpp"
#include "system/discrete_time_hybrid_automaton.hpp"

#include "ariadne-evolution.hpp"
#include "ariadne-testing.hpp"

using namespace Ariadne;

namespace {
using Evolver = HybridDiscreteTimeEvolver<ApproximateTag>;
using Orbit = HybridDiscreteTimeApproximateOrbit;

static_assert(std::is_same_v<Evolver::ResultType, Orbit>);
static_assert(std::is_same_v<decltype(Evolver::StepResult::successors),
                             std::vector<Evolver::Checkpoint>>);
static_assert(std::is_same_v<decltype(Evolver::CommittedResult::successors),
                             std::vector<EvolutionCheckpointId>>);
static_assert(std::is_same_v<Evolver::Paradigm, ApproximateTag>);
static_assert(!std::is_same_v<Evolver::ResultType, HybridDiscreteTimeEvolver<ValidatedTag>::ResultType>);

class AlternatingInputSampling final : public InputSamplingPolicy {
  public:
    AlternatingInputSampling* clone() const override { return new AlternatingInputSampling(*this); }
    Vector<FloatDPApproximation> sample(const ExactBoxType&,
                                        const InputSamplingContext& ctx) const override {
        const int choice = ctx.step % 2u == 0u ? 1 : -1;
        return Vector<FloatDPApproximation>({FloatDPApproximation(choice, dp)});
    }
};

class RecordedFrontierSampling final : public InputSamplingPolicy {
  public:
    using Call = std::pair<SizeType, SizeType>;
    std::shared_ptr<std::vector<Call>> calls = std::make_shared<std::vector<Call>>();
    RecordedFrontierSampling* clone() const override { return new RecordedFrontierSampling(*this); }
    Vector<FloatDPApproximation> sample(const ExactBoxType&, const InputSamplingContext& ctx) const override {
        calls->emplace_back(ctx.trajectory, ctx.step);
        return Vector<FloatDPApproximation>({FloatDPApproximation(ctx.trajectory % 2u == 0u ? 1 : -1, dp)});
    }
};

class TestHybridDiscreteTimeApproximateEvolver : public Testing::ContextFixture {
  public:
    using ContextFixture::ContextFixture;

    RealVariable x{"x"};
    DiscreteLocation source{1}, first_target{2}, second_target{3};
    DiscreteEvent first{"first"}, second{"second"};

    DifferenceAlgebraicEquation increment() const {
        return DifferenceAlgebraicEquation(List<PrimedRealAssignment>{next(x) = x + 1});
    }

    DifferenceAlgebraicEquation hold() const {
        return DifferenceAlgebraicEquation(List<PrimedRealAssignment>{next(x) = x});
    }

    HybridApproximatePoint point(DiscreteLocation location, double value) const {
        return HybridApproximatePoint(location, RealSpace({x}),
                                      FloatDPApproximationPoint({ExactDouble(value)}, dp));
    }

    DiscreteTimeHybridAutomaton permissive() const {
        DiscreteTimeHybridAutomaton system;
        system.new_mode(source, increment());
        system.new_mode(first_target, hold());
        system.new_mode(second_target, hold());
        // The progression and BOTH transitions are enabled at x=1.
        system.new_permissive_transition(source, first, first_target,
                                         {next(x) = x + 10}, x <= 3 / 2_q, x <= 2);
        system.new_permissive_transition(source, second, second_target,
                                         {next(x) = x + 20}, x <= 3 / 2_q, x <= 2);
        return system;
    }

    Void test_genealogical_frontier_and_projection() {
        const RealVariable u("u");
        DiscreteTimeHybridAutomaton system;
        system.new_mode(source, DifferenceAlgebraicInclusion(
                                    List<PrimedRealAssignment>{next(x) = x + u},
                                    RealVariablesBox({-1 <= u <= 1})));
        system.new_mode(first_target, hold());
        system.new_permissive_transition(source, first, first_target,
                                         {next(x) = x + 10}, x <= 3 / 2_q, x <= 2);
        RecordedFrontierSampling policy;
        Evolver evolver(system, policy);
        const Evolver::InitialListType initial(2u, point(source, 1.0));
        // Transition successors precede progression successors. Only the
        // source inclusion samples inputs, using global frontier indices.
        const std::vector<RecordedFrontierSampling::Call> calls{
            {0u, 0u},
            {1u, 0u},
            {1u, 1u},
            {3u, 1u},
            {1u, 2u},
            {4u, 2u}
        };
        struct ExpectedPath {
            SizeType initial_index;
            double middle;
            double terminal;
            bool first_jump;
            bool second_jump;
        };
        const std::vector<ExpectedPath> expected_paths{
            {0u, 11.0, 11.0,  true, false},
            {0u,  2.0,  1.0, false, false},
            {1u, 11.0, 11.0,  true, false},
            {1u,  0.0, 10.0, false,  true},
            {1u,  0.0, -1.0, false, false}
        };
        const auto run = evolver.evolution_history(initial, Integer(2));
        ARIADNE_TESTING_PROVE(run.semantics() == Semantics::NONE);
        ARIADNE_TESTING_PROVE(run.time_domain_type() == TimeDomainType::DISCRETE);
        ARIADNE_TESTING_REQUIRE(run.forest.roots.size() == 2u);
        ARIADNE_TESTING_REQUIRE(policy.calls->size() == calls.size());
        for (SizeType i = 0u; i != calls.size(); ++i) {
            ARIADNE_TESTING_EXPECT_EQUAL(policy.calls->at(i).first, calls[i].first);
            ARIADNE_TESTING_EXPECT_EQUAL(policy.calls->at(i).second, calls[i].second);
        }
        const auto projected = run.project_orbit();
        ARIADNE_TESTING_EXPECT_EQUAL(policy.calls->size(), calls.size());
        ARIADNE_TESTING_REQUIRE(projected.number_of_trajectories() == expected_paths.size());
        ARIADNE_TESTING_EXPECT_EQUAL(projected.number_of_trajectories(), run.terminals.size());
        ARIADNE_TESTING_PROVE(!projected.has_history());
        policy.calls->clear();
        auto retained = evolver.orbit(initial, Integer(2));
        ARIADNE_TESTING_PROVE(retained.has_history());
        ARIADNE_TESTING_PROVE(retained.semantics() == Semantics::NONE);
        ARIADNE_TESTING_PROVE(retained.time_domain_type() == TimeDomainType::DISCRETE);
        const auto native = retained.history().get<Evolver::EvolutionRun>();
        ARIADNE_TESTING_REQUIRE(native != nullptr);
        ARIADNE_TESTING_EXPECT_EQUAL(native->forest.roots.size(), 2u);
        ARIADNE_TESTING_PROVE(retained.history().get<int>() == nullptr);
        const auto view = retained.history().genealogy();
        ARIADNE_TESTING_REQUIRE(view.has_value());
        view->validate_structure();
        ARIADNE_TESTING_REQUIRE(!view->roots().empty());
        const auto observed_root = view->roots().front();
        const auto observation = view->observation(observed_root);
        const auto& observed_work = native->forest.roots.at(observed_root.root_index).history.object(observed_root.native.trajectory).entries.front().work;
        ARIADNE_TESTING_PROVE(observation.state_kind == GenealogyStateKind::HYBRID_SAMPLE);
        ARIADNE_TESTING_PROVE(observation.clock_kind == GenealogyClockKind::INTEGER_TICK);
        ARIADNE_TESTING_PROVE(observation.state.get<decltype(observed_work.point)>().get() == &observed_work.point);
        ARIADNE_TESTING_PROVE(observation.clock.get<Integer>().get() == &observed_work.index);
        const auto observed_local = view->local_result(observed_root);
        ARIADNE_TESTING_REQUIRE(observed_local.has_value());
        ARIADNE_TESTING_PROVE(observed_local->successor_count.has_value());
        ARIADNE_TESTING_PROVE(observed_local->contributions.empty());
        // Compare each ordered native successor with its public edge and
        // actual destination, including both same-node and child origins.
        view->visit_checkpoints([&](const GenealogyCheckpoint& checkpoint) {
            const auto& tree = native->forest.roots.at(checkpoint.id.root_index).history;
            const auto& producer = tree.object(checkpoint.id.native.trajectory).entries.at(checkpoint.id.native.entry);
            ARIADNE_TESTING_REQUIRE(producer.result.has_value());
            const auto edges = view->successors(checkpoint.id);
            ARIADNE_TESTING_REQUIRE(edges.size() == producer.result->successors.size());
            for (std::size_t ordinal = 0u; ordinal != edges.size(); ++ordinal) {
                const auto& edge = edges[ordinal];
                const auto id = producer.result->successors[ordinal];
                ARIADNE_TESTING_EXPECT_EQUAL(edge.target.root_index, checkpoint.id.root_index);
                ARIADNE_TESTING_PROVE(edge.target.native == id);
                ARIADNE_TESTING_PROVE(edge.operation == producer.result->genealogy_operation(ordinal, tree));
                const auto& destination = tree.object(id.trajectory).entries.at(id.entry);
                const auto observed = view->observation(edge.target);
                ARIADNE_TESTING_PROVE(observed.state.get<decltype(destination.work.point)>().get() == &destination.work.point);
                ARIADNE_TESTING_PROVE(observed.clock.get<Integer>().get() == &destination.work.index);
                ARIADNE_TESTING_EXPECT_EQUAL(destination.work.index, producer.work.index + Integer(1));
                if (id.trajectory == checkpoint.id.native.trajectory) {
                    ARIADNE_TESTING_REQUIRE(destination.origin.has_value());
                    ARIADNE_TESTING_EXPECT_EQUAL(destination.origin->entry, checkpoint.id.native.entry);
                    ARIADNE_TESTING_EXPECT_EQUAL(destination.origin->successor, ordinal);
                } else {
                    ARIADNE_TESTING_PROVE(tree.parent(id.trajectory) == checkpoint.id.native.trajectory);
                    const auto& origin = tree.metadata(id.trajectory).origin;
                    ARIADNE_TESTING_REQUIRE(origin.has_value());
                    ARIADNE_TESTING_EXPECT_EQUAL(origin->entry, checkpoint.id.native.entry);
                    ARIADNE_TESTING_EXPECT_EQUAL(origin->successor, ordinal);
                }
            }
        });
        std::size_t transitions = 0u, progressions = 0u;
        view->visit_edges([&](const GenealogyEdge& edge) {
            const auto& tree = native->forest.roots.at(edge.target.root_index).history;
            const auto& target = tree.object(edge.target.native.trajectory).entries.at(edge.target.native.entry).work;
            ARIADNE_TESTING_REQUIRE(target.incoming_branch.has_value());
            if (target.incoming_branch->kind == HybridDiscreteTimeBranchKind::TRANSITION) {
                ARIADNE_TESTING_PROVE(edge.operation == GenealogyOperation::TRANSITION);
                ++transitions;
            } else {
                ARIADNE_TESTING_PROVE(edge.operation == GenealogyOperation::PROGRESSION);
                ++progressions;
            }
        });
        ARIADNE_TESTING_PROVE(transitions > 0u);
        ARIADNE_TESTING_PROVE(progressions > 0u);
        const auto copy = retained;
        ARIADNE_TESTING_PROVE(copy.history().get<Evolver::EvolutionRun>() == native);
        ARIADNE_TESTING_PROVE(&copy.trajectories() == &retained.trajectories());
        ARIADNE_TESTING_REQUIRE(copy.number_of_trajectories() == projected.number_of_trajectories());
        for (SizeType i = 0u; i != copy.number_of_trajectories(); ++i) {
            const auto& actual = copy.trajectory(i);
            const auto& expected = projected.trajectory(i);
            ARIADNE_TESTING_EXPECT_EQUAL(actual.initial_index, expected.initial_index);
            ARIADNE_TESTING_PROVE(actual.blocked == expected.blocked);
            ARIADNE_TESTING_REQUIRE(actual.points.size() == expected.points.size());
            ARIADNE_TESTING_REQUIRE(actual.events.size() == expected.events.size());
            for (SizeType j = 0u; j != actual.points.size(); ++j) {
                ARIADNE_TESTING_PROVE(actual.points[j].location() == expected.points[j].location());
                ARIADNE_TESTING_EXPECT_EQUAL(actual.points[j].point()[0u].raw().get_d(), expected.points[j].point()[0u].raw().get_d());
            }
            for (SizeType j = 0u; j != actual.events.size(); ++j) {
                ARIADNE_TESTING_PROVE(actual.events[j].has_value() == expected.events[j].has_value());
                if (actual.events[j] && expected.events[j])
                    ARIADNE_TESTING_PROVE(*actual.events[j] == *expected.events[j]);
            }
        }
        ARIADNE_TESTING_REQUIRE(policy.calls->size() == calls.size());
        for (SizeType i = 0u; i != calls.size(); ++i) {
            ARIADNE_TESTING_EXPECT_EQUAL(policy.calls->at(i).first, calls[i].first);
            ARIADNE_TESTING_EXPECT_EQUAL(policy.calls->at(i).second, calls[i].second);
        }
        retained = Evolver::OrbitType{};
        ARIADNE_TESTING_PROVE(!retained.has_history());
        ARIADNE_TESTING_EXPECT_EQUAL(copy.number_of_trajectories(), projected.number_of_trajectories());
        for (SizeType i = 0u; i != projected.number_of_trajectories(); ++i) {
            const auto& actual = projected.trajectory(i);
            const auto& expected = expected_paths.at(i);
            ARIADNE_TESTING_EXPECT_EQUAL(actual.initial_index, expected.initial_index);
            ARIADNE_TESTING_PROVE(!actual.blocked);
            ARIADNE_TESTING_REQUIRE(actual.points.size() == 3u && actual.events.size() == 2u);
            ARIADNE_TESTING_PROVE(actual.points[0u].location() == source);
            ARIADNE_TESTING_PROVE(actual.points[1u].location() == (expected.first_jump ? first_target : source));
            ARIADNE_TESTING_PROVE(actual.points[2u].location() == (expected.first_jump || expected.second_jump ? first_target : source));
            ARIADNE_TESTING_EXPECT_EQUAL(actual.points[0u].point()[0u].raw().get_d(), 1.0);
            ARIADNE_TESTING_EXPECT_EQUAL(actual.points[1u].point()[0u].raw().get_d(), expected.middle);
            ARIADNE_TESTING_EXPECT_EQUAL(actual.points[2u].point()[0u].raw().get_d(), expected.terminal);
            ARIADNE_TESTING_PROVE(actual.events[0u].has_value() == expected.first_jump);
            ARIADNE_TESTING_PROVE(actual.events[1u].has_value() == expected.second_jump);
            if (actual.events[0u])
                ARIADNE_TESTING_PROVE(*actual.events[0u] == first);
            if (actual.events[1u])
                ARIADNE_TESTING_PROVE(*actual.events[1u] == first);
        }
        for (SizeType i = 0u; i != run.forest.roots.size(); ++i) {
            const auto& tree = run.forest.roots[i];
            const auto root = tree.history.root().value();
            const auto& seed = tree.history.object(root).entries.at(0u);
            ARIADNE_TESTING_PROVE(!seed.origin.has_value());
            ARIADNE_TESTING_PROVE(!seed.work.incoming_branch.has_value());
            ARIADNE_TESTING_EXPECT_EQUAL(seed.work.sampling_path, i);
            ARIADNE_TESTING_REQUIRE(seed.work.inputs.size() == 1u);
            ARIADNE_TESTING_EXPECT_EQUAL(seed.work.inputs[0u].raw().get_d(), i == 0u ? 1.0 : -1.0);
            ARIADNE_TESTING_REQUIRE(seed.result.has_value());
            ARIADNE_TESTING_REQUIRE(seed.result->successors.size() == 2u);
            ARIADNE_TESTING_PROVE(tree.history.metadata(root).complete());
            const auto children = tree.history.children(root);
            ARIADNE_TESTING_REQUIRE(children.size() == 2u);
            for (SizeType j = 0u; j != children.size(); ++j) {
                const auto& metadata = tree.history.metadata(children[j]);
                ARIADNE_TESTING_REQUIRE(metadata.origin.has_value());
                ARIADNE_TESTING_EXPECT_EQUAL(metadata.origin->entry, 0u);
                ARIADNE_TESTING_EXPECT_EQUAL(metadata.origin->successor, j);
                const auto id = seed.result->successors[j];
                ARIADNE_TESTING_PROVE(id == (EvolutionCheckpointId{children[j], 0u}));
                const auto& entry = tree.history.object(children[j]).entries.at(0u);
                ARIADNE_TESTING_PROVE(&tree.history.object(id.trajectory).entries.at(id.entry).work == &entry.work);
                ARIADNE_TESTING_EXPECT_EQUAL(entry.work.index, Integer(1));
                ARIADNE_TESTING_EXPECT_EQUAL(entry.work.sampling_path, 2u * i + j);
                ARIADNE_TESTING_REQUIRE(entry.work.incoming_branch.has_value());
            }
        }
        policy.calls->clear();
        const auto zero = evolver.evolution_history(initial, Integer(0));
        ARIADNE_TESTING_EXPECT_EQUAL(policy.calls->size(), 2u);
        ARIADNE_TESTING_EXPECT_EQUAL(zero.project_orbit().number_of_trajectories(), 2u);
        const auto empty = evolver.evolution_history(Evolver::InitialListType(0u, point(source, 1.0)), Integer(2));
        ARIADNE_TESTING_PROVE(empty.forest.roots.empty());
        ARIADNE_TESTING_EXPECT_EQUAL(empty.project_orbit().number_of_trajectories(), 0u);
        const auto retained_empty = evolver.evolution_history(Evolver::InitialListType(0u, point(source, 1.0)), Integer(2)).into_orbit();
        ARIADNE_TESTING_PROVE(retained_empty.has_history());
        ARIADNE_TESTING_EXPECT_EQUAL(retained_empty.number_of_trajectories(), 0u);
        evolver.configuration().set_maximum_paths(2u);
        ARIADNE_TESTING_EXPECT_EXCEPTION(evolver.evolution_history(initial, Integer(1)));
    }

    Void test_multiple_activations_continue_as_separate_paths() {
        Evolver evolver(permissive());
        std::unique_ptr<Evolver> copy(evolver.clone());
        auto result = copy->orbit(point(source, 1.0), Integer(2));
        ARIADNE_TESTING_EXPECT_EQUAL(result.number_of_trajectories(), 3u);

        SizeType progress = 0u, first_branch = 0u, second_branch = 0u;
        for (const auto& path: result.trajectories()) {
            ARIADNE_TESTING_EXPECT_EQUAL(path.initial_index, 0u);
            ARIADNE_TESTING_EXPECT_EQUAL(path.points.size(), 3u);
            ARIADNE_TESTING_EXPECT_EQUAL(path.events.size(), 2u);
            ARIADNE_TESTING_PROVE(!path.blocked);
            ARIADNE_TESTING_EXPECT_EQUAL(path.points.front().location(), source);
            ARIADNE_TESTING_PROVE(!path.events[1u].has_value());
            if (!path.events[0u].has_value()) {
                ++progress;
                ARIADNE_TESTING_EXPECT_EQUAL(path.points[1u].location(), source);
                ARIADNE_TESTING_EXPECT_WITHIN(path.points.back().point()[0u].raw().get_d(), 3.0, 1e-14);
            } else if (*path.events[0u] == first) {
                ++first_branch;
                ARIADNE_TESTING_EXPECT_EQUAL(path.points[1u].location(), first_target);
                ARIADNE_TESTING_EXPECT_WITHIN(path.points.back().point()[0u].raw().get_d(), 11.0, 1e-14);
            } else if (*path.events[0u] == second) {
                ++second_branch;
                ARIADNE_TESTING_EXPECT_EQUAL(path.points[1u].location(), second_target);
                ARIADNE_TESTING_EXPECT_WITHIN(path.points.back().point()[0u].raw().get_d(), 21.0, 1e-14);
            } else {
                ARIADNE_TESTING_PROVE(false);
            }
        }
        ARIADNE_TESTING_EXPECT_EQUAL(progress, 1u);
        ARIADNE_TESTING_EXPECT_EQUAL(first_branch, 1u);
        ARIADNE_TESTING_EXPECT_EQUAL(second_branch, 1u);
    }

    Void test_urgent_blocks_progression_and_takes_one_tick() {
        DiscreteTimeHybridAutomaton system;
        system.new_mode(source, increment());
        system.new_mode(first_target, hold());
        system.new_mode(second_target, hold());
        system.new_urgent_transition(source, first, first_target,
                                     {next(x) = x + 10}, x >= 1 / 2_q);
        system.new_urgent_transition(source, second, second_target,
                                     {next(x) = x + 20}, x >= 1 / 2_q);
        Evolver evolver(system);
        auto paths = evolver.orbit(point(source, 1.0), Integer(1));
        ARIADNE_TESTING_PROVE(paths.time_domain_type() == evolver.time_domain_type());
        ARIADNE_TESTING_PROVE(paths.semantics() == Semantics::NONE);
        ARIADNE_TESTING_EXPECT_EQUAL(paths.number_of_trajectories(), 2u);
        for (const auto& p: paths.trajectories()) {
            ARIADNE_TESTING_EXPECT_EQUAL(p.events.size(), 1u);
            ARIADNE_TESTING_PROVE(p.events[0u].has_value());
            ARIADNE_TESTING_PROVE(p.points[1u].location() != source);
        }

        auto below = evolver.orbit(point(source, -1.0), Integer(1));
        ARIADNE_TESTING_EXPECT_EQUAL(below.number_of_trajectories(), 1u);
        ARIADNE_TESTING_PROVE(!below.trajectory(0u).events[0u].has_value());
        ARIADNE_TESTING_EXPECT_EQUAL(below.trajectory(0u).points[1u].location(), source);
    }

    Void test_initial_bisection_and_explicit_path_budget() {
        Evolver evolver(permissive());
        auto initial_only = evolver.orbit(UpperBoxType({
                                              {0, 1}
        }),
                                          source, Integer(0));
        ARIADNE_TESTING_EXPECT_EQUAL(initial_only.number_of_trajectories(), 1u);
        ARIADNE_TESTING_EXPECT_WITHIN(
            initial_only.trajectory(0u).points[0u].point()[0u].raw().get_d(), 0.5, 1e-14);
        evolver.configuration().set_sampling_count(x, 3u);
        auto sampled = evolver.orbit(UpperBoxType({
                                         {0, 1}
        }),
                                     source, Integer(0));
        ARIADNE_TESTING_EXPECT_EQUAL(sampled.number_of_trajectories(), 3u);
        evolver.configuration().set_maximum_paths(2u);
        ARIADNE_TESTING_EXPECT_EXCEPTION(evolver.orbit(UpperBoxType({
                                                           {0, 1}
        }),
                                                       source, Integer(0)));
        evolver.configuration().clear_sampling_counts();
        ARIADNE_TESTING_EXPECT_EXCEPTION(evolver.orbit(point(source, 1.0), Integer(1)));
        ARIADNE_TESTING_EXPECT_EXCEPTION(evolver.orbit(point(source, 1.0), Integer(-1)));
        ARIADNE_TESTING_EXPECT_EXCEPTION(evolver.configuration().set_maximum_paths(0u));
    }

    Void test_inclusion_input_sampling_and_transition_from_prestate() {
        const RealVariable u("u");
        DiscreteTimeHybridAutomaton system;
        system.new_mode(source, DifferenceAlgebraicInclusion(
                                    List<PrimedRealAssignment>{next(x) = x + u},
                                    RealVariablesBox({-1 <= u <= 1})));
        system.new_mode(first_target, hold());
        system.new_permissive_transition(source, first, first_target,
                                         {next(x) = x + 10}, x <= 3 / 2_q, x <= 2);
        AlternatingInputSampling policy;
        Evolver evolver(system, policy);
        auto paths = evolver.orbit(point(source, 1.0), Integer(2));
        ARIADNE_TESTING_EXPECT_EQUAL(paths.number_of_trajectories(), 2u);
        SizeType progressed = 0u, reset = 0u;
        for (const auto& path: paths.trajectories()) {
            ARIADNE_TESTING_EXPECT_EQUAL(path.points.size(), 3u);
            if (!path.events[0u].has_value()) {
                ++progressed;
                // u[0]=+1, u[1]=-1. The value returns to the initial x.
                ARIADNE_TESTING_EXPECT_WITHIN(path.points.back().point()[0u].raw().get_d(), 1.0, 1e-14);
            } else {
                ++reset;
                // Reset acts on the source pre-state, not on x+u.
                ARIADNE_TESTING_EXPECT_WITHIN(path.points.back().point()[0u].raw().get_d(), 11.0, 1e-14);
            }
        }
        ARIADNE_TESTING_EXPECT_EQUAL(progressed, 1u);
        ARIADNE_TESTING_EXPECT_EQUAL(reset, 1u);

        Evolver missing_policy(system);
        ARIADNE_TESTING_EXPECT_EXCEPTION(missing_policy.orbit(point(source, 1.0), Integer(1)));
    }

    Void test_inclusion_auxiliary_guard_invariant_and_reset_share_current_input() {
        const RealVariable u("u"), a("a");
        DiscreteTimeHybridAutomaton system;
        system.new_mode(source, DifferenceAlgebraicInclusion(
                                    List<PrimedRealAssignment>{next(x) = x + u},
                                    List<RealAssignment>{let(a) = x + u},
                                    RealVariablesBox({-1 <= u <= 1})));
        system.new_mode(first_target, hold());
        system.new_permissive_transition(source, first, first_target,
                                         {next(x) = a + 3}, a >= 3 / 2_q, a <= 5 / 2_q);

        // At x=1, u[0]=+1 makes a=2: both reset and progression are enabled.
        // On the progression branch x=2, u[1]=-1 makes a=1: only progression
        // is enabled and x returns to 1. The reset branch instead holds x=5.
        AlternatingInputSampling alternating;
        Evolver evolver(system, alternating);
        const auto paths = evolver.orbit(point(source, 1.0), Integer(2));
        ARIADNE_TESTING_EXPECT_EQUAL(paths.number_of_trajectories(), 2u);
        SizeType progressed = 0u, reset = 0u;
        for (const auto& path: paths.trajectories()) {
            ARIADNE_TESTING_EXPECT_EQUAL(path.points.size(), 3u);
            ARIADNE_TESTING_EXPECT_EQUAL(path.events.size(), 2u);
            ARIADNE_TESTING_PROVE(!path.blocked);
            ARIADNE_TESTING_EXPECT_WITHIN(path.points[0u].point()[path.points[0u].space()[a]].raw().get_d(), 2.0, 1e-14);
            ARIADNE_TESTING_PROVE(!path.events[1u].has_value());
            if (!path.events[0u].has_value()) {
                ++progressed;
                ARIADNE_TESTING_EXPECT_EQUAL(path.points[1u].location(), source);
                ARIADNE_TESTING_EXPECT_WITHIN(path.points[1u].point()[0u].raw().get_d(), 2.0, 1e-14);
                ARIADNE_TESTING_EXPECT_WITHIN(path.points[1u].point()[path.points[1u].space()[a]].raw().get_d(), 1.0, 1e-14);
                ARIADNE_TESTING_EXPECT_WITHIN(path.points.back().point()[0u].raw().get_d(), 1.0, 1e-14);
            } else {
                ++reset;
                ARIADNE_TESTING_EXPECT_EQUAL(*path.events[0u], first);
                ARIADNE_TESTING_EXPECT_EQUAL(path.points[1u].location(), first_target);
                ARIADNE_TESTING_EXPECT_WITHIN(path.points[1u].point()[0u].raw().get_d(), 5.0, 1e-14);
                ARIADNE_TESTING_EXPECT_WITHIN(path.points.back().point()[0u].raw().get_d(), 5.0, 1e-14);
            }
        }
        ARIADNE_TESTING_EXPECT_EQUAL(progressed, 1u);
        ARIADNE_TESTING_EXPECT_EQUAL(reset, 1u);

        // With the midpoint policy the very same pre-state has a=1:
        // the guard is false and progression leaves x unchanged.
        Evolver midpoint(system, MidpointInputSampling());
        const auto midpoint_paths = midpoint.orbit(point(source, 1.0), Integer(1));
        ARIADNE_TESTING_EXPECT_EQUAL(midpoint_paths.number_of_trajectories(), 1u);
        ARIADNE_TESTING_PROVE(!midpoint_paths.trajectory(0u).events[0u].has_value());
        ARIADNE_TESTING_EXPECT_EQUAL(midpoint_paths.trajectory(0u).points.back().location(), source);
        ARIADNE_TESTING_EXPECT_WITHIN(midpoint_paths.trajectory(0u).points.back().point()[0u].raw().get_d(), 1.0, 1e-14);

        // At x=2, u[0]=+1 makes a=3: the invariant is false, so only
        // the reset to x=6 survives, not the progression to x=3.
        const auto reset_only = evolver.orbit(point(source, 2.0), Integer(1));
        ARIADNE_TESTING_EXPECT_EQUAL(reset_only.number_of_trajectories(), 1u);
        ARIADNE_TESTING_PROVE(reset_only.trajectory(0u).events[0u].has_value());
        ARIADNE_TESTING_EXPECT_EQUAL(reset_only.trajectory(0u).points.back().location(), first_target);
        ARIADNE_TESTING_EXPECT_WITHIN(reset_only.trajectory(0u).points.back().point()[0u].raw().get_d(), 6.0, 1e-14);
    }

    Void test_blocked_paths_are_not_erased() {
        DiscreteTimeHybridAutomaton system;
        system.new_mode(source, increment());
        system.new_mode(first_target, hold());
        system.new_permissive_transition(source, first, first_target,
                                         {next(x) = x + 10}, x >= 2, x <= 0);
        Evolver evolver(system);
        auto result = evolver.orbit(point(source, 1.0), Integer(3));
        ARIADNE_TESTING_EXPECT_EQUAL(result.number_of_trajectories(), 1u);
        ARIADNE_TESTING_PROVE(result.trajectory(0u).blocked);
        ARIADNE_TESTING_EXPECT_EQUAL(result.trajectory(0u).points.size(), 1u);
        ARIADNE_TESTING_EXPECT_EQUAL(result.trajectory(0u).events.size(), 0u);
        const auto run = evolver.evolution_history(point(source, 1.0), Integer(3));
        ARIADNE_TESTING_REQUIRE(run.terminals.size() == 1u);
        const auto& tree = run.forest.roots.at(0u);
        const auto root = tree.history.root().value();
        const auto& entry = tree.history.object(root).entries.at(0u);
        ARIADNE_TESTING_REQUIRE(entry.result.has_value());
        ARIADNE_TESTING_PROVE(entry.result->kind == Evolver::StepKind::BLOCKED);
        const auto view = result.history().genealogy();
        ARIADNE_TESTING_REQUIRE(view.has_value());
        const auto local = view->local_result(view->roots().front());
        ARIADNE_TESTING_REQUIRE(local.has_value());
        ARIADNE_TESTING_PROVE(local->stop_reason == GenealogyStopReason::BLOCKED);
        ARIADNE_TESTING_PROVE(entry.result->successors.empty());
        ARIADNE_TESTING_PROVE(tree.history.metadata(root).complete());
        const auto projected = run.project_orbit();
        ARIADNE_TESTING_REQUIRE(projected.number_of_trajectories() == 1u);
        ARIADNE_TESTING_PROVE(projected.trajectory(0u).blocked);
        ARIADNE_TESTING_EXPECT_EQUAL(projected.trajectory(0u).points.size(), 1u);
    }
};

} // namespace

int main(int argc, char** argv) {
    ARIADNE_TESTING_SUITE("test_hybrid_discrete_time_approximate_evolver");
    ARIADNE_TESTING_ADD_TEST(TestHybridDiscreteTimeApproximateEvolver, test_genealogical_frontier_and_projection);
    ARIADNE_TESTING_ADD_TEST(TestHybridDiscreteTimeApproximateEvolver, test_multiple_activations_continue_as_separate_paths);
    ARIADNE_TESTING_ADD_TEST(TestHybridDiscreteTimeApproximateEvolver, test_urgent_blocks_progression_and_takes_one_tick);
    ARIADNE_TESTING_ADD_TEST(TestHybridDiscreteTimeApproximateEvolver, test_initial_bisection_and_explicit_path_budget);
    ARIADNE_TESTING_ADD_TEST(TestHybridDiscreteTimeApproximateEvolver, test_inclusion_input_sampling_and_transition_from_prestate);
    ARIADNE_TESTING_ADD_TEST(TestHybridDiscreteTimeApproximateEvolver, test_inclusion_auxiliary_guard_invariant_and_reset_share_current_input);
    ARIADNE_TESTING_ADD_TEST(TestHybridDiscreteTimeApproximateEvolver, test_blocked_paths_are_not_erased);
    return Testing::run_logging_suite(ariadne_test_suite, argc, argv);
}
