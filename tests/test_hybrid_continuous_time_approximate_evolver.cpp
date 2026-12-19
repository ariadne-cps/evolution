/***************************************************************************
 *            test_hybrid_continuous_time_approximate_evolver.cpp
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

/** @file tests/test_hybrid_continuous_time_approximate_evolver.cpp
 *  @brief Test hybrid evolver behavior and numerical invariants.
 */

#include <cmath>
#include <sstream>
#include <type_traits>
#include <vector>

#include "evolution/hybrid_bounded_constraint_set.hpp"
#include "evolution/hybrid_continuous_time_approximate_evolver.hpp"
#include "evolution/hybrid_orbit.hpp"
#include "evolution/hybrid_time.hpp"
#include "log_verbosity_scope.hpp"
#include "logging/test_runner.hpp"
#include "system/hybrid_automata.hpp"

#include "ariadne-testing.hpp"
using namespace Ariadne;

// A valid progress predicate supplied through the supported automaton interface.
// ContinuousTimeHybridAutomaton's convenience invariant builder currently selects INVARIANT.
class ProgressAutomaton : public ContinuousTimeHybridAutomaton {
  public:
    ProgressAutomaton* clone() const override { return new ProgressAutomaton(*this); }
    EventKind event_kind(DiscreteLocation location, DiscreteEvent event) const override {
        auto kind = ContinuousTimeHybridAutomaton::event_kind(location, event);
        return kind == EventKind::INVARIANT ? EventKind::PROGRESS : kind;
    }
};

class TestHybridContinuousTimeApproximateEvolver : public Ariadne::Testing::ContextFixture {
  public:
    using Ariadne::Testing::ContextFixture::ContextFixture;

    RealVariable x{"x"}, y{"y"}, z{"z"};
    DiscreteLocation q{1}, target{2};
    DiscreteEvent jump{"jump"};
    using PointType = HybridContinuousTimeEvolver<ApproximateTag>::HybridApproximatePointType;
    using PointList = HybridContinuousTimeEvolver<ApproximateTag>::HybridApproximateListPointType;
    PointType point(double xv = 0.0) const {
        return PointType(q, RealSpace({x, y}), FloatDPApproximationPoint({ExactDouble(xv), 2.0_x}, dp));
    }
    Void expect_endpoint(const HybridInterpolatedCurve& curve, double time, double xv, double yv, double zv) {
        const auto& endpoint = curve.euclidean_set().end();
        ARIADNE_TESTING_PROVE(std::abs(endpoint->first.get_d() - time) < 1e-12);
        const auto& values = endpoint->second;
        ARIADNE_TESTING_PROVE(std::abs(values[curve.space()[x]].raw().get_d() - xv) < 1e-12);
        ARIADNE_TESTING_PROVE(std::abs(values[curve.space()[y]].raw().get_d() - yv) < 1e-12);
        ARIADNE_TESTING_PROVE(std::abs(values[curve.space()[z]].raw().get_d() - zv) < 1e-12);
    }
    ContinuousTimeHybridAutomaton flow_system() const {
        ContinuousTimeHybridAutomaton system;
        system.new_mode(q, {dot(x) = 1, dot(y) = 0}, {let(z) = x + 2 * y});
        return system;
    }

  public:
    Void test_labelled_flow() {
        HybridContinuousTimeEvolver<ApproximateTag> evolver(flow_system());
        evolver.configuration().set_step_size(0.25);
        PointType reordered(q, RealSpace({y, x}), FloatDPApproximationPoint({2.0_x, 0.0_x}, dp));
        HybridRealPoint real(q, RealSpace({x, y}), RealPoint({Real(0), Real(2)}));
        auto single = evolver.orbit(point(), HybridTime(1.0_x, 3));
        ARIADNE_TESTING_PROVE(single.semantics() == Semantics::NONE);
        auto permuted = evolver.orbit(reordered, HybridTime(1.0_x, 3));
        auto from_real = evolver.orbit(real, HybridTime(1.0_x, 3));
        expect_endpoint(single.curves()[0], 1.0, 1.0, 2.0, 5.0);
        expect_endpoint(permuted.curves()[0], 1.0, 1.0, 2.0, 5.0);
        expect_endpoint(from_real.curves()[0], 1.0, 1.0, 2.0, 5.0);
        auto list = evolver.orbit(PointList{point(), reordered}, HybridTime(1.0_x, 3));
        ARIADNE_TESTING_PROVE(list.semantics() == Semantics::NONE);
        ARIADNE_TESTING_EXPECT_EQUAL(list.number_of_trajectories(), 2u);
        expect_endpoint(list.curves(0)[0], 1.0, 1.0, 2.0, 5.0);
        expect_endpoint(list.curves(1)[0], 1.0, 1.0, 2.0, 5.0);
        HybridTerminationCriterion no_phantom_event(Real(1), Integer(3), Set<DiscreteEvent>{DiscreteEvent()});
        auto fresh = evolver.orbit(PointList{point()}, no_phantom_event);
        expect_endpoint(fresh.curves(0u)[0], 1.0, 1.0, 2.0, 5.0);
        auto none = evolver.orbit(PointList{}, HybridTime(1.0_x, 3));
        ARIADNE_TESTING_EXPECT_EQUAL(none.number_of_trajectories(), 0u);
        auto zero = evolver.orbit(point(), HybridTime(0.0_x, 3));
        expect_endpoint(zero.curves()[0], 0.0, 0.0, 2.0, 4.0);
        ARIADNE_TESTING_EXPECT_EXCEPTION(evolver.configuration().set_step_size(0.0));
        ARIADNE_TESTING_EXPECT_EXCEPTION(evolver.configuration().set_step_size(-0.25));
        const auto& configured = evolver;
        ARIADNE_TESTING_EXPECT_EQUAL(configured.configuration().step_size().raw().get_d(), 0.25);
    }
    Void test_genealogical_flow_and_reset() {
        using Evolver = HybridContinuousTimeEvolver<ApproximateTag>;
        using Kind = Evolver::StepKind;
        static_assert(std::is_same_v<decltype(Evolver::StepResult::successors),
                                     std::vector<Evolver::Checkpoint>>);
        static_assert(std::is_same_v<decltype(Evolver::CommittedResult::successors),
                                     std::vector<EvolutionCheckpointId>>);
        auto system = flow_system();
        system.new_mode(target, {dot(x) = 0, dot(y) = 0}, {let(z) = x + 2 * y});
        system.new_transition(q, jump, target, {next(x) = 0, next(y) = y}, x >= Real(1 / 4_q), EventKind::URGENT);
        Evolver evolver(system);
        evolver.configuration().set_step_size(0.25);
        HybridTerminationCriterion stop(Real(1), Integer(3), Set<DiscreteEvent>{jump});
        const auto run = evolver.evolution_history(point(), stop);
        ARIADNE_TESTING_PROVE(run.semantics() == Semantics::NONE);
        ARIADNE_TESTING_PROVE(run.time_domain_type() == TimeDomainType::CONTINUOUS);
        ARIADNE_TESTING_REQUIRE(run.forest.roots.size() == 1u);
        const auto& tree = run.forest.roots.at(0u);
        const auto root = tree.history.root().value();
        const auto& prefix = tree.history.object(root).entries;
        ARIADNE_TESTING_REQUIRE(prefix.size() == 3u);
        ARIADNE_TESTING_PROVE(tree.history.metadata(root).complete());
        for (SizeType i = 0u; i != 2u; ++i) {
            ARIADNE_TESTING_REQUIRE(prefix[i].result.has_value());
            ARIADNE_TESTING_PROVE(prefix[i].result->kind == Kind::FLOW);
            ARIADNE_TESTING_REQUIRE(prefix[i].result->numerical_duration.has_value());
            ARIADNE_TESTING_EXPECT_EQUAL(prefix[i].result->numerical_duration->get_d(), 0.25);
            ARIADNE_TESTING_EXPECT_EQUAL(prefix[i].result->inputs.size(), 0u);
            ARIADNE_TESTING_REQUIRE(prefix[i].result->successors.size() == 1u);
            const auto id = prefix[i].result->successors.front();
            ARIADNE_TESTING_PROVE(id == (EvolutionCheckpointId{root, i + 1u}));
            ARIADNE_TESTING_PROVE(&tree.history.object(id.trajectory).entries.at(id.entry).work == &prefix[i + 1u].work);
            ARIADNE_TESTING_REQUIRE(prefix[i + 1u].origin.has_value());
            ARIADNE_TESTING_EXPECT_EQUAL(prefix[i + 1u].origin->entry, i);
            ARIADNE_TESTING_EXPECT_EQUAL(prefix[i + 1u].origin->successor, 0u);
            ARIADNE_TESTING_REQUIRE(prefix[i].result->duration.has_value());
            ARIADNE_TESTING_PROVE(same(prefix[i + 1u].work.time.continuous_time() -
                                           prefix[i].work.time.continuous_time(),
                                       *prefix[i].result->duration));
        }
        const auto& before = prefix.back();
        ARIADNE_TESTING_REQUIRE(before.result.has_value());
        ARIADNE_TESTING_PROVE(before.result->kind == Kind::RESET);
        ARIADNE_TESTING_REQUIRE(before.result->event.has_value());
        ARIADNE_TESTING_PROVE(*before.result->event == jump);
        ARIADNE_TESTING_PROVE(!before.result->duration.has_value());
        const auto children = tree.history.children(root);
        ARIADNE_TESTING_REQUIRE(children.size() == 1u);
        const auto child = children[0u];
        ARIADNE_TESTING_REQUIRE(before.result->successors.size() == 1u);
        ARIADNE_TESTING_PROVE(before.result->successors.front() == (EvolutionCheckpointId{child, 0u}));
        ARIADNE_TESTING_PROVE(!before.result->numerical_duration.has_value());
        const auto& metadata = tree.history.metadata(child);
        ARIADNE_TESTING_REQUIRE(metadata.origin.has_value());
        ARIADNE_TESTING_EXPECT_EQUAL(metadata.origin->entry, 2u);
        ARIADNE_TESTING_EXPECT_EQUAL(metadata.origin->successor, 0u);
        ARIADNE_TESTING_PROVE(metadata.complete());
        const auto& suffix = tree.history.object(child).entries;
        ARIADNE_TESTING_REQUIRE(suffix.size() == 1u && suffix[0u].result.has_value());
        const auto& after = suffix[0u];
        ARIADNE_TESTING_PROVE(after.result->kind == Kind::TERMINATING_EVENT);
        ARIADNE_TESTING_PROVE(after.result->successors.empty());
        ARIADNE_TESTING_PROVE(same(before.work.time.continuous_time(), after.work.time.continuous_time()));
        ARIADNE_TESTING_PROVE(same(before.work.time.continuous_time(), Real(0.5_x)));
        ARIADNE_TESTING_PROVE(same(after.work.time.continuous_time(), Real(0.5_x)));
        ARIADNE_TESTING_EXPECT_EQUAL(after.work.time.discrete_time(), before.work.time.discrete_time() + Integer(1));
        ARIADNE_TESTING_EXPECT_EQUAL(after.work.continuous_step, before.work.continuous_step);
        ARIADNE_TESTING_PROVE(before.work.point.location() == q);
        ARIADNE_TESTING_PROVE(after.work.point.location() == target);
        auto single = run.project_orbit(0u);
        ARIADNE_TESTING_EXPECT_EQUAL(single.size(), 2u);
        expect_endpoint(single.curves()[0], 0.5, 0.5, 2.0, 4.5);
        expect_endpoint(single.curves()[1], 0.5, 0.0, 2.0, 4.0);
        ARIADNE_TESTING_PROVE(!single.has_history());
        auto retained = evolver.orbit(point(), stop);
        ARIADNE_TESTING_PROVE(retained.has_history());
        ARIADNE_TESTING_PROVE(retained.semantics() == Semantics::NONE);
        ARIADNE_TESTING_PROVE(retained.time_domain_type() == TimeDomainType::CONTINUOUS);
        const auto native = retained.history().get<Evolver::EvolutionRun>();
        ARIADNE_TESTING_REQUIRE(native != nullptr);
        ARIADNE_TESTING_EXPECT_EQUAL(native->forest.roots.size(), 1u);
        ARIADNE_TESTING_PROVE(retained.history().get<int>() == nullptr);
        const auto view = retained.history().genealogy();
        ARIADNE_TESTING_REQUIRE(view.has_value());
        view->validate_structure();
        ARIADNE_TESTING_REQUIRE(!view->roots().empty());
        const auto observed_root = view->roots().front();
        const auto observation = view->observation(observed_root);
        const auto& observed_work = native->forest.roots.at(observed_root.root_index).history.object(observed_root.native.trajectory).entries.front().work;
        ARIADNE_TESTING_PROVE(observation.state_kind == GenealogyStateKind::HYBRID_SAMPLE);
        ARIADNE_TESTING_PROVE(observation.clock_kind == GenealogyClockKind::HYBRID_TIME);
        ARIADNE_TESTING_PROVE(observation.state.get<decltype(observed_work.point)>().get() == &observed_work.point);
        ARIADNE_TESTING_PROVE(observation.clock.get<HybridTime>().get() == &observed_work.time);
        const auto observed_local = view->local_result(observed_root);
        ARIADNE_TESTING_REQUIRE(observed_local.has_value());
        ARIADNE_TESTING_PROVE(observed_local->successor_count.has_value());
        ARIADNE_TESTING_PROVE(observed_local->contributions.empty());
        std::size_t flows = 0u, resets = 0u;
        view->visit_checkpoints([&](const GenealogyCheckpoint& checkpoint) {
            const auto& history = native->forest.roots.at(checkpoint.id.root_index).history;
            const auto& producer = history.object(checkpoint.id.native.trajectory).entries.at(checkpoint.id.native.entry);
            ARIADNE_TESTING_REQUIRE(producer.result.has_value());
            const auto local = view->local_result(checkpoint.id);
            ARIADNE_TESTING_REQUIRE(local.has_value());
            if (producer.result->kind == Kind::FLOW || producer.result->kind == Kind::RESET)
                ARIADNE_TESTING_PROVE(local->stop_reason == GenealogyStopReason::NONE);
            if (producer.result->kind == Kind::TIME_HORIZON)
                ARIADNE_TESTING_PROVE(local->stop_reason == GenealogyStopReason::TIME_LIMIT);
            ARIADNE_TESTING_PROVE(local->stop_reason != GenealogyStopReason::UNKNOWN);
            const auto edges = view->successors(checkpoint.id);
            ARIADNE_TESTING_REQUIRE(edges.size() == producer.result->successors.size());
            for (std::size_t ordinal = 0u; ordinal != edges.size(); ++ordinal) {
                const auto& edge = edges[ordinal];
                const auto id = producer.result->successors[ordinal];
                ARIADNE_TESTING_EXPECT_EQUAL(edge.target.root_index, checkpoint.id.root_index);
                ARIADNE_TESTING_PROVE(edge.target.native == id);
                ARIADNE_TESTING_PROVE(edge.operation == producer.result->genealogy_operation(ordinal));
                const auto& destination = history.object(id.trajectory).entries.at(id.entry);
                const auto observed = view->observation(edge.target);
                ARIADNE_TESTING_PROVE(observed.state.get<decltype(destination.work.point)>().get() == &destination.work.point);
                ARIADNE_TESTING_PROVE(observed.clock.get<HybridTime>().get() == &destination.work.time);
                if (producer.result->kind == Kind::FLOW) {
                    ++flows;
                    ARIADNE_TESTING_PROVE(edge.operation == GenealogyOperation::PROGRESSION);
                    ARIADNE_TESTING_PROVE(id.trajectory == checkpoint.id.native.trajectory);
                    ARIADNE_TESTING_EXPECT_EQUAL(destination.work.continuous_step, producer.work.continuous_step + 1u);
                    ARIADNE_TESTING_EXPECT_EQUAL(destination.work.time.discrete_time(), producer.work.time.discrete_time());
                } else {
                    ++resets;
                    ARIADNE_TESTING_PROVE(producer.result->kind == Kind::RESET);
                    ARIADNE_TESTING_PROVE(edge.operation == GenealogyOperation::TRANSITION);
                    ARIADNE_TESTING_PROVE(history.parent(id.trajectory) == checkpoint.id.native.trajectory);
                    ARIADNE_TESTING_REQUIRE(producer.result->event.has_value());
                    ARIADNE_TESTING_PROVE(*producer.result->event == jump);
                    ARIADNE_TESTING_PROVE(same(destination.work.time.continuous_time(), producer.work.time.continuous_time()));
                    ARIADNE_TESTING_EXPECT_EQUAL(destination.work.time.discrete_time(), producer.work.time.discrete_time() + Integer(1));
                    ARIADNE_TESTING_EXPECT_EQUAL(destination.work.continuous_step, producer.work.continuous_step);
                }
            }
        });
        ARIADNE_TESTING_EXPECT_EQUAL(flows, 2u);
        ARIADNE_TESTING_EXPECT_EQUAL(resets, 1u);
        const auto copy = retained;
        ARIADNE_TESTING_PROVE(copy.history().get<Evolver::EvolutionRun>() == native);
        ARIADNE_TESTING_PROVE(&copy.curves() == &retained.curves());
        ARIADNE_TESTING_EXPECT_EQUAL(copy.size(), 2u);
        expect_endpoint(copy.curves()[0], 0.5, 0.5, 2.0, 4.5);
        expect_endpoint(copy.curves()[1], 0.5, 0.0, 2.0, 4.0);
        ARIADNE_TESTING_EXPECT_EXCEPTION(retained.insert(HybridTime(0.75_x, 1), point()));
        retained = run.project_orbit(0u);
        ARIADNE_TESTING_PROVE(!retained.has_history());
        ARIADNE_TESTING_EXPECT_EQUAL(copy.size(), 2u);

        const auto multiple = evolver.evolution_history(PointList{point(), point()}, HybridTime(0.875_x, 3));
        ARIADNE_TESTING_REQUIRE(multiple.forest.roots.size() == 2u);
        auto projected = multiple.project_orbit();
        for (SizeType i = 0u; i != 2u; ++i) {
            const auto& path = multiple.forest.roots[i];
            const auto& last_id = path.publication_order.back();
            const auto& last = path.history.object(last_id.trajectory).entries.at(last_id.entry);
            ARIADNE_TESTING_REQUIRE(last.result.has_value());
            ARIADNE_TESTING_PROVE(last.result->kind == Kind::TIME_HORIZON);
            ARIADNE_TESTING_REQUIRE(projected.size(i) == 2u);
            const auto& curves = projected.curves(static_cast<Nat>(i));
            ARIADNE_TESTING_PROVE(curves[0u].location() == q);
            ARIADNE_TESTING_PROVE(curves[1u].location() == target);
            expect_endpoint(curves[0u], 0.5, 0.5, 2.0, 4.5);
            expect_endpoint(curves[1u], 0.875, 0.0, 2.0, 4.0);
            const auto& prev_id = path.publication_order[path.publication_order.size() - 2u];
            const auto& prev = path.history.object(prev_id.trajectory).entries.at(prev_id.entry);
            ARIADNE_TESTING_REQUIRE(prev.result.has_value() && prev.result->numerical_duration.has_value());
            ARIADNE_TESTING_EXPECT_EQUAL(prev.result->numerical_duration->get_d(), 0.125);
        }
        auto retained_list = evolver.orbit(PointList{point(), point()}, HybridTime(0.875_x, 3));
        ARIADNE_TESTING_PROVE(retained_list.has_history());
        const auto native_list = retained_list.history().get<Evolver::EvolutionRun>();
        ARIADNE_TESTING_REQUIRE(native_list != nullptr);
        ARIADNE_TESTING_EXPECT_EQUAL(native_list->forest.roots.size(), 2u);
        const auto list_copy = retained_list;
        ARIADNE_TESTING_EXPECT_EQUAL(list_copy.number_of_trajectories(), 2u);
        for (Nat i = 0u; i != 2u; ++i) {
            ARIADNE_TESTING_PROVE(&list_copy.curves(i) == &retained_list.curves(i));
            expect_endpoint(list_copy.curves(i)[1], 0.875, 0.0, 2.0, 4.0);
        }
        ARIADNE_TESTING_EXPECT_EXCEPTION(retained_list.insert(HybridTime(1.0_x, 1), point(), 0u));
        ARIADNE_TESTING_EXPECT_EXCEPTION(evolver.evolution_history(PointList{point(), point()}, stop).into_single_orbit());
        const auto empty_retained = evolver.evolution_history(PointList{}, stop).into_orbit();
        ARIADNE_TESTING_PROVE(empty_retained.has_history());
        ARIADNE_TESTING_EXPECT_EQUAL(empty_retained.number_of_trajectories(), 0u);
        ARIADNE_TESTING_EXPECT_EXCEPTION(evolver.evolution_history(PointList{}, stop).into_single_orbit());
        const auto jump_limited = evolver.evolution_history(point(), HybridTime(1.0_x, 1));
        const auto& limited = jump_limited.forest.roots[0u];
        const auto last_id = limited.publication_order.back();
        const auto& last = limited.history.object(last_id.trajectory).entries.at(last_id.entry);
        ARIADNE_TESTING_REQUIRE(last.result.has_value());
        ARIADNE_TESTING_PROVE(last.result->kind == Kind::JUMP_LIMIT);
        const auto empty = evolver.evolution_history(PointList{}, HybridTime(1.0_x, 3));
        ARIADNE_TESTING_PROVE(empty.forest.roots.empty());
        ARIADNE_TESTING_EXPECT_EQUAL(empty.project_orbit().number_of_trajectories(), 0u);
    }

    Void test_transitions_and_termination() {
        auto system = flow_system();
        system.new_mode(target, {dot(x) = 0, dot(y) = 0}, {let(z) = x + 2 * y});
        system.new_transition(q, jump, target, {next(x) = 0, next(y) = y}, x >= Real(1 / 4_q), EventKind::URGENT);
        HybridContinuousTimeEvolver<ApproximateTag> evolver(system);
        evolver.configuration().set_step_size(0.25);
        for (unsigned verbosity: {0u, 100u}) {
            LogVerbosityScope logging(verbosity);
            HybridTerminationCriterion stop(Real(1), Integer(3), Set<DiscreteEvent>{jump});
            auto single = evolver.orbit(point(), stop);
            ARIADNE_TESTING_EXPECT_EQUAL(single.size(), 2u);
            ARIADNE_TESTING_EXPECT_EQUAL(single.curves()[1].location(), target);
            expect_endpoint(single.curves()[0], 0.5, 0.5, 2.0, 4.5);
            expect_endpoint(single.curves()[1], 0.5, 0.0, 2.0, 4.0);
            auto multiple = evolver.orbit(PointList{point()}, stop);
            ARIADNE_TESTING_EXPECT_EQUAL(multiple.size(0u), 2u);
            expect_endpoint(multiple.curves(0u)[1], 0.5, 0.0, 2.0, 4.0);
            auto continued = evolver.orbit(point(), HybridTime(1.0_x, 3));
            expect_endpoint(continued.curves()[1], 1.0, 0.0, 2.0, 4.0);
            auto continued_list = evolver.orbit(PointList{point()}, HybridTime(1.0_x, 3));
            expect_endpoint(continued_list.curves(0u)[1], 1.0, 0.0, 2.0, 4.0);
        }
    }
    Void test_invariant_and_progress_stopping() {
        for (EventKind kind: {EventKind::INVARIANT, EventKind::PROGRESS}) {
            auto base = flow_system();
            DiscreteEvent block("block");
            base.new_invariant(q, x <= 1, block);
            ProgressAutomaton progress;
            progress.new_mode(q, {dot(x) = 1, dot(y) = 0}, {let(z) = x + 2 * y});
            progress.new_invariant(q, x <= 1, block);
            HybridContinuousTimeEvolver<ApproximateTag> evolver(kind == EventKind::INVARIANT
                                                                    ? static_cast<const ContinuousTimeHybridAutomatonInterface&>(base)
                                                                    : static_cast<const ContinuousTimeHybridAutomatonInterface&>(progress));
            for (unsigned verbosity: {0u, 100u}) {
                LogVerbosityScope logging(verbosity);
                auto stopped = evolver.orbit(point(2.0), HybridTime(1.0_x, 3));
                ARIADNE_TESTING_EXPECT_EQUAL(stopped.curve(0u).size(), 1u);
                expect_endpoint(stopped.curves()[0], 0.0, 2.0, 2.0, 6.0);
                auto stopped_list = evolver.orbit(PointList{point(2.0)}, HybridTime(1.0_x, 3));
                ARIADNE_TESTING_EXPECT_EQUAL(stopped_list.curve(0u, 0u).size(), 1u);
                const auto run = evolver.evolution_history(point(2.0), HybridTime(1.0_x, 3));
                const auto& tree = run.forest.roots.at(0u);
                const auto& entries = tree.history.object(tree.history.root().value()).entries;
                ARIADNE_TESTING_REQUIRE(entries.size() == 1u && entries[0u].result.has_value());
                ARIADNE_TESTING_PROVE(entries[0u].result->kind == HybridContinuousTimeEvolver<ApproximateTag>::StepKind::INVARIANT_OR_PROGRESS);
                auto valid = evolver.orbit(point(), HybridTime(0.5_x, 3));
                expect_endpoint(valid.curves()[0], 0.5, 0.5, 2.0, 4.5);
            }
        }
    }
    Void test_box_sampling() {
        auto system = flow_system();
        HybridContinuousTimeEvolver<ApproximateTag> evolver(system);
        HybridUpperBox box(q, RealSpace({
                                  x, y
        }),
                           UpperBoxType({{0, 1}, {1, 2}}));
        auto default_orbit = evolver.orbit(
            box, q, system.state_space(), HybridTime(0.0_x, 3));
        ARIADNE_TESTING_EXPECT_EQUAL(default_orbit.number_of_trajectories(), 1u);

        evolver.configuration().set_sampling_counts(SamplingCounts{
            {x, 3u},
            {y, 2u}
        });
        auto sampled = evolver.orbit(box, q, system.state_space(), HybridTime(0.0_x, 3));
        ARIADNE_TESTING_EXPECT_EQUAL(sampled.number_of_trajectories(), 6u);
        for (SizeType i = 0u; i < sampled.number_of_trajectories(); ++i) {
            const auto p = sampled.curve(static_cast<Nat>(i), 0u).begin()->second;
            ARIADNE_TESTING_PROVE(p[0].raw().get_d() >= 0.0 && p[0].raw().get_d() <= 1.0);
            ARIADNE_TESTING_PROVE(p[1].raw().get_d() >= 1.0 && p[1].raw().get_d() <= 2.0);
        }

        HybridUpperBox flat(q, RealSpace({
                                   x, y
        }),
                            UpperBoxType({{0, 0}, {1, 2}}));
        auto flat_orbit = evolver.orbit(flat, q, system.state_space(), HybridTime(0.0_x, 3));
        ARIADNE_TESTING_EXPECT_EQUAL(flat_orbit.number_of_trajectories(), 2u);
        evolver.configuration().clear_sampling_counts();
        auto singleton = evolver.orbit(
            HybridBoundedConstraintSet(q, {x == 0, y == 2}), HybridTime(0.0_x, 3));
        ARIADNE_TESTING_EXPECT_EQUAL(singleton.number_of_trajectories(), 1u);
        expect_endpoint(singleton.curves(0u)[0], 0.0, 0.0, 2.0, 4.0);
        ARIADNE_TESTING_EXPECT_EXCEPTION(evolver.configuration().set_sampling_count(x, 0u));
    }
};

int main(int argc, char* argv[]) {
    ARIADNE_TESTING_SUITE("test_hybrid_continuous_time_approximate_evolver");
    ARIADNE_TESTING_ADD_TEST(TestHybridContinuousTimeApproximateEvolver, test_labelled_flow);
    ARIADNE_TESTING_ADD_TEST(TestHybridContinuousTimeApproximateEvolver, test_genealogical_flow_and_reset);
    ARIADNE_TESTING_ADD_TEST(TestHybridContinuousTimeApproximateEvolver, test_transitions_and_termination);
    ARIADNE_TESTING_ADD_TEST(TestHybridContinuousTimeApproximateEvolver, test_invariant_and_progress_stopping);
    ARIADNE_TESTING_ADD_TEST(TestHybridContinuousTimeApproximateEvolver, test_box_sampling);
    return Ariadne::Testing::run_logging_suite(ariadne_test_suite, argc, argv);
}
