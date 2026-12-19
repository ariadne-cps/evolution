/***************************************************************************
 *            test_continuous_time_approximate_evolver.cpp
 *
 *  Copyright  2006-20  Luca Geretti, Mirko Albanese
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

/** @file tests/test_continuous_time_approximate_evolver.cpp
 *  @brief Test vector field evolver behavior and numerical invariants.
 */

#include <cmath>
#include <fstream>
#include <iostream>
#include <sstream>
#include <type_traits>
#include <vector>

#include "algebra/algebra.hpp"
#include "algebra/matrix.hpp"
#include "algebra/vector.hpp"
#include "drawing/labelled_figure.hpp"
#include "evolution/continuous_time_approximate_evolver.hpp"
#include "evolution/enclosure.hpp"
#include "evolution/orbit.hpp"
#include "function/constraint.hpp"
#include "function/function.hpp"
#include "geometry/box.hpp"
#include "integration/integrator.hpp"
#include "log_verbosity_scope.hpp"
#include "logging/test_runner.hpp"
#include "numeric/rational.hpp"
#include "set/list_set.hpp"
#include "utility/tuple.hpp"

#include "ariadne-testing.hpp"
#include "expression-set/expression_set.hpp"

using namespace Ariadne;
using namespace std;

class TestContinuousTimeApproximateEvolver : public Ariadne::Testing::ContextFixture {
  public:
    using Ariadne::Testing::ContextFixture::ContextFixture;

  public:
    Void test_linear_flow_and_input_labels() {
        using Evolver = ContinuousTimeEvolver<ApproximateTag>;
        static_assert(std::is_same_v<decltype(Evolver::StepResult::successors),
                                     std::vector<Evolver::Checkpoint>>);
        static_assert(std::is_same_v<decltype(Evolver::CommittedResult::successors),
                                     std::vector<EvolutionCheckpointId>>);
        RealVariable x("x"), y("y"), z("z"), missing("missing");
        OrdinaryDifferentialAlgebraicEquation field({dot(x) = 1, dot(y) = 0}, {let(z) = x + 2 * y});
        ContinuousTimeEvolver<ApproximateTag> evolver(field);
        evolver.configuration().set_step_size(0.25);
        using PointType = ContinuousTimeEvolver<ApproximateTag>::ApproximatePointType;
        using Points = ContinuousTimeEvolver<ApproximateTag>::ApproximateListPointType;
        PointType start(RealSpace({x, y}), FloatDPApproximationPoint({0.0_x, 2.0_x}, dp));
        PointType reordered(RealSpace({y, x}), FloatDPApproximationPoint({2.0_x, 0.0_x}, dp));
        for (unsigned verbosity: {0u, 100u}) {
            LogVerbosityScope logging(verbosity);
            auto orbit = evolver.orbit(Points{start, reordered}, Real(1));
            ARIADNE_TESTING_EXPECT_EQUAL(orbit.curves().size(), 2u);
            for (const auto& curve: orbit.curves()) {
                const auto& endpoint = curve.end();
                ARIADNE_TESTING_EXPECT_EQUAL(endpoint->first.get_d(), 1.0);
                ARIADNE_TESTING_PROVE(std::abs(endpoint->second[curve.space()[x]].raw().get_d() - 1.0) < 1e-12);
                ARIADNE_TESTING_PROVE(std::abs(endpoint->second[curve.space()[y]].raw().get_d() - 2.0) < 1e-12);
                ARIADNE_TESTING_PROVE(std::abs(endpoint->second[curve.space()[z]].raw().get_d() - 5.0) < 1e-12);
            }
        }
        const auto run = evolver.evolution_history(Points{start, reordered}, Real(0.625_x));
        ARIADNE_TESTING_PROVE(run.semantics() == Semantics::NONE);
        ARIADNE_TESTING_PROVE(run.time_domain_type() == TimeDomainType::CONTINUOUS);
        ARIADNE_TESTING_REQUIRE(run.forest.roots.size() == 2u);
        auto projected = run.project_orbit();
        ARIADNE_TESTING_REQUIRE(projected.curves().size() == 2u);
        for (SizeType i = 0u; i != run.forest.roots.size(); ++i) {
            const auto& tree = run.forest.roots[i];
            const auto root = tree.history.root().value();
            const auto& entries = tree.history.object(root).entries;
            ARIADNE_TESTING_REQUIRE(entries.size() == 4u && tree.publication_order.size() == 4u);
            ARIADNE_TESTING_PROVE(tree.history.children(root).empty());
            ARIADNE_TESTING_PROVE(tree.history.metadata(root).complete());
            ARIADNE_TESTING_EXPECT_EQUAL(tree.history.metadata(root).pending_entries, 0u);
            ARIADNE_TESTING_REQUIRE(projected.curve(i).size() == entries.size());
            const auto& curve = projected.curve(i);
            auto actual = curve.begin();
            for (SizeType j = 0u; j != entries.size(); ++j) {
                const auto& entry = entries[j];
                ARIADNE_TESTING_REQUIRE(entry.result.has_value());
                ARIADNE_TESTING_EXPECT_EQUAL(entry.work.index, j);
                ARIADNE_TESTING_EXPECT_EQUAL(entry.work.time.get_d(), j == 3u ? 0.625 : static_cast<double>(j) * 0.25);
                ARIADNE_TESTING_PROVE(entry.result->inputs.size() == 0u);
                ARIADNE_TESTING_PROVE(entry.result->genealogy_stop_reason() == (j == 3u
                                                                                    ? GenealogyStopReason::HORIZON
                                                                                    : GenealogyStopReason::NONE));
                ARIADNE_TESTING_PROVE(tree.publication_order[j].trajectory == root);
                ARIADNE_TESTING_EXPECT_EQUAL(tree.publication_order[j].entry, j);
                if (j != 0u) {
                    ARIADNE_TESTING_REQUIRE(entry.origin.has_value());
                    ARIADNE_TESTING_EXPECT_EQUAL(entry.origin->entry, j - 1u);
                    ARIADNE_TESTING_EXPECT_EQUAL(entry.origin->successor, 0u);
                } else {
                    ARIADNE_TESTING_PROVE(!entry.origin.has_value());
                }
                if (j != 3u) {
                    ARIADNE_TESTING_REQUIRE(entry.result->duration.has_value());
                    ARIADNE_TESTING_EXPECT_EQUAL(entry.result->duration->get_d(), j == 2u ? 0.125 : 0.25);
                    ARIADNE_TESTING_REQUIRE(entry.result->successors.size() == 1u);
                    const auto successor = entry.result->successors.front();
                    ARIADNE_TESTING_PROVE(successor == (EvolutionCheckpointId{root, j + 1u}));
                    ARIADNE_TESTING_PROVE(&tree.history.object(successor.trajectory).entries.at(successor.entry).work ==
                                          &entries[j + 1u].work);
                    ARIADNE_TESTING_PROVE(entry.result->genealogy_operation(0u) == GenealogyOperation::PROGRESSION);
                    ARIADNE_TESTING_EXPECT_EQUAL(entries[j + 1u].work.time.get_d() - entry.work.time.get_d(),
                                                 entry.result->duration->get_d());
                } else {
                    ARIADNE_TESTING_PROVE(!entry.result->duration.has_value());
                    ARIADNE_TESTING_PROVE(entry.result->successors.empty());
                }
                // Independent analytic solution, including the auxiliary and
                // the truncated last integration step: x=t, y=2, z=t+4.
                const double exact_time = j == 3u ? 0.625 : static_cast<double>(j) * 0.25;
                ARIADNE_TESTING_EXPECT_EQUAL(actual->first.get_d(), exact_time);
                ARIADNE_TESTING_EXPECT_EQUAL(curve.space().dimension(), 3u);
                ARIADNE_TESTING_EXPECT_WITHIN(actual->second[curve.space()[x]].raw().get_d(), exact_time, 1e-12);
                ARIADNE_TESTING_EXPECT_WITHIN(actual->second[curve.space()[y]].raw().get_d(), 2.0, 1e-12);
                ARIADNE_TESTING_EXPECT_WITHIN(actual->second[curve.space()[z]].raw().get_d(), exact_time + 4.0, 1e-12);
                for (SizeType k = 0u; k != entry.work.point.space().dimension(); ++k)
                    ARIADNE_TESTING_EXPECT_EQUAL(actual->second[k].raw().get_d(), entry.work.point[k].raw().get_d());
                if (j + 1u != entries.size())
                    ++actual;
            }
        }
        using NativeRun = ContinuousTimeEvolver<ApproximateTag>::EvolutionRun;
        auto retained = evolver.orbit(Points{start, reordered}, Real(0.625_x));
        ARIADNE_TESTING_PROVE(!projected.has_history());
        ARIADNE_TESTING_PROVE(retained.has_history());
        ARIADNE_TESTING_PROVE(retained.semantics() == Semantics::NONE);
        ARIADNE_TESTING_PROVE(retained.time_domain_type() == TimeDomainType::CONTINUOUS);
        const auto native = retained.history().get<NativeRun>();
        ARIADNE_TESTING_REQUIRE(native != nullptr);
        ARIADNE_TESTING_EXPECT_EQUAL(native->forest.roots.size(), 2u);
        const auto view = retained.history().genealogy();
        ARIADNE_TESTING_REQUIRE(view.has_value());
        view->validate_structure();
        ARIADNE_TESTING_REQUIRE(!view->roots().empty());
        const auto observed_root = view->roots().front();
        const auto observation = view->observation(observed_root);
        const auto& observed_work = native->forest.roots.at(observed_root.root_index).history.object(observed_root.native.trajectory).entries.front().work;
        ARIADNE_TESTING_PROVE(observation.state_kind == GenealogyStateKind::ORDINARY_SAMPLE);
        ARIADNE_TESTING_PROVE(observation.clock_kind == GenealogyClockKind::SAMPLED_TIME);
        ARIADNE_TESTING_PROVE(observation.state.get<decltype(observed_work.point)>().get() == &observed_work.point);
        ARIADNE_TESTING_PROVE(observation.clock.get<FloatDP>().get() == &observed_work.time);
        const auto observed_local = view->local_result(observed_root);
        ARIADNE_TESTING_REQUIRE(observed_local.has_value());
        ARIADNE_TESTING_PROVE(observed_local->successor_count.has_value());
        ARIADNE_TESTING_PROVE(observed_local->contributions.empty());
        view->visit_checkpoints([&](const GenealogyCheckpoint& checkpoint) {
            const auto& tree = native->forest.roots.at(checkpoint.id.root_index).history;
            const auto& source = tree.object(checkpoint.id.native.trajectory).entries.at(checkpoint.id.native.entry);
            ARIADNE_TESTING_REQUIRE(source.result.has_value());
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
                ARIADNE_TESTING_PROVE(observed.clock.get<FloatDP>().get() == &destination.time);
                ARIADNE_TESTING_EXPECT_EQUAL(destination.index, source.work.index + 1u);
            }
        });
        const auto copy = retained;
        ARIADNE_TESTING_PROVE(copy.history().get<NativeRun>() == native);
        ARIADNE_TESTING_PROVE(&copy.curves() == &retained.curves());
        for (SizeType i = 0u; i != copy.curves().size(); ++i) {
            ARIADNE_TESTING_EXPECT_EQUAL(copy.curve(i).size(), projected.curve(i).size());
            auto actual = copy.curve(i).begin();
            auto expected = projected.curve(i).begin();
            for (SizeType j = 0u; j != copy.curve(i).size(); ++j) {
                ARIADNE_TESTING_EXPECT_EQUAL(actual->first.get_d(), expected->first.get_d());
                for (SizeType k = 0u; k != copy.curve(i).space().dimension(); ++k)
                    ARIADNE_TESTING_EXPECT_EQUAL(actual->second[k].raw().get_d(), expected->second[k].raw().get_d());
                if (j + 1u != copy.curve(i).size()) {
                    ++actual;
                    ++expected;
                }
            }
        }
        ARIADNE_TESTING_EXPECT_EXCEPTION(retained.insert(FloatDP(1, dp), start, 0u));
        const auto empty_retained = evolver.evolution_history(Points{}, Real(1)).into_orbit();
        ARIADNE_TESTING_PROVE(empty_retained.has_history());
        ARIADNE_TESTING_PROVE(empty_retained.curves().empty());
        const auto empty_run = evolver.evolution_history(Points{}, Real(1));
        ARIADNE_TESTING_PROVE(empty_run.forest.roots.empty());
        const auto zero_run = evolver.evolution_history(Points{start}, Real(0));
        ARIADNE_TESTING_REQUIRE(zero_run.forest.roots.size() == 1u);
        const auto& zero_tree = zero_run.forest.roots[0u];
        const auto& zero_entries = zero_tree.history.object(zero_tree.history.root().value()).entries;
        ARIADNE_TESTING_REQUIRE(zero_entries.size() == 1u && zero_entries[0u].result.has_value());
        ARIADNE_TESTING_PROVE(!zero_entries[0u].result->duration.has_value());
        ARIADNE_TESTING_PROVE(zero_entries[0u].result->successors.empty());
        ARIADNE_TESTING_EXPECT_EQUAL(evolver.orbit(Points{}, Real(1)).curves().size(), 0u);
        ARIADNE_TESTING_EXPECT_EQUAL(evolver.orbit(Points{start}, Real(0)).curve(0).size(), 1u);
        PointType incompatible(RealSpace({missing, y}), FloatDPApproximationPoint({0.0_x, 2.0_x}, dp));
        ARIADNE_TESTING_EXPECT_EXCEPTION(evolver.orbit(Points{incompatible}, Real(1)));
    }

    Void test_configuration_and_sampling() {
        RealVariable x("x"), y("y"), unknown("unknown");
        OrdinaryDifferentialAlgebraicEquation field({dot(x) = 0, dot(y) = 0});
        ContinuousTimeEvolver<ApproximateTag> evolver(field);
        auto& config = evolver.configuration();
        ARIADNE_TESTING_EXPECT_EXCEPTION(config.set_step_size(0.0));
        ARIADNE_TESTING_EXPECT_EXCEPTION(config.set_step_size(-1.0));
        ARIADNE_TESTING_EXPECT_EXCEPTION(config.set_sampling_count(x, 0u));
        config.set_sampling_count(x, 2u);
        ARIADNE_TESTING_EXPECT_EXCEPTION(config.set_sampling_count(x, 3u));
        ARIADNE_TESTING_EXPECT_EXCEPTION(config.set_sampling_counts(SamplingCounts{
            {x, 0u}
        }));
        ARIADNE_TESTING_EXPECT_EQUAL(config.sampling_counts().size(), 1u);
        config.clear_sampling_counts();
        ARIADNE_TESTING_PROVE(config.sampling_counts().empty());
        config.set_sampling_counts(SamplingCounts{});
        ARIADNE_TESTING_PROVE(config.sampling_counts().empty());
        config.set_sampling_counts(SamplingCounts{
            {x, 2u}
        });
        const auto& configured = evolver;
        ARIADNE_TESTING_EXPECT_EQUAL(configured.configuration().sampling_counts().size(), 1u);
        UpperBoxType box({
            {0, 1},
            {0, 1}
        });
        const auto history = evolver.evolution_history(box, Real(0));
        ARIADNE_TESTING_EXPECT_EQUAL(history.forest.roots.size(), 2u);
        auto divided = evolver.orbit(box, Real(0));
        ARIADNE_TESTING_EXPECT_EQUAL(divided.curves().size(), 2u);
        config.set_sampling_counts(SamplingCounts{
            {unknown, 2u}
        });
        ARIADNE_TESTING_EXPECT_EXCEPTION(evolver.orbit(box, Real(0)));
        config.clear_sampling_counts();
        auto sampled = evolver.orbit(box, Real(0));
        ARIADNE_TESTING_EXPECT_EQUAL(sampled.curves().size(), 1u);
        std::ostringstream description;
        const ConfigurationInterface& base = config;
        description << base;
        ARIADNE_TESTING_PROVE(description.str().find("sampling_counts") != std::string::npos);
    }

    Void test_multiple_trajectories_x() {
        typedef ContinuousTimeEvolver<ApproximateTag>::ApproximateListPointType ListPointType;

        Real mu = Dyadic(0.5_x);
        RealVariable x("x"), y("y"), z("z");

        OrdinaryDifferentialAlgebraicEquation vanderpol({dot(x) = y, dot(y) = mu * (1 - x * x) * y - x}, {let(z) = sqrt(sqr(x) + sqr(y))});
        ARIADNE_TESTING_NOTE(vanderpol);

        RealExpressionBoundedConstraintSet initial_set({-2.0_dec <= x <= -1.5_dec, 0.5_dec <= y <= 1});

        Real time = 1.0_dec;

        ContinuousTimeEvolver<ApproximateTag> evolver(vanderpol);
        evolver.configuration().set_step_size(0.05);

        Nat trajectory_number = 4;

        for (Nat t = 1; t <= trajectory_number; t++) {
            evolver.configuration().set_sampling_count(x, t);
            ARIADNE_TESTING_NOTE(evolver.configuration());

            Orbit<ListPointType> orbit = evolver.orbit(initial_set, time);

            List<LabelledInterpolatedCurve> curves = orbit.curves();

            ARIADNE_TESTING_EXPECT_EQUAL(curves.size(), t);

            evolver.configuration().clear_sampling_counts();
        }
    }

    Void test_multiple_trajectories_xy() {
        typedef ContinuousTimeEvolver<ApproximateTag>::ApproximateListPointType ListPointType;

        Real mu = Dyadic(0.5_x);
        RealVariable x("x"), y("y"), z("z");

        OrdinaryDifferentialAlgebraicEquation vanderpol({dot(x) = y, dot(y) = mu * (1 - x * x) * y - x}, {let(z) = sqrt(sqr(x) + sqr(y))});
        ARIADNE_TESTING_NOTE(vanderpol);

        RealExpressionBoundedConstraintSet initial_set({-2.0_dec <= x <= -1.5_dec, 0.5_dec <= y <= 1});

        Real time = 1.0_dec;

        ContinuousTimeEvolver<ApproximateTag> evolver(vanderpol);
        evolver.configuration().set_step_size(0.05);

        Nat trajectory_number = 4;

        for (Nat first = 1; first <= trajectory_number; first++) {
            for (Nat second = 1; second <= trajectory_number; second++) {
                evolver.configuration().set_sampling_count(x, first);
                evolver.configuration().set_sampling_count(y, second);
                ARIADNE_TESTING_NOTE(evolver.configuration());

                Orbit<ListPointType> orbit = evolver.orbit(initial_set, time);

                List<LabelledInterpolatedCurve> curves = orbit.curves();

                ARIADNE_TESTING_EXPECT_EQUAL(curves.size(), first * second);

                evolver.configuration().clear_sampling_counts();
            }
        }
    }

    Void test_multiple_real_expr_vdp_cycle() {
        typedef ContinuousTimeEvolver<ApproximateTag>::ApproximateListPointType ListPointType;

        Real mu = Dyadic(0.5_x);
        RealVariable x("x"), y("y"), z("z");

        OrdinaryDifferentialAlgebraicEquation vanderpol({dot(x) = y, dot(y) = mu * (1 - x * x) * y - x}, {let(z) = sqrt(sqr(x) + sqr(y))});
        ARIADNE_TESTING_NOTE(vanderpol);

        RealExpressionBoundedConstraintSet initial_set({-2.0_dec <= x <= -1.5_dec, 0.5_dec <= y <= 1});

        Real time = 6.3_dec;

        ContinuousTimeEvolver<ApproximateTag> evolver(vanderpol);
        evolver.configuration().set_step_size(0.05);
        evolver.configuration().set_sampling_count(x, 1);
        evolver.configuration().set_sampling_count(y, 1);

        ARIADNE_TESTING_NOTE(evolver.configuration());

        Orbit<ListPointType> orbit = evolver.orbit(initial_set, time);

        LabelledFigure fig({-2.5_dec <= x <= 2.5_dec, -2.5_dec <= y <= 2.5_dec});
        fig << orbit;
        fig.write("test_real_expr_continuous_time_evolver_xy");

        LabelledFigure fig2({0 <= TimeVariable() <= 6.3_dec, 0 <= z <= 2.5_dec});
        fig2 << orbit;
        fig2.write("test_real_expr_continuous_time_evolver_tz");
    }

    Void test_multiple_real_box_vdp_cycle() {
        typedef ContinuousTimeEvolver<ApproximateTag>::ApproximateListPointType ListPointType;

        Real mu = Dyadic(0.5_x);
        RealVariable x("x"), y("y"), z("z");

        OrdinaryDifferentialAlgebraicEquation vanderpol({dot(x) = y, dot(y) = mu * (1 - x * x) * y - x}, {let(z) = sqrt(sqr(x) + sqr(y))});
        ARIADNE_TESTING_NOTE(vanderpol);

        RealVariablesBox initial_set({-2.0_dec <= x <= -1.5_dec, 0.5_dec <= y <= 1});

        Real time = 6.3_dec;

        ContinuousTimeEvolver<ApproximateTag> evolver(vanderpol);
        evolver.configuration().set_step_size(0.05);
        evolver.configuration().set_sampling_count(x, 1);
        evolver.configuration().set_sampling_count(y, 1);

        ARIADNE_TESTING_NOTE(evolver.configuration());

        Orbit<ListPointType> orbit = evolver.orbit(initial_set, time);

        LabelledFigure fig({-2.5_dec <= x <= 2.5_dec, -3 <= y <= 3});
        fig << orbit;
        fig.write("test_real_box_list_continuous_time_evolver_xy");

        LabelledFigure fig2({0 <= TimeVariable() <= 6.3_dec, 0 <= z <= 2.5_dec});
        fig2 << orbit;
        fig2.write("test_real_box_list_continuous_time_evolver_tz");
    }
};

int main(int argc, const char* argv[]) {
    ARIADNE_TESTING_SUITE("test_continuous_time_approximate_evolver");
    ARIADNE_TESTING_ADD_TEST(TestContinuousTimeApproximateEvolver, test_linear_flow_and_input_labels);
    ARIADNE_TESTING_ADD_TEST(TestContinuousTimeApproximateEvolver, test_configuration_and_sampling);
    ARIADNE_TESTING_ADD_TEST(TestContinuousTimeApproximateEvolver, test_multiple_real_expr_vdp_cycle);
    ARIADNE_TESTING_ADD_TEST(TestContinuousTimeApproximateEvolver, test_multiple_real_box_vdp_cycle);
    ARIADNE_TESTING_ADD_TEST(TestContinuousTimeApproximateEvolver, test_multiple_trajectories_x);
    ARIADNE_TESTING_ADD_TEST(TestContinuousTimeApproximateEvolver, test_multiple_trajectories_xy);
    return Ariadne::Testing::run_logging_suite(ariadne_test_suite, argc, argv);
}
