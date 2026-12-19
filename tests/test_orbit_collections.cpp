/***************************************************************************
 *            test_orbit_collections.cpp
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

/** @file tests/test_orbit_collections.cpp
 *  @brief Test orbit collections behavior and numerical invariants.
 */

#include <memory>
#include <sstream>

#include "drawing/drawer.hpp"
#include "drawing/drawer_manager.hpp"
#include "drawing/labelled_figure.hpp"
#include "evolution/evolution_history.hpp"
#include "evolution/hybrid_orbit.hpp"
#include "evolution/hybrid_time.hpp"
#include "evolution/orbit.hpp"
#include "function/taylor_function.hpp"
#include "logging/test_runner.hpp"
#include "recording_canvas.hpp"
#include "rendering/figure.hpp"

#include "ariadne-testing.hpp"
using namespace Ariadne;

class TestOrbitCollections : public Ariadne::Testing::ContextFixture {
  public:
    using Ariadne::Testing::ContextFixture::ContextFixture;

    RealVariable x{"x"}, y{"y"}, z{"z"};
    RealSpace space{x, y};
    FloatDPApproximationPoint p{
        {1.0_x, 2.0_x},
        dp
    };
    FloatDPApproximationPoint next{
        {3.0_x, 4.0_x},
        dp
    };
    FloatDP time{1.0_x, dp};

  public:
    Void check_endpoint(const InterpolatedCurve& curve, SizeType expected_size) {
        ARIADNE_TESTING_EXPECT_EQUAL(curve.size(), expected_size);
        ARIADNE_TESTING_EXPECT_EQUAL(curve.end()->second[0].raw().get_d(), 3.0);
        ARIADNE_TESTING_EXPECT_EQUAL(curve.end()->second[1].raw().get_d(), 4.0);
    }
    Void test_point_collections() {
        Orbit<FloatDPApproximationPoint> single(p);
        single.insert(time, next);
        check_endpoint(single.curve(), 2u);
        Orbit<List<FloatDPApproximationPoint>> empty(List<FloatDPApproximationPoint>{});
        ARIADNE_TESTING_EXPECT_EQUAL(empty.curves().size(), 0u);
        Orbit<List<FloatDPApproximationPoint>> multiple(List<FloatDPApproximationPoint>{p, next});
        multiple.insert(time, next, 0u);
        check_endpoint(multiple.curve(0), 2u);
        ARIADNE_TESTING_EXPECT_EQUAL(multiple.curves().size(), 2u);
        ARIADNE_TESTING_EXPECT_EQUAL(multiple.curve(1).size(), 1u);
    }
    Void test_labelled_collections() {
        LabelledPoint<FloatDPApproximation> labelled(space, p), end(space, next);
        Orbit<LabelledPoint<FloatDPApproximation>> single(labelled);
        single.insert(time, end);
        check_endpoint(single.curves(), 2u);
        RecordingCanvas canvas;
        single.draw(canvas, Variables2d(x, y));
        ARIADNE_TESTING_PROVE(canvas.primitives > 0u);
        std::unique_ptr<LabelledDrawable2dInterface> copy(single.labelled_clone());
        RecordingCanvas copied;
        copy->draw(copied, Variables2d(x, y));
        ARIADNE_TESTING_EXPECT_EQUAL(copied.primitives, canvas.primitives);
        Orbit<List<LabelledPoint<FloatDPApproximation>>> empty(List<LabelledPoint<FloatDPApproximation>>{});
        ARIADNE_TESTING_EXPECT_EQUAL(empty.curves().size(), 0u);
        empty.draw(canvas, Variables2d(x, y));
        Orbit<List<LabelledPoint<FloatDPApproximation>>> multiple(List<LabelledPoint<FloatDPApproximation>>{labelled, end});
        ARIADNE_TESTING_PROVE(single.semantics() == Semantics::NONE);
        ARIADNE_TESTING_PROVE(multiple.semantics() == Semantics::NONE);
        multiple.insert(time, end, 0u);
        check_endpoint(multiple.curve(0u), 2u);
        ARIADNE_TESTING_EXPECT_EQUAL(multiple.curves().size(), 2u);
        RecordingCanvas drawn;
        multiple.draw(drawn, Variables2d(x, y));
        std::unique_ptr<LabelledDrawable2dInterface> cloned(multiple.labelled_clone());
        RecordingCanvas redrawn;
        cloned->draw(redrawn, Variables2d(x, y));
        ARIADNE_TESTING_PROVE(drawn.primitives > 0u);
        ARIADNE_TESTING_EXPECT_EQUAL(redrawn.primitives, drawn.primitives);
    }
    template<class Shape>
    Void check_filter(const Shape& shape) {
        RecordingCanvas canvas;
        shape.draw(canvas, {DiscreteLocation(9)}, Variables2d(x, y));
        ARIADNE_TESTING_EXPECT_EQUAL(canvas.primitives, 0u);
        shape.draw(canvas, {}, Variables2d(x, z));
        ARIADNE_TESTING_EXPECT_EQUAL(canvas.primitives, 0u);
        shape.draw(canvas, {DiscreteLocation(1)}, Variables2d(x, y));
        ARIADNE_TESTING_PROVE(canvas.primitives > 0u);
        auto count = canvas.primitives;
        shape.draw(canvas, {}, Variables2d(x, y));
        ARIADNE_TESTING_PROVE(canvas.primitives > count);
    }
    Void test_hybrid_collections() {
        HybridApproximatePoint start(DiscreteLocation(1), space, p), end(DiscreteLocation(1), space, next);
        HybridApproximatePoint jump(DiscreteLocation(2), space, p);
        Orbit<HybridApproximatePoint> single(start);
        single.insert(HybridTime(1.0_x, 0), end);
        single.insert(HybridTime(1.0_x, 1), jump);
        ARIADNE_TESTING_EXPECT_EQUAL(single.size(), 2u);
        check_endpoint(single.curve(0u), 2u);
        ARIADNE_TESTING_EXPECT_EQUAL(single.curves()[1].location(), DiscreteLocation(2));
        ARIADNE_TESTING_EXPECT_EXCEPTION(single.insert(HybridTime(1.0_x, -1), end));
        ARIADNE_TESTING_EXPECT_EXCEPTION(single.insert(HybridTime(1.0_x, 3), end));
        check_filter(single);
        Orbit<HybridApproximatePoint> copied(single.curves());
        ARIADNE_TESTING_EXPECT_EQUAL(copied.size(), 2u);
        Orbit<HybridApproximatePoint> empty(List<HybridInterpolatedCurve>{});
        ARIADNE_TESTING_EXPECT_EQUAL(empty.size(), 0u);
        RecordingCanvas blank;
        empty.draw(blank, {}, Variables2d(x, y));
        ARIADNE_TESTING_EXPECT_EQUAL(blank.primitives, 0u);
        std::ostringstream text;
        text << single;
        ARIADNE_TESTING_PROVE(text.str().find("InterpolatedCurve") != std::string::npos);
        Orbit<Vector<HybridApproximatePoint>> multi(Vector<HybridApproximatePoint>{start, end});
        multi.insert(HybridTime(1.0_x, 0), end, 0u);
        multi.insert(HybridTime(1.0_x, 1), jump, 0u);
        ARIADNE_TESTING_EXPECT_EQUAL(multi.size(0u), 2u);
        ARIADNE_TESTING_EXPECT_EQUAL(multi.size(1u), 1u);
        check_endpoint(multi.curve(0u, 0u), 2u);
        ARIADNE_TESTING_EXPECT_EQUAL(multi.curves(0u)[1].location(), DiscreteLocation(2));
        ARIADNE_TESTING_EXPECT_EXCEPTION(multi.insert(HybridTime(1.0_x, -1), end, 0u));
        ARIADNE_TESTING_EXPECT_EXCEPTION(multi.insert(HybridTime(1.0_x, 3), end, 0u));
        check_filter(multi);
        Orbit<Vector<HybridApproximatePoint>> no_points(Vector<HybridApproximatePoint>{});
        no_points.draw(blank, {}, Variables2d(x, y));
        ARIADNE_TESTING_EXPECT_EQUAL(blank.primitives, 0u);
    }
    template<class ES>
    Void check_adjoin(ES const& enclosure) {
        Orbit<ES> orbit(enclosure);
        ARIADNE_TESTING_EXPECT_EQUAL(orbit.initial().dimension(), 2u);
        ARIADNE_TESTING_EXPECT_EQUAL(orbit.reach().size(), 0u);
        ARIADNE_TESTING_EXPECT_EQUAL(orbit.intermediate().size(), 0u);
        ARIADNE_TESTING_EXPECT_EQUAL(orbit.final().size(), 0u);
        orbit.adjoin_reach(enclosure);
        orbit.adjoin_intermediate(enclosure);
        orbit.adjoin_final(enclosure);
        ListSet<ES> sets;
        sets.adjoin(enclosure);
        orbit.adjoin_reach(sets);
        orbit.adjoin_intermediate(sets);
        orbit.adjoin_final(sets);
        ARIADNE_TESTING_EXPECT_EQUAL(orbit.reach().size(), 2u);
        ARIADNE_TESTING_EXPECT_EQUAL(orbit.intermediate().size(), 2u);
        ARIADNE_TESTING_EXPECT_EQUAL(orbit.final().size(), 2u);
        std::ostringstream description;
        description << orbit;
        ARIADNE_TESTING_PROVE(description.str().find("intermediate=") != std::string::npos);
    }
    Void test_ordinary_history_projection() {
        EnclosureConfiguration config(TaylorFunctionFactory(ThresholdSweeper<FloatDP>(dp, 1e-8)));
        const LabelledEnclosure source(ExactBoxType({
                                           {0, 1},
                                           {0, 1}
        }),
                                       space, config);
        const LabelledEnclosure successor(ExactBoxType({
                                              {2, 3},
                                              {0, 1}
        }),
                                          space, config);
        struct Result {
            std::vector<EvolutionContribution<LabelledEnclosure>> contributions;
        };
        EvolutionHistory<LabelledEnclosure, Result> history;
        EvolutionTrajectory<LabelledEnclosure, Result> trajectory;
        trajectory.entries.push_back({source, std::nullopt, Result{{{source, EvolutionSetKind::REACH}, {successor, EvolutionSetKind::INTERMEDIATE}}}});
        trajectory.entries.push_back({
            successor, EvolutionEntryOrigin{0u, 0u},
             std::nullopt
        });
        EvolutionTrajectoryMetadata metadata;
        metadata.pending_entries = 1u;
        const auto root = history.create_root(std::move(trajectory), metadata);
        {
            Orbit<LabelledEnclosure> incomplete(source);
            ARIADNE_TESTING_EXPECT_EXCEPTION(project_evolution_trajectory(incomplete, history.object(root)));
        }
        auto& stored = history.object(root);
        stored.retired_entries.push_back(1u);
        history.metadata(root).pending_entries = 0u;
        stored.entries.push_back({
            successor, EvolutionEntryOrigin{0u, 1u},
             Result{{{successor, EvolutionSetKind::FINAL}}}
        });
        Orbit<LabelledEnclosure> projected(source);
        project_evolution_trajectory(projected, stored);
        ARIADNE_TESTING_EXPECT_EQUAL(projected.reach().size(), 1u);
        ARIADNE_TESTING_EXPECT_EQUAL(projected.intermediate().size(), 1u);
        ARIADNE_TESTING_EXPECT_EQUAL(projected.final().size(), 1u);
        ARIADNE_TESTING_EXPECT_EQUAL(cast_exact_interval(projected.reach()[0u].range_of(RealExpression(x))), ExactIntervalType(0, 1));
        ARIADNE_TESTING_EXPECT_EQUAL(cast_exact_interval(projected.final()[0u].range_of(RealExpression(x))), ExactIntervalType(2, 3));
    }

    Void test_observable_ranges() {
        EnclosureConfiguration config(TaylorFunctionFactory(ThresholdSweeper<FloatDP>(dp, 1e-8)));
        LabelledEnclosure first(ExactBoxType({
                                    {0, 1},
                                    {0, 1}
        }),
                                space, config);
        LabelledEnclosure second(ExactBoxType({
                                     {2, 3},
                                     {0, 1}
        }),
                                 space, config);
        const Orbit<LabelledEnclosure> unspecified(first);
        ARIADNE_TESTING_PROVE(unspecified.time_domain_type() == TimeDomainType::UNSPECIFIED);
        ARIADNE_TESTING_PROVE(unspecified.semantics() == Semantics::NONE);
        const Orbit<LabelledEnclosure> annotated(first, TimeDomainType::CONTINUOUS, Semantics::UPPER);
        const auto copy = annotated;
        ARIADNE_TESTING_PROVE(copy.time_domain_type() == TimeDomainType::CONTINUOUS);
        ARIADNE_TESTING_PROVE(copy.semantics() == Semantics::UPPER);
        const RealExpression observable = x - y;
        const auto function = make_function(space, observable);
        ARIADNE_TESTING_PROVE(subset(ExactIntervalType(-1, 1), cast_exact_interval(first.range_of(observable))));
        ARIADNE_TESTING_EXPECT_EQUAL(cast_exact_interval(first.range_of(observable)), cast_exact_interval(first.range_of(function)));
        ListSet<LabelledEnclosure> labelled;
        labelled.adjoin(first);
        labelled.adjoin(second);
        const auto expected = cast_exact_interval(hull(first.range_of(observable), second.range_of(observable)));
        ARIADNE_TESTING_EXPECT_EQUAL(cast_exact_interval(labelled.range_of(observable)), expected);
        ListSet<Enclosure> plain;
        plain.adjoin(first.euclidean_set());
        plain.adjoin(second.euclidean_set());
        ARIADNE_TESTING_EXPECT_EQUAL(cast_exact_interval(range_of(plain, function)), expected);
        ListSet<HybridEnclosure> hybrid;
        hybrid.adjoin(HybridEnclosure(DiscreteLocation(1), first));
        hybrid.adjoin(HybridEnclosure(DiscreteLocation(2), LabelledEnclosure(ExactBoxType({
                                                                                 {0, 1},
                                                                                 {2, 3}
        }),
                                                                             RealSpace({y, x}), config)));
        ARIADNE_TESTING_EXPECT_EQUAL(cast_exact_interval(hybrid.range_of(observable)), expected);
        const ListSet<LabelledEnclosure> empty;
        ARIADNE_TESTING_PROVE(definitely(empty.range_of(observable).is_empty()));
        ARIADNE_TESTING_EXPECT_EXCEPTION(first.range_of(RealExpression(z)));
        // The equality constraint certifies x-y=0 on the represented set.
        first.new_zero_state_constraint(function);
        first.add_certified_state_direction(Vector<FloatDPBounds>({FloatDPBounds(1u, dp), FloatDPBounds(-1, dp)}), UpperIntervalType(0, 0));
        ARIADNE_TESTING_PROVE(subset(cast_exact_interval(first.range_of(observable)), ExactIntervalType(0, 0)));
        // Clock and auxiliary maps must be evaluated on their common chart.
        second.set_time_function(config.function_factory().create_coordinate(second.parameter_domain(), 0u));
        second.set_auxiliary(RealSpace({z}), make_function(space, Vector<RealExpression>({x + y})));
        const RealExpression timed = z - second.time_variable() - y;
        ARIADNE_TESTING_PROVE(subset(cast_exact_interval(second.range_of(timed)), ExactIntervalType(0, 0)));
    }

    Void test_directional_plotting() {
        EnclosureConfiguration config(TaylorFunctionFactory(ThresholdSweeper<FloatDP>(dp, 1e-8)));
        LabelledEnclosure enclosure(ExactBoxType({
                                        {0, 1},
                                        {0, 1}
        }),
                                    space, config);
        const RealExpression observable = x + 2 * y;
        enclosure.new_zero_state_constraint(make_function(space, observable - 1));
        enclosure.set_time_function(config.function_factory().create_coordinate(enclosure.parameter_domain(), 0u));
        enclosure.set_auxiliary(RealSpace({z}), make_function(space, Vector<RealExpression>({observable})));

        // Select the box drawer to isolate the additional certificate from the
        // affine drawer's own constraint-based outer projection.
        struct RestoreDrawer {
            Drawer previous;
            ~RestoreDrawer() { DrawerManager::instance().set_drawer(previous); }
        } restore{DrawerManager::instance().drawer()};
        DrawerManager::instance().set_drawer(BoxDrawer());
        RecordingCanvas ordinary;
        enclosure.draw(ordinary, Variables2d(enclosure.time_variable(), z));
        ARIADNE_TESTING_EXPECT_EQUAL(ordinary.boundaries, 1u);
        bool has_nonconserved_vertex = false;
        for (const auto& point: ordinary.boundary_points)
            if (point.y != 1.0)
                has_nonconserved_vertex = true;
        ARIADNE_TESTING_PROVE(has_nonconserved_vertex);

        // The equality above proves this certificate on the constrained set.
        enclosure.add_certified_state_direction(
            Vector<FloatDPBounds>({FloatDPBounds(1u, dp), FloatDPBounds(2u, dp)}), UpperIntervalType(1, 1));
        ARIADNE_TESTING_PROVE(subset(cast_exact_interval(enclosure.range_of(RealExpression(z))), ExactIntervalType(1, 1)));
        for (const auto& drawer: {Drawer(BoxDrawer()), Drawer(AffineDrawer(1u))}) {
            DrawerManager::instance().set_drawer(drawer);
            RecordingCanvas labelled;
            enclosure.draw(labelled, Variables2d(enclosure.time_variable(), z));
            ARIADNE_TESTING_PROVE(labelled.boundaries > 0u);
            for (const auto& point: labelled.boundary_points)
                ARIADNE_TESTING_EXPECT_EQUAL(point.y, 1.0);
            RecordingCanvas plain;
            enclosure.euclidean_set().draw(plain, Projection2d(4u, 0u, 1u));
            ARIADNE_TESTING_PROVE(plain.boundaries > 0u);
            for (const auto& point: plain.boundary_points)
                ARIADNE_TESTING_EXPECT_EQUAL(point.x + 2.0 * point.y, 1.0);
            RecordingCanvas hybrid;
            HybridEnclosure(DiscreteLocation(1), enclosure).draw(hybrid, {}, Variables2d(enclosure.time_variable(), z));
            ARIADNE_TESTING_PROVE(hybrid.boundaries > 0u);
            for (const auto& point: hybrid.boundary_points)
                ARIADNE_TESTING_EXPECT_EQUAL(point.y, 1.0);
        }
    }

    Void test_enclosure_collections() {
        EnclosureConfiguration config(TaylorFunctionFactory(ThresholdSweeper<FloatDP>(dp, 1e-8)));
        Enclosure enclosure(ExactBoxType({
                                {0, 1},
                                {0, 1}
        }),
                            config);
        check_adjoin(enclosure);
        LabelledEnclosure labelled(enclosure, space);
        check_adjoin(labelled);
        Orbit<LabelledEnclosure> labelled_orbit(labelled);
        labelled_orbit.adjoin_reach(labelled);
        RecordingCanvas canvas;
        labelled_orbit.draw(canvas, Variables2d(x, y));
        ARIADNE_TESTING_PROVE(canvas.boundaries > 0u);
        std::unique_ptr<LabelledDrawable2dInterface> clone(labelled_orbit.labelled_clone());
        RecordingCanvas copy;
        clone->draw(copy, Variables2d(x, y));
        ARIADNE_TESTING_EXPECT_EQUAL(copy.boundaries, canvas.boundaries);
        HybridEnclosure hybrid(DiscreteLocation(1), labelled);
        check_adjoin(hybrid);
        Orbit<HybridEnclosure> hybrid_orbit(hybrid);
        hybrid_orbit.adjoin_reach(hybrid);
        RecordingCanvas hybrid_canvas;
        hybrid_orbit.draw(hybrid_canvas, {}, Variables2d(x, y));
        ARIADNE_TESTING_PROVE(hybrid_canvas.boundaries > 0u);
        Orbit<HybridEnclosure> no_initial;
        ARIADNE_TESTING_EXPECT_EQUAL(no_initial.reach().size(), 0u);
        Figure figure(Box<ApproximateIntervalType>({
                          {-1, 2},
                          {-1, 2}
        }),
                      Projection2d(2, 0, 1));
        Orbit<Enclosure> drawable(enclosure);
        drawable.adjoin_reach(enclosure);
        drawable.adjoin_final(enclosure);
        figure << drawable;
        auto recorded = std::make_shared<RecordingCanvas>();
        BackendScope backend{RenderingBackend(RecordingBackend(recorded))};
        figure.write("orbit-memory");
        ARIADNE_TESTING_PROVE(recorded->boundaries > 0u);
    }
};

int main(int argc, char* argv[]) {
    ARIADNE_TESTING_SUITE("test_orbit_collections");
    ARIADNE_TESTING_ADD_TEST(TestOrbitCollections, test_point_collections);
    ARIADNE_TESTING_ADD_TEST(TestOrbitCollections, test_labelled_collections);
    ARIADNE_TESTING_ADD_TEST(TestOrbitCollections, test_hybrid_collections);
    ARIADNE_TESTING_ADD_TEST(TestOrbitCollections, test_enclosure_collections);
    ARIADNE_TESTING_ADD_TEST(TestOrbitCollections, test_ordinary_history_projection);
    ARIADNE_TESTING_ADD_TEST(TestOrbitCollections, test_observable_ranges);
    ARIADNE_TESTING_ADD_TEST(TestOrbitCollections, test_directional_plotting);
    return Ariadne::Testing::run_logging_suite(ariadne_test_suite, argc, argv);
}
