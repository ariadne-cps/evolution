/***************************************************************************
 *            tests/test_hybrid_primitives.cpp
 *
 *  Copyright  2026  Luca Geretti
 *
 ****************************************************************************/

/*
 *  This file is part of Ariadne Hybrid.
 *
 *  Ariadne Hybrid is free software: you can redistribute it and/or modify
 *  it under the terms of the GNU General Public License as published by
 *  the Free Software Foundation, either version 3 of the License, or
 *  (at your option) any later version.
 *
 *  Ariadne Hybrid is distributed in the hope that it will be useful,
 *  but WITHOUT ANY WARRANTY; without even the implied warranty of
 *  MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE. See the
 *  GNU General Public License for more details.
 *
 *  You should have received a copy of the GNU General Public License
 *  along with Ariadne Hybrid. If not, see <https://www.gnu.org/licenses/>.
 */

/** @file tests/test_hybrid_primitives.cpp
 *  @brief Exercise hybrid primitives behavior.
 */

// Point construction, named-coordinate permutations and validated images.
#include <memory>
#include <sstream>
#include <string>

#include "evolution/hybrid_set.hpp"
#include "evolution/hybrid_validated_constrained_image_set.hpp"
#include "logging/test_runner.hpp"

#include "ariadne-testing.hpp"

using namespace Ariadne;

class TestHybridPrimitives : public Ariadne::Testing::ContextFixture {
  public:
    using ContextFixture::ContextFixture;

    Void test_validated_image() {
        DiscreteLocation loc(1), other(2);
        RealVariable x("x"), y("y");
        RealSpace space({x, y});
        ValidatedConstrainedImageSet euclidean(ExactBoxType({
            {0, 1},
            {2, 3}
        }));
        HybridValidatedConstrainedImageSet image(loc, space, euclidean);
        ARIADNE_TESTING_PROVE(image.variables(loc).contains(x));
        ARIADNE_TESTING_PROVE(image.locations().contains(loc));
        ARIADNE_TESTING_EXPECT_EQUAL(image.bounding_box().locations().size(), 1u);
        std::unique_ptr<HybridValidatedConstrainedImageSet> copy(image.clone());
        ARIADNE_TESTING_PROVE(copy->locations().contains(loc));
        const ValidatedHybridLocatedSetInterface& view = image;
        std::unique_ptr<ValidatedHybridLocatedSetInterface> cloned(view.clone());
        ARIADNE_TESTING_PROVE(cloned->variables(loc).contains(y));
        const HybridSetInterfaceBase& root = image;
        ARIADNE_TESTING_EXPECT_EQUAL(root.euclidean_set(loc, space).dimension(), 2u);
        HybridExactBox disjoint(loc, space, ExactBoxType({
                                                {4, 5},
                                                {6, 7}
        }));
        HybridExactBox absent(other, space, ExactBoxType({
                                                {4, 5},
                                                {6, 7}
        }));
        ARIADNE_TESTING_PROVE(definitely(image.separated(disjoint)));
        ARIADNE_TESTING_PROVE(definitely(image.separated(absent)));
        HybridExactBox enclosing(loc, space, ExactBoxType({
                                                 {-1, 2},
                                                 { 1, 4}
        }));
        ARIADNE_TESTING_PROVE(definitely(image.overlaps(enclosing)));
        ARIADNE_TESTING_PROVE(!definitely(image.overlaps(absent)));
        HybridExactBoxes boxes;
        boxes.insert(enclosing);
        ARIADNE_TESTING_PROVE(definitely(image.inside(boxes)));
        HybridExactBoxes no_boxes;
        ARIADNE_TESTING_PROVE(!definitely(image.inside(no_boxes)));
        std::ostringstream text;
        image._write(text);
        text << image;
        ARIADNE_TESTING_PROVE(!text.str().empty());
        ARIADNE_TESTING_EXPECT_EXCEPTION(image.variables(other));
        ARIADNE_TESTING_EXPECT_EXCEPTION(root.euclidean_set(other, space));
        ARIADNE_TESTING_EXPECT_EXCEPTION(root.euclidean_set(loc, RealSpace({y, x})));
    }
    Void test_equality_and_list_iteration() {
        DiscreteLocation first(1), second(2), third(3), fourth(4);
        RealVariable x("x"), y("y");
        RealSpace space({x});
        ExactBoxType unit({
            {0, 1}
        }),
            next_box({{1, 2}});
        HybridExactBox original(first, space, unit), same_box(first, space, unit);
        HybridExactBox other_location(second, space, unit);
        ARIADNE_TESTING_PROVE(definitely(original == same_box));
        ARIADNE_TESTING_PROVE(!definitely(original == other_location));
        HybridExactBox other_space(first, RealSpace({y}), unit);
        ARIADNE_TESTING_EXPECT_EXCEPTION(static_cast<void>(original == other_space));
        HybridListSet<ExactBoxType> list;
        list.insert(first, space);
        list.insert(third, space);
        list.adjoin(second, space, unit);
        list.adjoin(second, space, next_box);
        list.adjoin(fourth, space, unit);
        ARIADNE_TESTING_EXPECT_EXCEPTION(list.adjoin(second, RealSpace({y}), unit));
        auto begin = list.begin();
        auto shifted = begin;
        ARIADNE_TESTING_PROVE(begin == shifted);
        ++shifted;
        ARIADNE_TESTING_PROVE(begin != shifted);
        ARIADNE_TESTING_PROVE((*begin).location() == (*shifted).location());
        ++shifted;
        ARIADNE_TESTING_PROVE(begin != shifted);
        ARIADNE_TESTING_PROVE((*shifted).location() == fourth);
        ++shifted;
        ARIADNE_TESTING_PROVE(shifted == list.end());
        HybridListSet<ExactBoxType> empty;
        ARIADNE_TESTING_PROVE(empty.begin() == empty.end());
        ARIADNE_TESTING_EXPECT_EQUAL(list.size(), 3u);
    }

    Void test_curve_description() {
        DiscreteLocation loc(1);
        RealVariable x("x"), y("y");
        RealSpace space({x, y});
        InterpolatedCurve curve(Point<FloatDPApproximation>({0.0_x, 0.0_x}, dp),
                                Point<FloatDPApproximation>({1.0_x, 1.0_x}, dp));
        HybridBasicSet<InterpolatedCurve> path(loc, space, curve);
        std::ostringstream curve_text;
        curve_text << path;
        ARIADNE_TESTING_PROVE(curve_text.str().find("InterpolatedCurve") != std::string::npos);
    }
};

int main(int argc, char** argv) {
    ARIADNE_TESTING_SUITE("test_hybrid_primitives");
    ARIADNE_TESTING_ADD_TEST(TestHybridPrimitives, test_validated_image);
    ARIADNE_TESTING_ADD_TEST(TestHybridPrimitives, test_curve_description);
    ARIADNE_TESTING_ADD_TEST(TestHybridPrimitives, test_equality_and_list_iteration);
    return Ariadne::Testing::run_logging_suite(ariadne_test_suite, argc, argv);
}
