/***************************************************************************
 *            test_hybrid_set.cpp
 *
 *  Copyright  2008-20  Pieter Collins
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
 *  MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
 *  GNU General Public License for more details.
 *
 *  You should have received a copy of the GNU General Public License
 *  along with Ariadne Hybrid.  If not, see <https://www.gnu.org/licenses/>.
 */

/** @file tests/test_hybrid_set.cpp
 *  @brief Exercise test hybrid set behavior.
 */

#include <fstream>
#include <iostream>

#include "algebra/matrix.hpp"
#include "algebra/vector.hpp"
#include "drawing/box_draw.hpp"
#include "function/function.hpp"
#include "evolution/hybrid_bounded_constraint_set.hpp"
#include "evolution/hybrid_constraint_set.hpp"
#include "evolution/hybrid_set.hpp"
#include "logging/test_runner.hpp"
#include "numeric/rational.hpp"
#include "set/function_set.hpp"

#include "ariadne-testing.hpp"

using namespace std;
using namespace Ariadne;

class TestHybridSet : public Ariadne::Testing::ContextFixture {
  public:
    using ContextFixture::ContextFixture;

    Void test_hybrid_list_set() {
        HybridListSet<ExactBoxType> hls;
        DiscreteLocation loc1(123);
        DiscreteLocation loc2(105);
        RealVariable x("x"), y("y");
        RealSpace spc1({x});
        RealSpace spc2({x, y});

        ExactBoxType bx1 = {
            {0, 1}
        };
        ExactBoxType bx2 = {
            {2, 3}
        };
        ExactBoxType bx3 = {
            {1, 2},
            {2, 3}
        };
        ExactBoxType bx4 = {
            {4, 5},
            {5, 6}
        };
        ExactBoxType bx5 = {
            {6, 7},
            {8, 9}
        };
        ARIADNE_TESTING_EXPECT_NO_THROW(hls.adjoin(loc1, spc1, bx1));
        ARIADNE_TESTING_EXPECT_EXCEPTION(hls.adjoin(loc1, bx3)); // Should fail due to incompatible dimensions
        ARIADNE_TESTING_EXPECT_EXCEPTION(hls.adjoin(loc2, bx3)); // Should fail due to unspecified space
        ARIADNE_TESTING_EXPECT_NO_THROW(hls.adjoin(loc2, spc2, bx3));
        ARIADNE_TESTING_EXPECT_NO_THROW(hls.adjoin(loc2, bx4));
        ARIADNE_TESTING_NOTE(hls);
        ARIADNE_TESTING_EXPECT_NO_THROW(hls.adjoin(HybridExactBox(loc1, spc1, bx2)));
        ARIADNE_TESTING_EXPECT_NO_THROW(hls.adjoin(loc2, bx5));

        ARIADNE_TESTING_NOTE(hls);

        HybridListSet<ExactBoxType>::ConstIterator iter = hls.begin();
        ARIADNE_TESTING_EXPECT_EQUAL(*iter, HybridExactBox(loc2, spc2, bx3));
        ++iter;
        ARIADNE_TESTING_EXPECT_EQUAL(*iter, HybridExactBox(loc2, spc2, bx4));
        ++iter;
        ARIADNE_TESTING_EXPECT_EQUAL(*iter, HybridExactBox(loc2, spc2, bx5));
        ++iter;
        ARIADNE_TESTING_EXPECT_EQUAL(*iter, HybridExactBox(loc1, spc1, bx1));
        ++iter;
        ARIADNE_TESTING_EXPECT_EQUAL(*iter, HybridExactBox(loc1, spc1, bx2));
        ++iter;
        ARIADNE_TESTING_PROVE(iter == hls.end());

        ListSet<ExactBoxType> ls1;
        ls1.adjoin(bx1);
        ls1.adjoin(bx2);
        ListSet<ExactBoxType> ls2;
        ls2.adjoin(bx3);
        ls2.adjoin(bx4);
        ls2.adjoin(bx5);

        HybridListSet<ExactBoxType>::LocationsConstIterator loc_iter = hls.locations_begin();
        ARIADNE_TESTING_EXPECT_EQUAL(loc_iter->first, loc2);
        ARIADNE_TESTING_EXPECT_EQUAL(loc_iter->second.second, ls2);
        ++loc_iter;
        ARIADNE_TESTING_EXPECT_EQUAL(loc_iter->first, loc1);
        ARIADNE_TESTING_EXPECT_EQUAL(loc_iter->second.second, ls1);
        ++loc_iter;
        ARIADNE_TESTING_PROVE(loc_iter == hls.locations_end());
    }

    Void test_hybrid_initial_interface_views() {
        DiscreteLocation loc;
        RealVariable x("x"), v("v");
        RealSpace state_space({x, v});
        Dyadic height = 2;
        Dyadic radius = 1 / pow(two, 6);
        HybridBoundedConstraintSet initial(loc,
                                           {height - radius <= x <= height + radius, -radius <= v <= radius});
        const auto euclidean = initial.euclidean_set(loc, state_space);
        ARIADNE_TESTING_EXPECT_EQUAL(euclidean.dimension(), 2u);
        ARIADNE_TESTING_NOTE(euclidean.bounding_box());
        // Exercise each abstract view of the same multiply inherited
        // object. This used to dispatch via incompatible covariant thunks
        // on MSVC Debug, before reaching the paving implementation.
        const HybridSetInterfaceBase& as_base = initial;
        const EffectiveHybridBoundedSetInterface& as_bounded = initial;
        const EffectiveHybridClosedSetInterface& as_closed = initial;
        const EffectiveHybridCompactSetInterface& as_compact = initial;
        const EffectiveHybridLocatedSetInterface& as_located = initial;
        const EffectiveHybridSetInterface& as_full = initial;
        ARIADNE_TESTING_EXPECT_EQUAL(as_base.euclidean_set(loc, state_space).dimension(), 2u);
        ARIADNE_TESTING_EXPECT_EQUAL(as_bounded.euclidean_set(loc, state_space).dimension(), 2u);
        ARIADNE_TESTING_EXPECT_EQUAL(as_closed.euclidean_set(loc, state_space).dimension(), 2u);
        auto from_compact = as_compact.euclidean_set(loc, state_space);
        ARIADNE_TESTING_EXPECT_EQUAL(from_compact.dimension(), 2u);
        // Upper bounds have three-valued geometric equality. We need
        // identical endpoint representations across the two conversions.
        ARIADNE_TESTING_PROVE(same(from_compact.bounding_box(), euclidean.bounding_box()));
        ARIADNE_TESTING_EXPECT_EQUAL(as_located.euclidean_set(loc, state_space).dimension(), 2u);
        ARIADNE_TESTING_EXPECT_EQUAL(as_full.euclidean_set(loc, state_space).dimension(), 2u);
    }
};

int main(int argc, char** argv) {
    ARIADNE_TESTING_SUITE("test_hybrid_set");
    ARIADNE_TESTING_ADD_TEST(TestHybridSet, test_hybrid_list_set);
    ARIADNE_TESTING_ADD_TEST(TestHybridSet, test_hybrid_initial_interface_views);
    return Ariadne::Testing::run_logging_suite(ariadne_test_suite, argc, argv);
}
