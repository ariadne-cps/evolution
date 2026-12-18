/***************************************************************************
 *            hybrid/hybrid_set.cpp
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

/** @file src/hybrid_set.cpp
 *  @brief Implement sets of hybrid states.
 */

#include "evolution/hybrid_set.hpp"

#include "evolution/hybrid_expression_set.hpp"
#include "evolution/hybrid_validated_constrained_image_set.hpp"
#include "function/functional.hpp"
#include "hybrid/hybrid_space.hpp"
#include "numeric/casts.hpp"
#include "numeric/real.hpp"
#include "numeric/rounding.hpp"
#include "set/function_set.hpp"
#include "symbolic/assignment.hpp"

#include "expression-set/expression_set.hpp"

namespace Ariadne {

HybridUpperBoxes HybridValidatedConstrainedImageSet::bounding_box() const {
    return this->Base::bounding_boxes();
}

LowerKleenean HybridConstraintSet::overlaps(const HybridExactBox& bx) const {
    if (this->_sets.has_key(bx.location())) {
        return this->_sets[bx.location()].euclidean_set(bx.space()).overlaps(bx.euclidean_set());
    } else {
        return false;
    }
}

LowerKleenean HybridConstraintSet::covers(const HybridExactBox& bx) const {
    if (this->_sets.has_key(bx.location())) {
        return this->_sets[bx.location()].euclidean_set(bx.space()).covers(bx.euclidean_set());
    } else {
        return bx.euclidean_set().is_empty();
    }
}

LowerKleenean HybridConstraintSet::separated(const HybridExactBox& bx) const {
    if (this->_sets.has_key(bx.location())) {
        return this->_sets[bx.location()].euclidean_set(bx.space()).separated(bx.euclidean_set());
    } else {
        return true;
    }
}

LowerKleenean HybridBoundedConstraintSet::overlaps(const HybridExactBox& bx) const {
    if (this->_sets.has_key(bx.location())) {
        return this->_sets[bx.location()].euclidean_set(bx.space()).overlaps(bx.euclidean_set());
    } else {
        return false;
    }
}

LowerKleenean HybridBoundedConstraintSet::covers(const HybridExactBox& bx) const {
    if (this->_sets.has_key(bx.location())) {
        return this->_sets[bx.location()].euclidean_set(bx.space()).covers(bx.euclidean_set());
    } else {
        return bx.euclidean_set().is_empty();
    }
}

LowerKleenean HybridBoundedConstraintSet::separated(const HybridExactBox& bx) const {
    if (this->_sets.has_key(bx.location())) {
        return this->_sets[bx.location()].euclidean_set(bx.space()).separated(bx.euclidean_set());
    } else {
        return true;
    }
}

LowerKleenean HybridBoundedConstraintSet::inside(const HybridExactBoxes& bxs) const {
    LowerKleenean result = true;
    for (Map<DiscreteLocation, RealExpressionBoundedConstraintSet>::ConstIterator iter = this->_sets.begin(); iter != this->_sets.end(); ++iter) {
        const DiscreteLocation& loc = iter->first;
        const RealExpressionBoundedConstraintSet& set = iter->second;
        Set<RealVariable> vars = set.variables();
        const RealSpace& spc = bxs[loc].space();
        const ExactBoxType& bx = bxs[loc].euclidean_set();
        result = result && set.euclidean_set(spc).inside(bx);
    }
    return result;
}

HybridUpperBoxes HybridBoundedConstraintSet::bounding_box() const {
    HybridUpperBoxes result;
    for (Map<DiscreteLocation, RealExpressionBoundedConstraintSet>::ConstIterator iter = this->_sets.begin(); iter != this->_sets.end(); ++iter) {
        RealSpace spc = make_list(iter->second.variables());
        RealVariablesBox bnds = iter->second.bounds();
        RealBox rbx = bnds.euclidean_set(spc);
        UpperBoxType ebx(rbx, dp);
        result.insert(iter->first, spc, cast_exact_box(ebx));
    }
    return result;
}

HybridBoundedConstraintSet intersection(const HybridBoxesSet& hbxs, const HybridConstraintSet& hcs) {
    HybridBoundedConstraintSet res;
    for (auto loc: hbxs.locations()) {
        // A location without constraints retains its box. Do not query
        // a non-existent constraint set before checking has_location().
        if (hcs.has_location(loc)) {
            res.adjoin(loc, intersection(hbxs.continuous_set(loc), hcs.continuous_set(loc)));
        } else {
            res.adjoin(loc, hbxs.continuous_set(loc));
        }
    }
    return res;
}

Vector<FloatDPApproximation> evaluate(const ApproximateVectorMultivariateFunction& f, const Vector<FloatDPApproximation>& v);

template<>
String class_name<InterpolatedCurve>() { return "InterpolatedCurve"; }
} // namespace Ariadne
