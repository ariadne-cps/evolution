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

/** @file src/hybrid_set_adapters.cpp
 *  @brief Adapt hybrid sets to supported representations.
 */

#include "drawing/geometry_draw.hpp"
#include "drawing/labelled_figure.hpp"
#include "evolution/hybrid_bounded_constraint_set.hpp"
#include "evolution/hybrid_set_draw.hpp"
#include "evolution/hybrid_validated_constrained_image_set.hpp"

namespace Ariadne {

Void HybridBoundedConstraintSet::draw(CanvasInterface& c, const Set<DiscreteLocation>& q, const Variables2d& p) const {
    for (auto loc: this->locations()) {
        if (q.empty() || q.contains(loc)) {
            Set<RealVariable> variables = this->variables(loc);
            RealSpace space(List<RealVariable>(variables.begin(), variables.end()));
            Ariadne::draw(c, projection(space, p), this->euclidean_set(loc, space));
        }
    }
}

Void HybridValidatedConstrainedImageSet::draw(CanvasInterface& canvas, const Set<DiscreteLocation>& locations, const Variables2d& axes) const {
    Ariadne::draw(canvas, locations, axes, static_cast<const Base&>(*this));
}

} // namespace Ariadne
