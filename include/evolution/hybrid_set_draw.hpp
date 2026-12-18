/***************************************************************************
 *            evolution/hybrid_set_draw.hpp
 *
 *  Copyright  2011-20  Pieter Collins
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

/** @file evolution/hybrid_set_draw.hpp
 *  @brief Drawing adapters for geometric hybrid sets.
 */

#ifndef ARIADNE_EVOLUTION_HYBRID_SET_DRAW_HPP
#define ARIADNE_EVOLUTION_HYBRID_SET_DRAW_HPP

#include "drawing/geometry_draw.hpp"
#include "drawing/labelled_graphics_interface.hpp"
#include "hybrid/hybrid_box_set.hpp"
#include "rendering/geometry2d.hpp"

namespace Ariadne {

/** @brief Draw a set at its location, or at every location if the selection is empty. */
template<class ES>
Void draw(CanvasInterface& canvas, const Set<DiscreteLocation>& locations, const Variables2d& axes,
          const HybridBasicSet<ES>& set) {
    if (locations.empty() || locations.contains(set.location())) {
        const auto& space = set.space();
        const Projection2d projection(space.dimension(), space.index(axes.x()), space.index(axes.y()));
        Ariadne::draw(canvas, projection, set.euclidean_set());
    }
}

/** @brief Draw each selected box using the coordinate order of its location. */
template<class IVL>
Void draw(CanvasInterface& canvas, const Set<DiscreteLocation>& locations, const Variables2d& axes,
          const HybridBoxes<IVL>& boxes) {
    for (const auto& [location, labelled_box]: boxes) {
        if (locations.empty() || locations.contains(location)) {
            const auto& space = labelled_box.space();
            const Projection2d projection(space.dimension(), space.index(axes.x()), space.index(axes.y()));
            Ariadne::draw(canvas, projection, labelled_box.euclidean_set());
        }
    }
}

/** @brief Draw an effective box at its location using its named coordinates. */
inline Void draw(CanvasInterface& canvas, const Set<DiscreteLocation>& locations, const Variables2d& axes,
                 const HybridBoxSet& box) {
    if (locations.empty() || locations.contains(box.location())) {
        const auto space = box.space();
        const Projection2d projection(space.dimension(), space.index(axes.x()), space.index(axes.y()));
        Ariadne::draw(canvas, projection, box.euclidean_set(space));
    }
}

} // namespace Ariadne

#endif
