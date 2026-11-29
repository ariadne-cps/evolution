/***************************************************************************
 *            evolution/hybrid_expression_set.hpp
 *
 *  Copyright  2008-20  Pieter Collins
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
 *  MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
 *  GNU General Public License for more details.
 *
 *  You should have received a copy of the GNU General Public License
 *  along with Ariadne Evolution.  If not, see <https://www.gnu.org/licenses/>.
 */

/** @file evolution/hybrid_expression_set.hpp
 *  @brief Symbolic expression-defined sets in hybrid spaces.
 */

#ifndef ARIADNE_EVOLUTION_EXPRESSION_SET_HPP
#define ARIADNE_EVOLUTION_EXPRESSION_SET_HPP

#include <map>
#include <memory>

#include "algebra/declarations.hpp"
#include "function/declarations.hpp"
#include "geometry/box.hpp"
#include "geometry/declarations.hpp"
#include "geometry/point.hpp"
#include "evolution/hybrid_bounded_constraint_set.hpp"
#include "evolution/hybrid_constraint_set.hpp"
#include "evolution/hybrid_graphics_interface.hpp"
#include "hybrid/hybrid_set.decl.hpp"
#include "hybrid/hybrid_set_interface.hpp"
#include "hybrid/hybrid_space.hpp"
#include "hybrid/hybrid_variable_boxes.hpp"
#include "numeric/declarations.hpp"
#include "set/curve.hpp"
#include "set/function_set.hpp"
#include "set/list_set.hpp"
#include "utility/container.hpp"
#include "utility/macros.hpp"
#include "utility/stlio.hpp"


namespace Ariadne {

/** @brief HybridBoxSet represents symbolic expression-defined sets in hybrid spaces. */
class HybridBoxSet
    : public virtual EffectiveHybridSetInterface,
      public virtual HybridDrawableInterface,
      public HybridVariablesBox<RealInterval> {
  public:
    using HybridVariablesBox<RealInterval>::HybridVariablesBox;
    using HybridVariablesBox<RealInterval>::variables;
    using HybridVariablesBox<RealInterval>::euclidean_set;

    /** @brief Perform the hybrid-system operation. */
    RealBox euclidean_set(DiscreteLocation, RealSpace) const;
    /** @brief Return the requested property or representation. */
    virtual Set<DiscreteLocation> locations() const override;
    /** @brief Return the requested property or representation. */
    virtual Set<RealVariable> variables(DiscreteLocation) const override;
    /** @brief Return the requested property or representation. */
    RealSpace space() const;
    /** @brief Return the requested property or representation. */
    virtual RealSpace space(DiscreteLocation) const;
    /** @brief Return the requested property or representation. */
    virtual LowerKleenean is_empty() const;

    /** @brief Perform the hybrid-system operation. */
    virtual LowerKleenean overlaps(const HybridExactBox& bx) const override;
    /** @brief Perform the hybrid-system operation. */
    virtual LowerKleenean separated(const HybridExactBox& bx) const override;
    /** @brief Perform the hybrid-system operation. */
    virtual LowerKleenean covers(const HybridExactBox& bx) const override;
    /** @brief Perform the hybrid-system operation. */
    virtual LowerKleenean inside(const HybridExactBox& bx) const;
    //    virtual HybridUpperBox bounding_box() const;

    /** @brief Perform the hybrid-system operation. */
    virtual LowerKleenean inside(const HybridExactBoxes& bx) const override;
    /** @brief Perform the hybrid-system operation. */
    virtual HybridUpperBoxes bounding_box() const override;

    /** @brief Perform the hybrid-system operation. */
    virtual OutputStream& _write(OutputStream& os) const override;
    /** @brief Render the object. */
    virtual Void draw(CanvasInterface&, const Set<DiscreteLocation>&, const Variables2d&) const override;

  private:
    // Return the exact interface pointer type to avoid covariant-return
    // adjustment across the virtual-inheritance hierarchy on MSVC.
    /** @brief Perform the hybrid-system operation. */
    virtual HybridSetInterfaceBase* _clone() const override;
    /** @brief Perform the hybrid-system operation. */
    virtual EuclideanSetInterfaceBase* _euclidean_set(DiscreteLocation, RealSpace) const override;
};

/** @brief HybridBoxesSet represents symbolic expression-defined sets in hybrid spaces. */
class HybridBoxesSet
    // TODO: Support
    : public HybridVariablesBoxes<RealInterval> {
  public:
    using HybridVariablesBoxes<RealInterval>::HybridVariablesBoxes;
};

} // namespace Ariadne

#endif // ARIADNE_EVOLUTION_EXPRESSION_SET_HPP
