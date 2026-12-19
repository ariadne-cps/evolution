/***************************************************************************
 *            evolution/trajectory_seed_evidence.hpp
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

/** @file evolution/trajectory_seed_evidence.hpp
 *  @brief Constructive feasibility of admitted initial charts.
 */

#ifndef ARIADNE_TRAJECTORY_SEED_EVIDENCE_HPP
#define ARIADNE_TRAJECTORY_SEED_EVIDENCE_HPP

#include "evolution/enclosure.hpp"
#include "function/function.hpp"
#include "function/functional.hpp"

namespace Ariadne::EvolutionDetail {

/** @brief Sufficient constructive feasibility of one physical source parameter box. */
inline bool trajectory_seed_box_feasible(const Enclosure& seed, const ExactBoxType& box) {
    const auto count = seed.number_of_parameters();
    if (box.dimension() != count || box.is_empty() || !definitely(box.is_bounded()) ||
        !definitely(subset(box, seed.parameter_domain())) ||
        !definitely(subset(box, seed.reduced_domain())))
        return false;
    const auto bounds = seed.constraint_bounds();
    for (SizeType i = 0u; i != seed.number_of_constraints(); ++i) {
        const auto& constraint = seed.constraint(i);
        const UpperIntervalType range = count == 0u ? constraint.function().range()
                                                    : Ariadne::apply(constraint.function(), box);
        if (definitely(range.is_empty()) || !definitely(subset(cast_exact_interval(range), bounds[i])))
            return false;
    }
    return true;
}

} // namespace Ariadne::EvolutionDetail

#endif // ARIADNE_TRAJECTORY_SEED_EVIDENCE_HPP
