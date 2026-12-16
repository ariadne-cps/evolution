/***************************************************************************
 *            evolution/genealogy_time_slice.hpp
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

/** @file evolution/genealogy_time_slice.hpp
 *  @brief Outer temporal sections of native validated genealogy contributions.
 */

#ifndef ARIADNE_GENEALOGY_TIME_SLICE_HPP
#define ARIADNE_GENEALOGY_TIME_SLICE_HPP

#include <stdexcept>
#include <variant>

#include "evolution/enclosure.hpp"
#include "evolution/genealogy_observation.hpp"
#include "evolution/hybrid_enclosure.hpp"

namespace Ariadne {

/** @brief Native labelled or hybrid enclosure restricted in absolute time.
 *  @details No LOWER certificate is attached to the resulting outer set.
 */
using GenealogyOuterTimeSlice = std::variant<LabelledEnclosure, HybridEnclosure>;

/** @brief Construct a conservative temporal section without projecting an Orbit.
 *  @details Works on explicitly published continuous contributions, including
 *  instantaneous outputs. Does not infer trajectory totality or dense-flow
 *  evidence from a contribution's role. A copy retains the native state/time
 *  dependence and all existing constraints. The retained history is unchanged.
 *  Rejects discrete, sampled and unsupported numerical observations.
 */
inline GenealogyOuterTimeSlice outer_time_slice(const GenealogyContribution& contribution,
                                                const Rational& lower, const Rational& upper) {
    const auto clock = contribution.continuous_time_function.get<ValidatedScalarMultivariateFunctionPatch>();
    if (!clock || contribution.discrete_tick)
        throw std::invalid_argument("Temporal section requires a continuous validated contribution");
    if (const auto enclosure = contribution.enclosure.get<LabelledEnclosure>()) {
        if (clock.get() != &enclosure->time_function())
            throw std::invalid_argument("Temporal section clock does not belong to enclosure");
        auto result = *enclosure;
        result.restrict_time_outer(lower, upper);
        return result;
    }
    if (const auto enclosure = contribution.enclosure.get<HybridEnclosure>()) {
        if (clock.get() != &enclosure->time_function())
            throw std::invalid_argument("Temporal section clock does not belong to enclosure");
        auto result = *enclosure;
        result.restrict_time_outer(lower, upper);
        return result;
    }
    throw std::invalid_argument("Unsupported enclosure type for temporal section");
}

} // namespace Ariadne

#endif // ARIADNE_GENEALOGY_TIME_SLICE_HPP
