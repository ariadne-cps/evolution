/***************************************************************************
 *            evolution/evolution_contribution.hpp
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

/** @file evolution/evolution_contribution.hpp
 *  @brief Explicit numerical outputs and their common Orbit projection.
 */

#ifndef ARIADNE_EVOLUTION_CONTRIBUTION_HPP
#define ARIADNE_EVOLUTION_CONTRIBUTION_HPP

#include <cstdint>
#include <stdexcept>

namespace Ariadne {

/** @brief Conventional Orbit collection to which a numerical output contributes. */
enum class EvolutionSetKind : std::uint8_t {
    REACH,        //!< A reachable set, including swept and explicitly recorded pre-reset sets.
    INTERMEDIATE, //!< An intermediate output, not necessarily the next work item.
    FINAL         //!< An explicitly selected final set.
};

/** @brief A numerical contribution, separate from future work. */
template<class E>
struct EvolutionContribution {
    E enclosure;           //!< Validated output enclosure.
    EvolutionSetKind kind; //!< Collection in the returned Orbit.
};

/** @brief Append an explicitly classified contribution, without scheduling or inventing a final set. */
template<class O, class E>
void append_evolution_contribution(O& orbit, const EvolutionContribution<E>& contribution) {
    switch (contribution.kind) {
        case EvolutionSetKind::REACH:
            orbit.adjoin_reach(contribution.enclosure);
            break;
        case EvolutionSetKind::INTERMEDIATE:
            orbit.adjoin_intermediate(contribution.enclosure);
            break;
        case EvolutionSetKind::FINAL:
            orbit.adjoin_final(contribution.enclosure);
            break;
        default:
            throw std::invalid_argument("Unknown evolution contribution kind");
    }
}

} // namespace Ariadne

#endif // ARIADNE_EVOLUTION_CONTRIBUTION_HPP
