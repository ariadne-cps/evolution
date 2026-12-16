/***************************************************************************
 *            evolution/genealogy_operation.hpp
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

/** @file evolution/genealogy_operation.hpp
 *  @brief Numerical meaning of a recorded evolution derivation.
 */

#ifndef ARIADNE_GENEALOGY_OPERATION_HPP
#define ARIADNE_GENEALOGY_OPERATION_HPP

#include <cstdint>

namespace Ariadne {

/** @brief Native numerical operation, independent of structural edge kind.
 *  @details PROGRESSION includes ordinary ticks, continuous flow and local
 *  continuation (which need not advance physical time). INITIAL_SUBDIVISION
 *  denotes explicitly recorded initial admission, not an existence proof.
 *  SUBDIVISION may also occur at the initial time in kernels without a
 *  dedicated admission operation. No label establishes physical reachability,
 *  totality, coverage or witness compatibility.
 */
enum class GenealogyOperation : std::uint8_t {
    UNKNOWN,
    PROGRESSION,
    TRANSITION,
    INITIAL_SUBDIVISION,
    SUBDIVISION,
    RECONDITIONING,
    RECOMBINATION
};

} // namespace Ariadne

#endif // ARIADNE_GENEALOGY_OPERATION_HPP
