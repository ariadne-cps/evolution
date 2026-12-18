/***************************************************************************
 *            evolution/ordinary_recombination_configuration.hpp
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

/** @file evolution/ordinary_recombination_configuration.hpp
 *  @brief Shared value settings for ordinary validated recombination.
 */

#ifndef ARIADNE_ORDINARY_RECOMBINATION_CONFIGURATION_HPP
#define ARIADNE_ORDINARY_RECOMBINATION_CONFIGURATION_HPP

#include <stdexcept>

#include "evolution/enclosure_recombiner_interface.hpp"

namespace Ariadne::EvolutionDetail {

/** @brief Value configuration common to ordinary discrete and continuous evolution.
 *  @details The group bound enables or disables the policy. The numerical
 *  context is independent of the LOWER stopping radius. Neither setting
 *  owns scheduling state or numerical history.
 */
class OrdinaryRecombinationConfiguration {
    SizeType _group_size = 0u;
    EnclosureRecombinationContext _context;

  public:
    /** @brief Maximum group size; zero disables recombination. */
    SizeType group_size() const { return _group_size; }

    /** @brief Set zero or a bound of at least two checkpoints. */
    Void set_group_size(SizeType value) {
        if (value == 1u)
            throw std::invalid_argument("Recombination group size must be zero or at least two");
        _group_size = value;
    }

    /** @brief Numerical limits for each recombination attempt. */
    const EnclosureRecombinationContext& context() const { return _context; }

    /** @brief Copy the numerical limits, independently of the group bound. */
    Void set_context(const EnclosureRecombinationContext& value) { _context = value; }
};

} // namespace Ariadne::EvolutionDetail

#endif // ARIADNE_ORDINARY_RECOMBINATION_CONFIGURATION_HPP
