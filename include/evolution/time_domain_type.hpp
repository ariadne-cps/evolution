/***************************************************************************
 *            time_domain_type.hpp
 *
 *  Copyright  2007-20  Pieter Collins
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

/** @file evolution/time_domain_type.hpp
 *  @brief Classification of the temporal domain of a dynamical evolution.
 */

#ifndef ARIADNE_TIME_DOMAIN_TYPE_HPP
#define ARIADNE_TIME_DOMAIN_TYPE_HPP

namespace Ariadne {

/** @brief Discrete or continuous evolution, independently of numerical paradigm and hybrid structure. */
enum class TimeDomainType { UNSPECIFIED,
                            DISCRETE,
                            CONTINUOUS };

} // namespace Ariadne

#endif // ARIADNE_TIME_DOMAIN_TYPE_HPP
