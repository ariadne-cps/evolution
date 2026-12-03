/***************************************************************************
 *            discrete_time_input_binding.hpp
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

/** @file src/discrete_time_input_binding.hpp
 *  @brief Common validation of an already-bound discrete current input.
 */

#ifndef ARIADNE_EVOLUTION_DISCRETE_TIME_INPUT_BINDING_HPP
#define ARIADNE_EVOLUTION_DISCRETE_TIME_INPUT_BINDING_HPP

#include <stdexcept>

#include "evolution/enclosure.hpp"

namespace Ariadne::EvolutionDetail {

//! \brief Validate a supplied joint state/current-input representation.
//! \details The last INPUT coordinates are the current input, in model
//! order. A resumed or caller-constrained source may represent a proper
//! subset of the original input box, with existing state/history
//! correlations. Validation does not select, widen or resample that set,
//! nor establish its reached-subset provenance. Every newly introduced
//! input must instead be an independent full declared box.
inline Void validate_discrete_current_input_binding(
    const Enclosure& source, const ExactBoxType& declared_inputs) {
    if (source.auxiliary_arguments() != EnclosureFunctionArguments::STATE_INPUTS ||
        source.auxiliary_parameter_count() != declared_inputs.dimension())
        throw std::invalid_argument("Discrete inclusion current-input binding is missing");
    SizeType remaining = declared_inputs.dimension();
    const auto domain = source.parameter_domain();
    const auto& kinds = source.variable_kinds();
    for (SizeType i = kinds.size(); i != 0u && remaining != 0u; --i) {
        if (kinds[i - 1u] == EnclosureVariableKind::INPUT) {
            --remaining;
            if (!definitely(subset(domain[i - 1u], declared_inputs[remaining])))
                throw std::invalid_argument("Discrete inclusion current input is outside declared box");
        }
    }
    if (remaining != 0u)
        throw std::invalid_argument("Discrete inclusion current input coordinates are missing");
}

} // namespace Ariadne::EvolutionDetail

#endif // ARIADNE_EVOLUTION_DISCRETE_TIME_INPUT_BINDING_HPP
