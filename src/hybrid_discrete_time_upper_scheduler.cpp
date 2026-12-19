/***************************************************************************
 *            hybrid_discrete_time_upper_scheduler.cpp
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

/** @file src/hybrid_discrete_time_upper_scheduler.cpp
 *  @brief Breadth-first UPPER fan-out for integer-indexed hybrid systems.
 */

#include "evolution/hybrid_discrete_time_upper_scheduler.hpp"

#include "hybrid_discrete_time_traversal.hpp"

namespace Ariadne {

HybridDiscreteTimeUpperExploration HybridDiscreteTimeUpperScheduler::evolve(
    const DiscreteTimeHybridAutomatonInterface& automaton,
    const HybridEnclosure& initial,
    Integer initial_index,
    Integer termination_index,
    SizeType maximum_nodes,
    SizeType initial_subdivision_depth) {
    return EvolutionDetail::traverse_discrete_hybrid<HybridDiscreteTimeUpperExploration>(
        automaton, initial, initial_index, termination_index, maximum_nodes,
        HybridDiscreteTimeUpperTerminalKind::HORIZON,
        HybridDiscreteTimeUpperTerminalKind::BLOCKED, Semantics::UPPER,
        [&](const HybridEnclosure& source, const Integer& index, SizeType) {
            return HybridDiscreteTimeStepExecutor::execute_certified(automaton, source, index);
        },
        initial_subdivision_depth);
}

HybridDiscreteTimeUpperOrbitProjection HybridDiscreteTimeUpperScheduler::project_orbit(
    const HybridDiscreteTimeUpperExploration& exploration) {
    ListSet<HybridEnclosure> blocked;
    auto orbit = EvolutionDetail::project_discrete_hybrid_orbit(
        exploration, HybridDiscreteTimeUpperTerminalKind::HORIZON,
        HybridDiscreteTimeUpperTerminalKind::BLOCKED, Semantics::UPPER,
        [&](const HybridEnclosure& enclosure) { blocked.adjoin(enclosure); });
    return {std::move(orbit), std::move(blocked)};
}

} // namespace Ariadne
