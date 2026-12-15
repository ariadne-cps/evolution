/***************************************************************************
 *            src/hybrid_discrete_time_traversal.hpp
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

/** @file src/hybrid_discrete_time_traversal.hpp
 *  @brief Common integer-time hybrid worklist and orbit projection.
 */

#ifndef ARIADNE_EVOLUTION_HYBRID_DISCRETE_TIME_TRAVERSAL_HPP
#define ARIADNE_EVOLUTION_HYBRID_DISCRETE_TIME_TRAVERSAL_HPP

#include <stdexcept>
#include <utility>

#include "evolution/hybrid_discrete_time_step_executor.hpp"
#include "evolution/hybrid_orbit.hpp"
#include "hybrid_discrete_time_inclusion_capability.hpp"

namespace Ariadne::EvolutionDetail {

// The discrete index must describe the whole validated time set, not merely
// intersect it. In particular, ambiguous or non-singleton clocks are rejected.
inline Void check_discrete_hybrid_index(const HybridEnclosure& enclosure, const Integer& index) {
    const Real expected_time(index);
    const UpperIntervalType range = enclosure.time_range();
    if (!definitely(range.lower_bound() >= expected_time) ||
        !definitely(range.upper_bound() <= expected_time))
        throw std::invalid_argument("Discrete hybrid enclosure global time does not match sample index");
}

inline HybridEnclosure prepare_discrete_hybrid_initial(
    const DiscreteTimeHybridAutomatonInterface& automaton,
    const HybridEnclosure& initial, const Integer& initial_index,
    const Integer& termination_index, SizeType maximum_nodes) {
    if (termination_index < initial_index)
        throw std::invalid_argument("Discrete hybrid termination index precedes initial index");
    if (maximum_nodes == 0u)
        throw std::invalid_argument("Discrete hybrid maximum node budget must be positive");
    if (!automaton.has_mode(initial.location()))
        throw std::invalid_argument("Discrete hybrid initial mode does not exist");
    if (initial.state_space() != automaton.state_space(initial.location()))
        throw std::invalid_argument("Discrete hybrid initial state space mismatch");
    HybridEnclosure prepared = initial;
    if (automaton.has_inclusion(initial.location()))
        prepared = prepare_discrete_inclusion_source(automaton, initial);
    else if (automaton.has_equation(initial.location())) {
        const auto& equation = automaton.equation(initial.location());
        if (initial.auxiliary_space().dimension() != 0u &&
            initial.auxiliary_space() != equation.auxiliary_space())
            throw std::invalid_argument("Discrete hybrid initial auxiliary space mismatch");
        // Match inclusion/continuous preparation before publishing the root,
        // rather than waiting for the first numerical image to attach outputs.
        prepared.set_auxiliary(equation.auxiliary_space().variables(), equation.auxiliary_function());
    } else
        throw std::invalid_argument("Discrete hybrid initial mode has unsupported dynamics");
    check_discrete_hybrid_index(prepared, initial_index);

    return prepared;
}

// The existing worklist algorithm is independent of the requested
// semantics. Only step admission and the reason for stopping differ.
template<class Exploration, class TerminalKind, class ExecuteStep>
Exploration traverse_discrete_hybrid(
    const DiscreteTimeHybridAutomatonInterface& automaton,
    const HybridEnclosure& initial, const Integer& initial_index,
    const Integer& termination_index, SizeType maximum_nodes,
    TerminalKind horizon, TerminalKind stopped, ExecuteStep execute_step) {
    auto prepared = prepare_discrete_hybrid_initial(
        automaton, initial, initial_index, termination_index, maximum_nodes);
    Exploration result{initial_index, termination_index, {}, {}};
    result.nodes.push_back({initial_index, std::move(prepared), std::nullopt, std::nullopt});

    for (SizeType position = 0u; position < result.nodes.size(); ++position) {
        const Integer index = result.nodes[position].index;
        const HybridEnclosure source = result.nodes[position].enclosure;
        check_discrete_hybrid_index(source, index);
        if (index == termination_index) {
            result.terminals.push_back({position, horizon});
            continue;
        }
        // The source is independent of vector growth. Preserve the existing
        // all-or-fail node budget; LOWER checks it before imaging its choices.
        auto step = execute_step(source, index, maximum_nodes - result.nodes.size());
        if (step.source_index != index || step.successor_index != index + 1)
            throw std::logic_error("Discrete hybrid step produced inconsistent sample indices");
        if (step.successors.size() > maximum_nodes - result.nodes.size())
            throw std::length_error("Discrete hybrid evolution exceeds node budget");
        if (step.successors.empty()) {
            result.terminals.push_back({position, stopped});
            continue;
        }
        for (auto& successor: step.successors) {
            check_discrete_hybrid_index(successor.enclosure, step.successor_index);
            result.nodes.push_back({step.successor_index, std::move(successor.enclosure),
                                    position, std::move(successor.branch)});
        }
    }
    return result;
}

// Both semantics publish reached nodes and horizon leaves identically.
// The caller interprets non-horizon stop reasons without promoting them.
template<class Exploration, class TerminalKind, class RecordStopped>
Orbit<HybridEnclosure> project_discrete_hybrid_orbit(
    const Exploration& exploration, TerminalKind horizon, TerminalKind stopped,
    Semantics semantics, RecordStopped record_stopped) {
    if (exploration.nodes.empty())
        throw std::invalid_argument("Cannot project an empty discrete hybrid exploration");
    Orbit<HybridEnclosure> orbit(exploration.nodes.front().enclosure, evolution_time_domain_type<DiscreteTimeHybridAutomatonInterface>, semantics);
    for (SizeType position = 1u; position < exploration.nodes.size(); ++position) {
        const auto& node = exploration.nodes[position];
        orbit.adjoin_reach(node.enclosure);
        if (node.index < exploration.termination_index)
            orbit.adjoin_intermediate(node.enclosure);
    }
    for (const auto& terminal: exploration.terminals) {
        if (terminal.node_index >= exploration.nodes.size())
            throw std::invalid_argument("Discrete hybrid terminal references an invalid node");
        const auto& node = exploration.nodes[terminal.node_index];
        if (terminal.kind == horizon) {
            if (node.index != exploration.termination_index)
                throw std::invalid_argument("Discrete hybrid horizon terminal has wrong index");
            orbit.adjoin_final(node.enclosure);
        } else if (terminal.kind == stopped) {
            if (node.index >= exploration.termination_index)
                throw std::invalid_argument("Discrete hybrid stopped terminal is not before horizon");
            record_stopped(node.enclosure);
        } else {
            throw std::invalid_argument("Unknown discrete hybrid terminal kind");
        }
    }
    return orbit;
}

} // namespace Ariadne::EvolutionDetail

#endif // ARIADNE_EVOLUTION_HYBRID_DISCRETE_TIME_TRAVERSAL_HPP
