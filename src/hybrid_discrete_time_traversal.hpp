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

#include "evolution/hybrid_discrete_time_upper_scheduler.hpp"
#include "evolution/hybrid_orbit.hpp"
#include "evolution/initial_subdivision.hpp"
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
    TerminalKind horizon, TerminalKind stopped, Semantics semantics, ExecuteStep execute_step,
    SizeType initial_subdivision_depth = 0u) {
    auto prepared = prepare_discrete_hybrid_initial(
        automaton, initial, initial_index, termination_index, maximum_nodes);
    auto run = std::make_shared<HybridDiscreteEvolutionRun>();
    run->semantics = semantics;
    run->requested_termination_index = termination_index;
    EvolutionTrajectory<HybridDiscreteEvolutionCheckpoint, HybridDiscreteEvolutionCommittedResult> seed;
    seed.entries.push_back({
        {initial_index, std::move(prepared), std::nullopt},
        std::nullopt,
        std::nullopt
    });
    EvolutionTrajectoryMetadata metadata;
    metadata.pending_entries = 1u;
    const auto root = run->history.create_root(std::move(seed), metadata);

    // Admit the original initial pieces before any tick callback. Count all
    // admission checkpoints in the existing hard budget, including the root.
    if (initial_subdivision_depth != 0u && !initial.previous_events().empty())
        throw std::invalid_argument("Initial subdivision cannot partition an enclosure with prior events");
    (void)publish_initial_admission(
        run->history, run->publication_order, {root, 0u}, initial_subdivision_depth,
        [](const HybridDiscreteEvolutionCheckpoint& work) -> std::optional<HybridDiscreteEvolutionStepResult> {
            auto pieces = initial_subdivision_pieces(work.enclosure, [](const HybridEnclosure& enclosure) -> const Enclosure& {
                return enclosure.continuous_set();
            });
            if (!pieces)
                return std::nullopt;
            HybridDiscreteEvolutionStepResult local{HybridDiscreteEvolutionStepKind::INITIAL_SUBDIVISION, {}, {}};
            for (auto& piece: *pieces)
                local.successors.push_back({work.index, std::move(piece), std::nullopt});
            return local;
        },
        maximum_nodes);

    // Keep breadth-first indexed projection and numerical execution. Initial
    // partition edges belong to the projection but their sources are already
    // committed, so only admitted leaves enter the propagation queue.
    struct Pending {
        EvolutionCheckpointId id;
        std::optional<SizeType> parent;
    };
    std::vector<Pending> pending{
        {{root, 0u}, std::nullopt}
    };
    std::vector<SizeType> ready;
    for (SizeType position = 0u; position < pending.size(); ++position) {
        const auto id = pending[position].id;
        const auto& entry = run->history.object(id.trajectory).entries.at(id.entry);
        if (entry.result) {
            for (const auto child: entry.result->successors)
                pending.push_back({child, position});
        } else {
            ready.push_back(position);
        }
    }
    for (SizeType cursor = 0u; cursor < ready.size(); ++cursor) {
        const SizeType position = ready[cursor];
        const auto id = pending[position].id;
        const auto work = run->history.object(id.trajectory).entries.at(id.entry).work;
        const auto& index = work.index;
        const auto& source = work.enclosure;
        check_discrete_hybrid_index(source, index);
        HybridDiscreteEvolutionStepResult local{HybridDiscreteEvolutionStepKind::ADVANCE, {}, {}};
        if (index != initial_index) {
            local.contributions.push_back({source, EvolutionSetKind::REACH});
            if (index < termination_index)
                local.contributions.push_back({source, EvolutionSetKind::INTERMEDIATE});
        }
        if (index == termination_index) {
            local.kind = HybridDiscreteEvolutionStepKind::HORIZON;
            local.contributions.push_back({source, EvolutionSetKind::FINAL});
        } else {
            auto step = execute_step(source, index, maximum_nodes - pending.size());
            if (step.source_index != index || step.successor_index != index + 1)
                throw std::logic_error("Discrete hybrid step produced inconsistent sample indices");
            if (step.successors.size() > maximum_nodes - pending.size())
                throw std::length_error("Discrete hybrid evolution exceeds node budget");
            if (step.successors.empty()) {
                local.kind = semantics == Semantics::UPPER
                               ? HybridDiscreteEvolutionStepKind::BLOCKED
                               : HybridDiscreteEvolutionStepKind::UNCERTIFIED;
            }
            for (auto& successor: step.successors) {
                check_discrete_hybrid_index(successor.enclosure, step.successor_index);
                local.successors.push_back({step.successor_index, std::move(successor.enclosure),
                                            std::move(successor.branch)});
            }
        }
        // Hybrid discrete outputs describe the already reached source checkpoint.
        if (!local.contributions.empty())
            local.contribution_tick = index;
        // A sole ordinary progression continues its trajectory. Alternatives
        // and transitions derive children; predicate certainty alone is not
        // a whole-trajectory continuation or coverage certificate.
        const bool branches = local.successors.size() > 1u ||
                              (local.successors.size() == 1u &&
                               local.successors[0u].incoming_branch->kind == HybridDiscreteTimeBranchKind::TRANSITION);
        const auto next = publish_evolution_step(run->history, run->publication_order, id, std::move(local), branches);
        for (const auto child: next) {
            ready.push_back(pending.size());
            pending.push_back({child, position});
        }
    }

    // The historical indexed API is a breadth-first projection of the
    // committed genealogy, not the numerical scheduler's storage.
    Exploration result{initial_index, termination_index, {}, {}, run};
    result.nodes.reserve(pending.size());
    for (SizeType position = 0u; position < pending.size(); ++position) {
        const auto& item = pending[position];
        const auto& entry = run->history.object(item.id.trajectory).entries.at(item.id.entry);
        const auto& work = entry.work;
        result.nodes.push_back({work.index, work.enclosure, item.parent, work.incoming_branch});
        switch (entry.result.value().kind) {
            case HybridDiscreteEvolutionStepKind::ADVANCE:
            case HybridDiscreteEvolutionStepKind::INITIAL_SUBDIVISION:
                break;
            case HybridDiscreteEvolutionStepKind::HORIZON:
                result.terminals.push_back({position, horizon});
                break;
            case HybridDiscreteEvolutionStepKind::BLOCKED:
            case HybridDiscreteEvolutionStepKind::UNCERTIFIED:
                result.terminals.push_back({position, stopped});
                break;
            default:
                throw std::logic_error("Unknown discrete hybrid local result kind");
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
        if (node.index == exploration.initial_index && !node.incoming_branch)
            continue; // Admission is not a reached propagation output.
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
