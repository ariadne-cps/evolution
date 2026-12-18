/***************************************************************************
 *            evolution/discrete_trajectory_evidence.hpp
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

/** @file evolution/discrete_trajectory_evidence.hpp
 *  @brief Conditional horizon evidence for native ordinary discrete trajectories.
 */

#ifndef ARIADNE_DISCRETE_TRAJECTORY_EVIDENCE_HPP
#define ARIADNE_DISCRETE_TRAJECTORY_EVIDENCE_HPP

#include <algorithm>
#include <stdexcept>
#include <vector>

#include "evolution/discrete_evolution_history.hpp"

namespace Ariadne {

/** @brief One uninterrupted native parameter-history candidate.
 *  @details Seed and terminal belong to the same admitted trajectory.
 *  A physical witness must be established in this seed, not in an
 *  independently selected reached outer image. The candidate itself
 *  establishes neither admissibility nor formula satisfaction.
 */
struct DiscreteWitnessCandidate {
    EvolutionCheckpointId seed;
    EvolutionCheckpointId terminal;
};

/** @brief Evidence for an exact requested relative integer horizon.
 *  @details The UPPER conclusion relies on the native numerical image,
 *  initial partition and accepted outer recombination contracts, and on
 *  the caller's admissible initial source and defined dynamics. It is not
 *  a proof of nonemptiness. LOWER candidates require an independently
 *  established physical seed witness. No existential claim is obtained by
 *  combining unrelated candidates or arbitrary points in their enclosures.
 */
struct DiscreteHorizonEvidence {
    bool all_recorded_branches_reach_horizon = false;
    bool upper_coverage_under_source_contract = false;
    std::vector<DiscreteWitnessCandidate> lower_candidates;
};

/** @brief Audit the native ordinary discrete run at the specified full horizon.
 *  @details Explicit, read-only structural and temporal check. No Orbit
 *  projection, enclosure copies, numerical solving or time interpolation.
 *  Invalid canonical provenance throws. An incomplete or unsupported
 *  temporal history yields no corresponding certificate. Initial admission
 *  with no children is conservatively unresolved; no emptiness proof is
 *  inferred from an absent output. A shorter prefix of a longer run is
 *  deliberately not handled by this full-horizon query.
 */
inline DiscreteHorizonEvidence discrete_horizon_evidence(const DiscreteEvolutionRun& run,
                                                          const Integer& horizon) {
    if (horizon < Integer(0))
        throw std::invalid_argument("Discrete evidence horizon must be nonnegative");
    validate_evolution_history(run.history);
    DiscreteHorizonEvidence evidence;
    const auto root = run.history.root();
    if (!root)
        return evidence;

    const auto& history = run.history;
    const auto entry_at = [&](EvolutionCheckpointId id) -> const EvolutionEntry<DiscreteEvolutionCheckpoint, DiscreteEvolutionCommittedResult>& {
        return history.object(id.trajectory).entries.at(id.entry);
    };
    const auto tick_at = [&](EvolutionCheckpointId id) -> const Integer& { return entry_at(id).work.tick; };
    const auto recognized = run.image_contract == DiscreteImageContract::PARAMETRIC_MAP ||
                            run.image_contract == DiscreteImageContract::INDEPENDENT_NONEMPTY_INPUT_BOX;
    bool complete = tick_at({*root, 0u}) == Integer(0);
    std::vector<DerivationTreeNodeId> nodes{*root};
    for (std::size_t n = 0u; n != nodes.size(); ++n) {
        const auto node = nodes[n];
        const auto children = history.children(node);
        nodes.insert(nodes.end(), children.begin(), children.end());
        const auto& trajectory = history.object(node);
        const auto& metadata = history.metadata(node);
        const auto& seed_tick = trajectory.entries.front().work.tick;
        // The only nonzero-tick new trajectories are outer replacements.
        bool linear = metadata.recombined_checkpoints.empty() && seed_tick == Integer(0);
        if (!metadata.recombined_checkpoints.empty()) {
            if (run.semantics != Semantics::UPPER || seed_tick <= Integer(0) || seed_tick >= horizon)
                complete = false;
            for (const auto source: metadata.recombined_checkpoints)
                if (tick_at(source) != seed_tick)
                    complete = false;
        }
        // Check the initial-admission chain independently of other branches,
        // so a stopped sibling cannot invalidate a complete LOWER candidate.
        if (linear) {
            auto admission = node;
            while (const auto parent = history.parent(admission)) {
                const auto& origin = history.metadata(admission).origin;
                if (!origin || !history.metadata(admission).recombined_checkpoints.empty()) {
                    linear = false;
                    break;
                }
                const auto& producer = entry_at({*parent, origin->entry});
                if (producer.work.tick != Integer(0) || !producer.result ||
                    producer.result->kind != DiscreteEvolutionStepKind::INITIAL_SUBDIVISION ||
                    !producer.result->contributions.empty() || producer.result->contribution_tick) {
                    linear = false;
                    break;
                }
                admission = *parent;
            }
        }

        for (std::size_t i = 0u; i != trajectory.entries.size(); ++i) {
            const auto& entry = trajectory.entries[i];
            const auto& tick = entry.work.tick;
            bool valid = tick >= Integer(0) && tick <= horizon;
            if (!entry.result) {
                const bool retired = std::find(trajectory.retired_entries.begin(), trajectory.retired_entries.end(), i)
                                     != trajectory.retired_entries.end();
                // The structural audit already requires every retired entry
                // to be represented by an explicit replacement.
                if (!valid || !retired || run.semantics != Semantics::UPPER || tick <= Integer(0) || tick >= horizon)
                    complete = false;
                linear = false;
                continue;
            }

            const auto& local = *entry.result;
            switch (local.kind) {
                case DiscreteEvolutionStepKind::ADVANCE: {
                    valid = valid && tick < horizon && local.successors.size() == 1u &&
                            local.contribution_tick && *local.contribution_tick == tick + Integer(1);
                    if (valid) {
                        const auto successor = local.successors.front();
                        valid = successor.trajectory == node && successor.entry == i + 1u &&
                                tick_at(successor) == tick + Integer(1);
                    }
                    // Native images record both the covering reach and the
                    // endpoint. A generic callback may omit either.
                    valid = valid && local.contributions.size() == 2u &&
                            local.contributions[0u].kind == EvolutionSetKind::REACH &&
                            local.contributions[1u].kind == EvolutionSetKind::INTERMEDIATE;
                    break;
                }
                case DiscreteEvolutionStepKind::INITIAL_SUBDIVISION:
                    linear = false;
                    valid = valid && i == 0u && tick == Integer(0) &&
                            !local.successors.empty() && local.contributions.empty() && !local.contribution_tick;
                    for (const auto successor: local.successors)
                        if (successor.trajectory == node || successor.entry != 0u || tick_at(successor) != tick)
                            valid = false;
                    break;
                case DiscreteEvolutionStepKind::HORIZON:
                    valid = valid && tick == horizon && local.successors.empty() &&
                            local.contribution_tick && *local.contribution_tick == tick &&
                            local.contributions.size() == 1u && local.contributions.front().kind == EvolutionSetKind::FINAL &&
                            i + 1u == trajectory.entries.size();
                    if (valid && linear && recognized && run.semantics == Semantics::LOWER)
                        evidence.lower_candidates.push_back({{node, 0u}, {node, i}});
                    break;
                case DiscreteEvolutionStepKind::LOWER_SIZE_LIMIT:
                default:
                    valid = false;
                    break;
            }
            if (!valid) {
                complete = false;
                linear = false;
            }
        }
    }
    evidence.all_recorded_branches_reach_horizon = complete;
    evidence.upper_coverage_under_source_contract = complete && recognized && run.semantics == Semantics::UPPER;
    return evidence;
}

} // namespace Ariadne

#endif // ARIADNE_DISCRETE_TRAJECTORY_EVIDENCE_HPP
