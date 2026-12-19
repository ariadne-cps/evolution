/***************************************************************************
 *            evolution/hybrid_continuous_trajectory_evidence.hpp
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

/** @file evolution/hybrid_continuous_trajectory_evidence.hpp
 *  @brief Native continuous hybrid outer path evidence.
 */

#ifndef ARIADNE_HYBRID_CONTINUOUS_TRAJECTORY_EVIDENCE_HPP
#define ARIADNE_HYBRID_CONTINUOUS_TRAJECTORY_EVIDENCE_HPP

#include <algorithm>
#include <optional>
#include <stdexcept>
#include <unordered_map>
#include <vector>

#include "evolution/hybrid_evolution_tree.hpp"
#include "numeric/rational.hpp"

namespace Ariadne {

/** @brief A native horizon path and its particular terminal contribution.
 *  @details The checkpoint sequence starts at an admitted initial chart,
 *  retains transitions and same-time checkpoints, and may pass through
 *  retired sources into a shared recombination suffix. The final ordinal
 *  indexes the last checkpoint's committed contributions.
 */
struct HybridContinuousPath {
    std::vector<EvolutionCheckpointId> checkpoints;
    std::size_t final_ordinal;
};

namespace EvolutionDetail {

inline std::optional<RationalInterval> hybrid_continuous_evidence_clock(const HybridEnclosure& enclosure) {
    const auto clock = enclosure.time_function().range();
    const auto l = clock.lower_bound().raw();
    const auto u = clock.upper_bound().raw();
    if (!is_finite(l) || !is_finite(u) || l > u)
        return std::nullopt;
    return RationalInterval(Rational(l), Rational(u));
}

} // namespace EvolutionDetail

/** @brief Stream outer paths of the native UPPER run to an absolute physical horizon.
 *  @details The numerical coverage guarantee is the producer's UPPER
 *  semantics. This read-only audit requires a singleton initial clock,
 *  canonical provenance and exact horizon finals. A local final and
 *  successor are independent alternatives, not mutually exclusive roles.
 *  Recombination is traversed from each retired source to every recorded
 *  replacement. Outer local reach contributions can be shared by all
 *  outgoing alternatives; they are not branch-specific inner images.
 *  Unsupported or prematurely stopped paths prevent a complete cover.
 *  Visitor cancellation returns false. No physical existence is inferred.
 */
template<class Visitor>
bool visit_hybrid_continuous_upper_paths(const HybridContinuousEvolutionRun& run,
                                         const Rational& terminal, Visitor&& visitor) {
    using EvolutionDetail::hybrid_continuous_evidence_clock;
    using Kind = HybridEvolutionSuccessorKind;
    if (!is_finite(terminal))
        throw std::invalid_argument("Nonfinite hybrid continuous horizon");
    if (run.semantics != Semantics::UPPER || !run.history)
        return false;
    const auto& history = *run.history;
    validate_evolution_history(history);
    const auto root = history.root();
    if (!root)
        return false;
    const auto entry_at = [&](EvolutionCheckpointId id) -> const HybridEvolutionEntry& {
        return history.object(id.trajectory).entries.at(id.entry);
    };
    const auto first = hybrid_continuous_evidence_clock(entry_at({*root, 0u}).work.enclosure);
    if (!first || first->lower_bound() != first->upper_bound() || terminal < first->lower_bound())
        return false;

    // Canonical successors point to the original retired checkpoints,
    // never directly to their replacements. Index the replacement edges
    // once, so traversing a source does not rescan the entire genealogy.
    std::unordered_map<const HybridEvolutionEntry*, std::vector<EvolutionCheckpointId>> replacements;
    std::vector<DerivationTreeNodeId> nodes{*root};
    for (std::size_t i = 0u; i != nodes.size(); ++i) {
        const auto node = nodes[i];
        const auto children = history.children(node);
        nodes.insert(nodes.end(), children.begin(), children.end());
        for (const auto source: history.metadata(node).recombined_checkpoints)
            replacements[&entry_at(source)].push_back({node, 0u});
    }

    struct Frame {
        EvolutionCheckpointId id;
        std::size_t next = 0u;
        bool entered = false;
        bool appended = false;
    };
    std::vector<Frame> stack{{{*root, 0u}}};
    std::vector<EvolutionCheckpointId> path;
    bool complete = true;
    bool emitted = false;
    const auto pop = [&] {
        if (stack.back().appended)
            path.pop_back();
        stack.pop_back();
    };

    while (!stack.empty()) {
        auto& frame = stack.back();
        const auto& entry = entry_at(frame.id);
        const auto& enclosure = entry.work.enclosure;
        if (!frame.entered) {
            frame.entered = true;
            if (definitely(enclosure.is_empty())) {
                pop();
                continue;
            }
            const auto clock = hybrid_continuous_evidence_clock(enclosure);
            if (!clock || clock->upper_bound() < first->lower_bound() || clock->lower_bound() > terminal) {
                complete = false;
                pop();
                continue;
            }
            const bool admission = entry.result && !entry.result->successors.empty() &&
                std::all_of(entry.result->successors.begin(), entry.result->successors.end(),
                    [](const auto& successor) { return successor.kind == Kind::INITIAL_SUBDIVISION; });
            if (admission) {
                if (!path.empty() || !entry.result->contributions.empty() ||
                    clock->lower_bound() != first->lower_bound() || clock->upper_bound() != first->upper_bound()) {
                    complete = false;
                    pop();
                }
                continue;
            }

            path.push_back(frame.id);
            frame.appended = true;
            if (entry.result) {
                const auto& local = *entry.result;
                bool has_final = false;
                for (std::size_t j = 0u; j != local.contributions.size(); ++j) {
                    const auto& contribution = local.contributions[j];
                    if (contribution.kind != EvolutionSetKind::FINAL || definitely(contribution.enclosure.is_empty()))
                        continue;
                    const auto final_clock = hybrid_continuous_evidence_clock(contribution.enclosure);
                    if (!final_clock || final_clock->lower_bound() != terminal || final_clock->upper_bound() != terminal) {
                        complete = false;
                        continue;
                    }
                    has_final = true;
                    emitted = true;
                    if (!visitor(HybridContinuousPath{path, j}))
                        return false;
                }
                if (!has_final && local.successors.empty())
                    complete = false;
            }
        }

        if (!entry.result) {
            const auto found = replacements.find(&entry);
            if (found == replacements.end()) {
                complete = false;
                pop();
                continue;
            }
            if (frame.next == found->second.size()) {
                pop();
                continue;
            }
            stack.push_back({found->second[frame.next++]});
            continue;
        }

        const auto& local = *entry.result;
        if (frame.next == local.successors.size()) {
            pop();
            continue;
        }
        const auto& successor = local.successors[frame.next++];
        const auto& destination = entry_at(successor.checkpoint).work.enclosure;
        const auto source_clock = hybrid_continuous_evidence_clock(enclosure);
        const auto destination_clock = hybrid_continuous_evidence_clock(destination);
        bool valid = source_clock && destination_clock &&
                     destination_clock->upper_bound() >= source_clock->lower_bound();
        switch (successor.kind) {
            case Kind::INITIAL_SUBDIVISION:
                valid = valid && !frame.appended && !successor.event && !successor.event_kind &&
                        destination.location() == enclosure.location() &&
                        destination_clock->lower_bound() == first->lower_bound() &&
                        destination_clock->upper_bound() == first->upper_bound();
                break;
            case Kind::CONTINUATION:
            case Kind::RECONDITIONING:
                valid = valid && frame.appended && !successor.event && !successor.event_kind &&
                        destination.location() == enclosure.location();
                break;
            case Kind::TRANSITION:
                valid = valid && frame.appended && successor.event.has_value() && successor.event_kind.has_value();
                break;
            default:
                valid = false;
                break;
        }
        if (!valid) {
            complete = false;
            continue;
        }
        stack.push_back({successor.checkpoint});
    }
    return complete && emitted;
}

} // namespace Ariadne

#endif // ARIADNE_HYBRID_CONTINUOUS_TRAJECTORY_EVIDENCE_HPP
