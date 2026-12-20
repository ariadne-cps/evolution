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
 *  @brief Native continuous hybrid trajectory evidence.
 */

#ifndef ARIADNE_HYBRID_CONTINUOUS_TRAJECTORY_EVIDENCE_HPP
#define ARIADNE_HYBRID_CONTINUOUS_TRAJECTORY_EVIDENCE_HPP

#include <algorithm>
#include <optional>
#include <stdexcept>
#include <unordered_map>
#include <utility>
#include <vector>

#include "evolution/hybrid_evolution_tree.hpp"
#include "evolution/trajectory_seed_evidence.hpp"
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
    friend bool operator==(const HybridContinuousPath&, const HybridContinuousPath&) = default;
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

/** @brief Necessary coverage of elapsed clock time by recorded flow tubes.
 *  @details The native LOWER step supplies the physical continuation proof.
 *  A union of outer clock intervals alone never establishes existence.
 */
inline bool hybrid_continuous_prefix_recorded(const HybridEvolutionCommittedResult& local,
                                              const Rational& first, const Rational& last) {
    if (last < first)
        return false;
    if (last == first)
        return true;
    std::vector<RationalInterval> clocks;
    for (const auto& contribution: local.contributions) {
        if (contribution.kind != EvolutionSetKind::REACH || definitely(contribution.enclosure.is_empty()))
            continue;
        const auto clock = hybrid_continuous_evidence_clock(contribution.enclosure);
        if (!clock)
            return false;
        clocks.push_back(*clock);
    }
    std::sort(clocks.begin(), clocks.end(), [](const auto& a, const auto& b) {
        return a.lower_bound() < b.lower_bound();
    });
    Rational covered = first;
    for (const auto& clock: clocks) {
        if (clock.lower_bound() > covered)
            break;
        if (clock.upper_bound() > covered)
            covered = clock.upper_bound();
    }
    return covered >= last;
}

/** @brief Match effective targets without treating overlapping bounds as equality. */
inline bool hybrid_same_horizon(const Real& a, const Real& b) {
    return a.managed_pointer() == b.managed_pointer() || same(a, b);
}

/** @brief Audit one terminal selection against the requested native target. */
inline bool hybrid_horizon_final_matches(const HybridEvolutionCommittedResult& local, std::size_t ordinal,
                                         const Real& target, const RationalInterval& target_bounds,
                                         const RationalInterval& clock, bool lower, bool legacy_exact_lower = true) {
    const bool exact_clock = clock.lower_bound() == target_bounds.upper_bound() &&
                             clock.upper_bound() == target_bounds.lower_bound();
    for (const auto& selection: local.horizon_finals) {
        if (selection.contribution_ordinal != ordinal)
            continue;
        if (!hybrid_same_horizon(selection.horizon, target))
            return false;
        // Exact clocks retain the previous native path contract. A rounded
        // slice needs explicit LOWER continuation evidence, not just a
        // nonempty outer time section.
        if (lower && !selection.lower_continuation && !(legacy_exact_lower && exact_clock))
            return false;
        return clock.lower_bound() <= target_bounds.lower_bound() &&
               clock.upper_bound() >= target_bounds.upper_bound();
    }
    // A terminating event or jump limit exactly at the requested instant
    // remains usable. A rounded unmarked final is never a horizon proof.
    return exact_clock && (!lower || legacy_exact_lower);
}

/** @brief Shared traversal of native hybrid horizon paths.
 *  @details The numerical coverage guarantee is the producer's UPPER
 *  semantics. This read-only audit requires canonical provenance and
 *  explicit horizon selection for rounded finals. A local final and
 *  successor are independent alternatives, not mutually exclusive roles.
 *  Recombination is traversed from each retired source to every recorded
 *  replacement. Outer local reach contributions can be shared by all
 *  outgoing alternatives; they are not branch-specific inner images.
 *  Unsupported or prematurely stopped paths prevent a complete cover.
 *  LOWER excludes recombination and incomplete flow observations; its
 *  candidates are not a complete cover. Visitor cancellation returns false.
 *  No physical existence is inferred from this traversal alone.
 */
template<class Visitor>
bool visit_hybrid_continuous_paths(const HybridContinuousEvolutionRun& run,
                                   const Real& target, Visitor&& visitor) {
    using Kind = HybridEvolutionSuccessorKind;
    const auto bounds = target.get(dp);
    if (!is_finite(bounds.lower_raw()) || !is_finite(bounds.upper_raw()))
        throw std::invalid_argument("Nonfinite hybrid continuous horizon");
    const RationalInterval target_bounds(Rational(bounds.lower_raw()), Rational(bounds.upper_raw()));
    const Rational terminal = target_bounds.upper_bound();
    if ((run.semantics != Semantics::UPPER && run.semantics != Semantics::LOWER) || !run.history)
        return false;
    const bool lower = run.semantics == Semantics::LOWER;
    const auto& history = *run.history;
    validate_evolution_history(history);
    const auto root = history.root();
    if (!root)
        return false;
    const auto entry_at = [&](EvolutionCheckpointId id) -> const HybridEvolutionEntry& {
        return history.object(id.trajectory).entries.at(id.entry);
    };
    const auto first = hybrid_continuous_evidence_clock(entry_at({*root, 0u}).work.enclosure);
    if (!first || static_cast<bool>(terminal < first->lower_bound()))
        return false;

    // Preserve the old exact-clock fallback only in its original domain.
    // A newly admitted uncertain initial clock requires explicit LOWER
    // continuation evidence even if the terminal chart is a singleton.
    const bool legacy_exact_lower = first->lower_bound() == first->upper_bound();

    // Canonical successors point to the original retired checkpoints,
    // never directly to their replacements. Index the replacement edges
    // once, so traversing a source does not rescan the entire genealogy.
    std::unordered_map<const HybridEvolutionEntry*, std::vector<EvolutionCheckpointId>> replacements;
    std::vector<DerivationTreeNodeId> nodes{*root};
    for (std::size_t i = 0u; i != nodes.size(); ++i) {
        const auto node = nodes[i];
        const auto children = history.children(node);
        nodes.insert(nodes.end(), children.begin(), children.end());
        for (const auto source: history.metadata(node).recombined_checkpoints) {
            // A recombination only has outer coverage semantics.
            if (lower)
                return false;
            replacements[&entry_at(source)].push_back({node, 0u});
        }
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
            if (!clock || static_cast<bool>(clock->upper_bound() < first->lower_bound() || clock->lower_bound() > terminal)) {
                complete = false;
                pop();
                continue;
            }
            const bool admission = entry.result && !entry.result->successors.empty() &&
                                   std::all_of(entry.result->successors.begin(), entry.result->successors.end(),
                                               [](const auto& successor) { return successor.kind == Kind::INITIAL_SUBDIVISION; });
            if (admission) {
                if (!path.empty() || !entry.result->contributions.empty() ||
                    clock->upper_bound() < first->lower_bound() || clock->lower_bound() > first->upper_bound()) {
                    complete = false;
                    pop();
                }
                continue;
            }

            // The producer may have admitted an initial chart whose time
            // straddles the stopping time. Its horizon section alone does
            // not prove that the whole admitted source starts in time.
            // Check the admitted source rather than the wider root bound.
            if (path.empty()) {
                const Rational latest = clock->upper_bound() < first->upper_bound() ? clock->upper_bound() : first->upper_bound();
                if (latest > target_bounds.lower_bound()) {
                    complete = false;
                    pop();
                    continue;
                }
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
                    if (!final_clock || !hybrid_horizon_final_matches(local, j, target, target_bounds, *final_clock, lower, legacy_exact_lower)) {
                        complete = false;
                        continue;
                    }
                    if (lower) {
                        bool prefix_valid;
                        if (entry.work.phase == HybridEvolutionPhase::PROCESS_STARTING_EVENTS) {
                            // Starting-event processing has no swept interval.
                            // Only a certified whole-source horizon selection
                            // (or the legacy exact-clock case) can end here.
                            prefix_valid = clock->lower_bound() == terminal && clock->upper_bound() == target_bounds.lower_bound();
                            for (const auto& selection: local.horizon_finals) {
                                if (selection.contribution_ordinal == j && selection.lower_continuation &&
                                    hybrid_same_horizon(selection.horizon, target)) {
                                    prefix_valid = true;
                                    break;
                                }
                            }
                        } else {
                            prefix_valid = hybrid_continuous_prefix_recorded(local, clock->lower_bound(), terminal);
                        }
                        if (!prefix_valid) {
                            complete = false;
                            continue;
                        }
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
        bool valid = source_clock && destination_clock;
        if (valid)
            valid = destination_clock->upper_bound() >= source_clock->lower_bound();
        if (!valid) {
            complete = false;
            continue;
        }
        switch (successor.kind) {
            case Kind::INITIAL_SUBDIVISION:
                valid = valid && !frame.appended && !successor.event && !successor.event_kind &&
                        destination.location() == enclosure.location() &&
                        destination_clock->upper_bound() >= source_clock->lower_bound() &&
                        destination_clock->lower_bound() <= source_clock->upper_bound();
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
        if (valid && lower && successor.kind != Kind::INITIAL_SUBDIVISION) {
            if (entry.work.phase == HybridEvolutionPhase::PROCESS_STARTING_EVENTS ||
                successor.kind == Kind::RECONDITIONING) {
                // Starting-event processing and chart replacement consume
                // no physical time. Do not invent a swept interval from them.
                valid = destination_clock->lower_bound() >= source_clock->lower_bound() &&
                        destination_clock->upper_bound() <= source_clock->upper_bound();
            } else {
                valid = hybrid_continuous_prefix_recorded(local, source_clock->lower_bound(),
                                                          destination_clock->upper_bound());
            }
        }
        if (!valid) {
            complete = false;
            continue;
        }
        stack.push_back({successor.checkpoint});
    }
    return !lower && complete && emitted;
}

} // namespace EvolutionDetail

/** @brief Visit complete native UPPER paths; return true only for a complete cover. */
template<class Visitor>
bool visit_hybrid_continuous_upper_paths(const HybridContinuousEvolutionRun& run,
                                         const Real& terminal, Visitor&& visitor) {
    if (run.semantics != Semantics::UPPER)
        return false;
    return EvolutionDetail::visit_hybrid_continuous_paths(run, terminal, std::forward<Visitor>(visitor));
}

/** @brief Visit complete native LOWER paths, independently of stopped siblings.
 *  @details Each native branch retains its reached-subset guarantee.
 *  Structural clock/flow checks exclude incomplete observations, not
 *  replace the numerical proof. The visitor can stop at its own budget.
 */
template<class Visitor>
void visit_hybrid_continuous_lower_paths(const HybridContinuousEvolutionRun& run,
                                         const Real& terminal, Visitor&& visitor) {
    if (run.semantics == Semantics::LOWER)
        EvolutionDetail::visit_hybrid_continuous_paths(run, terminal, std::forward<Visitor>(visitor));
}

/** @brief Certify a nonempty admitted source for a complete native LOWER path.
 *  @details This certifies the whole path, not a restriction of later
 *  numerical charts to the selected source parameters. No coordinate
 *  correspondence is assumed across resets or reconditioning.
 */
inline bool hybrid_continuous_witness_seed_feasible(const HybridContinuousEvolutionRun& run,
                                                    const Real& terminal, const HybridContinuousPath& path,
                                                    const ExactBoxType& box) {
    if (run.semantics != Semantics::LOWER || path.checkpoints.empty())
        return false;
    bool found = false;
    visit_hybrid_continuous_lower_paths(run, terminal, [&](const HybridContinuousPath& candidate) {
        found = candidate == path;
        return !found;
    });
    if (!found)
        return false;
    const auto id = path.checkpoints.front();
    const auto& seed = run.history->object(id.trajectory).entries.at(id.entry).work.enclosure;
    return EvolutionDetail::trajectory_seed_box_feasible(seed.continuous_set(), box);
}

} // namespace Ariadne

#endif // ARIADNE_HYBRID_CONTINUOUS_TRAJECTORY_EVIDENCE_HPP
