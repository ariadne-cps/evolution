/***************************************************************************
 *            evolution/hybrid_discrete_trajectory_evidence.hpp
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

/** @file evolution/hybrid_discrete_trajectory_evidence.hpp
 *  @brief Whole-path evidence from native discrete hybrid evolution.
 */

#ifndef ARIADNE_HYBRID_DISCRETE_TRAJECTORY_EVIDENCE_HPP
#define ARIADNE_HYBRID_DISCRETE_TRAJECTORY_EVIDENCE_HPP

#include <vector>

#include "evolution/hybrid_discrete_time_evolver.hpp"
#include "evolution/trajectory_seed_evidence.hpp"
#include "numeric/rational.hpp"

namespace Ariadne {

/** @brief Canonical admitted seed and one checkpoint per subsequent integer tick.
 *  @details Initial subdivision ancestors are not signal samples.
 */
using HybridDiscretePath = std::vector<EvolutionCheckpointId>;

namespace EvolutionDetail {

inline bool hybrid_discrete_evidence_at(const HybridEnclosure& enclosure, const Integer& index) {
    const auto clock = enclosure.time_function().range();
    const auto l = clock.lower_bound().raw();
    const auto u = clock.upper_bound().raw();
    return is_finite(l) && is_finite(u) && Rational(l) == Rational(index) && Rational(u) == Rational(index);
}

} // namespace EvolutionDetail

/** @brief Visit complete native discrete hybrid paths lazily, in successor order.
 *  @details The requested terminal index is absolute. Native UPPER retains
 *  all possible branches, while native LOWER admits only whole-source
 *  certified continuations. A path is not by itself a nonemptiness proof.
 *  Return true only for UPPER when traversal completes and every nonempty
 *  explored branch reaches the requested horizon. A blocked or unsupported
 *  branch conservatively prevents claiming complete coverage. LOWER
 *  candidates from other branches may still be visited. No numerical
 *  enclosure is copied and no recombination is assumed in this scheduler.
 *  Structural provenance violations throw; a false visitor stops traversal.
 */
template<class Visitor>
bool visit_hybrid_discrete_paths(const HybridDiscreteEvolutionRun& run,
                                 const Integer& terminal, Visitor&& visitor) {
    using Kind = HybridDiscreteEvolutionStepKind;
    using EvolutionDetail::hybrid_discrete_evidence_at;
    validate_evolution_history(run.history);
    const auto& history = run.history;
    const auto root = history.root();
    if (!root || (run.semantics != Semantics::UPPER && run.semantics != Semantics::LOWER))
        return false;
    const auto entry_at = [&](EvolutionCheckpointId id) -> const auto& {
        return history.object(id.trajectory).entries.at(id.entry);
    };
    const auto& initial = entry_at({*root, 0u}).work;
    const Integer first = initial.index;
    if (terminal < first || initial.incoming_branch)
        return false;

    // Explicit stack avoids recursive depth proportional to the horizon.
    struct Frame {
        EvolutionCheckpointId id;
        std::size_t next = 0u;
        bool entered = false;
        bool appended = false;
    };
    std::vector<Frame> stack{{{*root, 0u}}};
    HybridDiscretePath path;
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
        const auto& work = entry.work;
        if (!frame.entered) {
            frame.entered = true;
            if (!entry.result || !history.metadata(frame.id.trajectory).recombined_checkpoints.empty() ||
                work.index < first || work.index > terminal ||
                !hybrid_discrete_evidence_at(work.enclosure, work.index)) {
                complete = false;
                pop();
                continue;
            }
            if (definitely(work.enclosure.continuous_set().is_empty())) {
                pop();
                continue;
            }

            const auto& local = *entry.result;
            if (local.kind == Kind::INITIAL_SUBDIVISION) {
                if (!path.empty() || work.index != first || work.incoming_branch ||
                    local.successors.empty() || !local.contributions.empty() || local.contribution_tick) {
                    complete = false;
                    pop();
                }
                continue;
            }

            if (work.index != first + Integer(path.size()) ||
                (work.index == first ? work.incoming_branch.has_value() : !work.incoming_branch.has_value())) {
                complete = false;
                pop();
                continue;
            }
            path.push_back(frame.id);
            frame.appended = true;

            // These outputs describe the current reached checkpoint, not
            // the next tick as in the ordinary discrete scheduler.
            const bool at_horizon = local.kind == Kind::HORIZON;
            const bool advance = local.kind == Kind::ADVANCE;
            bool valid = (at_horizon && work.index == terminal && local.successors.empty()) ||
                         (advance && work.index < terminal && !local.successors.empty());
            const std::size_t expected = (work.index == first ? 0u : (at_horizon ? 1u : 2u)) +
                                         (at_horizon ? 1u : 0u);
            valid = valid && local.contributions.size() == expected &&
                    (expected == 0u ? !local.contribution_tick
                                    : local.contribution_tick && *local.contribution_tick == work.index);
            for (std::size_t i = 0u; valid && i != local.contributions.size(); ++i) {
                const auto& contribution = local.contributions[i];
                const auto kind = at_horizon && i + 1u == expected ? EvolutionSetKind::FINAL
                                : i == 0u                          ? EvolutionSetKind::REACH
                                                                   : EvolutionSetKind::INTERMEDIATE;
                valid = contribution.kind == kind && contribution.enclosure.location() == work.enclosure.location() &&
                        hybrid_discrete_evidence_at(contribution.enclosure, work.index);
            }
            if (!valid) {
                complete = false;
                pop();
                continue;
            }
            if (at_horizon) {
                emitted = true;
                if (!visitor(path))
                    return false;
                pop();
                continue;
            }
        }

        const auto& local = *entry.result;
        if (frame.next == local.successors.size()) {
            pop();
            continue;
        }
        const auto next = local.successors[frame.next++];
        const auto& destination = entry_at(next).work;
        bool valid;
        if (local.kind == Kind::INITIAL_SUBDIVISION) {
            valid = destination.index == work.index && !destination.incoming_branch &&
                    destination.enclosure.location() == work.enclosure.location();
        } else {
            valid = destination.index == work.index + Integer(1) && destination.incoming_branch.has_value();
            if (valid) {
                const auto& branch = *destination.incoming_branch;
                valid = branch.target == destination.enclosure.location() &&
                        (run.semantics != Semantics::LOWER || branch.certain);
                if (branch.kind == HybridDiscreteTimeBranchKind::PROGRESSION)
                    valid = valid && !branch.event && destination.enclosure.location() == work.enclosure.location();
                else if (branch.kind == HybridDiscreteTimeBranchKind::TRANSITION)
                    valid = valid && branch.event.has_value();
                else
                    valid = false;
            }
        }
        if (!valid) {
            complete = false;
            continue;
        }
        stack.push_back({next});
    }
    return run.semantics == Semantics::UPPER && complete && emitted;
}

/** @brief Establish physical existence on a native complete LOWER path.
 *  @details Certify a nonempty parameter box in its admitted initial chart.
 *  The actual admissible initial-source assumption is inherited from
 *  Evolution. Whole-source branch certificates preserve a physical
 *  continuation across progressions and resets. The returned evidence
 *  applies to the whole path, not to independent points or restrictions
 *  of reached enclosures, even when reset or input charts change.
 */
inline bool hybrid_discrete_witness_seed_feasible(const HybridDiscreteEvolutionRun& run,
                                                  const Integer& terminal, const HybridDiscretePath& path,
                                                  const ExactBoxType& box) {
    if (run.semantics != Semantics::LOWER || path.empty())
        return false;
    bool found = false;
    visit_hybrid_discrete_paths(run, terminal, [&](const HybridDiscretePath& candidate) {
        found = candidate == path;
        return !found;
    });
    if (!found)
        return false;
    const auto& seed = run.history.object(path.front().trajectory).entries.at(path.front().entry).work.enclosure;
    return EvolutionDetail::trajectory_seed_box_feasible(seed.continuous_set(), box);
}

} // namespace Ariadne

#endif // ARIADNE_HYBRID_DISCRETE_TRAJECTORY_EVIDENCE_HPP
