/***************************************************************************
 *            evolution/evolution_history.hpp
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

/** @file evolution/evolution_history.hpp
 *  @brief Paradigm-independent storage for evolution genealogy.
 */

#ifndef ARIADNE_EVOLUTION_HISTORY_HPP
#define ARIADNE_EVOLUTION_HISTORY_HPP

#include <algorithm>
#include <concepts>
#include <cstddef>
#include <optional>
#include <stdexcept>
#include <type_traits>
#include <utility>
#include <vector>

#include "evolution/evolution_contribution.hpp"
#include "tree/derivation_tree.hpp"

namespace Ariadne {

/** @brief Source entry and successor ordinal identifying an append-only derivation.
 *  @details For an entry this refers within its own trajectory; for node metadata
 *  it refers to the parent trajectory. No enclosure is duplicated in this link.
 */
struct EvolutionEntryOrigin {
    std::size_t entry;     //!< Index of the computation that generated this checkpoint.
    std::size_t successor; //!< Index in that computation's result successors.
};

/** @brief Stable checkpoint identity: one entry of a genealogy trajectory. */
struct EvolutionCheckpointId {
    DerivationTreeNodeId trajectory; //!< Stable trajectory node identity.
    std::size_t entry;               //!< Index in the trajectory history.

    /** @brief Compare stable trajectory and entry identities. */
    friend bool operator==(const EvolutionCheckpointId&, const EvolutionCheckpointId&) = default;
};

/** @brief One computational checkpoint and its optional committed local result.
 *  @details Entries are ordered by creation, not necessarily by physical time.
 *  Equal predecessors can identify distinct parallel pieces.
 */
template<class W, class R>
struct EvolutionEntry {
    W work;                                     //!< System-specific checkpoint.
    std::optional<EvolutionEntryOrigin> origin; //!< Same-trajectory predecessor; absent for the seed.
    std::optional<R> result;                     //!< Absent until processing succeeds.
};

/** @brief One trajectory's history, with explicit replacement of pending entries. */
template<class W, class R>
struct EvolutionTrajectory {
    std::vector<EvolutionEntry<W, R>> entries; //!< Seed followed by continuations and numerical pieces.
    std::vector<std::size_t> retired_entries;   //!< Unprocessed checkpoints replaced by recombination.
};

/** @brief Common local completion and origin metadata, independent of physical dynamics.
 *  @note Neither completion nor provenance is an existence or coverage certificate.
 */
struct EvolutionTrajectoryMetadata {
    bool complete = false;                                 //!< All local pieces processed and derived children published; independent of descendants.
    std::optional<EvolutionEntryOrigin> origin;            //!< Parent entry/successor producing the seed, absent for root or replacement.
    std::vector<EvolutionCheckpointId> recombined_checkpoints; //!< Exact multiple-source provenance of a replacement.
    std::size_t pending_entries = 0u;                       //!< Number of still-pending local work items.
};

/** @brief Common genealogy container; backends supply checkpoint, result and policy metadata types. */
template<class W, class R, class M = EvolutionTrajectoryMetadata>
using EvolutionHistory = DerivationTree<EvolutionTrajectory<W, R>, M>;

/** @brief Independent physical roots, in the order supplied by initial sampling.
 *  @details Each member uses the same genealogy as a single-source evolution.
 *  No dummy state or physical transition joins independent initial samples.
 *  IDs are scoped to their tree; empty initial samples give an empty forest.
 */
template<class W, class R, class M = EvolutionTrajectoryMetadata>
struct EvolutionForest {
    struct TreeRun {
        EvolutionHistory<W, R, M> history;
        std::vector<EvolutionCheckpointId> publication_order;
    };
    std::vector<TreeRun> roots;
};

/** @brief Publish a local result and its children before any successor is scheduled.
 *  @details The caller serializes access and decides whether successors derive
 *  distinct trajectories. No scheduling or numerical coverage claim is made here.
 *  Returned identities follow the result's successor order.
 *  The transient result S must differ from R and provide an rvalue
 *  commit(ids) returning R. Successor work is moved into the new entries;
 *  only then is the retained result installed and publication recorded.
 *  The source must be pending, not committed or retired.
 *  On failure the caller must discard the unsuccessful run; the publisher
 *  does not roll back entries already installed by a failing computation.
 */
template<class W, class R, class M, class S>
    requires (!std::is_same_v<R, S>) &&
             requires(S&& result, const std::vector<EvolutionCheckpointId>& ids) {
                 { std::move(result).commit(ids) } -> std::same_as<R>;
             }
std::vector<EvolutionCheckpointId> publish_evolution_step(
    EvolutionHistory<W, R, M>& history, std::vector<EvolutionCheckpointId>& publication_order,
    EvolutionCheckpointId id, S result, bool branches) {
    {
        const auto& trajectory = history.object(id.trajectory);
        const auto& entry = trajectory.entries.at(id.entry);
        const auto& metadata = history.metadata(id.trajectory);
        if (entry.result)
            throw std::logic_error("Cannot publish an evolution checkpoint twice");
        if (std::find(trajectory.retired_entries.begin(), trajectory.retired_entries.end(),
                      id.entry) != trajectory.retired_entries.end())
            throw std::logic_error("Cannot publish a retired evolution checkpoint");
        if (metadata.complete || metadata.pending_entries == 0u)
            throw std::logic_error("Cannot publish an evolution checkpoint without pending work");
    }
    const auto count = result.successors.size();
    std::vector<EvolutionCheckpointId> next;
    next.reserve(count);
    for (std::size_t ordinal = 0u; ordinal != count; ++ordinal) {
        // No reference to the producer survives appending an entry.
        W successor = std::move(result.successors.at(ordinal));
        const EvolutionEntryOrigin origin{id.entry, ordinal};
        if (branches) {
            EvolutionTrajectory<W, R> child;
            child.entries.push_back({std::move(successor), std::nullopt, std::nullopt});
            M child_metadata;
            child_metadata.origin = origin;
            child_metadata.pending_entries = 1u;
            const auto node = history.add_child(id.trajectory, std::move(child), std::move(child_metadata));
            next.push_back({node, 0u});
        } else {
            auto& trajectory = history.object(id.trajectory);
            const auto index = trajectory.entries.size();
            trajectory.entries.push_back({std::move(successor), origin, std::nullopt});
            ++history.metadata(id.trajectory).pending_entries;
            next.push_back({id.trajectory, index});
        }
    }
    history.object(id.trajectory).entries.at(id.entry).result.emplace(std::move(result).commit(next));
    publication_order.push_back(id);
    auto& metadata = history.metadata(id.trajectory);
    --metadata.pending_entries;
    metadata.complete = metadata.pending_entries == 0u;
    return next;
}

/** @brief Project committed contributions in entry creation order.
 *  @details Retired unprocessed entries contribute nothing; any other missing result
 *  makes projection invalid. Completion and locking remain backend responsibilities.
 */
template<class O, class W, class R>
void project_evolution_trajectory(O& orbit, const EvolutionTrajectory<W, R>& trajectory) {
    for (std::size_t index = 0; index != trajectory.entries.size(); ++index) {
        const auto& entry = trajectory.entries[index];
        if (!entry.result) {
            if (std::find(trajectory.retired_entries.begin(), trajectory.retired_entries.end(),
                          index) != trajectory.retired_entries.end())
                continue;
            throw std::logic_error("Cannot project an unprocessed checkpoint into Orbit");
        }
        for (const auto& contribution: entry.result.value().contributions)
            append_evolution_contribution(orbit, contribution);
    }
}

} // namespace Ariadne

#endif // ARIADNE_EVOLUTION_HISTORY_HPP
