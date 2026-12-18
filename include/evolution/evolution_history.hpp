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
#include <unordered_map>
#include <unordered_set>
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

/** @brief Check canonical checkpoint provenance and local accounting.
 *  @details Explicit, read-only audit of a quiescent history, including pending
 *  work. Throws logic_error on an invariant violation. No numerical payloads
 *  are copied; auxiliary graph storage is temporary. Structural consistency
 *  does not certify physical coverage, existence, or witness compatibility.
 */
template<class W, class R, class M>
void validate_evolution_history(const EvolutionHistory<W, R, M>& history) {
    using Entry = EvolutionEntry<W, R>;
    const auto root = history.root();
    if (!root)
        return;

    const auto require = [](bool condition, const char* message) {
        if (!condition)
            throw std::logic_error(message);
    };
    const auto successor_id = [](const auto& successor) -> EvolutionCheckpointId {
        if constexpr (std::is_same_v<std::remove_cvref_t<decltype(successor)>, EvolutionCheckpointId>)
            return successor;
        else
            return successor.checkpoint;
    };
    const auto entry_at = [&](EvolutionCheckpointId id) -> const Entry& {
        require(history.contains(id.trajectory), "Genealogy refers to a foreign trajectory");
        const auto& entries = history.object(id.trajectory).entries;
        require(id.entry < entries.size(), "Genealogy refers to an unknown checkpoint");
        return entries.at(id.entry);
    };

    std::vector<DerivationTreeNodeId> nodes{*root};
    std::unordered_map<const Entry*, std::size_t> index;
    for (std::size_t i = 0u; i != nodes.size(); ++i) {
        const auto node = nodes[i];
        const auto children = history.children(node);
        nodes.insert(nodes.end(), children.begin(), children.end());
        const auto& entries = history.object(node).entries;
        require(!entries.empty(), "Genealogy trajectory has no seed");
        for (const auto& entry: entries)
            index.emplace(&entry, index.size());
    }

    std::vector<std::vector<std::size_t>> outgoing(index.size());
    std::vector<std::size_t> indegree(index.size(), 0u);
    std::vector<bool> retired(index.size(), false), replaced(index.size(), false);
    const auto add_edge = [&](const Entry& source, const Entry& target) {
        const auto from = index.at(&source);
        const auto to = index.at(&target);
        outgoing[from].push_back(to);
        ++indegree[to];
    };

    // Retirement is a property of the original pending checkpoint, not a
    // replacement of the producer's recorded successor identity.
    for (const auto node: nodes) {
        const auto& trajectory = history.object(node);
        for (const auto ordinal: trajectory.retired_entries) {
            require(ordinal < trajectory.entries.size(), "Unknown retired checkpoint");
            const auto& entry = trajectory.entries.at(ordinal);
            const auto id = index.at(&entry);
            require(!retired[id] && !entry.result, "Duplicate or committed retired checkpoint");
            retired[id] = true;
        }
    }

    for (const auto node: nodes) {
        const auto& trajectory = history.object(node);
        const auto& metadata = history.metadata(node);
        const auto parent = history.parent(node);
        const auto& seed = trajectory.entries.front();
        require(!seed.origin, "Genealogy seed has a same-trajectory origin");
        require(!metadata.origin || metadata.recombined_checkpoints.empty(), "Conflicting seed provenance");
        if (!parent) {
            require(!metadata.origin && metadata.recombined_checkpoints.empty(), "Physical root has a predecessor");
        } else {
            require(metadata.origin.has_value() || !metadata.recombined_checkpoints.empty(), "Child seed has no provenance");
        }
        const auto check_origin = [&](EvolutionCheckpointId source, std::size_t ordinal, EvolutionCheckpointId target) {
            const auto& entry = entry_at(source);
            require(entry.result.has_value(), "Genealogy origin has no committed producer");
            require(ordinal < entry.result->successors.size(), "Genealogy origin has an invalid successor ordinal");
            require(successor_id(entry.result->successors.at(ordinal)) == target, "Genealogy origin does not match canonical successor");
            add_edge(entry, entry_at(target));
        };
        if (parent && metadata.origin)
            check_origin({*parent, metadata.origin->entry}, metadata.origin->successor, {node, 0u});
        for (const auto& source_id: metadata.recombined_checkpoints) {
            const auto& source = entry_at(source_id);
            const auto source_index = index.at(&source);
            require(retired[source_index], "Recombination source is not retired");
            // A source may legitimately contribute to several replacement
            // outputs. Do not require a one-to-one recombination relation.
            replaced[source_index] = true;
            add_edge(source, seed);
        }

        std::size_t pending = 0u;
        for (std::size_t i = 0u; i != trajectory.entries.size(); ++i) {
            const auto& entry = trajectory.entries[i];
            if (i != 0u) {
                require(entry.origin.has_value() && entry.origin->entry < i, "Invalid same-trajectory origin");
                check_origin({node, entry.origin->entry}, entry.origin->successor, {node, i});
            }
            if (!entry.result) {
                if (!retired[index.at(&entry)])
                    ++pending;
                continue;
            }
            for (std::size_t ordinal = 0u; ordinal != entry.result->successors.size(); ++ordinal) {
                const auto target = successor_id(entry.result->successors.at(ordinal));
                const auto& destination = entry_at(target);
                if (target.trajectory == node) {
                    require(target.entry > i && destination.origin.has_value(), "Invalid continuation successor");
                    require(destination.origin->entry == i && destination.origin->successor == ordinal, "Continuation successor origin mismatch");
                } else {
                    const auto& child = history.metadata(target.trajectory);
                    require(target.entry == 0u && history.parent(target.trajectory) == std::optional<DerivationTreeNodeId>(node),
                            "Branch successor is not a direct child seed");
                    require(child.origin.has_value() && child.recombined_checkpoints.empty(), "Branch successor has invalid provenance");
                    require(child.origin->entry == i && child.origin->successor == ordinal, "Branch successor origin mismatch");
                }
            }
        }
        require(metadata.pending_entries == pending, "Genealogy pending count mismatch");
        require(metadata.complete == (pending == 0u), "Genealogy local completion mismatch");
    }

    require(retired == replaced, "Retired checkpoint has no recorded replacement");
    // Tree placement alone does not exclude cycles through cross-node
    // recombination provenance. Check the actual directed checkpoint graph.
    std::vector<std::size_t> ready;
    for (std::size_t i = 0u; i != indegree.size(); ++i)
        if (indegree[i] == 0u)
            ready.push_back(i);
    for (std::size_t i = 0u; i != ready.size(); ++i)
        for (const auto target: outgoing[ready[i]])
            if (--indegree[target] == 0u)
                ready.push_back(target);
    require(ready.size() == index.size(), "Cyclic genealogy provenance");
}

namespace EvolutionDetail {

/** @brief Install canonical successors and commit their producer.
 *  @details The caller serializes access. For each ordinal, placement returns
 *  fresh child metadata or nullopt for a same-node continuation, before
 *  take_work consumes the numerical payload. Commit consumes the remaining
 *  transient result and ordered IDs. The source must be pending. No new
 *  work may be scheduled until the function returns successfully.
 *  This core neither records a global order nor chooses scheduler policies.
 *  A failure after mutation invalidates the run; there is no rollback.
 */
template<class W, class R, class M, class S, class Placement, class TakeWork, class Commit>
    requires (!std::is_same_v<R, std::remove_cvref_t<S>>) &&
             requires(S&& result, Commit& commit, const std::vector<EvolutionCheckpointId>& ids) {
                 { commit(std::move(result), ids) } -> std::same_as<R>;
             }
std::vector<EvolutionCheckpointId> publish_canonical_step(
    EvolutionHistory<W, R, M>& history, EvolutionCheckpointId id, S&& result,
    Placement placement, TakeWork take_work, Commit commit) {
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
        // Decide placement while the transient payload is intact. No reference
        // to an installed history entry survives appending a successor.
        auto& payload = result.successors.at(ordinal);
        std::optional<M> child_metadata = placement(ordinal, std::as_const(payload));
        W successor = take_work(std::move(payload));
        const EvolutionEntryOrigin origin{id.entry, ordinal};
        if (child_metadata) {
            EvolutionTrajectory<W, R> child;
            child.entries.push_back({std::move(successor), std::nullopt, std::nullopt});
            child_metadata->origin = origin;
            child_metadata->pending_entries = 1u;
            child_metadata->complete = false;
            const auto node = history.add_child(id.trajectory, std::move(child), std::move(*child_metadata));
            next.push_back({node, 0u});
        } else {
            auto& trajectory = history.object(id.trajectory);
            const auto index = trajectory.entries.size();
            trajectory.entries.push_back({std::move(successor), origin, std::nullopt});
            ++history.metadata(id.trajectory).pending_entries;
            next.push_back({id.trajectory, index});
        }
    }
    history.object(id.trajectory).entries.at(id.entry).result.emplace(commit(std::move(result), std::as_const(next)));
    auto& metadata = history.metadata(id.trajectory);
    --metadata.pending_entries;
    metadata.complete = metadata.pending_entries == 0u;
    return next;
}

/** @brief One replacement work item with the exact source provenance in its metadata. */
template<class W, class M>
struct EvolutionReplacement {
    W work;
    M metadata;
};

/** @brief Install a numerically accepted recombination and retire its pending sources.
 *  @details The caller serializes access and establishes numerical compatibility
 *  and upper coverage. All source IDs and output provenance are checked before
 *  modifying the history. Sources retain their original canonical identities;
 *  replacement seeds have no ordinary producer or successor ordinal.
 *  The closest common ancestor is structural placement, not a physical edge.
 *  Queue, progress accounting and numerical acceptance remain caller policies.
 *  An exception after mutation invalidates the run.
 */
template<class W, class R, class M>
std::vector<EvolutionCheckpointId> publish_recombination(
    EvolutionHistory<W, R, M>& history, const std::vector<EvolutionCheckpointId>& sources,
    std::vector<EvolutionReplacement<W, M>> replacements) {
    using Entry = EvolutionEntry<W, R>;
    if (sources.size() < 2u || replacements.empty() || replacements.size() >= sources.size())
        throw std::logic_error("Recombination must reduce pending checkpoint count");
    const auto entry_at = [&](EvolutionCheckpointId id) -> const Entry& {
        if (!history.contains(id.trajectory) || id.entry >= history.object(id.trajectory).entries.size())
            throw std::logic_error("Recombination refers to an unknown checkpoint");
        return history.object(id.trajectory).entries.at(id.entry);
    };
    std::unordered_set<const Entry*> selected;
    std::unordered_map<const M*, std::size_t> counts;
    for (const auto id: sources) {
        const auto& entry = entry_at(id);
        const auto& trajectory = history.object(id.trajectory);
        const auto& metadata = history.metadata(id.trajectory);
        if (!selected.insert(&entry).second || entry.result || metadata.complete ||
            std::find(trajectory.retired_entries.begin(), trajectory.retired_entries.end(), id.entry) != trajectory.retired_entries.end())
            throw std::logic_error("Recombination source is not distinct pending work");
        if (++counts[&metadata] > metadata.pending_entries)
            throw std::logic_error("Invalid recombination pending count");
    }
    std::unordered_set<const Entry*> represented;
    for (const auto& replacement: replacements) {
        const auto& metadata = replacement.metadata;
        if (metadata.origin || metadata.recombined_checkpoints.empty())
            throw std::logic_error("Replacement has invalid seed provenance");
        for (const auto source: metadata.recombined_checkpoints) {
            const auto* entry = &entry_at(source);
            if (!selected.contains(entry))
                throw std::logic_error("Replacement references an unselected source");
            represented.insert(entry);
        }
    }
    if (represented.size() != selected.size())
        throw std::logic_error("Replacement provenance omits a pending source");

    const auto first = sources.front().trajectory;
    std::vector<DerivationTreeNodeId> candidates{first};
    const auto ancestors = history.ancestors(first);
    candidates.insert(candidates.end(), ancestors.begin(), ancestors.end());
    const auto parent = std::find_if(candidates.begin(), candidates.end(), [&](const auto candidate) {
        return std::all_of(sources.begin(), sources.end(), [&](const auto source) {
            if (source.trajectory == candidate)
                return true;
            const auto parents = history.ancestors(source.trajectory);
            return std::find(parents.begin(), parents.end(), candidate) != parents.end();
        });
    });
    if (parent == candidates.end())
        throw std::logic_error("Checkpoints have no common genealogy root");

    std::vector<EvolutionCheckpointId> next;
    next.reserve(replacements.size());
    for (auto& replacement: replacements) {
        EvolutionTrajectory<W, R> trajectory;
        trajectory.entries.push_back({std::move(replacement.work), std::nullopt, std::nullopt});
        replacement.metadata.pending_entries = 1u;
        replacement.metadata.complete = false;
        const auto node = history.add_child(*parent, std::move(trajectory), std::move(replacement.metadata));
        next.push_back({node, 0u});
    }
    for (const auto source: sources) {
        history.object(source.trajectory).retired_entries.push_back(source.entry);
        auto& metadata = history.metadata(source.trajectory);
        --metadata.pending_entries;
        metadata.complete = metadata.pending_entries == 0u;
    }
    return next;
}

} // namespace EvolutionDetail

/** @brief Publish a local result and its children before any successor is scheduled.
 *  @details Ordinary and discrete hybrid callers use uniform placement for
 *  all successors and retain a separate publication order for Orbit projection.
 *  The transient result transfers its work and commit(ids) returns R.
 *  On failure discard the unsuccessful run.
 */
template<class W, class R, class M, class S>
    requires (!std::is_same_v<R, S>) &&
             requires(S&& result, const std::vector<EvolutionCheckpointId>& ids) {
                 { std::move(result).commit(ids) } -> std::same_as<R>;
             }
std::vector<EvolutionCheckpointId> publish_evolution_step(
    EvolutionHistory<W, R, M>& history, std::vector<EvolutionCheckpointId>& publication_order,
    EvolutionCheckpointId id, S result, bool branches) {
    auto next = EvolutionDetail::publish_canonical_step(
        history, id, std::move(result),
        [branches](std::size_t, const W&) -> std::optional<M> {
            if (branches)
                return M{};
            return std::nullopt;
        },
        [](W&& work) -> W { return std::move(work); },
        [](S&& local, const std::vector<EvolutionCheckpointId>& ids) -> R {
            return std::move(local).commit(ids);
        });
    publication_order.push_back(id);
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
