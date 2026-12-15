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
 *  @brief Paradigm-independent storage for validated evolution genealogy.
 */

#ifndef ARIADNE_EVOLUTION_HISTORY_HPP
#define ARIADNE_EVOLUTION_HISTORY_HPP

#include <algorithm>
#include <cstddef>
#include <optional>
#include <stdexcept>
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
