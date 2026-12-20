/***************************************************************************
 *            hybrid_discrete_time_upper_scheduler.hpp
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

/** @file evolution/hybrid_discrete_time_upper_scheduler.hpp
 *  @brief Finite-horizon UPPER exploration for native discrete hybrid dynamics.
 */

#ifndef ARIADNE_HYBRID_DISCRETE_TIME_UPPER_SCHEDULER_HPP
#define ARIADNE_HYBRID_DISCRETE_TIME_UPPER_SCHEDULER_HPP

#include <cstdint>
#include <memory>
#include <optional>
#include <stdexcept>
#include <type_traits>
#include <utility>
#include <vector>

#include "evolution/evolution_history.hpp"
#include "evolution/genealogy_observation.hpp"
#include "evolution/genealogy_operation.hpp"
#include "evolution/hybrid_discrete_time_step_executor.hpp"
#include "evolution/hybrid_orbit.hpp"

namespace Ariadne {

//! \brief One reached enclosure, its integer index and incoming branch.
//! \details A parent refers to an earlier entry in the same exploration.
//! A certain precondition is not a LOWER image or reachability certificate.
struct HybridDiscreteTimeUpperNode {
    Integer index;
    HybridEnclosure enclosure;
    std::optional<SizeType> parent;
    std::optional<HybridDiscreteTimePlannedBranch> incoming_branch;
};

//! \brief Why a leaf of a finite-horizon exploration has no children.
enum class HybridDiscreteTimeUpperTerminalKind : std::uint8_t {
    HORIZON, //!< The requested terminal index was reached.
    BLOCKED  //!< Neither progression nor any transition was possible.
};

//! \brief Reference to a leaf node and its termination reason.
struct HybridDiscreteTimeUpperTerminal {
    SizeType node_index;
    HybridDiscreteTimeUpperTerminalKind kind;
};

/** @brief Actual discrete hybrid checkpoint and its incoming tick decision. */
struct HybridDiscreteEvolutionCheckpoint {
    Integer index;
    HybridEnclosure enclosure;
    std::optional<HybridDiscreteTimePlannedBranch> incoming_branch;

    /** @brief Read-only native state and clock, without conversion. */
    GenealogyObservation genealogy_observation(const std::shared_ptr<const void>& owner) const {
        return GenealogyObservation::make(owner, GenealogyStateKind::HYBRID_ENCLOSURE, enclosure,
                                          GenealogyClockKind::INTEGER_TICK, index);
    }

    /** @brief Meaning of the incoming branch, independent of edge topology. */
    GenealogyOperation incoming_operation() const {
        if (!incoming_branch)
            return GenealogyOperation::UNKNOWN;
        switch (incoming_branch->kind) {
            case HybridDiscreteTimeBranchKind::PROGRESSION:
                return GenealogyOperation::PROGRESSION;
            case HybridDiscreteTimeBranchKind::TRANSITION:
                return GenealogyOperation::TRANSITION;
            default:
                return GenealogyOperation::UNKNOWN;
        }
    }
};

/** @brief A computation's local result, independent of global coverage. */
enum class HybridDiscreteEvolutionStepKind : std::uint8_t {
    ADVANCE,
    INITIAL_SUBDIVISION,
    HORIZON,
    BLOCKED,
    UNCERTIFIED
};

/** @brief Local outputs and ordered successors of one hybrid tick.
 *  @details The transient specialization owns generated work. The retained
 *  specialization stores only successor IDs; the incoming branch belongs
 *  to the canonical destination checkpoint.
 */
template<class Successor>
struct HybridDiscreteEvolutionResult {
    HybridDiscreteEvolutionStepKind kind;
    std::vector<EvolutionContribution<HybridEnclosure>> contributions;
    std::vector<Successor> successors;
    std::optional<Integer> contribution_tick = std::nullopt; //!< Common absolute index of all local outputs, if any.

    /** @brief Report the recorded stopping decision, without certifying coverage. */
    GenealogyStopReason genealogy_stop_reason() const {
        switch (kind) {
            case HybridDiscreteEvolutionStepKind::ADVANCE:
                return GenealogyStopReason::NONE;
            case HybridDiscreteEvolutionStepKind::INITIAL_SUBDIVISION:
                return GenealogyStopReason::NONE;
            case HybridDiscreteEvolutionStepKind::HORIZON:
                return GenealogyStopReason::HORIZON;
            case HybridDiscreteEvolutionStepKind::BLOCKED:
                return GenealogyStopReason::BLOCKED;
            case HybridDiscreteEvolutionStepKind::UNCERTIFIED:
                return GenealogyStopReason::UNCERTIFIED;
            default:
                return GenealogyStopReason::UNKNOWN;
        }
    }

    /** @brief Numerical meaning of a transient next-index branch. */
    GenealogyOperation genealogy_operation(std::size_t ordinal) const
        requires std::is_same_v<Successor, HybridDiscreteEvolutionCheckpoint>
    {
        const auto& destination = successors.at(ordinal);
        return kind == HybridDiscreteEvolutionStepKind::INITIAL_SUBDIVISION
                 ? GenealogyOperation::INITIAL_SUBDIVISION
                 : destination.incoming_operation();
    }

    /** @brief Resolve committed branch provenance through its canonical destination. */
    template<class History>
    GenealogyOperation genealogy_operation(std::size_t ordinal, const History& history) const
        requires std::is_same_v<Successor, EvolutionCheckpointId>
    {
        const auto& target = successors.at(ordinal);
        if (kind == HybridDiscreteEvolutionStepKind::INITIAL_SUBDIVISION)
            return GenealogyOperation::INITIAL_SUBDIVISION;
        return history.object(target.trajectory).entries.at(target.entry).work.incoming_operation();
    }

    /** @brief Consume the transient outputs after the successor work is installed. */
    auto commit(const std::vector<EvolutionCheckpointId>& ids) && {
        if (ids.size() != successors.size())
            throw std::logic_error("Successor publication count mismatch");
        return HybridDiscreteEvolutionResult<EvolutionCheckpointId>{
            kind, std::move(contributions), ids, std::move(contribution_tick)};
    }
};

/** @brief Numerical step output before publication. */
using HybridDiscreteEvolutionStepResult = HybridDiscreteEvolutionResult<HybridDiscreteEvolutionCheckpoint>;
/** @brief Retained local output with ordered canonical successor IDs. */
using HybridDiscreteEvolutionCommittedResult = HybridDiscreteEvolutionResult<EvolutionCheckpointId>;

/** @brief Shared genealogy instantiated for native discrete hybrid evolution. */
using HybridDiscreteEvolutionHistory = EvolutionHistory<HybridDiscreteEvolutionCheckpoint, HybridDiscreteEvolutionCommittedResult>;

/** @brief Completed discrete hybrid run with stable checkpoint identities. */
struct HybridDiscreteEvolutionRun {
    Semantics semantics = Semantics::NONE;
    HybridDiscreteEvolutionHistory history;
    std::vector<EvolutionCheckpointId> publication_order;
    std::optional<Integer> requested_termination_index = std::nullopt; //!< Absolute native stopping index.

    const HybridEnclosure& initial() const { return history.object(history.root().value()).entries.front().work.enclosure; }
    TimeDomainType time_domain_type() const { return TimeDomainType::DISCRETE; }

    /** @brief Project explicit outputs without promoting stopped leaves to final. */
    Orbit<HybridEnclosure> project_orbit() const {
        const auto root = history.root().value();
        Orbit<HybridEnclosure> orbit(history.object(root).entries.front().work.enclosure,
                                     TimeDomainType::DISCRETE, semantics);
        for (const auto& id: publication_order) {
            const auto& local = history.object(id.trajectory).entries.at(id.entry).result.value();
            for (const auto& contribution: local.contributions)
                append_evolution_contribution(orbit, contribution);
        }
        return orbit;
    }
};

//! \brief All explored branches, preserving event labels and parentage.
//! \details The original initial enclosure is nodes[0]. Every later node has
//! an earlier parent. Initial partition nodes have the initial index and no
//! incoming tick branch; propagated nodes have an incoming branch.
//! Every terminal references a node.
//! These are UPPER enclosures, not a certificate of LOWER reachability.
struct HybridDiscreteTimeUpperExploration {
    Integer initial_index;
    Integer termination_index;
    std::vector<HybridDiscreteTimeUpperNode> nodes;
    std::vector<HybridDiscreteTimeUpperTerminal> terminals;
    std::shared_ptr<const HybridDiscreteEvolutionRun> genealogy = {}; //!< Actual run; absent for manually assembled explorations.
};

//! \brief A projection of a discrete exploration into the existing hybrid orbit.
//! \details reach contains each node reached after the initial index; intermediate
//! contains non-horizon reached nodes (including blocked leaves); final contains only
//! leaves at the requested horizon. Blocked leaves are also reported separately
//! so they are never mistaken for horizon results. Parentage and event history
//! remain available in the original exploration, not in Orbit.
struct HybridDiscreteTimeUpperOrbitProjection {
    Orbit<HybridEnclosure> orbit;
    ListSet<HybridEnclosure> blocked;
};

//! \brief Explore all possible equation/inclusion hybrid successors up to an index.
//! \details Each propagation branch consumes one tick. Optional initial
//! subdivision happens before propagation and consumes no tick.
//! Uncertain guard and invariant
//! evidence always retains every possibly admissible successor. The complete
//! source is copied independently for each branch and restricted only by
//! necessary closed pre-state conditions (UPPER semantics).
//! No zero-time transitions, implicit event priorities, or LOWER claims.
//!
//! The initial enclosure's entire certified time range must be the singleton
//! initial_index; a range merely containing that index is insufficient.
//! The same invariant is checked for all generated nodes.
//! Bounded-input inclusions preserve independent current/arrival input boxes
//! and correlated auxiliary outputs. A hard maximum_nodes budget aborts with an exception
//! instead of dropping branches or returning an incomplete exploration.
//! This scheduling layer is consumed by HybridDiscreteTimeEvolver<ValidatedTag>.
class HybridDiscreteTimeUpperScheduler {
  public:
    static HybridDiscreteTimeUpperExploration evolve(
        const DiscreteTimeHybridAutomatonInterface& automaton,
        const HybridEnclosure& initial,
        Integer initial_index,
        Integer termination_index,
        SizeType maximum_nodes,
        SizeType initial_subdivision_depth = 0u);

    //! \brief Project the explored tree without merging independent branches.
    //! \details Only HORIZON terminals contribute to orbit.final().
    //! BLOCKED terminals are returned separately, including a blocked root.
    static HybridDiscreteTimeUpperOrbitProjection project_orbit(
        const HybridDiscreteTimeUpperExploration& exploration);
};

} // namespace Ariadne

#endif // ARIADNE_HYBRID_DISCRETE_TIME_UPPER_SCHEDULER_HPP
