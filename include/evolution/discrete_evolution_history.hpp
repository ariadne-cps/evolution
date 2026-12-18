/***************************************************************************
 *            evolution/discrete_evolution_history.hpp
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

/** @file evolution/discrete_evolution_history.hpp
 *  @brief Common sequential genealogy for ordinary validated discrete evolution.
 */

#ifndef ARIADNE_DISCRETE_EVOLUTION_HISTORY_HPP
#define ARIADNE_DISCRETE_EVOLUTION_HISTORY_HPP

#include <optional>
#include <stdexcept>
#include <utility>
#include <vector>

#include "evolution/enclosure_recombiner.hpp"
#include "evolution/evolution_history.hpp"
#include "evolution/initial_subdivision.hpp"
#include "evolution/genealogy_operation.hpp"
#include "evolution/genealogy_observation.hpp"
#include "evolution/orbit.hpp"
#include "numeric/integer.hpp"

namespace Ariadne {

/** @brief Relative integer tick and its actual computational enclosure. */
struct DiscreteEvolutionCheckpoint {
    Integer tick;
    LabelledEnclosure enclosure;

    /** @brief Read-only native state and clock, without conversion. */
    GenealogyObservation genealogy_observation(const std::shared_ptr<const void>& owner) const {
        return GenealogyObservation::make(owner, GenealogyStateKind::ORDINARY_ENCLOSURE, enclosure,
                                          GenealogyClockKind::INTEGER_TICK, tick);
    }
};

/** @brief Local computation kind, not a coverage claim. */
enum class DiscreteEvolutionStepKind : std::uint8_t {
    ADVANCE,
    INITIAL_SUBDIVISION,
    HORIZON,
    LOWER_SIZE_LIMIT
};

/** @brief Explicit outputs and ordered successors of one computation.
 *  @details The transient specialization owns work; the committed one owns
 *  only successor IDs. The numerical meaning and output roles are identical.
 */
template<class Successor>
struct DiscreteEvolutionResult {
    DiscreteEvolutionStepKind kind;
    std::vector<EvolutionContribution<LabelledEnclosure>> contributions;
    std::vector<Successor> successors;
    std::optional<Integer> contribution_tick = std::nullopt; //!< Common native index of all local outputs, if any.

    /** @brief Numerical meaning of a recorded successor. */
    GenealogyOperation genealogy_operation(std::size_t ordinal) const {
        (void)successors.at(ordinal);
        switch (kind) {
            case DiscreteEvolutionStepKind::ADVANCE: return GenealogyOperation::PROGRESSION;
            case DiscreteEvolutionStepKind::INITIAL_SUBDIVISION: return GenealogyOperation::INITIAL_SUBDIVISION;
            default: return GenealogyOperation::UNKNOWN;
        }
    }

    /** @brief Consume the transient outputs after the successor work is installed. */
    auto commit(const std::vector<EvolutionCheckpointId>& ids) && {
        if (ids.size() != successors.size())
            throw std::logic_error("Successor publication count mismatch");
        return DiscreteEvolutionResult<EvolutionCheckpointId>{
            kind, std::move(contributions), ids, std::move(contribution_tick)};
    }
};

/** @brief Numerical step output before publication. */
using DiscreteEvolutionStepResult = DiscreteEvolutionResult<DiscreteEvolutionCheckpoint>;
/** @brief Retained local output; successors name their canonical checkpoints. */
using DiscreteEvolutionCommittedResult = DiscreteEvolutionResult<EvolutionCheckpointId>;

/** @brief Shared tree instantiated for ordinary validated discrete work. */
using DiscreteEvolutionHistory = EvolutionHistory<DiscreteEvolutionCheckpoint, DiscreteEvolutionCommittedResult>;

/** @brief Retained genealogy and ordered projection of a successful run. */
struct DiscreteEvolutionRun {
    Semantics semantics;
    DiscreteEvolutionHistory history;
    std::vector<EvolutionCheckpointId> publication_order;

    const LabelledEnclosure& initial() const { return history.object(history.root().value()).entries.front().work.enclosure; }
    TimeDomainType time_domain_type() const { return TimeDomainType::DISCRETE; }

    /** @brief Consume the run and retain it in a lazily projected Orbit. */
    Orbit<LabelledEnclosure> into_orbit() && {
        return Orbit<LabelledEnclosure>::from_history(std::move(*this));
    }

    /** @brief Recover the conventional Orbit in the original LIFO publication order. */
    Orbit<LabelledEnclosure> project_orbit() const {
        const auto root = history.root().value();
        Orbit<LabelledEnclosure> orbit(history.object(root).entries.front().work.enclosure,
                                      TimeDomainType::DISCRETE, semantics);
        for (const auto& id: publication_order) {
            const auto& result = history.object(id.trajectory).entries.at(id.entry).result.value();
            for (const auto& contribution: result.contributions)
                append_evolution_contribution(orbit, contribution);
        }
        return orbit;
    }
};

namespace EvolutionDetail {

/** @brief Recombine compatible pending ordinary checkpoints at a native tick.
 *  @details Never changes the frontier on numerical rejection. Original
 *  contributions and producer IDs survive replacement. Initial and terminal
 *  checkpoints are not merged; the caller invokes this only between ticks.
 */
inline std::vector<EvolutionCheckpointId> recombine_discrete_frontier(
    DiscreteEvolutionHistory& history, const std::vector<EvolutionCheckpointId>& frontier,
    const Integer& horizon, std::size_t maximum_group_size, const EnclosureRecombinationContext& context) {
    std::vector<EvolutionCheckpointId> ready;
    const auto work = [&](EvolutionCheckpointId id) -> const DiscreteEvolutionCheckpoint& {
        return history.object(id.trajectory).entries.at(id.entry).work;
    };
    for (std::size_t first = 0u; first < frontier.size();) {
        const auto& anchor = work(frontier[first]);
        if (anchor.tick >= horizon || !ordinary_recombination_eligible(anchor.enclosure)) {
            ready.push_back(frontier[first++]);
            continue;
        }
        std::size_t end = first + 1u;
        while (end < frontier.size() && end - first < maximum_group_size) {
            const auto& candidate = work(frontier[end]);
            if (candidate.tick != anchor.tick ||
                !ordinary_recombination_eligible(candidate.enclosure) ||
                candidate.enclosure.state_space() != anchor.enclosure.state_space() ||
                candidate.enclosure.auxiliary_space() != anchor.enclosure.auxiliary_space() ||
                !compatible_recombination_charts(anchor.enclosure, candidate.enclosure))
                break;
            ++end;
        }
        std::vector<EvolutionCheckpointId> group(frontier.begin() + static_cast<std::ptrdiff_t>(first),
                                                  frontier.begin() + static_cast<std::ptrdiff_t>(end));
        first = end;
        if (group.size() < 2u) {
            ready.push_back(group.front());
            continue;
        }
        List<Enclosure> sources;
        for (const auto id: group)
            sources.append(work(id).enclosure.euclidean_set());
        const auto result = ReferenceEnclosureRecombiner{}.recombine(sources, context);
        if (result.outputs.empty() || result.outputs.size() >= group.size() ||
            !result.discarded_sources.empty() || !result.radius_limit_satisfied ||
            !has_complete_recombination_provenance(result, group.size())) {
            ready.insert(ready.end(), group.begin(), group.end());
            continue;
        }
        std::vector<EvolutionReplacement<DiscreteEvolutionCheckpoint, EvolutionTrajectoryMetadata>> replacements;
        replacements.reserve(result.outputs.size());
        for (const auto& output: result.outputs) {
            const auto& representative = work(group[output.source_indices.front()]);
            EvolutionTrajectoryMetadata metadata;
            for (const auto index: output.source_indices)
                metadata.recombined_checkpoints.push_back(group[index]);
            replacements.push_back({{representative.tick,
                                     LabelledEnclosure(output.enclosure, representative.enclosure.state_space(),
                                                        representative.enclosure.auxiliary_space())},
                                    std::move(metadata)});
        }
        const auto next = publish_recombination(history, group, std::move(replacements));
        ready.insert(ready.end(), next.begin(), next.end());
    }
    return ready;
}

} // namespace EvolutionDetail

/** @brief Admit optional initial pieces, then execute the native discrete evolution.
 *  @details With explicit UPPER recombination, advance the pending frontier
 *  by native ticks and consider effective reductions between steps. Otherwise
 *  preserve the original independent linear execution order.
 *  Each propagation step has at most one successor. Failed callbacks
 *  throw without returning a successful run. A size-limit stop is not horizon coverage.
 */
template<class Advance>
DiscreteEvolutionRun run_discrete_evolution_history(const LabelledEnclosure& initial, Semantics semantics,
                                                    Advance advance, std::size_t initial_subdivision_depth = 0u,
                                                    std::size_t recombination_group_size = 0u,
                                                    const EnclosureRecombinationContext& recombination_context = {},
                                                    std::optional<Integer> recombination_horizon = std::nullopt) {
    DiscreteEvolutionRun run{semantics, {}, {}};
    using Trajectory = EvolutionTrajectory<DiscreteEvolutionCheckpoint, DiscreteEvolutionCommittedResult>;
    Trajectory seed;
    seed.entries.push_back({{Integer(0), initial}, std::nullopt, std::nullopt});
    EvolutionTrajectoryMetadata metadata;
    metadata.pending_entries = 1u;
    const auto root = run.history.create_root(std::move(seed), metadata);
    const auto admitted = EvolutionDetail::publish_initial_admission(
        run.history, run.publication_order, {root, 0u},
        initial_subdivision_depth,
        [](const DiscreteEvolutionCheckpoint& work) -> std::optional<DiscreteEvolutionStepResult> {
            auto pieces = EvolutionDetail::initial_subdivision_pieces(work.enclosure);
            if (!pieces)
                return std::nullopt;
            DiscreteEvolutionStepResult local{DiscreteEvolutionStepKind::INITIAL_SUBDIVISION, {}, {}};
            for (auto& piece: *pieces)
                local.successors.push_back({work.tick, std::move(piece)});
            return local;
        });
    const auto execute = [&](EvolutionCheckpointId id) {
        const auto& work = run.history.object(id.trajectory).entries.at(id.entry).work;
        auto result = advance(work);
        if (result.successors.size() > 1u || result.kind == DiscreteEvolutionStepKind::INITIAL_SUBDIVISION)
            throw std::logic_error("Ordinary discrete propagation cannot subdivide");
        return publish_evolution_step(run.history, run.publication_order, id, std::move(result), false);
    };
    if (semantics == Semantics::UPPER && recombination_group_size >= 2u && recombination_horizon &&
        admitted.size() > 1u && EvolutionDetail::ordinary_recombination_eligible(initial)) {
        auto frontier = admitted;
        while (!frontier.empty()) {
            std::vector<EvolutionCheckpointId> next;
            for (const auto id: frontier) {
                const auto successors = execute(id);
                next.insert(next.end(), successors.begin(), successors.end());
            }
            frontier = EvolutionDetail::recombine_discrete_frontier(run.history, next, *recombination_horizon,
                                                                      recombination_group_size, recombination_context);
        }
    } else {
        for (auto id: admitted) {
            for (;;) {
                const auto next = execute(id);
                if (next.empty())
                    break;
                id = next.front();
            }
        }
    }
    return run;
}

} // namespace Ariadne

#endif // ARIADNE_DISCRETE_EVOLUTION_HISTORY_HPP
