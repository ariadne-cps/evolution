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
#include <optional>
#include <stdexcept>
#include <vector>

#include "evolution/discrete_evolution_history.hpp"
#include "function/function.hpp"
#include "function/functional.hpp"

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
    bool complete = tick_at({*root, 0u}) == Integer(0);
    std::vector<DerivationTreeNodeId> nodes{*root};
    for (std::size_t n = 0u; n != nodes.size(); ++n) {
        const auto node = nodes[n];
        const auto children = history.children(node);
        nodes.insert(nodes.end(), children.begin(), children.end());
        const auto& trajectory = history.object(node);
        const auto& metadata = history.metadata(node);
        const auto& seed_tick = trajectory.entries.front().work.tick;
        // The only nonzero-tick new trajectories are replacements. NONE
        // may record the same topology without certifying physical coverage.
        bool linear = metadata.recombined_checkpoints.empty() && seed_tick == Integer(0);
        if (!metadata.recombined_checkpoints.empty()) {
            if (run.semantics == Semantics::LOWER || seed_tick <= Integer(0) || seed_tick >= horizon)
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
                const bool retired = std::find(trajectory.retired_entries.begin(), trajectory.retired_entries.end(), i) != trajectory.retired_entries.end();
                // The structural audit already requires every retired entry
                // to be represented by an explicit replacement.
                if (!valid || !retired || run.semantics == Semantics::LOWER || tick <= Integer(0) || tick >= horizon)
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
                    if (valid && linear && run.semantics == Semantics::LOWER)
                        evidence.lower_candidates.push_back({
                            {node, 0u},
                            {node,  i}
                        });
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
    evidence.upper_coverage_under_source_contract = complete && run.semantics == Semantics::UPPER;
    return evidence;
}

/** @brief Certify a nonempty common parameter box on one LOWER candidate.
 *  @details The supplied box is in the terminal chart, including every
 *  independent input coordinate introduced along the path. Each earlier
 *  checkpoint uses its exact prefix, never an independently chosen box.
 *  Verify the native parameter layout, domain inclusion and all constraints
 *  using validated ranges. A singleton is allowed; an empty or unproved
 *  feasible box is not. The result is conditional on the supplied initial
 *  chart having its physical source meaning: its selected feasible
 *  parameters must represent actual admissible initial states and any
 *  already-bound inputs. An arbitrary reached outer enclosure cannot
 *  acquire that meaning through this function. No numerical search or
 *  nonemptiness inference from a reached state image is performed.
 *
 *  The returned boxes are in native tick order. Failure to certify a
 *  requested box returns nullopt, not proof that no witness exists.
 */
inline std::optional<std::vector<ExactBoxType>> discrete_witness_parameter_boxes(
    const DiscreteEvolutionRun& run, const Integer& horizon,
    const DiscreteWitnessCandidate& candidate, const ExactBoxType& terminal_parameters) {
    const auto evidence = discrete_horizon_evidence(run, horizon);
    const auto found = std::find_if(evidence.lower_candidates.begin(), evidence.lower_candidates.end(),
                                    [&](const DiscreteWitnessCandidate& item) {
                                        return item.seed == candidate.seed && item.terminal == candidate.terminal;
                                    });
    if (found == evidence.lower_candidates.end() || terminal_parameters.is_empty() ||
        !definitely(terminal_parameters.is_bounded()))
        return std::nullopt;

    const auto& entries = run.history.object(candidate.seed.trajectory).entries;
    const auto& terminal = entries.at(candidate.terminal.entry).work.enclosure;
    if (terminal_parameters.dimension() != terminal.number_of_parameters())
        return std::nullopt;

    std::vector<ExactBoxType> boxes;
    boxes.reserve(entries.size());
    for (std::size_t k = 0u; k != entries.size(); ++k) {
        const auto& enclosure = entries[k].work.enclosure;
        const auto domain = enclosure.parameter_domain();
        const auto count = enclosure.number_of_parameters();
        if (domain.dimension() != count || count > terminal_parameters.dimension() ||
            enclosure.variable_kinds().size() != count)
            return std::nullopt;
        if (k != 0u) {
            const auto& previous = entries[k - 1u].work.enclosure;
            const auto previous_domain = previous.parameter_domain();
            const auto previous_count = previous.number_of_parameters();
            if (count < previous_count)
                return std::nullopt;
            // Native ordinary propagation preserves existing coordinates;
            // only independent INPUT coordinates may be appended. This is
            // the common layout check, irrespective of the numerical producer.
            for (SizeType i = 0u; i != previous_count; ++i)
                if (!same(domain[i], previous_domain[i]) ||
                    enclosure.variable_kinds()[i] != previous.variable_kinds()[i])
                    return std::nullopt;
            for (SizeType i = previous_count; i != count; ++i)
                if (enclosure.variable_kinds()[i] != EnclosureVariableKind::INPUT)
                    return std::nullopt;
        }

        ExactBoxType prefix(count);
        for (SizeType i = 0u; i != count; ++i)
            prefix[i] = terminal_parameters[i];
        if (!definitely(subset(prefix, domain)) ||
            !definitely(subset(prefix, enclosure.reduced_domain())))
            return std::nullopt;

        // An outer contractor's failure to prove emptiness is not a
        // witness. Require every constraint range to lie inside its
        // admissible interval, including equalities and zero dimensions.
        const auto bounds = enclosure.constraint_bounds();
        for (SizeType i = 0u; i != enclosure.number_of_constraints(); ++i) {
            const auto& constraint = enclosure.constraint(i);
            const UpperIntervalType range = count == 0u ? constraint.function().range()
                                                        : Ariadne::apply(constraint.function(), prefix);
            if (definitely(range.is_empty()) ||
                !definitely(subset(cast_exact_interval(range), bounds[i])))
                return std::nullopt;
        }
        boxes.push_back(std::move(prefix));
    }
    return boxes;
}

/** @brief Bound a physical observable on one common feasible parameter box.
 *  @details Uses the same certified terminal box and its native prefixes
 *  for every tick, including tick zero. Bounds are outer enclosures of
 *  observable values, not independently selectable witnesses. The caller
 *  may use the same box for multiple atoms of a temporal formula.
 *  A failed feasibility check returns nullopt. The source contract and
 *  the numerical image contract of discrete_witness_parameter_boxes apply.
 */
inline std::optional<std::vector<UpperIntervalType>> discrete_witness_ranges(
    const DiscreteEvolutionRun& run, const Integer& horizon,
    const DiscreteWitnessCandidate& candidate, const ExactBoxType& terminal_parameters,
    const EffectiveScalarMultivariateFunction& observable,
    EnclosureFunctionArguments arguments = EnclosureFunctionArguments::STATE) {
    const auto boxes = discrete_witness_parameter_boxes(run, horizon, candidate, terminal_parameters);
    if (!boxes)
        return std::nullopt;
    const auto& entries = run.history.object(candidate.seed.trajectory).entries;
    std::vector<UpperIntervalType> ranges;
    ranges.reserve(boxes->size());
    for (std::size_t k = 0u; k != boxes->size(); ++k) {
        const auto& enclosure = entries[k].work.enclosure;
        const auto map = enclosure.argument_function(
            arguments, enclosure_has_parameter_arguments(arguments) ? enclosure.constant_parameter_count()
                       : enclosure_has_input_arguments(arguments)   ? enclosure.auxiliary_parameter_count()
                                                                    : 0u);
        if (map.result_size() != observable.argument_size())
            throw std::invalid_argument("Discrete witness observable argument size mismatch");
        const auto function = compose(observable, map);
        const auto& box = boxes->at(k);
        const UpperIntervalType range = box.dimension() == 0u ? function.range() : Ariadne::apply(function, box);
        if (definitely(range.is_empty()))
            return std::nullopt;
        ranges.push_back(range);
    }
    return ranges;
}

} // namespace Ariadne

#endif // ARIADNE_DISCRETE_TRAJECTORY_EVIDENCE_HPP
