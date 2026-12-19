/***************************************************************************
 *            evolution/continuous_trajectory_evidence.hpp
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

/** @file evolution/continuous_trajectory_evidence.hpp
 *  @brief Native ordinary continuous LOWER trajectory evidence.
 */

#ifndef ARIADNE_CONTINUOUS_TRAJECTORY_EVIDENCE_HPP
#define ARIADNE_CONTINUOUS_TRAJECTORY_EVIDENCE_HPP

#include <algorithm>
#include <optional>
#include <stdexcept>
#include <vector>

#include "evolution/continuous_time_validated_evolver.hpp"
#include "function/function.hpp"
#include "function/functional.hpp"
#include "numeric/rational.hpp"

namespace Ariadne {

/** @brief One uninterrupted admitted ordinary continuous trajectory.
 *  @details The identity alone does not certify that its initial chart is
 *  nonempty. The native LOWER flow must retain a continuation of an
 *  admissible source witness throughout the path.
 */
struct ContinuousWitnessCandidate {
    EvolutionCheckpointId seed;
    EvolutionCheckpointId terminal;
    friend bool operator==(const ContinuousWitnessCandidate&, const ContinuousWitnessCandidate&) = default;
};

namespace EvolutionDetail {

inline std::optional<RationalInterval> continuous_evidence_clock_range(const LabelledEnclosure& enclosure) {
    const auto clock = enclosure.time_function().range();
    const auto l = clock.lower_bound().raw();
    const auto u = clock.upper_bound().raw();
    if (!is_finite(l) || !is_finite(u) || l > u)
        return std::nullopt;
    return RationalInterval(Rational(l), Rational(u));
}

inline bool continuous_evidence_at(const LabelledEnclosure& enclosure, const Rational& time) {
    const auto clock = continuous_evidence_clock_range(enclosure);
    return clock && clock->lower_bound() == time && clock->upper_bound() == time;
}

/** @brief Sufficient constructive feasibility of one physical source parameter box. */
inline bool continuous_seed_box_feasible(const LabelledEnclosure& seed, const ExactBoxType& box) {
    const auto count = seed.number_of_parameters();
    if (box.dimension() != count || box.is_empty() || !definitely(box.is_bounded()) ||
        !definitely(subset(box, seed.parameter_domain())) ||
        !definitely(subset(box, seed.reduced_domain())))
        return false;
    const auto bounds = seed.constraint_bounds();
    for (SizeType i = 0u; i != seed.number_of_constraints(); ++i) {
        const auto& constraint = seed.constraint(i);
        const UpperIntervalType range = count == 0u ? constraint.function().range()
                                                    : Ariadne::apply(constraint.function(), box);
        if (definitely(range.is_empty()) || !definitely(subset(cast_exact_interval(range), bounds[i])))
            return false;
    }
    return true;
}

} // namespace EvolutionDetail

/** @brief Enumerate complete native LOWER paths reaching the requested relative horizon.
 *  @details The source chart must represent the actual admissible initial
 *  conditions, as for the native evolver. A stopped sibling does not
 *  invalidate another path. Structural consistency and clock coverage
 *  are necessary checks, not independent numerical flow certificates.
 *  Reconditioning may enlarge the chart but does not choose a new physical
 *  witness. The whole path's outer tubes retain the continuation; no
 *  restriction of a reached chart or pointwise choice of witnesses is made.
 */
inline std::vector<ContinuousWitnessCandidate> continuous_lower_witness_candidates(
    const ContinuousTimeEvolver<ValidatedTag>::EvolutionRun& run, const Rational& horizon) {
    using StepKind = ContinuousTimeEvolver<ValidatedTag>::StepKind;
    using EvolutionDetail::continuous_evidence_at;
    using EvolutionDetail::continuous_evidence_clock_range;
    if (!is_finite(horizon) || horizon < Rational(0))
        throw std::invalid_argument("Invalid continuous evidence horizon");
    validate_evolution_history(run.history);
    std::vector<ContinuousWitnessCandidate> result;
    const auto& history = run.history;
    const auto root = history.root();
    if (!root || run.semantics != Semantics::LOWER)
        return result;
    const auto& initial = history.object(*root).entries.front().work;
    const auto clock = continuous_evidence_clock_range(initial.second);
    if (Rational(initial.first) != Rational(0) || !clock || clock->lower_bound() != clock->upper_bound())
        return result;
    const Rational first = clock->lower_bound();
    const auto space = initial.second.state_auxiliary_space();
    const auto entry_at = [&](EvolutionCheckpointId id) -> const auto& {
        return history.object(id.trajectory).entries.at(id.entry);
    };
    std::vector<DerivationTreeNodeId> nodes{*root};
    for (std::size_t n = 0u; n != nodes.size(); ++n) {
        const auto node = nodes[n];
        const auto children = history.children(node);
        nodes.insert(nodes.end(), children.begin(), children.end());
        const auto& trajectory = history.object(node);
        const auto& entries = trajectory.entries;
        if (!children.empty() || !trajectory.retired_entries.empty() ||
            Rational(entries.front().work.first) != Rational(0))
            continue;

        // Only initial subdivision may lead to the admitted seed.
        bool valid = history.metadata(node).recombined_checkpoints.empty();
        auto admission = node;
        while (valid) {
            const auto parent = history.parent(admission);
            if (!parent)
                break;
            const auto& metadata = history.metadata(admission);
            if (!metadata.origin || !metadata.recombined_checkpoints.empty()) {
                valid = false;
                break;
            }
            const auto& producer = entry_at({*parent, metadata.origin->entry});
            valid = Rational(producer.work.first) == Rational(0) &&
                    continuous_evidence_at(producer.work.second, first) &&
                    producer.result && producer.result->kind == StepKind::INITIAL_SUBDIVISION &&
                    producer.result->contributions.empty();
            admission = *parent;
        }

        for (std::size_t i = 0u; valid && i != entries.size(); ++i) {
            const auto& entry = entries[i];
            const Rational tick(entry.work.first);
            if (tick < Rational(0) || !entry.result ||
                entry.work.second.state_auxiliary_space() != space ||
                !continuous_evidence_at(entry.work.second, first + tick) ||
                definitely(entry.work.second.is_empty())) {
                valid = false;
                break;
            }
            const auto& local = *entry.result;
            if (local.kind == StepKind::HORIZON) {
                valid = i + 1u == entries.size() && tick >= horizon &&
                        local.successors.empty() && local.contributions.size() == 1u &&
                        local.contributions.front().kind == EvolutionSetKind::FINAL &&
                        local.contributions.front().enclosure.state_auxiliary_space() == space &&
                        continuous_evidence_at(local.contributions.front().enclosure, first + tick) &&
                        !definitely(local.contributions.front().enclosure.is_empty());
                if (valid)
                    result.push_back({{node, 0u}, {node, i}});
                break;
            }
            if (local.successors.size() != 1u || i + 1u == entries.size() ||
                local.successors.front() != EvolutionCheckpointId{node, i + 1u}) {
                valid = false;
                break;
            }
            const Rational end(entries[i + 1u].work.first);
            if (local.kind == StepKind::RECONDITIONING) {
                valid = end == tick && local.contributions.empty();
                continue;
            }
            if (local.kind != StepKind::ADVANCE || end <= tick) {
                valid = false;
                break;
            }
            std::vector<RationalInterval> clocks;
            SizeType endpoints = 0u;
            for (const auto& contribution: local.contributions) {
                const auto& enclosure = contribution.enclosure;
                if (enclosure.state_auxiliary_space() != space) {
                    valid = false;
                    break;
                }
                if (contribution.kind == EvolutionSetKind::REACH) {
                    if (definitely(enclosure.is_empty()))
                        continue;
                    const auto range = continuous_evidence_clock_range(enclosure);
                    if (!range) {
                        valid = false;
                        break;
                    }
                    clocks.push_back(*range);
                } else if (contribution.kind == EvolutionSetKind::INTERMEDIATE &&
                           continuous_evidence_at(enclosure, first + end) &&
                           !definitely(enclosure.is_empty())) {
                    ++endpoints;
                } else {
                    valid = false;
                    break;
                }
            }
            std::sort(clocks.begin(), clocks.end(), [](const auto& lhs, const auto& rhs) {
                return lhs.lower_bound() < rhs.lower_bound();
            });
            Rational covered = first + tick;
            for (const auto& piece: clocks) {
                if (piece.lower_bound() > covered)
                    break;
                if (piece.upper_bound() > covered)
                    covered = piece.upper_bound();
            }
            valid = valid && endpoints == 1u && covered >= first + end;
        }
    }
    return result;
}

/** @brief Certify a nonempty source box for one complete LOWER candidate.
 *  @details The selected box establishes existence of a physical initial
 *  witness under the native source assumptions. It does NOT certify that
 *  the later numerical charts use the same coordinates: consumers must
 *  observe the whole path enclosures, not restrict their parameters.
 *  The complete native path then encloses a continuation of that witness.
 */
inline bool continuous_witness_seed_feasible(
    const ContinuousTimeEvolver<ValidatedTag>::EvolutionRun& run, const Rational& horizon,
    const ContinuousWitnessCandidate& candidate, const ExactBoxType& box) {
    const auto candidates = continuous_lower_witness_candidates(run, horizon);
    if (std::find(candidates.begin(), candidates.end(), candidate) == candidates.end())
        return false;
    const auto& seed = run.history.object(candidate.seed.trajectory).entries.at(candidate.seed.entry).work.second;
    return EvolutionDetail::continuous_seed_box_feasible(seed, box);
}

} // namespace Ariadne

#endif // ARIADNE_CONTINUOUS_TRAJECTORY_EVIDENCE_HPP
