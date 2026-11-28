/***************************************************************************
 *            hybrid_outer_flow.cpp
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

/** @file src/hybrid_outer_flow.cpp
 *  @brief Validated hybrid outer flow and certified transition publication.
 */

#include "hybrid_outer_flow.hpp"

#include <stdexcept>

#include "continuous_integration.hpp"
#include "hybrid_parameters.hpp"
#include "hybrid_transition_handlers.hpp"
#include "system/continuous_time_hybrid_automaton_interface.hpp"

namespace Ariadne::EvolutionDetail {

// This is the SAME hybrid event policy used by the UPPER flow, applied
// as a sufficient whole-enclosure condition for LOWER uninterrupted
// progression. Guard intersections of outer LOWER enclosures cannot
// be used to pick a favourable source subset or to invent a reset.
bool lower_flow_predicate_certified(
    const HybridEnclosure& enclosure, const TransitionData& transition) {
    if (transition.event_kind == EventKind::PERMISSIVE)
        return true; // An optional jump never blocks uninterrupted flow.
    const auto bounds = enclosure.range_of(
        transition.guard_function, transition.source_arguments);
    if (transition.event_kind == EventKind::INVARIANT)
        return definitely(bounds.upper_bound() <= 0);
    if (transition_policy(transition.event_kind).blocks_flow)
        return definitely(bounds.upper_bound() < 0);
    return false;
}

bool lower_flow_step_certified(
    const HybridEnclosure& initial, const AppliedIntegrationStep& applied,
    const Map<DiscreteEvent, TransitionData>& transitions) {
    for (const auto& continuous: applied.reach) {
        HybridEnclosure tube = initial;
        tube.replace_continuous_set(continuous);
        for (const auto& entry: transitions)
            if (!lower_flow_predicate_certified(tube, entry.second))
                return false;
    }
    return true;
}

Void publish_lower_permissive_reach_resets(
    const ContinuousTimeHybridAutomatonInterface& system,
    const HybridEnclosure& initial, const AppliedIntegrationStep& applied,
    const Map<DiscreteEvent, TransitionData>& transitions,
    const Real& final_time, HybridEvolutionStepResult& result) {
    // The entire uninterrupted physical flow has already passed the
    // LOWER invariant and competing-blocker certificate. PERMISSIVE is
    // optional, so a new reset must never replace the no-jump branch.
    HybridEnclosure endpoint = initial;
    endpoint.replace_continuous_set(applied.evolved);
    if (!definitely(endpoint.time_range().upper_bound() <= final_time))
        return;

    bool published = false;
    for (const auto& entry: transitions) {
        const auto& transition = entry.second;
        if (transition.event_kind != EventKind::PERMISSIVE)
            continue;

        // Preserve the original target-mode invariant certificate for
        // every possible reset time. Restricting a target outer image to
        // an invariant alone would not prove a surviving LOWER witness.
        const auto publish = [&](const HybridEnclosure& source) {
            HybridEnclosure reset = source;
            apply_transition_reset(reset, transition);
            for (const auto& target_entry: outer_flow_transitions(system, transition.target)) {
                const auto& predicate = target_entry.second;
                if (predicate.event_kind == EventKind::INVARIANT &&
                    !lower_flow_predicate_certified(reset, predicate))
                    return false;
            }
            result.record_reach(source);
            result.record_intermediate(reset);
            result.transition_to(reset, transition.event, transition.event_kind);
            return true;
        };

        // When one complete validated tube satisfies the optional guard
        // throughout, every reached trajectory may legally reset at ANY
        // instant of that interval. Keep its full time/input chart and
        // publish the whole reset family rather than choosing a time.
        // A multipart reach is not independently a witnessed LOWER child;
        // retain the established endpoint rule for that representation.
        bool emitted_tube = false;
        if (applied.reach.size() == 1u) {
            HybridEnclosure tube = initial;
            tube.replace_continuous_set(applied.reach.front());
            if (definitely(tube.time_range().upper_bound() <= final_time) &&
                classify_initial_guard(tube, transition) ==
                    HybridInitialGuardActivation::FULL_SOURCE)
                emitted_tube = publish(tube);
        }
        if (emitted_tube) {
            published = true;
            continue;
        }

        // This preexisting endpoint certificate is independently valid
        // if the whole-tube guard/target proof does not succeed. Do not
        // lose a legal endpoint reset by demanding an earlier jump.
        if (classify_initial_guard(endpoint, transition) !=
            HybridInitialGuardActivation::FULL_SOURCE)
            continue;
        if (publish(endpoint))
            published = true;
    }
    if (published)
        result.stop_reason = HybridEvolutionStopReason::NONE;
    // Account for the common continuous prefix only once.
}

bool try_publish_lower_certified_crossings(
    const HybridEnclosure& initial, const AppliedIntegrationStep& applied,
    const Map<DiscreteEvent, TransitionData>& transitions,
    const Real& final_time, double processed_time, HybridEvolutionStepResult& result) {
    // The original equation/inclusion tube rigorously encloses complete
    // histories for all admissible inputs. A uniformly negative guard at
    // source and nonnegative guard at endpoint constructively force a
    // first boundary contact for every actual continuous trajectory.
    // This admits URGENT and IMPACT: an IMPACT first entry approached
    // from the negative side has a nonnegative incoming direction
    // (possibly zero). It does NOT certify unproved grazing tangencies.
    // All other blockers must stay inactive over the WHOLE tube.
    // Guard equality on the outer tube does not become an INNER image.
    if (applied.reach.size() == 1u && !transitions.empty()) {
        HybridEnclosure tube = initial;
        tube.replace_continuous_set(applied.reach[0u]);
        HybridEnclosure endpoint = initial;
        endpoint.replace_continuous_set(applied.evolved);
        // With uncertain arrival times a step bounded from the earliest
        // source time can end after the requested horizon for the actual
        // LOWER subset. Do not pick earlier outer times as witnesses.
        if (!definitely(endpoint.time_range().upper_bound() <= final_time))
            return false;
        for (const auto& entry: transitions) {
            const auto& crossing = entry.second;
            if (crossing.event_kind != EventKind::URGENT &&
                crossing.event_kind != EventKind::IMPACT)
                continue;
            const auto at_start = initial.range_of(crossing.guard_function, crossing.source_arguments);
            const auto at_finish = endpoint.range_of(crossing.guard_function, crossing.source_arguments);
            // A certified nonnegative endpoint also guarantees a real
            // first zero (possibly at the step endpoint) by continuity.
            // Strict positivity would unnecessarily exclude closed
            // boundary contacts where the guard is exactly zero.
            if (!definitely(at_start.upper_bound() < 0) ||
                !definitely(at_finish.lower_bound() >= 0))
                continue;
            bool no_competing_blocker = true;
            for (const auto& other_entry: transitions) {
                if (other_entry.first == entry.first)
                    continue;
                const auto& other = other_entry.second;
                if (!transition_policy(other.event_kind).blocks_flow)
                    continue;
                const auto range = tube.range_of(other.guard_function, other.source_arguments);
                const bool safe = other.event_kind == EventKind::INVARIANT
                                    ? definitely(range.upper_bound() <= 0)
                                    : definitely(range.upper_bound() < 0);
                if (!safe) {
                    no_competing_blocker = false;
                    break;
                }
            }
            if (!no_competing_blocker)
                continue;

            HybridEnclosure witnessed_crossing = tube;
            witnessed_crossing.new_guard(crossing.event,
                                         crossing.guard_function,
                                         crossing.source_arguments);
            if (definitely(witnessed_crossing.is_empty()))
                continue;
            result.record_reach(witnessed_crossing);
            apply_transition_reset(witnessed_crossing, crossing);
            result.record_intermediate(witnessed_crossing);
            result.transition_to(witnessed_crossing, crossing.event, crossing.event_kind);
            // One certified integration step furnished this crossing.
            // The precise first-entry time is deliberately not guessed.
            result.continuous_evolution_time = processed_time;
            return true;
        }
    }
    return false;
}

Void validate_outer_event_kinds(const ContinuousTimeHybridAutomatonInterface& system, DiscreteLocation location) {
    for (const auto& event: system.events(location)) {
        const auto kind = system.event_kind(location, event);
        if (kind != EventKind::INVARIANT && kind != EventKind::PROGRESS &&
            kind != EventKind::URGENT && kind != EventKind::PERMISSIVE &&
            kind != EventKind::IMPACT)
            throw std::invalid_argument(
                "Hybrid outer-flow bridge supports INVARIANT, PROGRESS, URGENT, PERMISSIVE and IMPACT events");
    }
}

Map<DiscreteEvent, TransitionData> outer_flow_transitions(
    const ContinuousTimeHybridAutomatonInterface& system, DiscreteLocation location) {
    validate_outer_event_kinds(system, location);
    Map<DiscreteEvent, TransitionData> transitions;
    for (const auto& event: system.events(location)) {
        TransitionData transition;
        transition.event = event;
        transition.event_kind = system.event_kind(location, event);
        transition.source_arguments = hybrid_function_arguments(system, location);
        if (transition.event_kind == EventKind::INVARIANT) {
            transition.guard_function = system.invariant_function(location, event);
        } else {
            transition.guard_function = system.guard_function(location, event);
            // A PROGRESS guard blocks continuous flow; it is not a reset.
            if (transition_policy(transition.event_kind).activates_reset) {
                transition.target = system.target(location, event);
                transition.target_space = system.continuous_state_space(transition.target);
                transition.reset_function = system.reset_function(location, event);
                transition.target_auxiliary_space = system.continuous_auxiliary_space(transition.target);
                transition.target_auxiliary_function = system.auxiliary_function(transition.target);
                configure_transition_target(system, transition);
            }
        }
        transitions.insert(event, transition);
    }
    return transitions;
}

Void apply_state_invariants(HybridEnclosure& set,
                            const Map<DiscreteEvent, TransitionData>& transitions) {
    for (const auto& item: transitions) {
        const DiscreteEvent event = item.first;
        const TransitionData& transition = item.second;
        if (transition.event_kind == EventKind::INVARIANT &&
            possibly(set.range_of(transition.guard_function, transition.source_arguments).upper_bound() >= 0)) {
            set.new_invariant(event, transition.guard_function, transition.source_arguments);
        }
    }
}

Void apply_outer_flow_blockers(
    HybridEnclosure& set, const Map<DiscreteEvent, TransitionData>& transitions) {
    apply_state_invariants(set, transitions);
    for (const auto& item: transitions) {
        const auto& transition = item.second;
        // This must match the ODAE event policy: a validated UPPER
        // continuous branch cannot lie strictly beyond an URGENT or
        // PROGRESS/IMPACT boundary before taking a transition. PERMISSIVE
        // never blocks flow. Guard intersections remain outer filters.
        if (transition.event_kind != EventKind::INVARIANT &&
            transition_policy(transition.event_kind).blocks_flow &&
            possibly(set.range_of(transition.guard_function, transition.source_arguments).upper_bound() >= 0)) {
            set.new_invariant(transition.event, transition.guard_function, transition.source_arguments);
        }
    }
}

Void publish_outer_jump_candidates(
    const HybridEnclosure& reach, const Map<DiscreteEvent, TransitionData>& transitions,
    const Real& final_time, HybridEvolutionStepResult& result) {
    // The validated outer reach contains each feasible trajectory state/time
    // at which a guard can activate. Its intersection with g>=0 can include
    // spurious candidates, which is allowed for UPPER. Neither a first entry
    // nor a full-source urgent transition is inferred from such an intersection.
    for (const auto& item: transitions) {
        const auto& transition = item.second;
        if (!transition_policy(transition.event_kind).activates_reset)
            continue;
        HybridEnclosure candidate = reach;
        if (transition.event_kind == EventKind::IMPACT) {
            // Every admissible impact, including a zero-derivative contact,
            // lies on g=0. Retain the entire boundary intersection: arbitrary
            // measurable inputs need not supply a unique directional value.
            // Inward or repeated contacts may remain spurious UPPER jumps.
            candidate.new_guard(transition.event, transition.guard_function, transition.source_arguments);
        } else {
            candidate.new_activation(transition.event, transition.guard_function, transition.source_arguments);
        }
        if (possibly(candidate.time_range().upper_bound() > final_time))
            candidate.bound_time(final_time);
        if (definitely(candidate.is_empty()))
            continue;
        apply_transition_reset(candidate, transition);
        result.transition_to(candidate, transition.event, transition.event_kind);
    }
}

HybridEvolutionStepResult publish_outer_step(const HybridEnclosure& initial,
                                             const AppliedIntegrationStep& applied, const Map<DiscreteEvent, TransitionData>& invariants,
                                             const Real& final_time, double processed_time) {
    HybridEvolutionStepResult result;
    HybridEnclosure endpoint = initial;
    endpoint.replace_continuous_set(applied.evolved);
    // Necessary state restrictions include invariants, PROGRESS, URGENT and IMPACT
    // blockers. They do not certify an inclusion crossing time.
    EvolutionDetail::apply_outer_flow_blockers(endpoint, invariants);
    const auto endpoint_time = endpoint.time_range();
    const bool at_horizon = definitely(endpoint_time.lower_bound() >= final_time) &&
                            definitely(endpoint_time.upper_bound() <= final_time);
    HybridEvolutionStepResult completed;
    for (const auto& continuous: applied.reach) {
        auto reach = initial;
        reach.replace_continuous_set(continuous);
        // Restrict the certified outer tube by invariant and every
        // blocking guard, including competing URGENT events. The guard
        // boundary is retained for conservative event candidates.
        EvolutionDetail::apply_outer_flow_blockers(reach, invariants);
        // Publish the pre-reset guard intersection, retaining the full
        // source-time chart. The reset is a separate successor; UPPER may
        // include infeasible (spurious) candidate transitions.
        EvolutionDetail::publish_outer_jump_candidates(reach, invariants, final_time, completed);
        if (!at_horizon && possibly(reach.time_range().upper_bound() >= final_time)) {
            auto final_slice = reach;
            final_slice.set_time(final_time);
            if (!definitely(final_slice.is_empty())) {
                // Keep the old time equality as a constraint on the state and
                // dwell maps, then expose the certified stopping time itself.
                final_slice.set_time_function(initial.configuration().function_factory().create_constant(
                    final_slice.parameter_domain(), final_time));
                completed.record_final(final_slice);
            }
        }
        if (possibly(reach.time_range().upper_bound() > final_time))
            reach.bound_time(final_time);
        if (!definitely(reach.is_empty()))
            completed.record_reach(reach);
    }
    if (at_horizon) {
        endpoint.set_time(final_time);
        if (!definitely(endpoint.is_empty()))
            completed.record_final(endpoint);
    } else if (possibly(endpoint_time.lower_bound() < final_time)) {
        if (possibly(endpoint_time.upper_bound() > final_time))
            endpoint.bound_time(final_time);
        if (!definitely(endpoint.is_empty())) {
            completed.record_intermediate(endpoint);
            completed.continue_with(endpoint);
        }
    }
    completed.continuous_evolution_time = processed_time;
    if (completed.successors.empty())
        completed.stop_reason = HybridEvolutionStopReason::TIME_LIMIT;
    result = std::move(completed);
    return result;
}

} // namespace Ariadne::EvolutionDetail
