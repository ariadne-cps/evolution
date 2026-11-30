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
#include "function/formula.hpp"
#include "function/function.hpp"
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

namespace {
// A LOWER reset can be published only when the original whole reset
// image satisfies every target invariant. Necessary intersections of an
// outer enclosure alone cannot prove the reached subset survives.
bool lower_target_invariants_certified(
    const ContinuousTimeHybridAutomatonInterface& system,
    const HybridEnclosure& reset, DiscreteLocation target) {
    for (const auto& entry: outer_flow_transitions(system, target)) {
        const auto& predicate = entry.second;
        if (predicate.event_kind == EventKind::INVARIANT &&
            !lower_flow_predicate_certified(reset, predicate))
            return false;
    }
    return true;
}
} // namespace

Void publish_lower_permissive_endpoint_resets(
    const ContinuousTimeHybridAutomatonInterface& system,
    const HybridEnclosure& initial, const Enclosure& evolved,
    const Map<DiscreteEvent, TransitionData>& transitions,
    const Real& final_time, HybridEvolutionStepResult& result) {
    // The caller has already certified the entire uninterrupted prefix.
    // An endpoint reset is optional and cannot replace the no-jump branch.
    HybridEnclosure endpoint = initial;
    endpoint.replace_continuous_set(evolved);
    if (!definitely(endpoint.time_range().upper_bound() <= final_time))
        return;
    bool published = false;
    for (const auto& entry: transitions) {
        const auto& transition = entry.second;
        if (transition.event_kind != EventKind::PERMISSIVE ||
            classify_initial_guard(endpoint, transition) != HybridInitialGuardActivation::FULL_SOURCE)
            continue;
        HybridEnclosure reset = endpoint;
        apply_transition_reset(reset, transition);
        // A necessary target-invariant restriction of an outer image
        // cannot prove that the actually reached subset survives it.
        if (!lower_target_invariants_certified(system, reset, transition.target))
            continue;
        result.record_reach(endpoint);
        result.record_intermediate(reset);
        result.transition_to(reset, transition.event, transition.event_kind);
        published = true;
    }
    if (published)
        result.stop_reason = HybridEvolutionStopReason::NONE;
    // continuous_evolution_time belongs to the shared prefix, counted once.
}

bool try_publish_lower_certified_crossings(
    const ContinuousTimeHybridAutomatonInterface& system,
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
                bool safe = other.event_kind == EventKind::INVARIANT
                              ? definitely(range.upper_bound() <= 0)
                              : definitely(range.upper_bound() < 0);
                if (!safe) {
                    // Before the FIRST zero of the selected guard g_a, its
                    // value is strictly negative. A whole-tube proof that
                    // g_a - g_i >= 0 keeps a source INVARIANT g_i <= 0
                    // admissible up to AND AT this first contact, including
                    // a coincident boundary. Competing URGENT, IMPACT and
                    // PROGRESS blockers still require strict g_a-g_b > 0
                    // to exclude simultaneous events.
                    //
                    // The two mode predicates use the same source arguments.
                    // When they are symbolically identical, their difference
                    // is EXACTLY zero. Generic interval subtraction of two
                    // independently evaluated copies may straddle zero,
                    // concealing this valid nonstrict invariant certificate.
                    // Identity is used only as a proof of equality for the
                    // CLOSED invariant; never to order competing jumps.
                    if (other.event_kind == EventKind::INVARIANT)
                        safe = identical(
                            simplify(make_formula(crossing.guard_function)),
                            simplify(make_formula(other.guard_function)));
                    if (!safe) {
                        const auto separation = tube.range_of(
                            crossing.guard_function - other.guard_function,
                            crossing.source_arguments);
                        safe = other.event_kind == EventKind::INVARIANT
                                 ? definitely(separation.lower_bound() >= 0)
                                 : definitely(separation.lower_bound() > 0);
                    }
                }
                if (!safe) {
                    no_competing_blocker = false;
                    break;
                }
            }
            if (!no_competing_blocker)
                continue;

            HybridEnclosure witnessed_crossing = tube;
            // Reuse the native boundary restriction only after the
            // full-source first-contact certificate above succeeded.
            restrict_reach_jump_candidate(witnessed_crossing, crossing, true);
            if (definitely(witnessed_crossing.is_empty()))
                continue;
            HybridEnclosure reset = witnessed_crossing;
            apply_transition_reset(reset, crossing);
            // The first-contact proof covers the source trajectory,
            // not automatically the invariant-validity of its target.
            // Do not publish a LOWER reset after merely intersecting the
            // outer reset image with an uncertain target invariant.
            if (!lower_target_invariants_certified(system, reset, crossing.target))
                continue;
            result.record_reach(witnessed_crossing);
            result.record_intermediate(reset);
            result.transition_to(reset, crossing.event, crossing.event_kind);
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
        // Reuse exactly the original native ODAE source/tube activation:
        // an active-side guard for URGENT/PERMISSIVE, an equality boundary
        // for IMPACT. The numerical producer supplies the complete tube.
        // UPPER may still include spurious impacts; arbitrary measurable
        // inputs do not supply a unique Lie-derivative direction.
        restrict_reach_jump_candidate(
            candidate, transition, transition.event_kind == EventKind::IMPACT);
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

bool publish_lower_certified_step(
    const ContinuousTimeHybridAutomatonInterface& system,
    const HybridEnclosure& initial, const AppliedIntegrationStep& applied,
    const Map<DiscreteEvent, TransitionData>& transitions,
    const Real& final_time, double processed_time, HybridEvolutionStepResult& result) {
    // Use the original crossing certificate before attempting uninterrupted
    // flow, preserving the existing URGENT/IMPACT priority and all blockers.
    if (try_publish_lower_certified_crossings(
            system, initial, applied, transitions, final_time, processed_time, result))
        return true;
    if (!lower_flow_step_certified(initial, applied, transitions))
        return false;
    // The full validated tube carries the same nonempty reachable subset.
    // The original endpoint reset policy only appends certified optional
    // branches; no guard intersection is promoted to a LOWER witness.
    result = publish_outer_step(initial, applied, {}, final_time, processed_time);
    publish_lower_permissive_endpoint_resets(
        system, initial, applied.evolved, transitions, final_time, result);
    return true;
}

} // namespace Ariadne::EvolutionDetail
