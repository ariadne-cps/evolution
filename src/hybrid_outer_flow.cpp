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

#include "continuous_integration.hpp"
#include "hybrid_crossing_analysis.hpp"
#include "hybrid_parameters.hpp"
#include "hybrid_step_results.hpp"
#include "hybrid_transition_handlers.hpp"
#include "system/continuous_time_hybrid_automaton_interface.hpp"

namespace Ariadne::EvolutionDetail {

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
            !permits_initial_reset(classify_initial_guard(endpoint, transition), Semantics::LOWER))
            continue;
        HybridEnclosure reset = endpoint;
        if (!apply_admitted_transition_reset(system, reset, transition, Semantics::LOWER))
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
    // This admits URGENT, IMPACT and PERMISSIVE resets at first contact.
    // For PERMISSIVE the first contact is one legal switching time, not
    // a mandatory event. An IMPACT first entry approached from the
    // negative side has a nonnegative incoming direction (possibly zero).
    // It does NOT certify unproved grazing tangencies.
    // All other blockers must allow the prefix through first contact.
    // Guard equality on the outer tube does not become an INNER image.
    bool published = false;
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
            if (!transition_policy(crossing.event_kind).activates_reset)
                continue;
            if (!certify_tube_first_contact(initial, tube, endpoint, crossing, transitions))
                continue;

            HybridEnclosure witnessed_crossing = tube;
            // Reuse the native boundary restriction only after the
            // full-source first-contact certificate above succeeded.
            restrict_reach_jump_candidate(witnessed_crossing, crossing, true);
            if (definitely(witnessed_crossing.is_empty()))
                continue;
            HybridEnclosure reset = witnessed_crossing;
            if (!apply_admitted_transition_reset(system, reset, crossing, Semantics::LOWER))
                continue;
            if (!published) {
                // A certified first contact proves a physical source
                // prefix, not merely a feasible boundary section. Keep
                // the numerical tube enclosing that prefix, subject to
                // the existing necessary flow restrictions. These do not
                // supply the LOWER proof (the first-contact certificate
                // above does). The tube may overapproximate the prefix;
                // it does not certify post-contact flow. Share it once
                // across all admitted reset alternatives.
                HybridEnclosure prefix = tube;
                apply_outer_flow_blockers(prefix, transitions);
                result.record_reach(prefix);
            }
            result.record_reach(witnessed_crossing);
            result.record_intermediate(reset);
            result.transition_to(reset, crossing.event, crossing.event_kind);
            // As in the original equation event loop, do not stop after
            // the first admitted reset. Simultaneous alternatives are
            // independent legal histories of the same incoming witness.
            published = true;
        }
    }
    // Credit the common numerical step only once, regardless of resets.
    if (published)
        result.continuous_evolution_time = processed_time;
    return published;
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
                                             const Real& final_time, double processed_time, bool whole_source_flow) {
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
            if (restrict_to_final_time(final_slice, final_time)) {
                // The horizon equality contracts the feasible parameter box,
                // but bounding_box() uses the full map domain. Materialize
                // the certified contraction for this final reach slice only.
                // Keep all maps, variable kinds and constraints together.
                const auto reduced = final_slice.continuous_set().reduced_domain();
                if (reduced != final_slice.parameter_domain()) {
                    final_slice.restrict(reduced);
                }
                // A full certificate with multiple slabs does not say
                // which individual slab contains every source's horizon.
                const bool whole_source_horizon = whole_source_flow && applied.reach.size() == 1u &&
                                                  definitely(initial.time_range().upper_bound() <= final_time) &&
                                                  definitely(endpoint_time.lower_bound() >= final_time);
                completed.record_horizon_final(final_slice, final_time, whole_source_horizon);
            }
        }
        if (possibly(reach.time_range().upper_bound() > final_time))
            reach.bound_time(final_time);
        if (!definitely(reach.is_empty()))
            completed.record_reach(reach);
    }
    if (at_horizon) {
        if (restrict_to_final_time(endpoint, final_time))
            completed.record_horizon_final(endpoint, final_time, whole_source_flow);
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
    // As in the original equation path, certify uninterrupted flow
    // independently of the admissibility of each reset. If the full
    // prefix cannot be certified, a shorter prefix ending at a proved
    // contact may still admit a mandatory or optional transition.
    // Enumerate all such contacts; no iteration order imposes priority.
    if (!lower_flow_step_certified(initial, applied, transitions))
        return try_publish_lower_certified_crossings(
            system, initial, applied, transitions, final_time, processed_time, result);

    // The full validated tube carries the same nonempty reachable subset.
    // Retain its uninterrupted flow and the existing certified optional
    // endpoint resets without adding redundant first-contact branches.
    result = publish_outer_step(initial, applied, {}, final_time, processed_time, true);
    publish_lower_permissive_endpoint_resets(
        system, initial, applied.evolved, transitions, final_time, result);
    return true;
}

} // namespace Ariadne::EvolutionDetail
