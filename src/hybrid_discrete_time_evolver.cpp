/***************************************************************************
 *            src/hybrid_discrete_time_evolver.cpp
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

/** @file src/hybrid_discrete_time_evolver.cpp
 *  @brief Public validated discrete hybrid equation/inclusion evolver.
 */

#include "evolution/hybrid_discrete_time_evolver.hpp"

#include <stdexcept>
#include <utility>
#include <vector>

#include "evolution/hybrid_discrete_time_predicate_evaluator.hpp"
#include "evolution/hybrid_discrete_time_step_image.hpp"
#include "evolution/hybrid_discrete_time_step_planner.hpp"
#include "hybrid_discrete_time_inclusion_capability.hpp"
#include "hybrid_discrete_time_traversal.hpp"

namespace Ariadne {
namespace {

// A physical initial/constant parameter may be fixed to its certified
// value; every historical or current input must remain its entire domain.
// ERROR/NOISE/TEMPORAL/UNKNOWN are not physical witness coordinates.
Bool has_full_input_fiber_coordinates(const Enclosure& source) {
    for (const auto kind: source.variable_kinds()) {
        if (kind != EnclosureVariableKind::INITIAL &&
            kind != EnclosureVariableKind::PARAMETER &&
            kind != EnclosureVariableKind::INPUT)
            return false;
    }
    return true;
}

// Keep the original physical midpoint across map/reset images and across
// reductions of the same parameterization. A reduced outer box can contain
// spurious boundary histories and is not a new source of physical witnesses.
// Discrete images preserve these parameter axes and append fresh INPUT axes.
// Use every original input interval; a contracted input hull is not a new
// full input box. The existing feasibility check below must still succeed.
ExactBoxType full_input_witness_fiber(const Enclosure& source) {
    const ExactBoxType domain = source.parameter_domain();
    const auto midpoint = domain.midpoint();
    const auto& kinds = source.variable_kinds();
    return ExactBoxType(domain.dimension(), [&](SizeType i) {
        return kinds[i] == EnclosureVariableKind::INPUT ? domain[i] : ExactIntervalType(midpoint[i]);
    });
}

// Do not use the ordinary existential midpoint fallback on a fiber: that
// would silently pick an INPUT value. Every source constraint must hold
// on the whole input fiber, not just at an admissible input sample.
Bool has_certified_full_input_fiber(const Enclosure& source, const ExactBoxType& fiber) {
    if (!definitely(!fiber.is_empty()) ||
        !definitely(Ariadne::subset(fiber, source.reduced_domain())))
        return false;
    if (source.number_of_constraints() == 0u)
        return true;
    return definitely(Ariadne::subset(Ariadne::apply(source.constraint_function(), fiber), source.constraint_bounds()));
}

Bool same_branch(const HybridDiscreteTimePlannedBranch& first,
                 const HybridDiscreteTimePlannedBranch& second) {
    return first.kind == second.kind && first.target == second.target &&
           first.event == second.event;
}

Bool has_certain_matching_branch(
    const HybridDiscreteTimeStepPlan& plan,
    const HybridDiscreteTimePlannedBranch& branch) {
    for (const auto& candidate: plan.branches) {
        if (candidate.certain && same_branch(candidate, branch))
            return true;
    }
    return false;
}

// LOWER may not independently select a parameter child of a
// witness-bearing outer enclosure, in line with hybrid continuous LOWER.

// Use the common branch-admission rule with LOWER semantics directly.
// UNKNOWN evidence never yields a LOWER branch. In particular
// we do not impose an arbitrary priority on competing transitions.
// Each branch certain on the WHOLE LOWER enclosure carries a reached
// subset to a legal successor. An additional branch may be certified on a
// carried physical-parameter witness and EVERY input-history coordinate,
// provided all original constraints hold on that full input fiber. The
// numerical image retains the complete parameter domain and adds only the
// necessary pre-state predicates. No input point/subbox is selected.
// Aggregate all certified alternatives without prioritising an event.
List<HybridDiscreteTimePlannedBranch> certified_lower_branches(
    const DiscreteTimeHybridAutomatonInterface& automaton,
    const HybridEnclosure& source, const Integer& index) {
    if (!automaton.has_mode(source.location()) ||
        (!automaton.has_equation(source.location()) &&
         !automaton.has_inclusion(source.location())))
        throw std::invalid_argument(
            "Discrete hybrid LOWER requires an equation or bounded-input inclusion mode");
    const auto evaluate = [&](DiscreteLocation, DiscreteEvent,
                              DiscreteTimePredicateRole,
                              const ContinuousPredicate& predicate) {
        return HybridDiscreteTimePredicateEvaluator::classify(
            automaton, source, predicate);
    };
    const auto plan = HybridDiscreteTimeStepPlanner::plan(
        automaton, source.location(), index, evaluate, Semantics::LOWER);
    List<HybridDiscreteTimePlannedBranch> certified;
    for (const auto& candidate: plan.branches) {
        if (candidate.kind == HybridDiscreteTimeBranchKind::TRANSITION &&
            !automaton.has_equation(candidate.target) &&
            !automaton.has_inclusion(candidate.target))
            continue;
        certified.append(candidate);
    }

    const Enclosure& continuous = source.continuous_set();
    if (!has_full_input_fiber_coordinates(continuous) ||
        !definitely(continuous.parameter_domain().is_bounded()))
        return certified;

    const ExactBoxType fiber = full_input_witness_fiber(continuous);
    if (!has_certified_full_input_fiber(continuous, fiber))
        return certified;

    HybridEnclosure witness = source;
    witness.restrict(fiber);
    const auto witness_evaluate = [&](DiscreteLocation location, DiscreteEvent event,
                                      DiscreteTimePredicateRole role,
                                      const ContinuousPredicate& predicate) {
        const auto evidence = HybridDiscreteTimePredicateEvaluator::classify(
            automaton, witness, predicate);
        const auto original = evaluate(location, event, role, predicate);
        // Preserve the original requirement that the selected fiber branch
        // does not contradict the whole-source evidence.
        if (original != DiscreteTimePredicateEvidence::UNKNOWN && original != evidence)
            return DiscreteTimePredicateEvidence::UNKNOWN;
        return evidence;
    };
    const auto witness_plan = HybridDiscreteTimeStepPlanner::plan(
        automaton, source.location(), index, witness_evaluate, Semantics::LOWER);
    for (auto candidate: witness_plan.branches) {
        if (has_certain_matching_branch(plan, candidate))
            continue;
        if (candidate.kind == HybridDiscreteTimeBranchKind::TRANSITION &&
            !automaton.has_equation(candidate.target) &&
            !automaton.has_inclusion(candidate.target))
            continue;
        // Certainty holds on the fiber, not on the full outer set.
        candidate.certain = false;
        certified.append(candidate);
    }
    // UNKNOWN evidence at the carried point never becomes a LOWER branch.
    return certified;
}


} // namespace

HybridDiscreteTimeTerminationCriterion::HybridDiscreteTimeTerminationCriterion(
    Integer initial_index, Integer termination_index)
    : _initial_index(std::move(initial_index)),
      _termination_index(std::move(termination_index)) {
    if (_termination_index < _initial_index)
        throw std::invalid_argument("Discrete hybrid termination index precedes initial index");
}

HybridDiscreteTimeEvolverConfiguration<ValidatedTag>::HybridDiscreteTimeEvolverConfiguration()
    : _maximum_nodes(10000u) {}

Void HybridDiscreteTimeEvolverConfiguration<ValidatedTag>::set_maximum_nodes(SizeType value) {
    if (value == 0u)
        throw std::invalid_argument("Discrete hybrid maximum node budget must be positive");
    _maximum_nodes = value;
}

OutputStream& HybridDiscreteTimeEvolverConfiguration<ValidatedTag>::_write(OutputStream& os) const {
    return os << "HybridDiscreteTimeEvolverConfiguration<ValidatedTag>(maximum_nodes="
              << _maximum_nodes << ")";
}

HybridDiscreteTimeEvolver<ValidatedTag>::HybridDiscreteTimeEvolver(const SystemType& system)
    : _system(system.clone()), _configuration(std::make_shared<ConfigurationType>()) {}

HybridDiscreteTimeEvolver<ValidatedTag>::HybridDiscreteTimeEvolver(
    const HybridDiscreteTimeEvolver<ValidatedTag>& other)
    : _system(other._system->clone()),
      _configuration(std::make_shared<ConfigurationType>()) {
    _configuration->set_maximum_nodes(other.configuration().maximum_nodes());
}

HybridDiscreteTimeEvolver<ValidatedTag>* HybridDiscreteTimeEvolver<ValidatedTag>::clone() const {
    return new HybridDiscreteTimeEvolver<ValidatedTag>(*this);
}

HybridDiscreteTimeUpperExploration HybridDiscreteTimeEvolver<ValidatedTag>::explore(
    const EnclosureType& initial, const TerminationType& termination, Semantics semantics) const {
    if (semantics != Semantics::UPPER)
        throw std::invalid_argument("This typed exploration requires UPPER; use explore_lower for LOWER");
    return HybridDiscreteTimeUpperScheduler::evolve(
        this->system(), initial, termination.initial_index(),
        termination.termination_index(), this->configuration().maximum_nodes());
}

HybridDiscreteTimeUpperOrbitProjection HybridDiscreteTimeEvolver<ValidatedTag>::orbit_with_blocked(
    const EnclosureType& initial, const TerminationType& termination, Semantics semantics) const {
    return HybridDiscreteTimeUpperScheduler::project_orbit(
        this->explore(initial, termination, semantics));
}

HybridDiscreteTimeLowerExploration HybridDiscreteTimeEvolver<ValidatedTag>::explore_lower(
    const EnclosureType& initial, const TerminationType& termination) const {
    return EvolutionDetail::traverse_discrete_hybrid<HybridDiscreteTimeLowerExploration>(
        this->system(), initial, termination.initial_index(),
        termination.termination_index(), this->configuration().maximum_nodes(),
        HybridDiscreteTimeLowerTerminalKind::HORIZON,
        HybridDiscreteTimeLowerTerminalKind::UNCERTIFIED,
        [&](const HybridEnclosure& source, const Integer& index, SizeType remaining_nodes) {
            const auto choices = certified_lower_branches(this->system(), source, index);
            if (choices.size() > remaining_nodes)
                throw std::length_error("Discrete hybrid LOWER evolution exceeds node budget");
            HybridDiscreteTimeStepExecution step{index, index + Integer(1), {}};
            step.successors.reserve(choices.size());
            for (const auto& choice: choices) {
                HybridEnclosure successor = choice.certain
                    ? HybridDiscreteTimeStepImage::apply(this->system(), source, choice)
                    : HybridDiscreteTimeStepImage::apply_restricted(this->system(), source, choice);
                step.successors.push_back({choice, std::move(successor)});
            }
            return step;
        });
}

Orbit<HybridEnclosure> HybridDiscreteTimeEvolver<ValidatedTag>::orbit(
    const EnclosureType& initial, const TerminationType& termination, Semantics semantics) const {
    if (semantics == Semantics::UPPER)
        return this->orbit_with_blocked(initial, termination, semantics).orbit;
    if (semantics != Semantics::LOWER)
        throw std::invalid_argument("Unknown discrete hybrid evolution semantics");

    // The single LOWER traversal is used by both the orbit projection and
    // the diagnostic tree, so event and numerical policies cannot diverge.
    const auto tree = this->explore_lower(initial, termination);
    return EvolutionDetail::project_discrete_hybrid_orbit(
        tree, HybridDiscreteTimeLowerTerminalKind::HORIZON,
        HybridDiscreteTimeLowerTerminalKind::UNCERTIFIED,
        [](const HybridEnclosure&) {
            // An uncertified leaf is diagnostic, not a horizon result.
        });
}

} // namespace Ariadne
