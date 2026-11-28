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
#include "evolution/hybrid_discrete_time_step_executor.hpp"
#include "evolution/hybrid_discrete_time_step_image.hpp"
#include "evolution/hybrid_discrete_time_step_planner.hpp"
#include "hybrid_discrete_time_inclusion_capability.hpp"
#include "hybrid_discrete_time_predicate_function.hpp"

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

// The physical parameter midpoint is a sufficient candidate, never an
// input sample. The fiber contains EVERY admissible input history.
ExactBoxType full_input_witness_fiber(const Enclosure& source) {
    const ExactBoxType domain = source.reduced_domain();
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

// Reuse the same complete branch planner as validated UPPER, but require a
// single branch whose precondition is certified for the entire source.
// Unlike UPPER, UNKNOWN evidence never yields a LOWER witness. In particular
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
        automaton, source.location(), index, evaluate);
    List<HybridDiscreteTimePlannedBranch> certified;
    for (const auto& candidate: plan.branches) {
        if (!candidate.certain)
            continue;
        if (candidate.kind == HybridDiscreteTimeBranchKind::TRANSITION &&
            !automaton.has_equation(candidate.target) &&
            !automaton.has_inclusion(candidate.target))
            continue;
        certified.append(candidate);
    }

    const Enclosure& continuous = source.continuous_set();
    if (!has_full_input_fiber_coordinates(continuous) ||
        !definitely(continuous.reduced_domain().is_bounded()))
        return certified;

    const ExactBoxType fiber = full_input_witness_fiber(continuous);
    if (!has_certified_full_input_fiber(continuous, fiber))
        return certified;

    HybridEnclosure witness = source;
    witness.restrict(fiber);
    const auto witness_evaluate = [&](DiscreteLocation, DiscreteEvent,
                                      DiscreteTimePredicateRole,
                                      const ContinuousPredicate& predicate) {
        return HybridDiscreteTimePredicateEvaluator::classify(
            automaton, witness, predicate);
    };
    const auto witness_plan = HybridDiscreteTimeStepPlanner::plan(
        automaton, source.location(), index, witness_evaluate);
    for (const auto& candidate: plan.branches) {
        if (candidate.certain ||
            !has_certain_matching_branch(witness_plan, candidate))
            continue;
        if (candidate.kind == HybridDiscreteTimeBranchKind::TRANSITION &&
            !automaton.has_equation(candidate.target) &&
            !automaton.has_inclusion(candidate.target))
            continue;
        certified.append(candidate);
    }
    // UNKNOWN evidence at the carried point never becomes a LOWER branch.
    return certified;
}

HybridEnclosure restricted_lower_image(
    const DiscreteTimeHybridAutomatonInterface& automaton,
    const HybridEnclosure& source, const Integer& index,
    const HybridDiscreteTimePlannedBranch& branch) {
    const auto execution = HybridDiscreteTimeStepExecutor::execute_certified(
        automaton, source, index);
    for (const auto& successor: execution.successors) {
        if (same_branch(successor.branch, branch))
            return successor.enclosure;
    }
    throw std::logic_error(
        "Discrete hybrid LOWER certified branch has no restricted image");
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
        throw std::invalid_argument("Discrete hybrid validated LOWER evolution is not implemented");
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
    // Reuse UPPER's numerical image maps but require independent LOWER
    // branch certificates. No event priority or input sampling is added.
    const DiscreteLocation location = initial.location();
    const Bool equation_source = this->system().has_equation(location);
    const Bool inclusion_source = this->system().has_inclusion(location);
    if (!this->system().has_mode(location) ||
        (!equation_source && !inclusion_source))
        throw std::invalid_argument(
            "Discrete hybrid LOWER requires an equation or bounded-input inclusion source");
    if (initial.state_space() != this->system().state_space(location))
        throw std::invalid_argument("Discrete hybrid LOWER initial state space mismatch");

    HybridEnclosure prepared = initial;
    if (equation_source) {
        const auto& equation = this->system().equation(location);
        if (initial.auxiliary_space().dimension() != 0u &&
            initial.auxiliary_space() != equation.auxiliary_space())
            throw std::invalid_argument("Discrete hybrid LOWER initial auxiliary space mismatch");
        prepared.set_auxiliary(equation.auxiliary_space().variables(),
                              equation.auxiliary_function());
    } else {
        prepared = EvolutionDetail::prepare_discrete_inclusion_source(
            this->system(), initial);
    }
    // Initial feasibility is not a prerequisite for symbolic propagation:
    // constraints remain carried, including when they eventually solve empty.
    const auto check_index = [](const HybridEnclosure& set, const Integer& index) {
        const Real expected_time(index);
        const UpperIntervalType range = set.time_range();
        if (!definitely(range.lower_bound() >= expected_time) ||
            !definitely(range.upper_bound() <= expected_time))
            throw std::invalid_argument(
                "Discrete hybrid LOWER enclosure time does not match the absolute index");
    };
    check_index(prepared, termination.initial_index());

    HybridDiscreteTimeLowerExploration tree{
        termination.initial_index(), termination.termination_index(), {}, {}};
    tree.nodes.push_back({termination.initial_index(), prepared,
                          std::nullopt, std::nullopt});

    // Nodes are copied before appending children: vector reallocation must
    // never invalidate the current source, clock or incoming provenance.
    for (SizeType position = 0u; position < tree.nodes.size(); ++position) {
        const Integer index = tree.nodes[position].index;
        const HybridEnclosure current = tree.nodes[position].enclosure;
        check_index(current, index);
        if (index == termination.termination_index()) {
            tree.terminals.push_back({position, HybridDiscreteTimeLowerTerminalKind::HORIZON});
            continue;
        }

        const auto choices = certified_lower_branches(this->system(), current, index);
        if (choices.empty()) {
            tree.terminals.push_back({position, HybridDiscreteTimeLowerTerminalKind::UNCERTIFIED});
            continue;
        }
        if (choices.size() > this->configuration().maximum_nodes() - tree.nodes.size())
            throw std::length_error("Discrete hybrid LOWER evolution exceeds node budget");

        const Integer successor_index = index + Integer(1);
        for (const auto& choice: choices) {
            HybridEnclosure successor = choice.certain
                                          ? HybridDiscreteTimeStepImage::apply(
                                                this->system(), current, choice)
                                          : restricted_lower_image(
                                                this->system(), current, index, choice);
            check_index(successor, successor_index);
            tree.nodes.push_back({successor_index, std::move(successor), position, choice});
        }
    }
    return tree;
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
    OrbitType orbit(tree.nodes.front().enclosure);
    for (SizeType position = 1u; position < tree.nodes.size(); ++position) {
        const auto& node = tree.nodes[position];
        orbit.adjoin_reach(node.enclosure);
        if (node.index < tree.termination_index)
            orbit.adjoin_intermediate(node.enclosure);
    }
    Bool reached_horizon = false;
    for (const auto& terminal: tree.terminals) {
        if (terminal.kind != HybridDiscreteTimeLowerTerminalKind::HORIZON)
            continue;
        reached_horizon = true;
        orbit.adjoin_final(tree.nodes[terminal.node_index].enclosure);
    }
    if (!reached_horizon)
        throw std::invalid_argument(
            "Discrete hybrid LOWER has no certain continuation to the requested horizon");
    return orbit;
}

} // namespace Ariadne
