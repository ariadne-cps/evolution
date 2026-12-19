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

#include "evolution/hybrid_discrete_time_predicate_evaluator.hpp"
#include "evolution/hybrid_discrete_time_step_image.hpp"
#include "evolution/hybrid_discrete_time_step_planner.hpp"
#include "hybrid_discrete_time_traversal.hpp"

namespace Ariadne {
namespace {

// Use exactly the common LOWER branch-admission rule. A whole-source
// certificate preserves any actual reachable witness in the enclosure.
// A feasible parameter fiber of an arbitrary outer source does not prove
// that the fiber contains such a witness. Do not select one independently.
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
              << _maximum_nodes << ", initial_subdivision_depth=" << _initial_subdivision_depth << ")";
}

HybridDiscreteTimeEvolver<ValidatedTag>::HybridDiscreteTimeEvolver(const SystemType& system)
    : _system(system.clone()), _configuration(std::make_shared<ConfigurationType>()) {}

HybridDiscreteTimeEvolver<ValidatedTag>::HybridDiscreteTimeEvolver(
    const HybridDiscreteTimeEvolver<ValidatedTag>& other)
    : _system(other._system->clone()),
      _configuration(std::make_shared<ConfigurationType>()) {
    _configuration->set_maximum_nodes(other.configuration().maximum_nodes());
    _configuration->set_initial_subdivision_depth(other.configuration().initial_subdivision_depth());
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
        termination.termination_index(), this->configuration().maximum_nodes(),
        this->configuration().initial_subdivision_depth());
}

HybridDiscreteTimeUpperOrbitProjection HybridDiscreteTimeEvolver<ValidatedTag>::orbit_with_blocked(
    const EnclosureType& initial, const TerminationType& termination, Semantics semantics) const {
    const auto exploration = this->explore(initial, termination, semantics);
    ListSet<HybridEnclosure> blocked;
    for (const auto& terminal: exploration.terminals)
        if (terminal.kind == HybridDiscreteTimeUpperTerminalKind::BLOCKED)
            blocked.adjoin(exploration.nodes.at(terminal.node_index).enclosure);
    return {Orbit<HybridEnclosure>::from_history(exploration.genealogy), std::move(blocked)};
}

HybridDiscreteTimeLowerExploration HybridDiscreteTimeEvolver<ValidatedTag>::explore_lower(
    const EnclosureType& initial, const TerminationType& termination) const {
    return EvolutionDetail::traverse_discrete_hybrid<HybridDiscreteTimeLowerExploration>(
        this->system(), initial, termination.initial_index(),
        termination.termination_index(), this->configuration().maximum_nodes(),
        HybridDiscreteTimeLowerTerminalKind::HORIZON,
        HybridDiscreteTimeLowerTerminalKind::UNCERTIFIED, Semantics::LOWER,
        [&](const HybridEnclosure& source, const Integer& index, SizeType remaining_nodes) {
            const auto choices = certified_lower_branches(this->system(), source, index);
            if (choices.size() > remaining_nodes)
                throw std::length_error("Discrete hybrid LOWER evolution exceeds node budget");
            HybridDiscreteTimeStepExecution step{index, index + Integer(1), {}};
            step.successors.reserve(choices.size());
            for (const auto& choice: choices) {
                // The LOWER planner admits only whole-source certified branches.
                HybridEnclosure successor =
                    HybridDiscreteTimeStepImage::apply(this->system(), source, choice);
                step.successors.push_back({choice, std::move(successor)});
            }
            return step;
        },
        this->configuration().initial_subdivision_depth());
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
    return Orbit<HybridEnclosure>::from_history(tree.genealogy);
}

} // namespace Ariadne
