/***************************************************************************
 *            src/hybrid_discrete_time_step_executor.cpp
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

/** @file src/hybrid_discrete_time_step_executor.cpp
 *  @brief One-tick validated hybrid UPPER fan-out with event provenance.
 */

#include "evolution/hybrid_discrete_time_step_executor.hpp"

#include <stdexcept>

#include "evolution/hybrid_discrete_time_predicate_evaluator.hpp"
#include "hybrid_discrete_time_inclusion_capability.hpp"

namespace Ariadne {
namespace {

HybridDiscreteTimeStepExecution execute_impl(
    const DiscreteTimeHybridAutomatonInterface& automaton,
    const HybridEnclosure& source, Integer source_index,
    const HybridDiscreteTimeStepPlanner::EvidenceEvaluator& evaluate,
    Bool restrict_prestate) {
    if (!automaton.has_mode(source.location()))
        throw std::invalid_argument("Discrete hybrid step source mode does not exist");
    if (automaton.has_inclusion(source.location()))
        EvolutionDetail::validate_discrete_inclusion_source(automaton, source);
    else if (!automaton.has_equation(source.location()))
        throw std::invalid_argument("Unknown discrete hybrid source dynamics");

    const HybridDiscreteTimeStepPlan plan =
        HybridDiscreteTimeStepPlanner::plan(automaton, source.location(), source_index, evaluate, Semantics::UPPER);

    HybridDiscreteTimeStepExecution result{plan.source_index, plan.successor_index, {}};
    result.successors.reserve(plan.branches.size());
    for (const HybridDiscreteTimePlannedBranch& branch: plan.branches) {
        // Every successor independently images the same original source,
        // restricted only by its own necessary pre-state predicates.
        // A failure aborts the entire operation; there is no partial UPPER.
        result.successors.push_back({branch, restrict_prestate
                                                 ? HybridDiscreteTimeStepImage::apply_restricted(automaton, source, branch)
                                                 : HybridDiscreteTimeStepImage::apply(automaton, source, branch)});
    }
    return result;
}

} // namespace

HybridDiscreteTimeStepExecution HybridDiscreteTimeStepExecutor::execute_certified(
    const DiscreteTimeHybridAutomatonInterface& automaton,
    const HybridEnclosure& source, Integer source_index) {
    // The certified planner must classify and restrict exactly the same
    // current-input-augmented enclosure as the numerical branch image.
    const HybridEnclosure prepared = automaton.has_inclusion(source.location())
                                       ? EvolutionDetail::prepare_discrete_inclusion_source(automaton, source)
                                       : source;
    const auto evaluate = [&](DiscreteLocation, DiscreteEvent,
                              DiscreteTimePredicateRole, const ContinuousPredicate& predicate) {
        return HybridDiscreteTimePredicateEvaluator::classify(automaton, prepared, predicate);
    };
    return execute_impl(automaton, prepared, source_index, evaluate, true);
}

HybridDiscreteTimeStepExecution HybridDiscreteTimeStepExecutor::execute(
    const DiscreteTimeHybridAutomatonInterface& automaton,
    const HybridEnclosure& source, Integer source_index,
    const HybridDiscreteTimeStepPlanner::EvidenceEvaluator& evaluate) {
    return execute_impl(automaton, source, source_index, evaluate, false);
}

} // namespace Ariadne
