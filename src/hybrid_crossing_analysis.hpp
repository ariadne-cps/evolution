/***************************************************************************
 *            hybrid_crossing_analysis.hpp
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

/** @file src/hybrid_crossing_analysis.hpp
 *  @brief Analyze equation crossing geometry and numerical evidence.
 */

#ifndef ARIADNE_EVOLUTION_HYBRID_CROSSING_ANALYSIS_HPP
#define ARIADNE_EVOLUTION_HYBRID_CROSSING_ANALYSIS_HPP

#include "evolution/hybrid_crossing.hpp"
#include "evolution/hybrid_enclosure.hpp"

namespace Ariadne {
class EquationSolverInterface;
struct TransitionData;
namespace EvolutionDetail {
/** @brief Lift the existing clocked equation field to numerical chart [x,t,p].
 *  Clock derivative is one and physical parameter derivatives are zero.
 *  The model's physical state space and enclosure are not modified.
 */
EffectiveVectorMultivariateFunction clocked_crossing_field(
    const EffectiveVectorMultivariateFunction&, SizeType state_dimension, bool timed, SizeType parameter_count);

/** @brief Express an existing guard on the same numerical chart.
 *  Autonomous parameterized guards ignore the inserted clock.
 */
EffectiveScalarMultivariateFunction clocked_crossing_guard(
    const EffectiveScalarMultivariateFunction&, SizeType state_dimension, bool timed, SizeType parameter_count);

/** @brief Determine the physical output layout, independently of flow inputs.
 *  A state-only chart has n outputs, a lifted chart has [x,t,p] outputs.
 */
EnclosureFunctionArguments equation_guard_chart_layout(SizeType state_dimension, SizeType output_dimension);

/** @brief Lift a physical flow with actual clock and fixed-parameter maps.
 *  All maps already live on the same reach domain, including elapsed time.
 */
ValidatedVectorMultivariateFunctionPatch clocked_crossing_flow(
    const ValidatedVectorMultivariateFunctionPatch& physical,
    const ValidatedScalarMultivariateFunctionPatch& clock,
    const ValidatedVectorMultivariateFunctionPatch& parameters);

/** @brief Lift a normalized local physical flow [x0,t0,p,r] -> x to
 *  [x0,t0,p,r] -> [x,t0+r,p], without an additional integration.
 */
ValidatedVectorMultivariateFunctionPatch clocked_crossing_flow(
    const ValidatedVectorMultivariateFunctionPatch&, const ValidatedFunctionPatchFactory&, SizeType parameter_count);

/** @brief Original autonomous equation-flow crossing analysis. */

Map<DiscreteEvent, CrossingData> analyze_crossings(
    const Set<DiscreteEvent>& active_events,
    const EffectiveVectorMultivariateFunction& dynamic,
    const Map<DiscreteEvent, EffectiveScalarMultivariateFunction>& guards,
    const ValidatedVectorMultivariateFunctionPatch& flow,
    const HybridEnclosure& initial, const EquationSolverInterface& solver);
/** @brief Same geometry and implicit solver on an explicit numerical chart.
 *  The local elapsed-time axis is last. The number of input coordinates
 *  need not equal the physical chart dimension: a carried flow may have
 *  fewer or more parameters than state/clock/parameter components.
 *  Initial arguments map the original enclosure domain to the flow inputs.
 *  Lie derivatives act on the output (physical) chart, not on its inputs.
 */
Map<DiscreteEvent, CrossingData> analyze_crossings(
    const Set<DiscreteEvent>& active_events,
    const EffectiveVectorMultivariateFunction& dynamic,
    const Map<DiscreteEvent, EffectiveScalarMultivariateFunction>& guards,
    const ValidatedVectorMultivariateFunctionPatch& flow,
    const HybridEnclosure& initial,
    const ValidatedVectorMultivariateFunctionPatch& initial_arguments,
    const EquationSolverInterface& solver);
/** @brief Existing sufficient whole-tube first-contact and competitor evidence.
 *  Used when the numerical producer cannot supply the original implicit
 *  crossing-time or critical-time maps. The caller must separately check
 *  event kind, horizon, direction requirements and target admissibility.
 *  No candidate construction or publication is performed here.
 */
bool certify_tube_first_contact(
    const HybridEnclosure& initial, const HybridEnclosure& tube,
    const HybridEnclosure& endpoint, const TransitionData& crossing,
    const Map<DiscreteEvent, TransitionData>& transitions);
} // namespace EvolutionDetail
} // namespace Ariadne
#endif
