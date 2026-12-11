/***************************************************************************
 *            continuous_integration.hpp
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

/** @file src/continuous_integration.hpp
 *  @brief Shared validated integration step preparation and application.
 */

#ifndef ARIADNE_EVOLUTION_CONTINUOUS_INTEGRATION_HPP
#define ARIADNE_EVOLUTION_CONTINUOUS_INTEGRATION_HPP

#include "evolution/enclosure.hpp"
#include "evolution/evolver_interface.hpp"
#include "integration/validated_integration_step.hpp"

namespace Ariadne {
class ValidatedIntegrationStep;
class OrdinaryDifferentialAlgebraicInclusion;
class SelectedParametricMultifunctionIntegrator;
class TaylorMultifunctionIntegrator;
class IntegratorBase;
class CoordinatedIntegrationController;
class AdaptiveReconditioningPolicy;
class ValidatedIntegrationRequest;

namespace EvolutionDetail {
/** @brief Match the ordinary/hybrid equation field's explicit state/time/parameter layout.
 * Autonomous parameterized fields acquire an ignored numerical clock argument.
 */
EffectiveVectorMultivariateFunction prepare_equation_field(const EffectiveVectorMultivariateFunction&,
                                                           SizeType state_dimension, bool timed, SizeType parameter_count);
/** @brief Shared numerical dispatch for a carried request, independently of field and semantics.
 *  The source chart changes only after Integration certifies the step and plan.
 */
ValidatedIntegrationStep solve_coordinated_step(
    Enclosure&, const IntegratorBase&, const ValidatedIntegrationRequest&,
    CoordinatedIntegrationController&, const AdaptiveReconditioningPolicy*);

/** @brief Execute an adaptive equation request on the original carried chart.
 * Retain the native symbolic endpoint, affine and directional continuation metadata
 * without requiring a coordinated accuracy controller.
 */
ValidatedIntegrationStep compute_carried_equation_step(
    const EffectiveVectorMultivariateFunction&, bool timed, SizeType parameter_count,
    const Enclosure&, const ValidatedIntegrationStep* previous, const Dyadic& time,
    const Dyadic& maximum_step, const IntegratorBase&);

/** @brief Prepare an adaptive equation request on the original carried chart.
 *  Both ordinary and hybrid evolution use the physical field and its actual
 *  clock/parameter maps, with numerical dispatch and reconditioning shared.
 */
ValidatedIntegrationStep compute_coordinated_equation_step(
    const EffectiveVectorMultivariateFunction&, bool timed, SizeType parameter_count,
    Enclosure&, const ValidatedIntegrationStep* previous, const Dyadic& time,
    const Dyadic& maximum_step, const IntegratorBase&,
    CoordinatedIntegrationController&, const AdaptiveReconditioningPolicy*);

/** @brief Standalone prescribed inclusion on the existing carried chart.
 * Retains native symbolic, directional and affine evidence without a controller.
 */
ValidatedIntegrationStep compute_carried_inclusion_step(
    const OrdinaryDifferentialAlgebraicInclusion&, Enclosure&,
    const ValidatedIntegrationStep* previous, const Dyadic& maximum_step,
    const IntegratorBase&);

/** @brief Construct and certify a prescribed inclusion request on the carried chart.
 *  Keeps the borrowed field alive through numerical dispatch. Only preparation
 *  of the field and certified bound differs from the equation request.
 */
ValidatedIntegrationStep compute_coordinated_inclusion_step(
    const OrdinaryDifferentialAlgebraicInclusion&, Enclosure&,
    const ValidatedIntegrationStep* previous, const Dyadic& maximum_step,
    const IntegratorBase&, CoordinatedIntegrationController&, const AdaptiveReconditioningPolicy*);

/** @brief Shared inclusion request/bound construction; no workload or Orbit is created. */
ValidatedIntegrationStep compute_inclusion_step(
    const OrdinaryDifferentialAlgebraicInclusion&, const Enclosure&,
    const ValidatedVectorMultivariateFunctionPatch& constant_parameters,
    const Dyadic& time, const Dyadic& maximum_step,
    const SelectedParametricMultifunctionIntegrator& solver);
ValidatedIntegrationStep compute_inclusion_step(
    const OrdinaryDifferentialAlgebraicInclusion&, const Enclosure&,
    const ValidatedVectorMultivariateFunctionPatch& constant_parameters,
    const Dyadic& time, const Dyadic& maximum_step,
    const TaylorMultifunctionIntegrator& solver);

/** @brief A numerical step conditioned on an enclosure's external clock map.
 *  The first numerical conditioning argument is the clock origin for this step;
 *  it is composed from the source, never adjoined as a physical state or a
 *  trajectory-constant model parameter. Local duration advances that clock.
 */
struct AnchoredIntegrationStep {
    ValidatedIntegrationStep step;
    ValidatedVectorMultivariateFunctionPatch arguments;
};
AnchoredIntegrationStep compute_clocked_equation_step(
    const EffectiveVectorMultivariateFunction& field, const Enclosure&,
    const ValidatedVectorMultivariateFunctionPatch& model_parameters, const Dyadic& maximum_step, const IntegratorInterface&);
AnchoredIntegrationStep compute_clocked_inclusion_step(
    const OrdinaryDifferentialAlgebraicInclusion&, const Enclosure&,
    const ValidatedVectorMultivariateFunctionPatch& model_parameters, const Dyadic& maximum_step, const SelectedParametricMultifunctionIntegrator&);
AnchoredIntegrationStep compute_clocked_inclusion_step(
    const OrdinaryDifferentialAlgebraicInclusion&, const Enclosure&,
    const ValidatedVectorMultivariateFunctionPatch& model_parameters, const Dyadic& maximum_step, const TaylorMultifunctionIntegrator&);

/** @brief Validate a structured equation step and normalize its local duration
 *  to the last axis using the ordinary integration adapter's normalization.
 *  No input/history axis may be interpreted as an equation chart coordinate.
 */
ValidatedVectorMultivariateFunctionPatch local_equation_reach(
    const Enclosure&, const ValidatedIntegrationStep&,
    const ValidatedVectorMultivariateFunctionPatch& arguments, const Dyadic& maximum_step);

/** @brief Normalize an already-carried single equation slab without composing it with the source state.
 *  Require the exact prepared enclosure domain and an independent endpoint on that domain.
 */
ValidatedVectorMultivariateFunctionPatch carried_equation_reach(
    const Enclosure&, const ValidatedIntegrationStep&, const Dyadic& maximum_step);

/** @brief Partition a structured equation certificate into chronological processing windows.
 *  Each local chart must cover the original numerical arguments; a carried
 *  chart must retain the exact original parameter-domain prefix.
 *  A single-valued equation has no independent physical input beyond these
 *  arguments. Additional numerical uncertainty coordinates are enclosed
 *  by interval substitution over their entire individual domains, not
 *  identified across slabs or treated as freely selectable trajectories.
 *  Every window retains the original source chart and rebases local time.
 *  Overlap is consumed only once, since each slab encloses the same complete
 *  deterministic flow on its interval. Intermediate endpoints are reach
 *  sections; the last uses the independent numerical endpoint. No integration
 *  or mutation of the native certificate is performed.
 */
List<ValidatedIntegrationStep> equation_step_windows(
    const Enclosure&, const ValidatedIntegrationStep&,
    const ValidatedVectorMultivariateFunctionPatch& original_arguments,
    const Dyadic& maximum_step, bool carried);

/** @brief Whether the maps take physical states or existing enclosure parameters. */
enum class IntegrationStepCoordinates { STATE,
                                        PARAMETERS };

/** @brief Whether uncorrelated outer boxes may replace unavailable certificates. */
enum class IntegrationStepRepresentation { REQUIRE_STRUCTURED,
                                           ALLOW_BOX_UPPER_ENCLOSURES,
                                           ALLOW_BOX_LOWER_ENCLOSURES };

/** @brief Each reach patch retains its time interval and uncertainty domain.
 *  The endpoint is the independent evolve certificate. A box component is an
 *  explicit outer Cartesian enclosure, never a correlated solver model.
 */
struct AppliedIntegrationStep {
    List<Enclosure> reach;
    Enclosure evolved;
    bool used_box_enclosure = false;
};

/** @brief Attach physical observable bounds from one certified reach slab.
 * A null slab index selects the independently certified endpoint.
 * Only call for an enclosure obtained from that certificate or a restriction.
 */
Void retain_directional_bounds(Enclosure&, const ValidatedIntegrationStep&, std::optional<SizeType> slab);

/** @brief Retain the union of native reach ranges on a derived equation window.
 * Such windows may have abstracted or rebased the native parameter charts.
 */
Void retain_directional_reach_hull(Enclosure&, const ValidatedIntegrationStep&);

/** @brief Apply a validated step without mutating the source enclosure.
 *  Preserves available structure, constraints, outputs, time and fixed parameters.
 *  New input coordinates are appended independently for reach and endpoint.
 *  Unavailable maps require an explicit permission matching the requested
 *  semantics. LOWER permission means that the caller has proved the certified
 *  boxes enclose the continuation of a known nonempty reached subset; replacing
 *  its correlations by independent ERROR axes only enlarges that enclosure.
 */
AppliedIntegrationStep apply_integration_step(
    const Enclosure& initial, const ValidatedIntegrationStep& step,
    IntegrationStepCoordinates coordinates, Semantics semantics,
    IntegrationStepRepresentation representation = IntegrationStepRepresentation::REQUIRE_STRUCTURED);

/** @brief Apply a step using a map from existing enclosure parameters to
 *  the numerical [state, constant parameters] arguments, excluding time.
 *  Model parameters are composed from their original coordinates on every step.
 *  A clocked step additionally composes its explicit source-clock conditioning
 *  coordinate; this is not persisted as a model parameter.
 */
AppliedIntegrationStep apply_integration_step(
    const Enclosure& initial, const ValidatedIntegrationStep& step,
    const ValidatedVectorMultivariateFunctionPatch& arguments, Semantics semantics,
    IntegrationStepRepresentation representation = IntegrationStepRepresentation::REQUIRE_STRUCTURED);
} // namespace EvolutionDetail
} // namespace Ariadne
#endif
