/***************************************************************************
 *            continuous_time_validated_evolver.cpp
 *
 *  Copyright  2008-20  Alberto Casagrande, Pieter Collins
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

/** @file src/continuous_time_validated_evolver.cpp
 *  @brief Implement vector field evolver operations.
 */

#include "evolution/continuous_time_validated_evolver.hpp"

#include <algorithm>
#include <stdexcept>

#include "algebra/vector.hpp"
#include "continuous_integration.hpp"
#include "evolution/enclosure.hpp"
#include "evolution/orbit.hpp"
#include "evolution_time.hpp"
#include "function/constraint.hpp"
#include "function/function.hpp"
#include "function/functional.hpp"
#include "function/taylor_function.hpp"
#include "integration/coordinated_integration_controller.hpp"
#include "integration/integrator.hpp"
#include "integration/validated_integration_request.hpp"
#include "logging/logging.hpp"
#include "symbolic/assignment.hpp"
#include "symbolic/space.hpp"
#include "system/odae.hpp"
#include "utility/array.hpp"
#include "utility/container.hpp"
#include "utility/macros.hpp"
#include "utility/stlio.hpp"
#include "utility/tuple.hpp"

#include "expression-set/expression_set.hpp"

namespace Ariadne {

// TODO: Move to Numeric module
inline PositiveValidatedUpperNumber abs(PositiveValidatedUpperNumber y) { return y; }

namespace {

template<class ES>
List<ES> subdivide(const ES& enclosure) {
    List<ES> result;
    Pair<ES, ES> split = enclosure.split();
    result.append(split.first);
    result.append(split.second);
    return result;
}

} // namespace

namespace EvolutionDetail {

Dyadic limit_step_to_remaining_time(const Dyadic& configured, const Dyadic& remaining) {
    const FloatDP representable(remaining, FloatDP::ROUND_DOWNWARD, DoublePrecision());
    const Dyadic binary64_step(representable);
    if (binary64_step == Dyadic(0u)) {
        throw std::runtime_error(
            "ContinuousTimeEvolver<ValidatedTag>: remaining time is too small for a positive binary64 step");
    }
    return min(configured, binary64_step);
}

} // namespace EvolutionDetail

ContinuousTimeEvolver<ValidatedTag>::ContinuousTimeEvolver(const OrdinaryDifferentialAlgebraicEquation& system, const IntegratorInterface& i)
    : _system(new SystemType(system)), _integrator(i.clone()),
      _function_factory(i.function_factory()), _configuration(new ConfigurationType()) {
}

ContinuousTimeEvolver<ValidatedTag>::ContinuousTimeEvolver(const OrdinaryDifferentialAlgebraicInclusion& system,
                                                           const SingleFlowIntegratorBase& integrator,
                                                           const InputApproximation& reach, const InputApproximation& evolve)
    : _system(new SystemType(system)),
      _inclusion_integrator(new SelectedParametricMultifunctionIntegrator(integrator, reach, evolve)),
      _function_factory(integrator.function_factory()), _configuration(new ConfigurationType()) {
    if (integrator.affine_preconditioning().has_value()) {
        throw std::invalid_argument("Preconditioned continuous integration does not support inclusion input approximations");
    }
    if (system.has_input_function() && system.number_of_inputs() == 0u) {
        throw std::invalid_argument("The selected high-order inclusion method requires free inputs; select a capable solver explicitly");
    }
}

ContinuousTimeEvolver<ValidatedTag>::ContinuousTimeEvolver(const OrdinaryDifferentialAlgebraicInclusion& system,
                                                           const TaylorMultifunctionIntegrator& integrator)
    : _system(new SystemType(system)), _taylor_inclusion_integrator(new TaylorMultifunctionIntegrator(integrator)),
      _function_factory(integrator.function_factory()),
      _configuration(new ConfigurationType()) {}

ValidatedIntegrationStep ContinuousTimeEvolver<ValidatedTag>::_inclusion_step(
    const EnclosureType& current, const TimeStepType& time, const StepSizeType& maximum_step) const {
    const auto& inclusion = *this->system().inclusion();
    const auto parameters = current.constant_parameter_function(inclusion.parameter_space().dimension());
    if (this->_inclusion_integrator) {
        return EvolutionDetail::compute_inclusion_step(inclusion, current.euclidean_set(), parameters, time, maximum_step, *this->_inclusion_integrator);
    }
    return EvolutionDetail::compute_inclusion_step(inclusion, current.euclidean_set(), parameters, time, maximum_step, *this->_taylor_inclusion_integrator);
}

auto ContinuousTimeEvolver<ValidatedTag>::enclosure(const ExactBoxType& box) const -> EnclosureType {
    return EnclosureType(box, this->system().state_space(), EnclosureConfiguration(this->function_factory()));
}

auto ContinuousTimeEvolver<ValidatedTag>::function_factory() const -> const FunctionFactoryType& {
    return this->_function_factory;
}

auto ContinuousTimeEvolver<ValidatedTag>::orbit(const RealVariablesBox& initial_set, const TimeType& time, Semantics semantics) const -> Orbit<EnclosureType> {
    auto enclosure = EnclosureType(initial_set, this->system().state_space(), EnclosureConfiguration(this->function_factory()));
    return orbit(enclosure, time, semantics);
}

auto ContinuousTimeEvolver<ValidatedTag>::orbit(const RealExpressionBoundedConstraintSet& initial_set, const TimeType& time, Semantics semantics) const -> Orbit<EnclosureType> {
    auto enclosure = EnclosureType(initial_set.euclidean_set(this->system().state_space()), this->system().state_space(), EnclosureConfiguration(this->function_factory()));
    return orbit(enclosure, time, semantics);
}

auto ContinuousTimeEvolver<ValidatedTag>::orbit(const EnclosureType& initial_set, const TimeType& time, Semantics semantics) const -> Orbit<EnclosureType> {
    LOGGING_SCOPE_CREATE
    ARIADNE_PRECONDITION(this->system().state_space() == initial_set.state_space())
    ARIADNE_PRECONDITION(initial_set.auxiliary_space().size() == 0u ||
                         this->system().auxiliary_space() == initial_set.auxiliary_space())

    if (this->system().inclusion() != nullptr) {
        if (semantics != Semantics::UPPER && semantics != Semantics::LOWER)
            throw std::invalid_argument("Unknown continuous inclusion semantics");
    }
    if (const auto& settings = configuration().coordinated_accuracy()) {
        const auto* native = dynamic_cast<const IntegratorBase*>(this->_integrator.get());
        if ((semantics != Semantics::UPPER && semantics != Semantics::LOWER) ||
            this->system().inclusion() != nullptr || native == nullptr) {
            throw std::invalid_argument("Coordinated continuous evolution currently requires validated equations");
        }
        if (native->directional_continuation_enabled() ||
            !std::holds_alternative<SymbolicRemainderPolicy>(native->remainder_policy())) {
            throw std::invalid_argument("Coordinated continuous evolution requires a supported symbolic integrator without directional continuation");
        }
        // Validate numerical settings even for a zero-duration orbit, without
        // storing mutable history on the evolver or its configuration.
        (void)CoordinatedIntegrationController(*settings);
        if (configuration().enable_reconditioning()) {
            (void)AdaptiveReconditioningPolicy(AdaptiveReconditioningConfiguration{
                FloatDP(configuration().maximum_spacial_error(), dp), configuration().maximum_reconditioning_parameters(), true});
        }
    }
    EnclosureType initial = initial_set;
    if (initial.has_constant_parameter_binding()) {
        if (initial.constant_parameter_space() != this->system().parameter_space())
            throw std::invalid_argument("Continuous evolution cannot resume different physical parameter names or ordering");
        if (!definitely(subset(initial.constant_parameter_domain(), this->system().constant_parameter_domain())))
            throw std::invalid_argument("Continuous evolution cannot resume physical parameters outside its declared domain");
    }
    if (this->system().parameter_space().dimension() != 0u) {
        // Both semantics transport the same bound physical parameters.
        // Bind the complete declared tuple once; resumed maps and their
        // state/time correlations retain the existing coordinates.
        if (!initial.has_constant_parameter_binding())
            initial.adjoin_constant_parameters(this->system().parameter_space(), this->system().constant_parameter_domain());
    }
    if (this->system().auxiliary_space().size() != 0u) {
        const SizeType count = this->system().parameter_space().dimension();
        const bool timed = this->system().has_explicit_time();
        const auto arguments = count != 0u
                                 ? (timed ? EnclosureFunctionArguments::STATE_TIME_PARAMETERS : EnclosureFunctionArguments::STATE_PARAMETERS)
                                 : (timed ? EnclosureFunctionArguments::STATE_TIME : EnclosureFunctionArguments::STATE);
        initial.set_auxiliary(this->system().auxiliary_space(), this->system().equation()->auxiliary_function(), arguments, count);
    }
    auto result = std::make_shared<SynchronisedOrbit>(initial);
    WorkloadType workload([time](const TimedEnclosureType& timed_enclosure, SharedPointer<ProgressIndicator> indicator) {
        indicator->update_current(timed_enclosure.first.get_d());
        indicator->update_final(time.get_d());
    },
                          std::bind_front(&ContinuousTimeEvolver<ValidatedTag>::_process_timed_enclosure, this), time, semantics, result);
    // LOWER enclosures cannot be independently split: an outer child
    // might not contain the nonempty reachable subset of the parent.
    // This applies equally to ordinary equations and inclusions;
    // UPPER continues to use its existing initial subdivision path.
    if (semantics == Semantics::LOWER)
        workload.append({TimeStepType(0u), initial});
    else
        _append_initial_set(workload, TimeStepType(0u), initial);
    workload.process();

    return std::move(*result);
}

Void ContinuousTimeEvolver<ValidatedTag>::
    _append_initial_set(WorkloadType& workload, const TimeStepType& initial_time, const EnclosureType& current_set) const {
    if (possibly(current_set.euclidean_set().bounding_box().radius() > this->_configuration->maximum_enclosure_radius())) {
        LOGGING_PRINTLN_AT(1, "set is too large, splitting")
        Pair<EnclosureType, EnclosureType> split_sets = current_set.split();
        if (!definitely(split_sets.first.is_empty())) {
            _append_initial_set(workload, initial_time, split_sets.first);
        }
        if (!definitely(split_sets.second.is_empty())) {
            _append_initial_set(workload, initial_time, split_sets.second);
        }
    } else {
        workload.append({initial_time, current_set});
    }
}

Void ContinuousTimeEvolver<ValidatedTag>::
    _process_timed_enclosure(WorkloadType::Access& workload,
                             const TimedEnclosureType& current_timed_set,
                             const TimeType& maximum_time,
                             Semantics semantics,
                             SharedPointer<SynchronisedOrbit> result) const {
    LOGGING_SCOPE_CREATE
    TimeStepType current_time = current_timed_set.first;
    EnclosureType current_set = current_timed_set.second;
    FloatDPUpperBound current_set_radius = current_set.euclidean_set().bounding_box().radius();

    LOGGING_PRINTLN("#r=" << std::setw(5) << std::left << result->reach_size()
                          << " t=" << std::setw(7) << std::fixed << current_time.get_d()
                          << " p=" << std::setw(4) << std::left << current_set.number_of_parameters()
                          << " r=" << std::setw(7) << current_set.radius()
                          << " c=" << current_set.centre())

    if (definitely(current_time >= maximum_time)) {
        result->adjoin_final(current_set);
    } else if (semantics == Semantics::UPPER and this->_configuration->enable_subdivisions() and decide(current_set_radius > this->_configuration->maximum_enclosure_radius())) {
        // Subdivide
        List<EnclosureType> subdivisions = subdivide(current_set);
        for (SizeType i = 0; i != subdivisions.size(); ++i) {
            const EnclosureType& subdivided_set_model = subdivisions[i];
            // A smaller domain can certify a much larger step. Do not
            // inherit a step restriction obtained on its parent chart.
            workload.append({current_time, subdivided_set_model});
        }
    } else if (semantics == Semantics::LOWER and decide(current_set_radius > this->_configuration->maximum_enclosure_radius())) {
        LOGGING_PRINTLN("Terminating lower evolution at time " << current_time << " and set " << current_set << " due to maximum radius being exceeded.")
    } else {
        this->_process_timed_enclosure_step(workload, current_timed_set, maximum_time, semantics, result);
    }
}

Void ContinuousTimeEvolver<ValidatedTag>::
    _process_timed_enclosure_step(WorkloadType::Access& workload,
                                  const TimedEnclosureType& working_timed_set_model,
                                  const TimeType& maximum_time,
                                  Semantics semantics,
                                  SharedPointer<SynchronisedOrbit> result) const {
    LOGGING_SCOPE_CREATE
    typedef EffectiveVectorMultivariateFunction FunctionType;

    EnclosureType current_set = working_timed_set_model.second;
    TimeStepType current_time = working_timed_set_model.first;
    const auto& previous_carried_step = working_timed_set_model.previous_carried_step;
    LOGGING_PRINTLN_AT(1, "working_timed_set_model time = " << current_time)

    LOGGING_PRINTLN("current_time = " << current_time)
    LOGGING_PRINTLN("current_set = " << current_set)

    LOGGING_PRINTLN("box = " << current_set.bounding_box())
    LOGGING_PRINTLN("radius = " << current_set.euclidean_set().bounding_box().radius())

    const IntegratorInterface* integrator = this->_integrator.get();
    const auto* native_integrator = dynamic_cast<const IntegratorBase*>(integrator);
    const bool affine = native_integrator != nullptr && native_integrator->affine_preconditioning().has_value();

    const auto& coordinated = configuration().coordinated_accuracy();
    // Legacy chart-changing reconditioning is never run on the coordinated
    // path: Integration decides from the native symbolic state, not its
    // independently materialized scalar radii. Affine legacy continuation
    // likewise retains its numerical chart.
    if (!coordinated && !affine && this->_configuration->enable_reconditioning()) {
        const SizeType protected_parameters = current_set.number_of_protected_parameters();
        const SizeType parameter_limit =
            (current_set.configuration().reconditioning_num_blocks() + 1u) * current_set.state_dimension() +
            protected_parameters;
        const bool too_many_parameters = this->system().inclusion() != nullptr &&
                                         current_set.number_of_parameters() > parameter_limit;
        if (too_many_parameters || possibly(norm(current_set.state_function().errors()) > this->_configuration->maximum_spacial_error())) {
            current_set.recondition();
            // Reconditioning changes the numerical chart; start a fresh proposal.
            workload.append({current_time, current_set});
            return;
        }
    }

    /////////////// Main Evolution ////////////////////////////////

    // Limit the next step to the remaining evolution horizon. Evolution
    // horizons are Real, while integration steps are exact Dyadic values:
    // use validated bounds rather than an unchecked floating-point cast.
    // UPPER reaches at least the horizon; LOWER stays at or before it.
    const auto maximum_time_bounds = maximum_time.get(DoublePrecision());
    const TimeStepType dyadic_end_time =
        (semantics == Semantics::LOWER)
            ? TimeStepType(maximum_time_bounds.lower_raw())
            : TimeStepType(maximum_time_bounds.upper_raw());
    if (current_time >= dyadic_end_time) {
        result->adjoin_final(current_set);
        return;
    }

    // Set evolution parameters
    const StepSizeType configured_step_size = this->_configuration->maximum_step_size();
    const StepSizeType remaining_time = dyadic_end_time - current_time;
    auto step_history = working_timed_set_model.step_history;
    if (coordinated || !this->_configuration->enable_adaptive_step_proposal())
        step_history.reset();
    else if (!step_history)
        step_history.emplace(configured_step_size);
    const StepSizeType proposed_step = step_history ? step_history->propose(remaining_time) : configured_step_size;
    // The integration machinery constructs FloatDP from its suggested
    // Dyadic step and requires exact binary64 representability. An exact
    // difference of accumulated dyadic times need not satisfy that.
    // Round the positive remainder downward before passing it to the
    // integrator, so neither LOWER nor UPPER can overshoot the chosen bound.
    const StepSizeType maximum_step_size = EvolutionDetail::limit_step_to_remaining_time(
        proposed_step, remaining_time);

    // Get bounding boxes for time and space bounding_box
    auto current_set_bounds = cast_exact_box(current_set.euclidean_set().bounding_box());
    LOGGING_PRINTLN("current_set_bounds = " << current_set_bounds)

    StepSizeType step_size;
    EvolutionDetail::AppliedIntegrationStep applied{{}, current_set, false};
    SharedPointer<const ValidatedIntegrationStep> next_carried_step;
    SharedPointer<const CoordinatedIntegrationController> next_controller;

    if (this->system().inclusion() != nullptr) {
        const auto parameters = current_set.constant_parameter_function(this->system().parameter_space().dimension());
        const auto& model = *this->system().inclusion();
        const auto numerical = [&]() -> EvolutionDetail::AnchoredIntegrationStep {
            if (model.has_explicit_time()) {
                return this->_inclusion_integrator
                         ? EvolutionDetail::compute_clocked_inclusion_step(model, current_set, parameters, maximum_step_size, *this->_inclusion_integrator)
                         : EvolutionDetail::compute_clocked_inclusion_step(model, current_set, parameters, maximum_step_size, *this->_taylor_inclusion_integrator);
            }
            return {this->_inclusion_step(current_set, current_time, maximum_step_size), join(current_set.state_function(), parameters)};
        }();
        step_size = numerical.step.time_step();
        // Both numerical methods provide structured outer certificates.
        // For LOWER these enclose the continuation of the reached subset;
        // fresh velocity/input coordinates are not selected input samples.
        applied = EvolutionDetail::apply_integration_step(current_set, numerical.step, numerical.arguments, semantics);
    } else {
        const auto& equation_field = this->system().equation()->function();
        const SizeType parameter_count = _system->parameter_space().dimension();
        const FunctionType dynamic = coordinated ? equation_field : EvolutionDetail::prepare_equation_field(
            equation_field, this->system().dimension(), this->system().has_explicit_time(), parameter_count);
        if (coordinated) {
            // Each work item has an immutable accepted snapshot; copy before
            // the attempt so a failed step/bridge or a different continuation
            // cannot change the prior history. Subdivision creates a fresh
            // work item with neither a carried step nor a controller.
            const auto& accepted = working_timed_set_model.controller;
            auto controller = accepted
                                  ? std::make_shared<CoordinatedIntegrationController>(*accepted)
                                  : std::make_shared<CoordinatedIntegrationController>(*coordinated);
            // Supply only the external horizon/configuration cap. A Ready
            // reconditioning decision resets numerical history inside
            // Integration; pre-clipping with the old proposal would defeat
            // that reset. Integration dispatches and certifies the duration.
            const auto& field = dynamic;
            const auto request = [&]() {
                // A genuinely conditioned field needs the actual physical
                // clock and fixed-parameter maps, not an independent box
                // or an artificial time state. Otherwise use the ordinary
                // request. The controller and bridge below are identical.
                if (_system->has_explicit_time() || parameter_count != 0u) {
                    const auto parameters = current_set.constant_parameter_function(parameter_count);
                    return previous_carried_step
                               ? ValidatedIntegrationRequest::with_conditioning(field, *previous_carried_step,
                                     current_set.time_function(), parameters, suggest(maximum_step_size))
                               : ValidatedIntegrationRequest::with_conditioning(field, current_set.state_function(),
                                     current_set.time_function(), parameters, suggest(maximum_step_size));
                }
                return previous_carried_step
                           ? ValidatedIntegrationRequest(field, *previous_carried_step, suggest(maximum_step_size))
                           : ValidatedIntegrationRequest(field, current_set.state_function(), suggest(maximum_step_size), current_time);
            }();
            auto common_step = [&]() {
                if (!configuration().enable_reconditioning()) {
                    return controller->step(*native_integrator, request);
                }
                const AdaptiveReconditioningPolicy policy(AdaptiveReconditioningConfiguration{
                    FloatDP(configuration().maximum_spacial_error(), dp),
                    configuration().maximum_reconditioning_parameters(), true});
                auto accepted_step = controller->step_reconditioned(
                    *native_integrator, request, policy, current_set.reconditioning_protected_axes());
                if (!accepted_step.step) {
                    throw std::runtime_error("Coordinated reconditioning could not certify a continuation");
                }
                if (accepted_step.decision.status == ReconditioningDecisionStatus::Ready) {
                    const auto& plan = accepted_step.decision.plan.value();
                    // Apply the SAME certified chart change, whether it
                    // exposes errors, discards coordinates, or does both.
                    // In a conditioned request the returned START maps
                    // carry the actual clock/parameter error slots.
                    current_set.apply_reconditioning_plan(plan, accepted_step.initial_clock, accepted_step.parameters);
                }
                return std::move(*accepted_step.step);
            }();
            if (common_step.symbolic_continuation() == nullptr) {
                throw std::logic_error("Coordinated equation step lost its native symbolic continuation");
            }
            step_size = common_step.time_step();
            // The maps already contain the carried state: composing them
            // with the enclosure state again would change their meaning.
            applied = EvolutionDetail::apply_integration_step(current_set, common_step,
                                                              EvolutionDetail::IntegrationStepCoordinates::PARAMETERS, semantics);
            next_carried_step = std::make_shared<ValidatedIntegrationStep>(std::move(common_step));
            next_controller = std::move(controller);
        } else if (_system->has_explicit_time()) {
            const auto parameters = current_set.constant_parameter_function(parameter_count);
            const auto numerical = EvolutionDetail::compute_clocked_equation_step(dynamic, current_set, parameters, maximum_step_size, *integrator);
            step_size = numerical.step.time_step();
            applied = EvolutionDetail::apply_integration_step(current_set, numerical.step, numerical.arguments, semantics);
        } else if (parameter_count != 0u) {
            // Bound the equation over absolute time and its fixed-parameter domain.
            // In particular, the bound is a certified enclosure, not an
            // unverified estimate constructed from the initial-state box.
            const auto parameters = current_set.constant_parameter_function(parameter_count);
            const auto parameter_domain = cast_exact_box(UpperBoxType(parameters.range()));
            const auto common_step = [&]() {
                if (affine) {
                    // The configured solver owns bounding in the widened
                    // affine chart and may shorten its adaptive step.
                    return integrator->step(ValidatedIntegrationRequest(
                        dynamic, current_set_bounds, current_time, suggest(maximum_step_size), parameter_domain));
                }
                EulerBounder bounder;
                StepSizeType bounded_step;
                UpperBoxType bounding_box;
                make_lpair(bounded_step, bounding_box) = bounder.compute(
                    dynamic, current_set_bounds, current_time, parameter_domain,
                    suggest(maximum_step_size));
                return integrator->step(ValidatedIntegrationRequest(
                    dynamic, current_set_bounds, current_time, bounded_step,
                    parameter_domain, bounding_box));
            }();
            step_size = common_step.time_step();
            applied = EvolutionDetail::apply_integration_step(
                current_set, common_step, join(current_set.state_function(), parameters), semantics);
        } else if (affine) {
            // The common step owns its affine continuation and returns maps
            // already expressed on the enclosure's parameter domain.
            const auto request = previous_carried_step
                                     ? ValidatedIntegrationRequest(dynamic, *previous_carried_step, suggest(maximum_step_size))
                                     : ValidatedIntegrationRequest(dynamic, current_set.state_function(), suggest(maximum_step_size), current_time);
            auto common_step = integrator->step(request);
            step_size = common_step.time_step();
            applied = EvolutionDetail::apply_integration_step(current_set, common_step,
                                                              EvolutionDetail::IntegrationStepCoordinates::PARAMETERS, semantics);
            next_carried_step = std::make_shared<ValidatedIntegrationStep>(std::move(common_step));
        } else {
            const auto common_step = integrator->step(ValidatedIntegrationRequest(
                dynamic, current_set_bounds, suggest(maximum_step_size), current_time));
            step_size = common_step.time_step();
            applied = EvolutionDetail::apply_integration_step(current_set, common_step,
                                                              EvolutionDetail::IntegrationStepCoordinates::STATE, semantics);
        }
    }

    TimeStepType next_time = current_time + TimeStepType(step_size);

    for (const auto& reach: applied.reach) {
        result->adjoin_reach(EnclosureType(reach, current_set.state_space(), current_set.auxiliary_space()));
    }
    EnclosureType next_set(applied.evolved, current_set.state_space(), current_set.auxiliary_space());
    result->adjoin_intermediate(next_set);
    if (!coordinated)
        EvolutionDetail::observe_adaptive_step(step_history, configured_step_size, maximum_step_size, step_size);
    workload.append({next_time, next_set, std::move(next_carried_step), std::move(step_history), std::move(next_controller)});
}

ContinuousTimeEvolverConfiguration<ValidatedTag>::ContinuousTimeEvolverConfiguration() {
    set_maximum_step_size(1);
    set_maximum_enclosure_radius(100.0);
    set_maximum_spacial_error(1e-2);
    set_enable_reconditioning(true);
    set_enable_subdivisions(false);
}

OutputStream&
    ContinuousTimeEvolverConfiguration<ValidatedTag>::_write(OutputStream& os) const {
    os << "ContinuousTimeEvolverConfiguration<ValidatedTag>("
       << "\n maximum_step_size=" << maximum_step_size()
       << ",\n enable_adaptive_step_proposal=" << enable_adaptive_step_proposal()
       << ",\n coordinated_accuracy=" << coordinated_accuracy().has_value()
       << ",\n maximum_enclosure_radius=" << maximum_enclosure_radius()
       << ",\n maximum_spacial_error=" << maximum_spacial_error()
       << ",\n enable_reconditioning=" << enable_reconditioning()
       << ",\n enable_subdivisions=" << enable_subdivisions()
       << "\n)";
    return os;
}

} // namespace Ariadne

