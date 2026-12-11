/***************************************************************************
 *            continuous_integration.cpp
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

/** @file src/continuous_integration.cpp
 *  @brief Shared validated integration step preparation and application.
 */

#include "continuous_integration.hpp"

#include <optional>
#include <stdexcept>

#include "evolution_time.hpp"
#include "function/function.hpp"
#include "integration/coordinated_integration_controller.hpp"
#include "integration/integrator.hpp"
#include "integration/multifunction_integrator.hpp"
#include "integration/selected_inclusion_integrator.hpp"
#include "integration/symbolic_flow_step.hpp"
#include "integration/validated_integration_request.hpp"
#include "system/odai.hpp"

namespace Ariadne::EvolutionDetail {
EffectiveVectorMultivariateFunction prepare_equation_field(const EffectiveVectorMultivariateFunction& field,
                                                           SizeType state_dimension, bool timed, SizeType parameter_count) {
    ARIADNE_PRECONDITION(field.argument_size() == state_dimension + (timed ? 1u : 0u) + parameter_count);
    if (timed || parameter_count == 0u)
        return field;
    const auto coordinates = EffectiveScalarMultivariateFunction::coordinates(state_dimension + 1u + parameter_count);
    List<EffectiveScalarMultivariateFunction> arguments;
    for (SizeType i = 0u; i != state_dimension; ++i)
        arguments.append(coordinates[i]);
    for (SizeType i = 0u; i != parameter_count; ++i)
        arguments.append(coordinates[state_dimension + 1u + i]);
    return compose(field, EffectiveVectorMultivariateFunction(arguments));
}

namespace {

// Use the original field with a time argument that is ignored. This is
// an argument adapter, not a synthetic dynamical-system state.
EffectiveVectorMultivariateFunction with_ignored_clock(
    const EffectiveVectorMultivariateFunction& field, SizeType n) {
    const auto coordinates = EffectiveScalarMultivariateFunction::coordinates(field.argument_size() + 1u);
    List<EffectiveScalarMultivariateFunction> arguments;
    for (SizeType i = 0u; i != field.argument_size(); ++i)
        arguments.append(coordinates[i < n ? i : i + 1u]);
    return compose(field, EffectiveVectorMultivariateFunction(arguments));
}

void pad_inclusion_bound(UpperBoxType& bound) {
    for (SizeType i = 0u; i != bound.dimension(); ++i) {
        const FloatDPUpperBound padding = cast_positive(mag(bound[i]) + FloatDPUpperBound(1u, dp)) *
                                          cast_positive(FloatDPUpperBound(0x1p-40_x, dp));
        bound[i] = widen(bound[i], padding);
    }
}

ValidatedIntegrationStep at_autonomous_time(const ValidatedIntegrationStep& step, const StepSizeType& time) {
    // Autonomous fields are time-translation invariant. Keep the numerical
    // patch arguments unchanged and record their offset from physical time.
    return ValidatedIntegrationStep(step.time_step(), step.reach(), step.evolve(), {}, step.reach_models(),
                                    step.has_evolve_model() ? std::optional(step.evolve_model()) : std::nullopt,
                                    time, step.reach_time_index(), false, step.constant_parameter_domain(),
                                    step.reach_time_offset() + time - step.initial_time());
}

Pair<StepSizeType, UpperBoxType> interval_field_bound(
    const ValidatedIntervalTaylorBoxMultifunctionDP& field, const ExactBoxType& initial, StepSizeType h,
    bool structured) {
    const auto domain = field.domain();
    if (!definitely(subset(initial, domain))) {
        throw std::invalid_argument("Inclusion state lies outside the interval model's domain");
    }
    const UpperBoxType bound(domain);
    const auto values = [&]() -> UpperBoxType {
        if (structured) {
            // Polynomial expansion can lose coefficient correlations. Bound
            // the actual numerical input field used by the selected solver,
            // which can be wider than the original pointwise box extension.
            const auto data = field.inclusion_integrator_field();
            return UpperBoxType(apply(data.field, product(bound, UpperBoxType(data.inputs))));
        }
        return field.evaluate(bound);
    }();
    for (SizeType attempt = 0u; attempt != 64u; ++attempt) {
        UpperBoxType tube(initial.dimension());
        for (SizeType i = 0u; i != initial.dimension(); ++i) {
            tube[i] = UpperIntervalType(initial[i]) + UpperIntervalType(0u, h) * values[i];
        }
        if (definitely(inside(tube, domain))) {
            return {h, bound};
        }
        h = EvolutionDetail::limit_step_to_remaining_time(h, h / 2u);
    }
    throw BoundingNotFoundException("Cannot certify an inclusion step inside the interval model's domain");
}
ValidatedIntegrationStep inclusion_step_impl(
    const OrdinaryDifferentialAlgebraicInclusion& inclusion, const Enclosure& current,
    const ValidatedVectorMultivariateFunctionPatch& parameters,
    const StepSizeType& time, const StepSizeType& maximum_step,
    const SelectedParametricMultifunctionIntegrator* selected,
    const TaylorMultifunctionIntegrator* taylor) {
    const auto initial = hull(cast_exact_box(current.bounding_box()),
                              cast_exact_box(UpperBoxType(current.state_function().range())));
    if (parameters.domain() != current.parameter_domain() ||
        parameters.result_size() != inclusion.parameter_space().dimension()) {
        throw std::invalid_argument("Inclusion parameters must retain their original enclosure coordinates");
    }
    const auto run = [&](const ValidatedIntegrationRequest& request) {
        if (selected) {
            return selected->step(request);
        }
        return taylor->step(request);
    };
    if (!inclusion.has_input_function()) {
        const ValidatedIntervalTaylorBoxMultifunctionDP field(inclusion.interval_taylor_multifunction());
        const auto bounded = interval_field_bound(field, initial, maximum_step, selected != nullptr);
        return at_autonomous_time(run(ValidatedIntegrationRequest(field, initial, bounded.first, bounded.second)), time);
    }
    const SizeType np = inclusion.parameter_space().dimension();
    const auto parameter_domain = cast_exact_box(UpperBoxType(parameters.range()));
    const auto uncertain_arguments = product(parameter_domain, inclusion.inputs());
    EulerBounder bounder;
    auto bounded = inclusion.has_explicit_time()
                     ? bounder.compute(inclusion.function(), initial, time, uncertain_arguments, suggest(maximum_step))
                     : bounder.compute(inclusion.function(), initial, uncertain_arguments, suggest(maximum_step));
    // Refinement can make Euler's bound coincide with the tube. The chosen
    // inclusion solver still verifies strict containment on this padded box.
    pad_inclusion_bound(bounded.second);
    // The timed box capability also accepts a zero-dimensional input domain.
    if (inclusion.has_explicit_time() || np != 0u || inclusion.number_of_inputs() == 0u) {
        const auto function = inclusion.has_explicit_time()
                                ? inclusion.function()
                                : with_ignored_clock(inclusion.function(), inclusion.dimension());
        const ValidatedTimedInputFieldBoxAdapterDP field(
            function, cast_exact_box(bounded.second), IntervalDomainType(time, time + bounded.first),
            parameter_domain, inclusion.inputs());
        return run(ValidatedIntegrationRequest(field, initial, time, bounded.first, parameter_domain, bounded.second));
    }
    const ValidatedInputFieldBoxAdapterDP field(inclusion.function(), inclusion.inputs(), cast_exact_box(bounded.second));
    return at_autonomous_time(run(ValidatedIntegrationRequest(field, initial, bounded.first, bounded.second)), time);
}

struct ModelContext {
    Enclosure enclosure;
    std::optional<ValidatedVectorMultivariateFunctionPatch> arguments;
};

ModelContext model_context(const Enclosure& initial, const ExactBoxType& model_domain,
                           IntegrationStepCoordinates coordinates,
                           const ValidatedVectorMultivariateFunctionPatch* argument_map) {
    const bool mapped = argument_map != nullptr || coordinates == IntegrationStepCoordinates::STATE;
    const SizeType base = argument_map != nullptr ? argument_map->result_size()
                                                  : (mapped ? initial.state_dimension() : initial.number_of_parameters());
    if (model_domain.dimension() < base) {
        throw std::invalid_argument("Integration model omits existing enclosure coordinates");
    }
    const ExactBoxType original(project(model_domain, range(0u, base)));
    const ExactBoxType added(project(model_domain, range(base, model_domain.dimension())));
    ModelContext result{initial, std::nullopt};
    if (mapped) {
        const auto map = argument_map != nullptr ? *argument_map : initial.state_function();
        if (!subset(cast_exact_box(UpperBoxType(map.range())), original)) {
            throw std::invalid_argument("Integration argument map exceeds the certified numerical domain");
        }
        result.arguments = embed(map, added);
    } else if (original != initial.parameter_domain()) {
        throw std::invalid_argument("Parameterized integration maps must retain the enclosure domain prefix");
    }
    result.enclosure.adjoin_parameters(added, EnclosureVariableKind::INPUT);
    if (mapped && added.dimension() != 0u) {
        const auto extra = initial.configuration().function_factory().create_projection(
            result.enclosure.parameter_domain(),
            range(initial.number_of_parameters(), result.enclosure.number_of_parameters()));
        result.arguments = join(*result.arguments, extra);
    }
    return result;
}

ValidatedVectorMultivariateFunctionPatch local_reach(
    const Enclosure& initial, const ValidatedVectorMultivariateFunctionPatch& tube,
    SizeType time_index, const StepSizeType& origin) {
    const auto domain = tube.domain();
    const ExactBoxType spatial = product(
        ExactBoxType(project(domain, range(0u, time_index))),
        ExactBoxType(project(domain, range(time_index + 1u, domain.dimension()))));
    const IntervalDomainType time(StepSizeType(domain[time_index].lower_bound()) - origin,
                                  StepSizeType(domain[time_index].upper_bound()) - origin);
    if (time_index + 1u == domain.dimension() && origin == StepSizeType(0u)) {
        return tube;
    }
    const auto local_domain = product(spatial, time);
    const auto& factory = initial.configuration().function_factory();
    const auto clock = factory.create_coordinate(local_domain, spatial.dimension());
    auto arguments = factory.create_zeros(tube.argument_size(), local_domain);
    for (SizeType i = 0u; i != tube.argument_size(); ++i) {
        arguments[i] = i == time_index
                         ? clock + origin
                         : factory.create_coordinate(local_domain, i < time_index ? i : i - 1u);
    }
    return compose(tube, arguments);
}

Enclosure apply_reach_model(const Enclosure& initial,
                            const ValidatedVectorMultivariateFunctionPatch& tube,
                            const ValidatedIntegrationStep& step, IntegrationStepCoordinates coordinates,
                            const ValidatedVectorMultivariateFunctionPatch* argument_map) {
    const SizeType index = step.reach_time_index().value_or(tube.argument_size());
    if (index >= tube.argument_size() || tube.result_size() != initial.state_dimension()) {
        throw std::invalid_argument("Reach model has incompatible state or time coordinates");
    }
    const auto flow = local_reach(initial, tube, index, step.initial_time() - step.reach_time_offset());
    const auto domain = flow.domain();
    const SizeType time_index = domain.dimension() - 1u;
    auto context = model_context(initial, ExactBoxType(project(domain, range(0u, time_index))),
                                 coordinates, argument_map);
    auto mapped_flow = flow;
    if (context.arguments) {
        const auto time_domain = domain[time_index];
        const auto parameters = product(context.enclosure.parameter_domain(), time_domain);
        const auto time = initial.configuration().function_factory().create_coordinate(
            parameters, context.enclosure.number_of_parameters());
        mapped_flow = compose(cast_unrestricted(flow), join(embed(*context.arguments, time_domain), time));
    }
    context.enclosure.apply_parameterised_full_reach_step(mapped_flow);
    return std::move(context.enclosure);
}

Enclosure apply_endpoint_model(const Enclosure& initial, const ValidatedIntegrationStep& step,
                               IntegrationStepCoordinates coordinates,
                               const ValidatedVectorMultivariateFunctionPatch* argument_map) {
    const auto& endpoint = step.evolve_model();
    auto context = model_context(initial, endpoint.domain(), coordinates, argument_map);
    const auto mapped = context.arguments ? compose(cast_unrestricted(endpoint), *context.arguments) : endpoint;
    context.enclosure.apply_parameterised_fixed_evolve_step(mapped, step.time_step());
    return std::move(context.enclosure);
}

Enclosure apply_box(const Enclosure& initial, const UpperBoxType& box,
                    const StepSizeType& duration, bool reach) {
    // A Cartesian outer box retains no state/input correlation. Keep the
    // original feasible parameters and add independent ERROR coordinates;
    // these axes are an outer enclosure rather than a correlated trajectory
    // model, but may retain a caller-certified nonempty reached subset.
    if (!definitely(box.is_bounded())) {
        throw std::invalid_argument("A compact enclosure cannot represent an unbounded box certificate");
    }
    Enclosure result = initial;
    const SizeType first = initial.number_of_parameters();
    result.adjoin_parameters(cast_exact_box(box), EnclosureVariableKind::ERROR);
    const auto state = initial.configuration().function_factory().create_projection(
        result.parameter_domain(), range(first, result.number_of_parameters()));
    if (reach) {
        result.apply_parameterised_full_reach_step(
            embed(state, IntervalDomainType(StepSizeType(0u), duration)));
    } else {
        result.apply_parameterised_fixed_evolve_step(state, duration);
    }
    return result;
}

AppliedIntegrationStep apply_step(const Enclosure& initial, const ValidatedIntegrationStep& step,
                                  IntegrationStepCoordinates coordinates,
                                  const ValidatedVectorMultivariateFunctionPatch* argument_map,
                                  Semantics semantics, IntegrationStepRepresentation representation) {
    if (step.reach().dimension() != initial.state_dimension()) {
        throw std::invalid_argument("Integration step has an incompatible state dimension");
    }
    // Nullable guards must be separate from validated logical expressions,
    // whose overloaded operators may evaluate both operands.
    if (argument_map != nullptr) {
        if (argument_map->domain() != initial.parameter_domain() ||
            argument_map->result_size() != initial.state_dimension() + step.constant_parameter_domain().dimension()) {
            throw std::invalid_argument("Integration argument map must retain the enclosure domain and fixed parameters");
        }
    } else if (coordinates == IntegrationStepCoordinates::STATE && step.constant_parameter_domain().dimension() != 0u) {
        throw std::invalid_argument("A state-coordinate step cannot silently introduce trajectory-constant parameters");
    }
    const bool boxes = !step.has_reach_models() || !step.has_evolve_model();
    if (boxes) {
        const bool allowed =
            (semantics == Semantics::UPPER &&
             representation == IntegrationStepRepresentation::ALLOW_BOX_UPPER_ENCLOSURES) ||
            (semantics == Semantics::LOWER &&
             representation == IntegrationStepRepresentation::ALLOW_BOX_LOWER_ENCLOSURES);
        if (!allowed)
            throw std::invalid_argument(
                "Box certificates require explicit permission matching the evolution semantics");
        if (step.constant_parameter_domain().dimension() != 0u) {
            if (argument_map == nullptr) {
                throw std::invalid_argument("Box certificates with fixed parameters require an explicit argument map");
            }
            const ExactBoxType parameters(project(cast_exact_box(UpperBoxType(argument_map->range())),
                                                  range(initial.state_dimension(), argument_map->result_size())));
            if (!subset(parameters, step.constant_parameter_domain())) {
                throw std::invalid_argument("Box certificate parameters do not cover the enclosure arguments");
            }
        }
    }
    AppliedIntegrationStep result{{}, initial, boxes};
    for (SizeType i = 0u; i != step.reach_models().size(); ++i) {
        auto reach = apply_reach_model(initial, step.reach_models()[i], step, coordinates, argument_map);
        retain_directional_bounds(reach, step, i);
        result.reach.append(std::move(reach));
    }
    if (!step.has_reach_models()) {
        result.reach.append(apply_box(initial, step.reach(), step.time_step(), true));
    }
    result.evolved = step.has_evolve_model()
                       ? apply_endpoint_model(initial, step, coordinates, argument_map)
                       : apply_box(initial, step.evolve(), step.time_step(), false);
    if (step.has_evolve_model())
        retain_directional_bounds(result.evolved, step, std::nullopt);
    return result;
}

void attach_observable_range(Enclosure& enclosure, const DirectionalContinuation& observable,
                             const UpperIntervalType& bounds) {
    if (observable.direction.row_size() != 1u ||
        observable.direction.column_size() != enclosure.state_dimension())
        throw std::invalid_argument("Invalid directional observable dimension");
    Vector<FloatDPBounds> direction(enclosure.state_dimension(), FloatDPBounds(0u, dp));
    for (SizeType i = 0u; i != direction.size(); ++i)
        direction[i] = observable.direction[0u][i];
    enclosure.add_certified_state_direction(direction, bounds);
}
} // namespace

Void retain_directional_bounds(Enclosure& enclosure, const ValidatedIntegrationStep& step,
                               std::optional<SizeType> slab) {
    for (const auto& observable: step.directional_continuations()) {
        if (observable.reach_models.size() != step.reach_models().size() ||
            (slab && *slab >= observable.reach_models.size()))
            throw std::invalid_argument("Directional observable and physical slab partitions disagree");
        const auto& model = slab ? observable.reach_models[*slab] : observable.evolve_model;
        const auto& physical = slab ? step.reach_models()[*slab] : step.evolve_model();
        if (model.domain() != physical.domain())
            throw std::invalid_argument("Directional observable and physical certificate charts disagree");
        attach_observable_range(enclosure, observable, model.range());
    }
}

Void retain_directional_reach_hull(Enclosure& enclosure, const ValidatedIntegrationStep& step) {
    for (const auto& observable: step.directional_continuations()) {
        if (observable.reach_models.empty() ||
            observable.reach_models.size() != step.reach_models().size())
            throw std::invalid_argument("Directional observable and physical slab partitions disagree");
        UpperIntervalType bounds = observable.reach_models.front().range();
        for (SizeType i = 0u; i != observable.reach_models.size(); ++i) {
            if (observable.reach_models[i].domain() != step.reach_models()[i].domain())
                throw std::invalid_argument("Directional observable and physical certificate charts disagree");
            bounds = hull(bounds, observable.reach_models[i].range());
        }
        attach_observable_range(enclosure, observable, bounds);
    }
}

ValidatedIntegrationStep compute_inclusion_step(
    const OrdinaryDifferentialAlgebraicInclusion& inclusion, const Enclosure& current,
    const ValidatedVectorMultivariateFunctionPatch& parameters,
    const StepSizeType& time, const StepSizeType& maximum_step,
    const SelectedParametricMultifunctionIntegrator& solver) {
    return inclusion_step_impl(inclusion, current, parameters, time, maximum_step, &solver, nullptr);
}

ValidatedIntegrationStep compute_inclusion_step(
    const OrdinaryDifferentialAlgebraicInclusion& inclusion, const Enclosure& current,
    const ValidatedVectorMultivariateFunctionPatch& parameters,
    const StepSizeType& time, const StepSizeType& maximum_step,
    const TaylorMultifunctionIntegrator& solver) {
    return inclusion_step_impl(inclusion, current, parameters, time, maximum_step, nullptr, &solver);
}

namespace {
// The numerical parameter is a step-local conditioning coordinate: the source
// absolute clock. No synthetic ODAE/ODAI declaration or dot(time)=1 is created.
EffectiveVectorMultivariateFunction clocked_field(const EffectiveVectorMultivariateFunction& field, SizeType n) {
    const auto coordinates = EffectiveScalarMultivariateFunction::coordinates(field.argument_size() + 1u);
    List<EffectiveScalarMultivariateFunction> arguments;
    for (SizeType i = 0u; i != n; ++i)
        arguments.append(coordinates[i]);
    arguments.append(coordinates[n] + coordinates[n + 1u]);
    for (SizeType i = n + 1u; i != field.argument_size(); ++i)
        arguments.append(coordinates[i + 1u]);
    return compose(field, EffectiveVectorMultivariateFunction(arguments));
}

// An interval Taylor multifunction already owns its validated evaluation
// and its optional structured provider. Preserve both when the common
// conditioned request requires a timed field.
class TimedAutonomousInclusion final : public ValidatedTimedBoxMultifunctionInterface,
                                       public TimedInclusionIntegratorFieldProvider {
    const ValidatedIntervalTaylorBoxMultifunctionDP& _field;
    IntervalDomainType _time;

  public:
    TimedAutonomousInclusion(const ValidatedIntervalTaylorBoxMultifunctionDP& field,
                             const IntervalDomainType& time)
        : _field(field), _time(time) {}
    SizeType argument_size() const override { return _field.argument_size(); }
    SizeType result_size() const override { return _field.result_size(); }
    BoxDomainType domain() const override { return _field.domain(); }
    IntervalDomainType time_domain() const override { return _time; }
    BoxDomainType parameter_domain() const override { return BoxDomainType(0u); }
    UpperBoxType evaluate(const UpperBoxType& states, const UpperIntervalType& time,
                          const UpperBoxType& parameters) const override {
        if (parameters.dimension() != 0u || !definitely(subset(time, _time)))
            throw std::invalid_argument("Autonomous inclusion adapter evaluated outside the clock domain");
        return _field.evaluate(states);
    }
    InclusionIntegratorFieldData timed_inclusion_integrator_field() const override {
        const auto data = _field.inclusion_integrator_field();
        return {with_ignored_clock(data.field, argument_size()), data.inputs};
    }
};

ExactBoxType symbolic_domain(const ValidatedVectorMultivariateFunctionPatch& map,
                             SymbolicRemainderPolicy policy) {
    const auto* native = dynamic_cast<const ValidatedVectorMultivariateTaylorFunctionModelDP*>(map.raw_pointer());
    if (native == nullptr)
        throw std::invalid_argument("Coordinated integration requires native DP Taylor maps");
    return symbolic_flow_domain(make_taylor_function_with_remainder(*native, policy));
}

AnchoredIntegrationStep clocked_step(
    const EffectiveVectorMultivariateFunction& field, const ExactBoxType& inputs,
    const Enclosure& current, const ValidatedVectorMultivariateFunctionPatch& model_parameters,
    const StepSizeType& maximum_step, const IntegratorInterface* equation, const SelectedParametricMultifunctionIntegrator* selected,
    const TaylorMultifunctionIntegrator* taylor) {
    const auto n = current.state_dimension();
    if (field.result_size() != n || field.argument_size() != n + 1u + model_parameters.result_size() + inputs.dimension() ||
        model_parameters.domain() != current.parameter_domain())
        throw std::invalid_argument("Clocked integration requires [state, global time, inputs]");
    const auto initial = hull(cast_exact_box(current.bounding_box()), cast_exact_box(UpperBoxType(current.state_function().range())));
    const auto origin = product(ExactBoxType({cast_exact_interval(current.time_function().range())}),
                                cast_exact_box(UpperBoxType(model_parameters.range())));
    if (origin.is_empty() || !origin.is_bounded())
        throw std::invalid_argument("Clocked integration requires a finite global time chart");
    const auto dynamic = clocked_field(field, n);
    // The affine solver must bound its widened local initial chart itself.
    // The ordinary Euler bound is not a certificate for that chart or for
    // the reconstructed physical Taylor maps. Retain the same conditioning
    // coordinates and maximum duration, but let Integration accept the step.
    const auto* native = dynamic_cast<const IntegratorBase*>(equation);
    if (native != nullptr && native->affine_preconditioning().has_value()) {
        auto step = equation->step(ValidatedIntegrationRequest(
            dynamic, initial, StepSizeType(0u), suggest(maximum_step), origin));
        return {std::move(step), join(join(current.state_function(), current.time_function()), model_parameters)};
    }
    EulerBounder bounder;
    auto bounded = bounder.compute(dynamic, initial, StepSizeType(0u), product(origin, inputs), suggest(maximum_step));
    if (equation == nullptr)
        pad_inclusion_bound(bounded.second);
    const auto run = [&]() -> ValidatedIntegrationStep {
        if (equation)
            return equation->step(ValidatedIntegrationRequest(
                dynamic, initial, StepSizeType(0u), bounded.first, origin, bounded.second));
        const ValidatedTimedInputFieldBoxAdapterDP adapter(dynamic, cast_exact_box(bounded.second),
                                                           IntervalDomainType(StepSizeType(0u), bounded.first), origin, inputs);
        const ValidatedIntegrationRequest request(adapter, initial, StepSizeType(0u), bounded.first, origin, bounded.second);
        if (selected)
            return selected->step(request);
        return taylor->step(request);
    };
    return {run(), join(join(current.state_function(), current.time_function()), model_parameters)};
}
} // namespace

ValidatedIntegrationStep solve_coordinated_step(
    Enclosure& current, const IntegratorBase& solver, const ValidatedIntegrationRequest& request,
    CoordinatedIntegrationController& controller, const AdaptiveReconditioningPolicy* policy) {
    if (policy == nullptr)
        return controller.step(solver, request);
    auto accepted = controller.step_reconditioned(solver, request, *policy,
                                                  current.reconditioning_protected_axes());
    if (!accepted.step)
        throw std::runtime_error("Coordinated reconditioning could not certify a continuation");
    if (accepted.decision.status == ReconditioningDecisionStatus::Ready) {
        if (!accepted.initial_state)
            throw std::logic_error("Ready reconditioning lacks its prepared physical source map");
        current.apply_reconditioning_plan(accepted.decision.plan.value(), *accepted.initial_state,
                                          accepted.initial_clock, accepted.parameters);
    }
    return std::move(*accepted.step);
}

namespace {
ValidatedIntegrationRequest carried_equation_request(
    const EffectiveVectorMultivariateFunction& field, bool timed, SizeType parameter_count,
    const Enclosure& current, const ValidatedIntegrationStep* previous, const Dyadic& time,
    const Dyadic& maximum_step) {
    if (timed || parameter_count != 0u) {
        const auto parameters = current.constant_parameter_function(parameter_count);
        return previous
                 ? ValidatedIntegrationRequest::with_conditioning(field, *previous,
                                                                  current.time_function(), parameters, suggest(maximum_step))
                 : ValidatedIntegrationRequest::with_conditioning(field, current.state_function(),
                                                                  current.time_function(), parameters, suggest(maximum_step));
    }
    return previous
             ? ValidatedIntegrationRequest(field, *previous, suggest(maximum_step))
             : ValidatedIntegrationRequest(field, current.state_function(), suggest(maximum_step), time);
}
} // namespace

ValidatedIntegrationStep compute_carried_equation_step(
    const EffectiveVectorMultivariateFunction& field, bool timed, SizeType parameter_count,
    const Enclosure& current, const ValidatedIntegrationStep* previous, const Dyadic& time,
    const Dyadic& maximum_step, const IntegratorBase& solver) {
    auto step = solver.step(carried_equation_request(field, timed, parameter_count, current, previous, time, maximum_step));
    if (std::holds_alternative<SymbolicRemainderPolicy>(solver.remainder_policy()) &&
        step.symbolic_continuation() == nullptr)
        throw std::logic_error("Carried equation integration lost its native symbolic continuation");
    return step;
}

ValidatedIntegrationStep compute_coordinated_equation_step(
    const EffectiveVectorMultivariateFunction& field, bool timed, SizeType parameter_count,
    Enclosure& current, const ValidatedIntegrationStep* previous, const Dyadic& time,
    const Dyadic& maximum_step, const IntegratorBase& solver,
    CoordinatedIntegrationController& controller, const AdaptiveReconditioningPolicy* policy) {
    const auto request = carried_equation_request(field, timed, parameter_count, current, previous, time, maximum_step);
    return solve_coordinated_step(current, solver, request, controller, policy);
}

namespace {
ValidatedIntegrationStep carried_inclusion_step(
    const OrdinaryDifferentialAlgebraicInclusion& model, Enclosure& current,
    const ValidatedIntegrationStep* previous, const Dyadic& maximum_step,
    const IntegratorBase& solver, CoordinatedIntegrationController* controller,
    const AdaptiveReconditioningPolicy* policy) {
    const auto remainder = solver.remainder_policy();
    const auto* symbolic = std::get_if<SymbolicRemainderPolicy>(&remainder);
    const auto parameters = current.constant_parameter_function(model.parameter_space().dimension());
    const auto clock = current.time_function();
    const auto conditioning = join(clock, parameters);
    const auto origin = symbolic != nullptr
                          ? symbolic_domain(conditioning, SymbolicRemainderPolicy(0u))
                          : cast_exact_box(UpperBoxType(conditioning.range()));
    const auto initial = [&]() {
        if (symbolic != nullptr) {
            if (previous != nullptr && previous->symbolic_continuation() != nullptr)
                return symbolic_flow_domain(previous->symbolic_continuation()->evolve_model());
            return symbolic_domain(current.state_function(), *symbolic);
        }
        return cast_exact_box(UpperBoxType(current.state_function().range()));
    }();
    const auto parameter_domain = ExactBoxType(project(origin, range(1u, origin.dimension())));
    const auto time_domain = [&](const StepSizeType& h) {
        return cast_exact_interval(UpperIntervalType(origin[0u]) + UpperIntervalType(0u, h));
    };
    // A prescribed inclusion request borrows its numerical field. Dispatch
    // inside this scope, retaining the native previous step and current maps.
    const auto solve = [&](const ValidatedTimedBoxMultifunctionInterface& field,
                           const Pair<StepSizeType, UpperBoxType>& bounded) {
        const auto request = previous
                               ? ValidatedIntegrationRequest::with_conditioning(std::cref(field), *previous,
                                                                                clock, parameters, bounded.first, bounded.second)
                               : ValidatedIntegrationRequest::with_conditioning(std::cref(field), current.state_function(),
                                                                                clock, parameters, bounded.first, bounded.second);
        return controller != nullptr
                 ? solve_coordinated_step(current, solver, request, *controller, policy)
                 : solver.step(request);
    };
    if (!model.has_input_function()) {
        const ValidatedIntervalTaylorBoxMultifunctionDP field(model.interval_taylor_multifunction());
        const auto bounded = interval_field_bound(field, initial, maximum_step,
                                                  dynamic_cast<const SelectedParametricMultifunctionIntegrator*>(&solver) != nullptr);
        const TimedAutonomousInclusion timed(field, time_domain(bounded.first));
        return solve(timed, bounded);
    }

    const auto field = model.has_explicit_time()
                         ? model.function()
                         : with_ignored_clock(model.function(), model.dimension());
    // Bound the physical inclusion over the full clock and parameter
    // ranges, including the symbolic perturbation segments. The clocked
    // form below is only for the existing Euler bounder.
    EulerBounder bounder;
    auto bounded = bounder.compute(clocked_field(field, model.dimension()), initial, StepSizeType(0u),
                                   product(origin, model.inputs()), suggest(maximum_step));
    pad_inclusion_bound(bounded.second);
    // The effective state field has no model-declared finite state domain.
    // The certified physical tube bound is a separate request property:
    // an affine local box mapped back to physical coordinates can exceed it
    // through interval wrapping, even when the actual flow does not.
    // Allow validated evaluation on the full state chart; Integration still
    // certifies the local tube and checks the physical result against the
    // unchanged supplied bound. Interval Taylor fields above retain their
    // actual finite model domain.
    const ExactBoxType field_domain(model.dimension(), ExactIntervalType(EntireInterval{}));
    const ValidatedTimedInputFieldBoxAdapterDP adapter(field, field_domain,
                                                       time_domain(bounded.first), parameter_domain, model.inputs());
    return solve(adapter, bounded);
}
} // namespace

ValidatedIntegrationStep compute_carried_inclusion_step(
    const OrdinaryDifferentialAlgebraicInclusion& model, Enclosure& current,
    const ValidatedIntegrationStep* previous, const Dyadic& maximum_step,
    const IntegratorBase& solver) {
    auto step = carried_inclusion_step(model, current, previous, maximum_step, solver, nullptr, nullptr);
    if (std::holds_alternative<SymbolicRemainderPolicy>(solver.remainder_policy()) &&
        step.symbolic_continuation() == nullptr)
        throw std::logic_error("Carried inclusion integration lost its native symbolic continuation");
    return step;
}

ValidatedIntegrationStep compute_coordinated_inclusion_step(
    const OrdinaryDifferentialAlgebraicInclusion& model, Enclosure& current,
    const ValidatedIntegrationStep* previous, const Dyadic& maximum_step,
    const IntegratorBase& solver, CoordinatedIntegrationController& controller,
    const AdaptiveReconditioningPolicy* policy) {
    return carried_inclusion_step(model, current, previous, maximum_step, solver, &controller, policy);
}

AnchoredIntegrationStep compute_clocked_equation_step(const EffectiveVectorMultivariateFunction& field,
                                                      const Enclosure& current, const ValidatedVectorMultivariateFunctionPatch& parameters,
                                                      const StepSizeType& maximum_step, const IntegratorInterface& solver) {
    return clocked_step(field, ExactBoxType(0u), current, parameters, maximum_step, &solver, nullptr, nullptr);
}
AnchoredIntegrationStep compute_clocked_inclusion_step(const OrdinaryDifferentialAlgebraicInclusion& model,
                                                       const Enclosure& current, const ValidatedVectorMultivariateFunctionPatch& parameters,
                                                       const StepSizeType& maximum_step, const SelectedParametricMultifunctionIntegrator& solver) {
    if (!model.has_explicit_time() || model.parameter_space().dimension() != parameters.result_size())
        throw std::invalid_argument("Clocked inclusion step requires explicit time and the original model parameter map");
    return clocked_step(model.function(), model.inputs(), current, parameters, maximum_step, nullptr, &solver, nullptr);
}
AnchoredIntegrationStep compute_clocked_inclusion_step(const OrdinaryDifferentialAlgebraicInclusion& model,
                                                       const Enclosure& current, const ValidatedVectorMultivariateFunctionPatch& parameters,
                                                       const StepSizeType& maximum_step, const TaylorMultifunctionIntegrator& solver) {
    if (!model.has_explicit_time() || model.parameter_space().dimension() != parameters.result_size())
        throw std::invalid_argument("Clocked inclusion step requires explicit time and the original model parameter map");
    return clocked_step(model.function(), model.inputs(), current, parameters, maximum_step, nullptr, nullptr, &solver);
}

ValidatedVectorMultivariateFunctionPatch local_equation_reach(
    const Enclosure& initial, const ValidatedIntegrationStep& step,
    const ValidatedVectorMultivariateFunctionPatch& arguments, const StepSizeType& maximum_step) {
    const SizeType m = arguments.result_size();
    if (step.time_step() <= StepSizeType(0u) || step.time_step() > maximum_step ||
        step.reach_models().size() != 1u || !step.has_evolve_model() ||
        !step.reach_time_index() ||
        arguments.domain() != initial.parameter_domain() ||
        m != initial.state_dimension() + step.constant_parameter_domain().dimension())
        throw std::invalid_argument("Hybrid event analysis requires one structured local equation reach patch and endpoint");
    const auto& tube = step.reach_models()[0u];
    if (*step.reach_time_index() >= tube.argument_size() ||
        tube.argument_size() != m + 1u || tube.result_size() != initial.state_dimension())
        throw std::invalid_argument("Hybrid equation reach patch has an incompatible coordinate layout");
    // Use the very same time-axis normalization as ordinary integration.
    const auto flow = local_reach(initial, tube, *step.reach_time_index(),
                                  step.initial_time() - step.reach_time_offset());
    const ExactBoxType spatial(project(flow.domain(), range(0u, m)));
    const auto argument_bounds = cast_exact_box(UpperBoxType(arguments.range()));
    if (flow.domain()[m] != ExactIntervalType(0u, step.time_step()) ||
        step.evolve_model().argument_size() != m ||
        step.evolve_model().result_size() != initial.state_dimension() ||
        !subset(argument_bounds, spatial) ||
        !subset(argument_bounds, step.evolve_model().domain()))
        throw std::invalid_argument("Hybrid equation maps do not cover the initial chart and complete local time interval");
    return flow;
}

ValidatedVectorMultivariateFunctionPatch carried_equation_reach(
    const Enclosure& initial, const ValidatedIntegrationStep& step, const Dyadic& maximum_step) {
    const auto m = initial.number_of_parameters();
    if (step.time_step() <= StepSizeType(0u) || step.time_step() > maximum_step ||
        step.reach_models().size() != 1u || !step.has_evolve_model() || !step.reach_time_index())
        throw std::invalid_argument("Hybrid event analysis requires one structured carried equation reach patch and endpoint");
    const auto& tube = step.reach_models()[0u];
    if (*step.reach_time_index() >= tube.argument_size() ||
        tube.argument_size() != m + 1u || tube.result_size() != initial.state_dimension())
        throw std::invalid_argument("Hybrid carried reach patch has an incompatible coordinate layout");
    const auto flow = local_reach(initial, tube, *step.reach_time_index(),
                                  step.initial_time() - step.reach_time_offset());
    if (flow.domain() != product(initial.parameter_domain(), ExactIntervalType(0u, step.time_step())) ||
        step.evolve_model().domain() != initial.parameter_domain() ||
        step.evolve_model().result_size() != initial.state_dimension())
        throw std::invalid_argument("Hybrid carried equation maps must retain the prepared parameter domain and complete local time interval");
    return flow;
}

List<ValidatedIntegrationStep> equation_step_windows(
    const Enclosure& initial, const ValidatedIntegrationStep& step,
    const ValidatedVectorMultivariateFunctionPatch& original_arguments,
    const Dyadic& maximum_step, bool carried) {
    if (step.time_step() <= StepSizeType(0u) || step.time_step() > maximum_step ||
        !step.has_reach_models() || !step.has_evolve_model() || !step.reach_time_index() ||
        original_arguments.domain() != initial.parameter_domain())
        throw std::invalid_argument("Hybrid equation windows require a structured step and original argument map");
    const auto& factory = initial.configuration().function_factory();
    const auto source_domain = initial.parameter_domain();
    const SizeType m = original_arguments.result_size();
    const auto argument_bounds = cast_exact_box(UpperBoxType(original_arguments.range()));
    const auto& endpoint = step.evolve_model();
    if (carried ? m != source_domain.dimension()
                : m != initial.state_dimension() + step.constant_parameter_domain().dimension())
        throw std::invalid_argument("Hybrid equation windows have incompatible original arguments");
    const auto compatible = [&](const ExactBoxType& domain) -> bool {
        if (domain.dimension() < m)
            return false;
        const ExactBoxType prefix(project(domain, range(0u, m)));
        return definitely(carried ? prefix == source_domain : subset(argument_bounds, prefix));
    };
    // These are numerical uncertainty axes of a single-valued equation,
    // not additional physical inputs. Enclose their entire contribution
    // pointwise on the original chart. A suffix from another slab or the
    // endpoint has no certified coordinate-wise relationship to this one.
    const auto abstract_suffix = [&](ValidatedVectorMultivariateFunctionPatch patch, bool has_time) {
        const SizeType nt = has_time ? 1u : 0u;
        while (patch.argument_size() > m + nt) {
            const SizeType axis = patch.argument_size() - 1u - nt;
            const auto interval = patch.domain()[axis];
            patch = partial_evaluate(patch, axis,
                                     FloatDPBounds(interval.lower_bound(), interval.upper_bound()));
        }
        return patch;
    };
    if (endpoint.result_size() != initial.state_dimension() || !compatible(endpoint.domain()))
        throw std::invalid_argument("Hybrid equation endpoint has incompatible original coordinates");
    const auto bounded_endpoint = abstract_suffix(endpoint, false);
    const auto original_endpoint = carried ? bounded_endpoint : compose(cast_unrestricted(bounded_endpoint), original_arguments);
    List<ValidatedIntegrationStep> windows;
    StepSizeType covered(0u);
    for (const auto& tube: step.reach_models()) {
        if (*step.reach_time_index() >= tube.argument_size() ||
            tube.argument_size() < m + 1u || tube.result_size() != initial.state_dimension())
            throw std::invalid_argument("Hybrid equation slab has incompatible original coordinates");
        const auto native_flow = local_reach(initial, tube, *step.reach_time_index(),
                                             step.initial_time() - step.reach_time_offset());
        const auto space = ExactBoxType(project(native_flow.domain(), range(0u, native_flow.argument_size() - 1u)));
        if (!compatible(space))
            throw std::invalid_argument("Hybrid equation slab does not cover the original argument chart");
        const auto interval = native_flow.domain()[native_flow.argument_size() - 1u];
        const StepSizeType lower(interval.lower_bound()), upper(interval.upper_bound());
        if (upper <= covered)
            continue; // An overlapping or point slab adds no positive-duration window.
        if (lower > covered || upper > step.time_step())
            throw std::invalid_argument("Hybrid equation windows do not cover the certified duration");
        const auto flow = abstract_suffix(native_flow, true);
        const auto duration = upper - covered;
        const ExactIntervalType local_time(0u, duration);
        const auto domain = product(source_domain, local_time);
        const auto time = factory.create_coordinate(domain, source_domain.dimension());
        // The only transformation of an already-carried map is the local
        // time restriction/rebase; the original parameter identity remains.
        const auto patch = compose(cast_unrestricted(flow),
                                   join(embed(original_arguments, local_time), time + covered));
        const auto end = upper == step.time_step()
                           ? original_endpoint
                           : partial_evaluate(patch, patch.argument_size() - 1u, duration);
        windows.append(ValidatedIntegrationStep(
            duration, UpperBoxType(patch.range()), UpperBoxType(end.range()), {},
            List<ValidatedVectorMultivariateFunctionPatch>{patch}, end,
            StepSizeType(0u), source_domain.dimension()));
        covered = upper;
    }
    if (covered != step.time_step())
        throw std::invalid_argument("Hybrid equation windows have incomplete temporal coverage");
    return windows;
}

AppliedIntegrationStep apply_integration_step(const Enclosure& initial, const ValidatedIntegrationStep& step,
                                              IntegrationStepCoordinates coordinates, Semantics semantics,
                                              IntegrationStepRepresentation representation) {
    return apply_step(initial, step, coordinates, nullptr, semantics, representation);
}

AppliedIntegrationStep apply_integration_step(const Enclosure& initial, const ValidatedIntegrationStep& step,
                                              const ValidatedVectorMultivariateFunctionPatch& arguments, Semantics semantics,
                                              IntegrationStepRepresentation representation) {
    return apply_step(initial, step, IntegrationStepCoordinates::PARAMETERS, &arguments, semantics, representation);
}
} // namespace Ariadne::EvolutionDetail
