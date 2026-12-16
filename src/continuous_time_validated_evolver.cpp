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
    : ContinuousTimeEvolver(system, SelectedParametricMultifunctionIntegrator(integrator, reach, evolve)) {
    if (integrator.affine_preconditioning().has_value()) {
        throw std::invalid_argument("Configure affine inclusion on the selected multifunction integrator, not its local solver");
    }
}

ContinuousTimeEvolver<ValidatedTag>::ContinuousTimeEvolver(
    const OrdinaryDifferentialAlgebraicInclusion& system, const SelectedParametricMultifunctionIntegrator& integrator)
    : _system(new SystemType(system)), _inclusion_integrator(new SelectedParametricMultifunctionIntegrator(integrator)),
      _function_factory(integrator.function_factory()), _configuration(new ConfigurationType()) {
    if (system.has_input_function() && system.number_of_inputs() == 0u) {
        throw std::invalid_argument("The selected high-order inclusion method requires free inputs; select a capable solver explicitly");
    }
}

ContinuousTimeEvolver<ValidatedTag>::ContinuousTimeEvolver(const OrdinaryDifferentialAlgebraicInclusion& system,
                                                           const TaylorMultifunctionIntegrator& integrator)
    : _system(new SystemType(system)), _taylor_inclusion_integrator(new TaylorMultifunctionIntegrator(integrator)),
      _function_factory(integrator.function_factory()),
      _configuration(new ConfigurationType()) {}

const IntegratorBase* ContinuousTimeEvolver<ValidatedTag>::_native_integrator() const {
    if (_inclusion_integrator)
        return _inclusion_integrator.get();
    if (_taylor_inclusion_integrator)
        return _taylor_inclusion_integrator.get();
    return dynamic_cast<const IntegratorBase*>(_integrator.get());
}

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

auto ContinuousTimeEvolver<ValidatedTag>::_prepare_initial(const EnclosureType& initial_set, Semantics semantics) const -> EnclosureType {
    ARIADNE_PRECONDITION(this->system().state_space() == initial_set.state_space())
    ARIADNE_PRECONDITION(initial_set.auxiliary_space().size() == 0u ||
                         this->system().auxiliary_space() == initial_set.auxiliary_space())

    if (semantics != Semantics::UPPER && semantics != Semantics::LOWER)
        throw std::invalid_argument("Unknown continuous evolution semantics");
    if (const auto& settings = configuration().coordinated_accuracy()) {
        const auto* native = _native_integrator();
        if ((semantics != Semantics::UPPER && semantics != Semantics::LOWER) || native == nullptr) {
            throw std::invalid_argument("Coordinated continuous evolution requires a supported validated integrator");
        }
        if (this->system().inclusion() != nullptr && settings->local) {
            throw std::invalid_argument("Coordinated inclusions require prescribed steps without native local retuning");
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
    return initial;
}

auto ContinuousTimeEvolver<ValidatedTag>::orbit(const EnclosureType& initial_set, const TimeType& time, Semantics semantics) const -> Orbit<EnclosureType> {
    return evolution_history(initial_set, time, semantics).into_orbit();
}

auto ContinuousTimeEvolver<ValidatedTag>::orbit_flat(const EnclosureType& initial_set, const TimeType& time, Semantics semantics) const -> Orbit<EnclosureType> {
    LOGGING_SCOPE_CREATE
    const auto initial = _prepare_initial(initial_set, semantics);
    auto result = std::make_shared<SynchronisedOrbit>(initial, semantics);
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

auto ContinuousTimeEvolver<ValidatedTag>::_initial_subdivision(const TimedEnclosureType& work) const -> std::optional<StepResult> {
    const auto& current_set = work.second;
    if (!possibly(current_set.euclidean_set().bounding_box().radius() > this->_configuration->maximum_enclosure_radius()))
        return std::nullopt;
    LOGGING_PRINTLN_AT(1, "set is too large, splitting")
    const auto split_sets = current_set.split();
    StepResult local{StepKind::INITIAL_SUBDIVISION, {}, {}};
    if (!definitely(split_sets.first.is_empty()))
        local.successors.emplace_back(work.first, split_sets.first);
    if (!definitely(split_sets.second.is_empty()))
        local.successors.emplace_back(work.first, split_sets.second);
    return local;
}

Void ContinuousTimeEvolver<ValidatedTag>::
    _append_initial_set(WorkloadType& workload, const TimeStepType& initial_time, const EnclosureType& current_set) const {
    const TimedEnclosureType work(initial_time, current_set);
    if (const auto split = _initial_subdivision(work)) {
        for (const auto& successor: split->successors)
            _append_initial_set(workload, successor.first, successor.second);
    } else {
        workload.append(work);
    }
}

auto ContinuousTimeEvolver<ValidatedTag>::evolution_history(
    const EnclosureType& initial_set, const TimeType& time, Semantics semantics) const -> EvolutionRun {
    LOGGING_SCOPE_CREATE
    const auto initial = _prepare_initial(initial_set, semantics);
    EvolutionRun run{semantics, {}, {}};
    EvolutionTrajectory<TimedEnclosureType, StepResult> seed;
    seed.entries.push_back({TimedEnclosureType(TimeStepType(0u), initial), std::nullopt, std::nullopt});
    EvolutionTrajectoryMetadata metadata;
    metadata.pending_entries = 1u;
    const auto root = run.history.create_root(std::move(seed), metadata);
    // Keep the original recursive initial UPPER admission separate from
    // ordinary work: it applies even when the horizon is zero.
    std::vector<EvolutionCheckpointId> admitted;
    const auto prepare = [&](const auto& self, EvolutionCheckpointId id) -> void {
        const auto work = run.history.object(id.trajectory).entries.at(id.entry).work;
        if (semantics == Semantics::UPPER) {
            if (auto split = _initial_subdivision(work)) {
                const auto next = publish_evolution_step(run.history, run.publication_order, id, std::move(*split), true);
                for (const auto child: next)
                    self(self, child);
                return;
            }
        }
        admitted.push_back(id);
    };
    prepare(prepare, {root, 0u});

    struct Token {
        EvolutionCheckpointId id;
        TimeStepType time;
    };
    using HistoryWorkload = DynamicWorkload<Token>;
    std::mutex publication_mutex;
    SizeType reach_count = 0u;
    HistoryWorkload workload(
        [time](const Token& token, SharedPointer<ProgressIndicator> indicator) {
            indicator->update_current(token.time.get_d());
            indicator->update_final(time.get_d());
        },
        [&](HistoryWorkload::Access& producer, const Token& token) {
            SizeType observed_reach = 0u;
            const auto work = [&]() {
                std::lock_guard<std::mutex> lock(publication_mutex);
                observed_reach = reach_count;
                return run.history.object(token.id.trajectory).entries.at(token.id.entry).work;
            }();
            // The numerical integrator and controller fork run outside the lock.
            auto local = _local_step(work, time, semantics, observed_reach);
            std::vector<Token> next;
            {
                std::lock_guard<std::mutex> lock(publication_mutex);
                for (const auto& contribution: local.contributions)
                    if (contribution.kind == EvolutionSetKind::REACH)
                        ++reach_count;
                const bool branches = local.kind == StepKind::SUBDIVISION || local.successors.size() > 1u;
                const auto ids = publish_evolution_step(run.history, run.publication_order, token.id, std::move(local), branches);
                for (const auto id: ids)
                    next.push_back({id, run.history.object(id.trajectory).entries.at(id.entry).work.first});
            }
            // Do not acquire the workload lock while holding the history lock.
            for (const auto& successor: next)
                producer.append(successor);
        });
    for (const auto id: admitted)
        workload.append({id, run.history.object(id.trajectory).entries.at(id.entry).work.first});
    workload.process();
    return run;
}

Void ContinuousTimeEvolver<ValidatedTag>::
    _process_timed_enclosure(WorkloadType::Access& workload,
                             const TimedEnclosureType& current_timed_set,
                             const TimeType& maximum_time,
                             Semantics semantics,
                             SharedPointer<SynchronisedOrbit> result) const {
    auto local = _local_step(current_timed_set, maximum_time, semantics, result->reach_size());
    for (const auto& contribution: local.contributions)
        append_evolution_contribution(*result, contribution);
    for (const auto& successor: local.successors)
        workload.append(successor);
}

auto ContinuousTimeEvolver<ValidatedTag>::_local_step(
    const TimedEnclosureType& current_timed_set, const TimeType& maximum_time,
    Semantics semantics, [[maybe_unused]] SizeType reach_count) const -> StepResult {
    LOGGING_SCOPE_CREATE
    const auto& current_time = current_timed_set.first;
    const auto& current_set = current_timed_set.second;
    const FloatDPUpperBound current_set_radius = current_set.euclidean_set().bounding_box().radius();

    LOGGING_PRINTLN("#r=" << std::setw(5) << std::left << reach_count
                          << " t=" << std::setw(7) << std::fixed << current_time.get_d()
                          << " p=" << std::setw(4) << current_set.number_of_parameters()
                          << " r=" << std::setw(7) << current_set.radius()
                          << " c=" << current_set.centre())

    if (definitely(current_time >= maximum_time))
        return {StepKind::HORIZON, {{current_set, EvolutionSetKind::FINAL}}, {}};
    if (semantics == Semantics::UPPER and this->_configuration->enable_subdivisions() and decide(current_set_radius > this->_configuration->maximum_enclosure_radius())) {
        StepResult local{StepKind::SUBDIVISION, {}, {}};
        for (const auto& piece: subdivide(current_set)) {
            // A smaller domain may certify a larger step. Do not inherit
            // the step restriction or native state of its parent chart.
            local.successors.emplace_back(current_time, piece);
        }
        return local;
    }
    if (semantics == Semantics::LOWER and decide(current_set_radius > this->_configuration->maximum_enclosure_radius())) {
        LOGGING_PRINTLN("Terminating lower evolution at time " << current_time << " and set " << current_set << " due to maximum radius being exceeded.")
        return {StepKind::LOWER_SIZE_LIMIT, {}, {}};
    }
    return _process_timed_enclosure_step(current_timed_set, maximum_time, semantics);
}

auto ContinuousTimeEvolver<ValidatedTag>::_process_timed_enclosure_step(
    const TimedEnclosureType& working_timed_set_model, const TimeType& maximum_time,
    Semantics semantics) const -> StepResult {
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
    const auto* native_integrator = _native_integrator();
    const bool affine = integrator != nullptr && native_integrator != nullptr &&
                        native_integrator->affine_preconditioning().has_value();
    const bool carried = native_integrator != nullptr &&
                         (native_integrator->directional_continuation_enabled() ||
                          std::holds_alternative<SymbolicRemainderPolicy>(native_integrator->remainder_policy()));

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
            return {StepKind::RECONDITIONING, {}, {TimedEnclosureType(current_time, current_set)}};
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
        return {StepKind::HORIZON, {{current_set, EvolutionSetKind::FINAL}}, {}};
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

    if (coordinated) {
        // Fork a private history before each step, independent of the model
        // kind and semantics. Publish only after the enclosure bridge succeeds.
        const auto& accepted = working_timed_set_model.controller;
        auto controller = accepted
                            ? std::make_shared<CoordinatedIntegrationController>(*accepted)
                            : std::make_shared<CoordinatedIntegrationController>(*coordinated);
        std::optional<AdaptiveReconditioningPolicy> policy;
        if (configuration().enable_reconditioning()) {
            policy.emplace(AdaptiveReconditioningConfiguration{
                FloatDP(configuration().maximum_spacial_error(), dp),
                configuration().maximum_reconditioning_parameters(), true});
        }
        const auto* reconditioning = policy ? &*policy : nullptr;
        auto common_step = [&]() {
            if (const auto* inclusion = this->system().inclusion()) {
                return EvolutionDetail::compute_coordinated_inclusion_step(
                    *inclusion, current_set, previous_carried_step.get(), maximum_step_size,
                    *native_integrator, *controller, reconditioning);
            }
            return EvolutionDetail::compute_coordinated_equation_step(
                this->system().equation()->function(), _system->has_explicit_time(),
                _system->parameter_space().dimension(), current_set,
                previous_carried_step.get(), current_time, maximum_step_size,
                *native_integrator, *controller, reconditioning);
        }();
        if (std::holds_alternative<SymbolicRemainderPolicy>(native_integrator->remainder_policy()) &&
            common_step.symbolic_continuation() == nullptr)
            throw std::logic_error("Coordinated integration lost its native symbolic continuation");
        step_size = common_step.time_step();
        // Both equations and inclusions return carried maps, never compose
        // them with the initial state again. The bridge appends any new
        // uncertainty coordinates independently for reach and endpoint.
        applied = EvolutionDetail::apply_integration_step(current_set, common_step,
                                                          EvolutionDetail::IntegrationStepCoordinates::PARAMETERS, semantics);
        next_carried_step = std::make_shared<ValidatedIntegrationStep>(std::move(common_step));
        next_controller = std::move(controller);
    } else if (this->system().inclusion() != nullptr && carried) {
        auto common_step = EvolutionDetail::compute_carried_inclusion_step(
            *this->system().inclusion(), current_set, previous_carried_step.get(),
            maximum_step_size, *native_integrator);
        step_size = common_step.time_step();
        applied = EvolutionDetail::apply_integration_step(current_set, common_step,
                                                          EvolutionDetail::IntegrationStepCoordinates::PARAMETERS, semantics);
        next_carried_step = std::make_shared<ValidatedIntegrationStep>(std::move(common_step));
    } else if (this->system().inclusion() != nullptr) {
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
        const FunctionType dynamic = EvolutionDetail::prepare_equation_field(
            equation_field, this->system().dimension(), this->system().has_explicit_time(), parameter_count);
        if (carried) {
            // A local step would discard the native symbolic or directional
            // endpoint before the next request.
            auto common_step = EvolutionDetail::compute_carried_equation_step(
                equation_field, _system->has_explicit_time(), parameter_count, current_set,
                previous_carried_step.get(), current_time, maximum_step_size, *native_integrator);
            step_size = common_step.time_step();
            applied = EvolutionDetail::apply_integration_step(current_set, common_step,
                                                              EvolutionDetail::IntegrationStepCoordinates::PARAMETERS, semantics);
            next_carried_step = std::make_shared<ValidatedIntegrationStep>(std::move(common_step));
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

    StepResult local{StepKind::ADVANCE, {}, {}};
    for (const auto& reach: applied.reach) {
        local.contributions.push_back({EnclosureType(reach, current_set.state_space(), current_set.auxiliary_space()), EvolutionSetKind::REACH});
    }
    EnclosureType next_set(applied.evolved, current_set.state_space(), current_set.auxiliary_space());
    local.contributions.push_back({next_set, EvolutionSetKind::INTERMEDIATE});
    if (!coordinated)
        EvolutionDetail::observe_adaptive_step(step_history, configured_step_size, maximum_step_size, step_size);
    local.successors.emplace_back(next_time, next_set, std::move(next_carried_step), std::move(step_history), std::move(next_controller));
    return local;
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

