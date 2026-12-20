/***************************************************************************
 *            hybrid_continuous_time_validated_evolver.cpp
 *
 *  Copyright  2009-20  Pieter Collins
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

/** @file src/hybrid_continuous_time_validated_evolver.cpp
 *  @brief Implement hybrid evolver evolution operations.
 */

#include "evolution/hybrid_continuous_time_validated_evolver.hpp"

#include <algorithm>
#include <typeinfo>

#include "algebra/polynomial.hpp"
#include "algebra/vector.hpp"
#include "continuous_integration.hpp"
#include "evolution/hybrid_bounded_constraint_set.hpp"
#include "evolution/hybrid_continuous_time_validated_evolver.hpp"
#include "evolution/hybrid_evolution_tree.hpp"
#include "evolution/hybrid_expression_set.hpp"
#include "evolution/hybrid_time.hpp"
#include "evolution/orbit.hpp"
#include "evolution_time.hpp"
#include "function/function.hpp"
#include "function/function_model.hpp"
#include "function/function_patch.hpp"
#include "hybrid_crossing_analysis.hpp"
#include "hybrid_guard_predicate.hpp"
#include "hybrid_outer_flow.hpp"
#include "hybrid_parameters.hpp"
#include "hybrid_step_results.hpp"
#include "hybrid_timing.hpp"
#include "hybrid_transition_handlers.hpp"
#include "integration/coordinated_integration_controller.hpp"
#include "integration/integrator.hpp"
#include "integration/multifunction_integrator.hpp"
#include "integration/selected_inclusion_integrator.hpp"
#include "integration/validated_integration_request.hpp"
#include "numeric/numeric.hpp"
#include "system/continuous_time_hybrid_automaton_interface.hpp"
#include "system/odae.hpp"
#include "system/odai.hpp"

#include "equation-solving/equation_solver.hpp"
#include "equation-solving/interval_newton_method.hpp"

namespace Ariadne {

namespace {

// A numerical step is observed once, after successful publication. Only
// ordinary continuations inherit it; reset branches have fresh dynamics.
Void carry_step_history(HybridEvolutionStepResult& result,
                        std::optional<AdaptiveStepProposal> history,
                        const StepSizeType& configured, const StepSizeType& proposed,
                        const StepSizeType& accepted) {
    if (!history)
        return;
    bool observed = false;
    for (auto& successor: result.successors) {
        if (successor.kind != HybridEvolutionSuccessorKind::CONTINUATION)
            continue;
        if (!observed) {
            EvolutionDetail::observe_adaptive_step(history, configured, proposed, accepted);
            observed = true;
        }
        successor.work.step_history = history;
    }
}

// Each numerical attempt owns its private controller; an accepted work
// item is immutable, including when a later attempt or publication fails.
std::shared_ptr<CoordinatedIntegrationController> fork_coordinated_controller(
    const CoordinatedAccuracyConfiguration& settings,
    const std::shared_ptr<const ValidatedIntegrationStep>& previous,
    const std::shared_ptr<const CoordinatedIntegrationController>& accepted) {
    if (static_cast<bool>(previous) != static_cast<bool>(accepted))
        throw std::logic_error("Incomplete coordinated hybrid continuation history");
    return accepted ? std::make_shared<CoordinatedIntegrationController>(*accepted)
                    : std::make_shared<CoordinatedIntegrationController>(settings);
}

} // namespace

// TODO: Move this functionality to Numeric module
inline PositiveValidatedUpperNumber abs(PositiveValidatedUpperNumber y) { return y; }
inline PositiveValidatedUpperNumber mag(PositiveValidatedUpperNumber y) { return y; }

static const FloatDP hybrid_zero = {0, dp};

inline auto operator+(Int n, FloatDPBounds x) -> decltype(FloatDP(n, dp) + x) { return FloatDP(n, dp) + x; }

template<class PR>
inline auto operator*(FloatUpperBound<PR> x1, PositiveFloat<PR> x2) -> FloatUpperBound<PR> {
    return FloatUpperBound<PR>(mul(up, x1._u, x2._v));
}
template<class PR>
inline auto operator*(PositiveFloatUpperBound<PR> x1, PositiveFloat<PR> x2) -> PositiveFloatUpperBound<PR> {
    return PositiveFloatUpperBound<PR>(mul(up, x1._u, x2._v));
}

inline auto operator>(FloatDPLowerBound x, Real r) -> decltype(x > declval<FloatDPBounds>()) { return x > FloatDPBounds(r, dp); }
inline auto operator>=(FloatDPLowerBound x, Real r) -> decltype(x >= declval<FloatDPBounds>()) { return x >= FloatDPBounds(r, dp); }
inline auto operator>(FloatDPUpperBound x, Real r) -> decltype(x > declval<FloatDPBounds>()) { return x > FloatDPBounds(r, dp); }
inline auto operator<=(FloatDPUpperBound x, Real r) -> decltype(x <= declval<FloatDPBounds>()) { return x <= FloatDPBounds(r, dp); }

static const DiscreteEvent final_event("_tmax_");

typedef Vector<FloatDP> ExactFloatVector;
typedef Vector<ExactIntervalType> ExactIntervalVectorType;

Set<DiscreteEvent> blocking_events(const Map<DiscreteEvent, TransitionData>& transitions);
Set<DiscreteEvent> activating_events(const Map<DiscreteEvent, TransitionData>& transitions);

OutputStream& operator<<(OutputStream& os, const StepKind& stpk) {
    switch (stpk) {
        case StepKind::CONSTANT_EVOLUTION_TIME:
            os << "CONSTANT_EVOLUTION_TIME";
            break;
        case StepKind::SPACE_DEPENDENT_EVOLUTION_TIME:
            os << "SPACE_DEPENDENT_EVOLUTION_TIME";
            break;
        case StepKind::TIME_DEPENDENT_EVOLUTION_TIME:
            os << "TIME_DEPENDENT_EVOLUTION_TIME";
            break;
        case StepKind::SPACETIME_DEPENDENT_EVOLUTION_TIME:
            os << "SPACETIME_DEPENDENT_EVOLUTION_TIME";
            break;
        case StepKind::PARAMETER_DEPENDENT_EVOLUTION_TIME:
            os << "PARAMETER_DEPENDENT_EVOLUTION_TIME";
            break;
        case StepKind::PARAMETER_DEPENDENT_FINISHING_TIME:
            os << "PARAMETER_DEPENDENT_FINISHING_TIME";
            break;
        case StepKind::SPACETIME_DEPENDENT_FINISHING_TIME:
            os << "SPACETIME_DEPENDENT_FINISHING_TIME";
            break;
        case StepKind::CONSTANT_FINISHING_TIME:
            os << "CONSTANT_FINISHING_TIME";
            break;
        default:
            os << "UNKNOWN";
            break;
    }
    return os;
}

OutputStream& operator<<(OutputStream& os, const FinishingKind& fnshk) {
    switch (fnshk) {
        case FinishingKind::BEFORE_FINAL_TIME:
            os << "BEFORE_FINAL_TIME";
            break;
        case FinishingKind::AT_FINAL_TIME:
            os << "AT_FINAL_TIME";
            break;
        case FinishingKind::AFTER_FINAL_TIME:
            os << "AFTER_FINAL_TIME";
            break;
        case FinishingKind::STRADDLE_FINAL_TIME:
            os << "STRADDLE_FINAL_TIME";
            break;
        default:
            os << "UNKNOWN";
            break;
    }
    return os;
}

OutputStream& operator<<(OutputStream& os, const TransitionData& transition) {
    os << "kind=" << transition.event_kind << ", guard=" << transition.guard_function << ", "
                                                                                         "target="
       << transition.target;
    if (is_activating(transition.event_kind)) {
        os << ", reset=" << transition.reset_function;
    }
    return os;
}

OutputStream& operator<<(OutputStream& os, const TimingData& timing) {
    os << "step_kind=" << timing.step_kind << ", finishing_kind=" << timing.finishing_kind << ", step_size=" << timing.step_size << ", "
       << "final_time=" << timing.final_time;
    if (timing.step_kind == StepKind::SPACETIME_DEPENDENT_EVOLUTION_TIME) {
        os << ", spacial_evolution_time=" << timing.spacetime_dependent_evolution_time;
    } else if (timing.step_kind == StepKind::PARAMETER_DEPENDENT_FINISHING_TIME) {
        os << ", parameter_dependent_finishing_time=" << timing.parameter_dependent_finishing_time;
    }
    os << ", parameter_dependent_evolution_time=" << timing.parameter_dependent_evolution_time;
    return os;
}

Bool is_blocking(EventKind evk) { return EvolutionDetail::transition_policy(evk).blocks_flow; }

Bool is_activating(EventKind evk) { return EvolutionDetail::transition_policy(evk).activates_reset; }

// Extract the blocking events.
Set<DiscreteEvent> blocking_events(const Map<DiscreteEvent, TransitionData>& transitions) {
    Set<DiscreteEvent> events;
    for (Map<DiscreteEvent, TransitionData>::ConstIterator transition_iter = transitions.begin();
         transition_iter != transitions.end(); ++transition_iter) {
        if (is_blocking(transition_iter->second.event_kind)) {
            events.insert(transition_iter->first);
        }
    }
    return events;
}

// Extract the activating events.
Set<DiscreteEvent> activating_events(const Map<DiscreteEvent, TransitionData>& transitions) {
    Set<DiscreteEvent> events;
    for (Map<DiscreteEvent, TransitionData>::ConstIterator transition_iter = transitions.begin();
         transition_iter != transitions.end(); ++transition_iter) {
        if (is_activating(transition_iter->second.event_kind)) {
            events.insert(transition_iter->first);
        }
    }
    return events;
}

Orbit<HybridEnclosure>
    HybridContinuousTimeEvolverBase<ValidatedTag>::
        orbit(const HybridExactBoxType& initial_box,
              const HybridTerminationCriterion& termination,
              Semantics semantics) const {
    LOGGING_SCOPE_CREATE;
    LOGGING_PRINTLN_AT(1, "initial_box=" << initial_box);
    HybridEnclosure initial_enclosure(initial_box, EnclosureConfiguration(this->function_factory()));
    EvolutionDetail::prepare_hybrid_mode(this->system(), initial_enclosure);
    LOGGING_PRINTLN_AT(1, "initial_enclosure=" << initial_enclosure);
    return this->orbit(initial_enclosure, termination, semantics);
}

Orbit<HybridEnclosure>
    HybridContinuousTimeEvolverBase<ValidatedTag>::
        orbit(const HybridBoxSet& initial_box,
              const HybridTerminationCriterion& termination,
              Semantics semantics) const {
    LOGGING_SCOPE_CREATE;
    LOGGING_PRINTLN_AT(1, "initial_box=" << initial_box);
    HybridEnclosure initial_enclosure(initial_box, this->system().continuous_state_space(initial_box.location()), EnclosureConfiguration(this->function_factory()));
    EvolutionDetail::prepare_hybrid_mode(this->system(), initial_enclosure);
    LOGGING_PRINTLN_AT(1, "initial_enclosure=" << initial_enclosure);
    return this->orbit(initial_enclosure, termination, semantics);
}

Orbit<HybridEnclosure>
    HybridContinuousTimeEvolverBase<ValidatedTag>::
        orbit(const HybridBoundedConstraintSet& initial_set,
              const HybridTerminationCriterion& termination,
              Semantics semantics) const {
    LOGGING_SCOPE_CREATE;
    LOGGING_PRINTLN_AT(1, "initial_set=" << initial_set);
    HybridEnclosure initial_enclosure(initial_set, this->system().continuous_state_space(initial_set.location()), EnclosureConfiguration(this->function_factory()));
    EvolutionDetail::prepare_hybrid_mode(this->system(), initial_enclosure);
    LOGGING_PRINTLN_AT(1, "initial_enclosure=" << initial_enclosure);
    return this->orbit(initial_enclosure, termination, semantics);
}

Orbit<HybridEnclosure>
    HybridContinuousTimeEvolverBase<ValidatedTag>::
        orbit(const HybridEnclosure& initial,
              const HybridTerminationCriterion& termination,
              Semantics semantics) const {
    this->_validate_mode(initial.location(), semantics);
    ARIADNE_PRECONDITION(this->system().state_auxiliary_space().has_location(initial.location()))
    ARIADNE_PRECONDITION(this->system().continuous_state_space(initial.location()) == initial.state_space())
    ARIADNE_PRECONDITION(initial.auxiliary_space().size() == 0u || this->system().continuous_auxiliary_space(initial.location()) == initial.auxiliary_space())
    HybridEnclosure prepared = initial;
    EvolutionDetail::prepare_hybrid_mode(this->system(), prepared);
    auto backend = _backend_factory_ptr->create(prepared, termination.maximum_time());
    backend->set_semantics(semantics);
    backend->set_termination_criterion(termination);
    backend->set_initial_subdivision_depth(configuration().initial_subdivision_depth());
    backend->run([this, &termination, semantics](const HybridEvolutionWorkItem& item, const HybridEvolutionStatistics& statistics) {
        return this->_process_working_set(item, termination, semantics, statistics);
    });
    auto result = backend->release_orbit();
    if (result.time_domain_type() != TimeDomainType::UNSPECIFIED && result.time_domain_type() != this->time_domain_type()) {
        throw std::logic_error("Hybrid evolution backend returned an incompatible time domain type");
    }
    if (result.semantics() != Semantics::NONE && result.semantics() != semantics) {
        throw std::logic_error("Hybrid evolution backend returned incompatible orbit semantics");
    }
    result._time_domain_type = this->time_domain_type();
    result._semantics = semantics;
    return result;
}

HybridContinuousTimeEvolverBase<ValidatedTag>::HybridContinuousTimeEvolverBase(const SystemType& system) {
    this->_create(system, FunctionFactoryType(make_taylor_function_patch_factory()));
}

HybridContinuousTimeEvolverBase<ValidatedTag>::HybridContinuousTimeEvolverBase(const SystemType& system,
                                                                               const FunctionFactoryType& factory) {
    this->_create(system, factory);
}

Void HybridContinuousTimeEvolverBase<ValidatedTag>::_create(
    const SystemType& system,
    const FunctionFactoryType& factory) {
    this->_sys_ptr = std::shared_ptr<SystemType>(system.clone());
    this->_function_factory_ptr = factory.managed_pointer();
    this->_solver_ptr = std::shared_ptr<EquationSolverInterface>(new IntervalNewtonSolver(1e-8, 12));
    this->_backend_factory_ptr = std::make_shared<TreeHybridEvolutionBackendFactory>();
    this->ALLOW_CREEP = true;
    this->ALLOW_UNWIND = false;
}

const HybridContinuousTimeEvolverBase<ValidatedTag>::SystemType&
    HybridContinuousTimeEvolverBase<ValidatedTag>::system() const {
    return *this->_sys_ptr;
}

HybridContinuousTimeEvolverBase<ValidatedTag>::ConfigurationType&
    HybridContinuousTimeEvolverBase<ValidatedTag>::configuration() {
    return *this->_configuration_ptr;
}

const HybridContinuousTimeEvolverBase<ValidatedTag>::ConfigurationType&
    HybridContinuousTimeEvolverBase<ValidatedTag>::configuration() const {
    return *this->_configuration_ptr;
}

Void HybridContinuousTimeEvolverBase<ValidatedTag>::set_function_factory(const FunctionFactoryType& factory) {
    this->_function_factory_ptr = factory.managed_pointer();
}

const HybridContinuousTimeEvolverBase<ValidatedTag>::FunctionFactoryType
    HybridContinuousTimeEvolverBase<ValidatedTag>::function_factory() const {
    return FunctionFactoryType(this->_function_factory_ptr);
}

Void HybridContinuousTimeEvolverBase<ValidatedTag>::set_integrator(const IntegratorInterface& integrator) {
    this->_integrator_ptr = std::shared_ptr<IntegratorInterface>(integrator.clone());
    this->_inclusion_integrator_ptr.reset();
    this->_taylor_inclusion_integrator_ptr.reset();
}

Void HybridContinuousTimeEvolverBase<ValidatedTag>::set_integrator(const SingleFlowIntegratorBase& base, const InputApproximation& reach,
                                                                   const InputApproximation& evolve) {
    if (base.affine_preconditioning().has_value())
        throw std::invalid_argument("Hybrid inclusion input approximations do not support preconditioning");
    auto selected = std::make_shared<SelectedParametricMultifunctionIntegrator>(base, reach, evolve);
    this->set_integrator(static_cast<const IntegratorInterface&>(base));
    this->_inclusion_integrator_ptr = std::move(selected);
}

Void HybridContinuousTimeEvolverBase<ValidatedTag>::set_integrator(const SelectedParametricMultifunctionIntegrator& integrator) {
    this->_inclusion_integrator_ptr = std::make_shared<SelectedParametricMultifunctionIntegrator>(integrator);
    this->_taylor_inclusion_integrator_ptr.reset();
}

Void HybridContinuousTimeEvolverBase<ValidatedTag>::set_integrator(const TaylorMultifunctionIntegrator& integrator) {
    this->_taylor_inclusion_integrator_ptr = std::make_shared<TaylorMultifunctionIntegrator>(integrator);
    this->_inclusion_integrator_ptr.reset();
}

const IntegratorBase* HybridContinuousTimeEvolverBase<ValidatedTag>::_native_integrator(DiscreteLocation location) const {
    if (this->system().inclusion(location) != nullptr) {
        if (_inclusion_integrator_ptr)
            return _inclusion_integrator_ptr.get();
        return _taylor_inclusion_integrator_ptr.get();
    }
    return dynamic_cast<const IntegratorBase*>(_integrator_ptr.get());
}

bool HybridContinuousTimeEvolverBase<ValidatedTag>::_uses_carried_continuation(DiscreteLocation location) const {
    const auto* native = _native_integrator(location);
    return native != nullptr &&
           (native->directional_continuation_enabled() ||
            std::holds_alternative<SymbolicRemainderPolicy>(native->remainder_policy()));
}

ValidatedIntegrationStep HybridContinuousTimeEvolverBase<ValidatedTag>::_compute_coordinated_step(
    HybridEnclosure& source, const StepSizeType& maximum_step,
    const std::shared_ptr<const ValidatedIntegrationStep>& previous,
    const std::shared_ptr<const CoordinatedIntegrationController>& accepted,
    std::shared_ptr<CoordinatedIntegrationController>& controller) const {
    // The numerical producer does not know the orbit semantics. Only the
    // request's mathematical field and conditioning distinguish the solvers.
    const auto location = source.location();
    auto trial = fork_coordinated_controller(*configuration().coordinated_accuracy(), previous, accepted);
    std::optional<AdaptiveReconditioningPolicy> policy;
    if (configuration().enable_reconditioning())
        policy.emplace(AdaptiveReconditioningConfiguration{
            FloatDP(configuration().maximum_spacial_error(), dp), configuration().maximum_reconditioning_parameters(), true});
    auto continuous = source.continuous_set();
    const auto& native = *_native_integrator(location);
    auto step = [&]() {
        if (const auto* inclusion = this->system().inclusion(location))
            return EvolutionDetail::compute_coordinated_inclusion_step(
                *inclusion, continuous, previous.get(), maximum_step, native, *trial, policy ? &*policy : nullptr);
        return EvolutionDetail::compute_coordinated_equation_step(
            this->system().dynamic_function(location), this->system().time_variable(location).has_value(),
            EvolutionDetail::hybrid_parameter_space(this->system(), location).dimension(),
            continuous, previous.get(), StepSizeType(0u), maximum_step, native, *trial, policy ? &*policy : nullptr);
    }();
    if (std::holds_alternative<SymbolicRemainderPolicy>(native.remainder_policy()) &&
        step.symbolic_continuation() == nullptr)
        throw std::logic_error("Coordinated hybrid integration lost its native symbolic continuation");
    source.replace_continuous_set(continuous);
    controller = std::move(trial);
    return step;
}

Void HybridContinuousTimeEvolverBase<ValidatedTag>::_validate_mode(DiscreteLocation location, Semantics semantics) const {
    if (semantics != Semantics::UPPER && semantics != Semantics::LOWER)
        throw std::invalid_argument("Unknown continuous hybrid evolution semantics");
    if (const auto& settings = configuration().coordinated_accuracy()) {
        const auto* native = _native_integrator(location);
        if ((semantics != Semantics::UPPER && semantics != Semantics::LOWER) || native == nullptr)
            throw std::invalid_argument("Coordinated hybrid evolution requires a supported validated integrator");
        if (this->system().inclusion(location) != nullptr && settings->local)
            throw std::invalid_argument("Coordinated hybrid inclusions require prescribed steps without native local retuning");
        (void)CoordinatedIntegrationController(*settings);
        if (configuration().enable_reconditioning()) {
            (void)AdaptiveReconditioningPolicy(AdaptiveReconditioningConfiguration{
                FloatDP(configuration().maximum_spacial_error(), dp), configuration().maximum_reconditioning_parameters(), true});
        }
    }
    const bool parameterized = EvolutionDetail::hybrid_parameter_space(this->system(), location).dimension() != 0u;

    // All equation variants use the original geometric evolution in both
    // semantics. Time and physical parameters change only its numerical chart.
    if (parameterized) {
        EvolutionDetail::validate_outer_event_kinds(this->system(), location);
    }
    if (const auto* inclusion = this->system().inclusion(location)) {
        if (semantics != Semantics::UPPER && semantics != Semantics::LOWER)
            throw std::invalid_argument("Unknown hybrid inclusion evolution semantics");
        EvolutionDetail::validate_outer_event_kinds(this->system(), location);
        if (!this->_inclusion_integrator_ptr && !this->_taylor_inclusion_integrator_ptr)
            throw std::invalid_argument("Select an explicit integration method for hybrid inclusion modes");
        if (this->_inclusion_integrator_ptr && inclusion->has_input_function() && inclusion->number_of_inputs() == 0u)
            throw std::invalid_argument("The selected hybrid inclusion method requires free numerical inputs");
        if (semantics == Semantics::LOWER) {
            // Both selected-input and first-order Taylor outer tubes may
            // carry a known nonempty reached subset. The first-order velocity
            // enclosure does not select an input: every admissible history is
            // enclosed. Apply the SAME hybrid event obligations to either
            // method on its full validated reach tube.
            // Physical parameter bindings and target compatibility are
            // checked by the shared mode/reset preparation. An uncertain
            // blocker or crossing cannot be promoted to a LOWER witness.
        }
    }
}

Void HybridContinuousTimeEvolverBase<ValidatedTag>::set_solver(const EquationSolverInterface& solver) {
    this->_solver_ptr = std::shared_ptr<EquationSolverInterface>(solver.clone());
}

Void HybridContinuousTimeEvolverBase<ValidatedTag>::set_evolution_backend_factory(const HybridEvolutionBackendFactoryInterface& factory) {
    _backend_factory_ptr = std::shared_ptr<const HybridEvolutionBackendFactoryInterface>(factory.clone());
}

HybridContinuousTimeEvolverBase<ValidatedTag>::EnclosureType
    HybridContinuousTimeEvolverBase<ValidatedTag>::enclosure(const HybridExactBox& initial_box) const {
    HybridEnclosure result(initial_box, EnclosureConfiguration(this->function_factory()));
    EvolutionDetail::prepare_hybrid_mode(this->system(), result);
    return result;
}

HybridContinuousTimeEvolverBase<ValidatedTag>::EnclosureType
    HybridContinuousTimeEvolverBase<ValidatedTag>::enclosure(const HybridBoundedConstraintSet& initial_set) const {
    HybridEnclosure result(initial_set, this->system().continuous_state_space(initial_set.location()), EnclosureConfiguration(this->function_factory()));
    EvolutionDetail::prepare_hybrid_mode(this->system(), result);
    return result;
}

struct EvolutionStepData {
    EvolutionStepData() : progress(false), finishing(false), events() {}
    Bool progress;
    Bool finishing;
    Set<DiscreteEvent> events;
};

Void HybridContinuousTimeEvolverBase<ValidatedTag>::
    _log_summary(const HybridEnclosure& starting_set, const HybridEvolutionStatistics& statistics) const {
    UpperBoxType starting_bounding_box = starting_set.state_bounding_box();
    UpperIntervalType starting_time_range = starting_set.time_range();
    UpperIntervalType starting_dwell_time_range = starting_set.dwell_time_range();
    std::streamsize old_precision = std::clog.precision();
    LOGGING_PRINTLN(
        "#r=" << std::setw(5) << std::left << statistics.reach
              << " #i=" << std::setw(5) << std::left << statistics.intermediate
              << " #f=" << std::setw(4) << std::left << statistics.final
              << " #e=" << std::setw(3) << std::left << starting_set.previous_events().size()
              << " #p=" << std::setw(2) << std::left << starting_set.number_of_parameters()
              << " #c=" << std::setw(1) << std::left << starting_set.number_of_constraints()
              << " t=[" << std::setw(6) << std::setprecision(3) << std::left << std::fixed << starting_time_range.lower_bound()
              << "," << std::setw(6) << std::left << std::fixed << starting_time_range.upper_bound() << "]" << std::flush
              << " dwt=[" << std::setw(6) << std::setprecision(3) << std::left << std::fixed << starting_dwell_time_range.lower_bound()
              << "," << std::setw(6) << std::left << std::fixed << starting_dwell_time_range.upper_bound() << "]" << std::flush
              << " c=" << starting_bounding_box.centre()
              << " r=" << std::setw(4) << std::fixed << std::setprecision(3) << starting_bounding_box.radius()
              << " te=" << std::setw(7) << std::scientific << std::setprecision(1) << starting_set.time_function().error() << std::flush
              << " se=" << std::setw(7) << std::scientific << std::setprecision(1) << sup_norm(starting_set.state_function().errors()) << std::fixed << std::flush
              << " l=" << std::left << starting_set.location()
              << " e=" << starting_set.previous_events() << std::setprecision(old_precision));
}

Map<DiscreteEvent, TransitionData>
    HybridContinuousTimeEvolverBase<ValidatedTag>::
        _extract_transitions(const DiscreteLocation& location) const {
    LOGGING_SCOPE_CREATE;
    const auto events = this->system().events(location);
    if (events.empty())
        return {};

    // Only the autonomous equation has the original geometric
    // Lie-derivative evidence. Its PROGRESS indicator was historically an
    // invariant_function, sometimes provided by a model adapter without
    // any corresponding guard_function. Select that predicate BEFORE
    // extraction, never by rewriting an already fetched guard.
    const bool native_geometry =
        this->system().inclusion(location) == nullptr &&
        !this->system().time_variable(location) &&
        EvolutionDetail::hybrid_parameter_space(this->system(), location).dimension() == 0u;
    Map<DiscreteEvent, TransitionData> transitions =
        EvolutionDetail::outer_flow_transitions(
            this->system(), location,
            native_geometry
                ? EvolutionDetail::HybridProgressIndicatorSource::INVARIANT
                : EvolutionDetail::HybridProgressIndicatorSource::GUARD);
    if (!native_geometry)
        return transitions;

    const EffectiveVectorMultivariateFunction& dynamic =
        this->system().dynamic_function(location);
    for (const auto& event: events) {
        auto& transition = transitions[event];
        transition.guard_flow_derivative_function =
            lie_derivative(transition.guard_function, dynamic);
    }
    LOGGING_PRINTLN("transitions=" << transitions);
    return transitions;
}

Void HybridContinuousTimeEvolverBase<ValidatedTag>::
    _apply_invariants(HybridEnclosure& initial_set,
                      const Map<DiscreteEvent, TransitionData>& transitions) const {
    LOGGING_SCOPE_CREATE;
    LOGGING_PRINTLN_AT(1, "initial_set=" << initial_set);
    LOGGING_PRINTLN("transitions=" << transitions);
    EvolutionDetail::apply_state_invariants(initial_set, transitions);
}

Void HybridContinuousTimeEvolverBase<ValidatedTag>::
    _process_starting_events(const HybridEnclosure& initial_set,
                             const Map<DiscreteEvent, TransitionData>& transitions,
                             Semantics semantics,
                             HybridEvolutionStepResult& result) const {
    LOGGING_SCOPE_CREATE;
    HybridEnclosure invariant_set = initial_set;

    // Apply restrictions due to invariants
    this->_apply_invariants(invariant_set, transitions);

    // Set the flowable set, storing the invariant set as a base for jumps
    HybridEnclosure flowable_set = invariant_set;
    // Preserve the existing inclusion initial IMPACT exclusion: an
    // already active impact needs direction evidence which this phase
    // does not compute. Do not generalize this limitation to URGENT or
    // PROGRESS, whose guards only constrain independent reset/flow choices.
    const bool inclusion_lower =
        semantics == Semantics::LOWER && this->system().inclusion(initial_set.location()) != nullptr;
    if (inclusion_lower) {
        for (const auto& entry: transitions) {
            if (entry.second.event_kind == EventKind::IMPACT &&
                !EvolutionDetail::lower_flow_predicate_certified(initial_set, entry.second)) {
                result.stop_reason = HybridEvolutionStopReason::NO_CONTINUATION;
                return;
            }
        }
    }

    // Source invariants were certified before any restriction. As in
    // main, decide each immediate reset independently from permission
    // to flow. An uncertain blocker is not a priority over another
    // whole-source certified reset.
    bool safely_flowable = true;

    // Compute possibly initially active events
    Set<DiscreteEvent> events = transitions.keys();
    for (Map<DiscreteEvent, TransitionData>::ConstIterator transition_iter = transitions.begin();
         transition_iter != transitions.end(); ++transition_iter) {
        DiscreteEvent event = transition_iter->first;
        const TransitionData& transition = transition_iter->second;
        // Assume that an impact cannot occur immediately after any other event.
        // This is true after the impact, since $L_{f}g$ changes sign.
        // After a different event, this is not so clear, though it should be
        // a modelling error for the set to intersect the interior of the guard
        // FIXME: Need to consider impact which really can occur immediately due to mapping to boundary.
        // TODO: The condition for an impact to occur is $L_{f}g>0$.
        //       Since this is now available, we should implement this!
        const auto policy = EvolutionDetail::transition_policy(transition.event_kind);
        // Keep the existing sufficient whole-source inactivity condition
        // for inclusion flow, without using it to veto a certified reset.
        if (inclusion_lower && policy.blocks_flow &&
            transition.event_kind != EventKind::INVARIANT &&
            !EvolutionDetail::lower_flow_predicate_certified(initial_set, transition))
            safely_flowable = false;
        if (policy.inspect_initial_activation) {
            const auto activation = EvolutionDetail::classify_initial_guard(invariant_set, transition);
            if (activation != EvolutionDetail::HybridInitialGuardActivation::EXCLUDED) {
                if (policy.resets_initially && EvolutionDetail::permits_initial_reset(activation, semantics)) {
                    HybridEnclosure immediate_jump_set = invariant_set;
                    EvolutionDetail::restrict_source_guard(
                        immediate_jump_set, event, transition.guard_function, transition.source_arguments);
                    if (!definitely(immediate_jump_set.is_empty())) {
                        // UPPER retains possible (including spurious) jumps.
                        // LOWER never selects only the guard-active part of a
                        // source whose whole activation has not been certified.
                        LOGGING_PRINTLN_AT(1, event << ": " << transition.event_kind << ", immediate");
                        result.record_reach(immediate_jump_set);
                        const bool admitted = EvolutionDetail::apply_admitted_transition_reset(
                            this->system(), immediate_jump_set, transition, semantics);
                        LOGGING_PRINTLN_AT(1, "immediate_jump_set=" << immediate_jump_set);
                        // Preserve the pre-reset reach contribution, but
                        // never publish an unproved LOWER target.
                        if (admitted) {
                            result.record_intermediate(immediate_jump_set);
                            const auto resolution = policy.blocks_flow &&
                                                            activation == EvolutionDetail::HybridInitialGuardActivation::FULL_SOURCE
                                                      ? HybridEvolutionTransitionResolution::FULL_SOURCE
                                                      : HybridEvolutionTransitionResolution::UNRESOLVED;
                            result.transition_to(immediate_jump_set, event, transition.event_kind, std::nullopt, resolution);
                        }
                    }
                }
                // The original closed starting-flow restriction is
                // g <= 0. For LOWER it must not select a possibly
                // witness-free child of the source. Certify the same
                // inequality on the unchanged source before keeping
                // the continuous alternative. The closed boundary
                // itself still goes to the native geometric handler.
                if (policy.blocks_flow) {
                    if (semantics == Semantics::LOWER &&
                        !definitely(invariant_set.range_of(transition.guard_function,
                                                           transition.source_arguments)
                                        .upper_bound() <= hybrid_zero))
                        safely_flowable = false;
                    flowable_set.new_invariant(event, transition.guard_function, transition.source_arguments);
                }
            }
        }
    }

    // Immediate certified resets are independent alternatives. Only
    // the continuous successor requires the starting-flow certificate.
    if ((semantics != Semantics::LOWER || safely_flowable) &&
        !definitely(flowable_set.is_empty())) {
        result.continue_with(flowable_set);
    }
}

ValidatedIntegrationStep
    HybridContinuousTimeEvolverBase<ValidatedTag>::
        _compute_integration_step(EffectiveVectorMultivariateFunction dynamic,
                                  const ExactBoxType& initial_box,
                                  const StepSizeType& maximum_step_size) const {
    LOGGING_SCOPE_CREATE;

    const IntegratorInterface& integrator = *this->_integrator_ptr;

    // The common step contract preserves adaptive error control and caps the
    // certified interval at the requested maximum.
    return integrator.step(ValidatedIntegrationRequest(
        dynamic, initial_box, suggest(maximum_step_size)));
}

Set<DiscreteEvent>
    HybridContinuousTimeEvolverBase<ValidatedTag>::
        _compute_active_events(const EffectiveVectorMultivariateFunction& dynamic,
                               const Map<DiscreteEvent, EffectiveScalarMultivariateFunction>& guards,
                               const ValidatedVectorMultivariateFunctionPatch& flow,
                               const HybridEnclosure& starting_set) const {
    return _compute_active_events(dynamic, guards, flow, starting_set, nullptr);
}

Set<DiscreteEvent> HybridContinuousTimeEvolverBase<ValidatedTag>::_compute_active_events(
    const EffectiveVectorMultivariateFunction& dynamic,
    const Map<DiscreteEvent, EffectiveScalarMultivariateFunction>& guards,
    const ValidatedVectorMultivariateFunctionPatch& flow,
    const HybridEnclosure& starting_set,
    const EvolutionDetail::HybridEquationGuardChart* chart) const {
    LOGGING_SCOPE_CREATE;
    Set<DiscreteEvent> events = guards.keys();
    Set<DiscreteEvent> active_events;
    HybridEnclosure reach_set = starting_set;
    UpperBoxType flow_bounds = flow.range();
    LOGGING_PRINTLN("flow_bounds=" << flow_bounds);
    auto layout = EnclosureFunctionArguments::STATE;
    if (chart) {
        // A mode may carry physical parameters bound by a previous mode
        // without using them in its own field or guard. The chart, not
        // the persistent binding, determines the current argument layout.
        layout = EvolutionDetail::equation_guard_chart_layout(
            starting_set.state_dimension(), flow.result_size());
        auto continuous = starting_set.continuous_set();
        const auto duration = this->function_factory().create_constant(
            starting_set.parameter_domain(), flow.domain()[flow.argument_size() - 1u].upper_bound());
        continuous.apply_parameter_reach_step(chart->physical_flow, duration, chart->initial_arguments);
        if (chart->native_step != nullptr)
            EvolutionDetail::retain_directional_reach_hull(continuous, *chart->native_step);
        reach_set.replace_continuous_set(continuous);
    } else {
        reach_set.apply_full_reach_step(flow);
    }
    LOGGING_PRINTLN_AT(1, "reach_set=" << reach_set);
    for (Set<DiscreteEvent>::Iterator event_iter = events.begin(); event_iter != events.end(); ++event_iter) {
        const DiscreteEvent event = *event_iter;
        const EffectiveScalarMultivariateFunction& guard_function = guards[event];
        EffectiveScalarMultivariateFunction flow_derivative = lie_derivative(guard_function, dynamic);
        LOGGING_PRINTLN_AT(1, "event=" << event << ", guard=" << guard_function << ", flow_derivative=" << flow_derivative);
        // First try a simple test based on the bounding box
        UpperIntervalType guard_range = chart ? reach_set.range_of(guard_function, layout)
                                              : apply(guard_function, reach_set.state_bounding_box());
        // For IMPACT events, also look at flow direction
        UpperIntervalType flow_derivative_range = chart ? reach_set.range_of(flow_derivative, layout)
                                                        : apply(flow_derivative, reach_set.state_bounding_box());
        LOGGING_PRINTLN_AT(1, "guard_range=" << guard_range << ", flow_derivative_range=" << flow_derivative_range);
        if (possibly(guard_range.upper_bound() >= hybrid_zero)) {
            // Now make a set containing the complement of the constraint,
            // and test for emptiness. If the set is empty, then the guard is
            // not satisfied anywhere.
            HybridEnclosure test_set = reach_set;
            test_set.new_activation(event, guard_function, layout);
            if (!definitely(test_set.is_empty())) {
                active_events.insert(*event_iter);
            }
        }
    }
    return active_events;
}

Map<DiscreteEvent, CrossingData>
    HybridContinuousTimeEvolverBase<ValidatedTag>::_compute_crossings(
        const Set<DiscreteEvent>& active_events, const EffectiveVectorMultivariateFunction& dynamic,
        const Map<DiscreteEvent, EffectiveScalarMultivariateFunction>& guards,
        const FlowFunctionModel& flow, const HybridEnclosure& initial_set) const {
    return EvolutionDetail::analyze_crossings(active_events, dynamic, guards, flow, initial_set, *this->_solver_ptr);
}

Void HybridContinuousTimeEvolverBase<ValidatedTag>::
    _recondition(HybridEnclosure& set) const {
    set.recondition();
}

Void HybridContinuousTimeEvolverBase<ValidatedTag>::
    _apply_reach_step(HybridEnclosure& set,
                      const ValidatedVectorMultivariateFunctionPatch& flow,
                      const TimingData& timing_data) const {
    set.apply_parameter_reach_step(flow, timing_data.parameter_dependent_evolution_time);
}

Void HybridContinuousTimeEvolverBase<ValidatedTag>::
    _apply_evolve_step(HybridEnclosure& set,
                       const ValidatedVectorMultivariateFunctionPatch& flow,
                       const TimingData& timing_data) const {
    _apply_evolve_step(set, flow, timing_data, set.state_function());
}

Void HybridContinuousTimeEvolverBase<ValidatedTag>::_apply_evolve_step(
    HybridEnclosure& set, const ValidatedVectorMultivariateFunctionPatch& flow,
    const TimingData& timing_data, const ValidatedVectorMultivariateFunctionPatch& arguments) const {
    auto continuous = set.continuous_set();
    switch (timing_data.step_kind) {
        case StepKind::CONSTANT_EVOLUTION_TIME:
        case StepKind::SPACE_DEPENDENT_EVOLUTION_TIME:
        case StepKind::TIME_DEPENDENT_EVOLUTION_TIME:
        case StepKind::SPACETIME_DEPENDENT_EVOLUTION_TIME:
        case StepKind::PARAMETER_DEPENDENT_EVOLUTION_TIME:
            continuous.apply_parameter_evolve_step(flow, timing_data.parameter_dependent_evolution_time, arguments);
            break;
        case StepKind::PARAMETER_DEPENDENT_FINISHING_TIME:
        case StepKind::SPACETIME_DEPENDENT_FINISHING_TIME:
        case StepKind::CONSTANT_FINISHING_TIME:
            continuous.apply_finishing_parameter_evolve_step(flow, timing_data.parameter_dependent_finishing_time, arguments);
            break;
        default:
            ARIADNE_FAIL_MSG("Unhandled step kind " << timing_data.step_kind);
    }
    set.replace_continuous_set(continuous);
}

Void HybridContinuousTimeEvolverBase<ValidatedTag>::
    _process_jumped_set(const HybridEnclosure& jumped_set,
                        const TerminationType& termination,
                        Semantics semantics,
                        HybridEvolutionStepResult& result) const {
    const Real final_time = termination.maximum_time();
    const Integer maximum_steps = termination.maximum_steps();
    const Set<DiscreteEvent>& terminating_events = termination.terminating_events();

    HybridEnclosure initial_set = jumped_set;
    LOGGING_PRINTLN_AT(1, "initial_set=" << initial_set);

    LOGGING_RUN_MUTED(auto time_range = initial_set.time_range());
    if (definitely(time_range.lower_bound() > final_time)) {
        // A state already beyond the requested horizon requires no step.
        // This is a normal terminal condition, not an evolution warning.
        LOGGING_PRINTLN_AT(1, "Jumped set beyond horizon: time=" << time_range
                                                                 << ", final_time=" << final_time);
        result.stop_reason = HybridEvolutionStopReason::PAST_HORIZON;
        return;
    }

    // Extract starting location
    const DiscreteLocation location = initial_set.location();

    // Cache dynamic and constraint functions
    LOGGING_RUN_AT(1, auto transitions = this->_extract_transitions(location));
    Set<DiscreteEvent> events = transitions.keys();

    LOGGING_PRINTLN_AT(1, "initial_set " << initial_set);
    LOGGING_PRINTLN_AT(2, "transitions=" << transitions);

    // An empty constrained source has an empty continuation. It does not
    // have to pass a whole-source guard or flow certificate first.
    if (definitely(initial_set.is_empty())) {
        result.stop_reason = HybridEvolutionStopReason::EMPTY;
        return;
    }

    // A terminal checkpoint requires no further flow or guard proof,
    // but it must still be a legal state of its declared mode. Likewise
    // an immediate reset cannot obtain a witness from an uncertified
    // invariant intersection. The sufficient whole-source certificate
    // is identical for every continuous numerical producer. Inconclusive
    // evidence is not a claim that the original source is impossible.
    if (semantics == Semantics::LOWER &&
        !EvolutionDetail::lower_location_invariants_certified(initial_set, transitions)) {
        result.stop_reason = HybridEvolutionStopReason::NO_CONTINUATION;
        return;
    }

    if (definitely(time_range.lower_bound() >= final_time)) {
        // At zero remaining horizon, no flow/guard continuation needs
        // certification. The LOWER source invariant proof is already
        // available; UPPER retains the existing necessary restrictions.
        // The closed horizon includes points at t=T, including a reset that
        // lands exactly there. Retain its invariant-valid slice before any
        // further continuous or discrete evolution.
        this->_apply_invariants(initial_set, transitions);
        result.stop_reason = HybridEvolutionStopReason::TIME_LIMIT;
        if (EvolutionDetail::restrict_to_final_time(initial_set, final_time)) {
            const bool whole_source_horizon = semantics == Semantics::LOWER && definitely(time_range.upper_bound() <= final_time);
            result.record_horizon_final(initial_set, final_time, whole_source_horizon);
        }
        return;
    }

    // Test if maximum number of steps has been exceeded; if so, the set should be discarded.
    // NOTE: We could also place a test for the maximum number of steps being reaches which computing jump sets
    // This is not done since the maximum_steps information is not passed to the _apply_evolution_step(...) method.
    if (initial_set.previous_events().size() >= maximum_steps) {
        LOGGING_PRINTLN_AT(2, "initial_set has undergone more than the maximum number of events (" << maximum_steps << ")");
        LOGGING_RUN_AT(1, this->_apply_invariants(initial_set, transitions));
        result.record_final(initial_set);
        result.stop_reason = HybridEvolutionStopReason::DISCRETE_LIMIT;
        return;
    }

    // Test if a terminating event has been reached.
    if (initial_set.previous_events().size() >= 1 && terminating_events.contains(initial_set.previous_events().back())) {
        LOGGING_PRINTLN_AT(2, "initial_set has undergone event " << initial_set.previous_events().back());
        LOGGING_RUN_AT(1, this->_apply_invariants(initial_set, transitions));
        result.record_final(initial_set);
        result.stop_reason = HybridEvolutionStopReason::TERMINATING_EVENT;
        return;
    }

    // Process the initially active events; cut out active points to leave initial flowable set.
    LOGGING_PRINTLN_AT(2, "initial_set has not reached the discrete termination condition");

    this->_process_starting_events(initial_set, transitions, semantics, result);
}

HybridEvolutionStepResult HybridContinuousTimeEvolverBase<ValidatedTag>::
    _process_working_set(const HybridEvolutionWorkItem& working_set,
                         const HybridTerminationCriterion& termination,
                         const Semantics& semantics,
                         const HybridEvolutionStatistics& statistics) const {
    LOGGING_SCOPE_CREATE;
    this->_validate_mode(working_set.enclosure.location(), semantics);
    HybridEvolutionStepResult result;
    switch (working_set.phase) {
        case HybridEvolutionPhase::PROCESS_STARTING_EVENTS:
            this->_process_jumped_set(working_set.enclosure, termination, semantics, result);
            break;
        case HybridEvolutionPhase::EVOLVE_CONTINUOUSLY:
            this->_log_summary(working_set.enclosure, statistics);
            if (configuration().coordinated_accuracy() || _uses_carried_continuation(working_set.enclosure.location()))
                this->_evolution_step_impl(working_set.enclosure, termination.maximum_time(), semantics, result,
                                           working_set.step_history, working_set.previous_carried_step, working_set.controller);
            else
                this->_evolution_step(working_set.enclosure, termination.maximum_time(), semantics, result,
                                      working_set.step_history);
            break;
        default:
            ARIADNE_FAIL_MSG("Unknown hybrid evolution processing phase");
    }
    if (result.successors.empty() && result.stop_reason == HybridEvolutionStopReason::NONE) {
        result.stop_reason = HybridEvolutionStopReason::NO_CONTINUATION;
    }
    return result;
}

Void HybridContinuousTimeEvolverBase<ValidatedTag>::
    _evolution_step(const HybridEnclosure& set,
                    const Real& final_time,
                    const Semantics& semantics,
                    HybridEvolutionStepResult& result,
                    std::optional<AdaptiveStepProposal> step_history) const {
    _evolution_step_impl(set, final_time, semantics, result, std::move(step_history), {}, {});
}

Void HybridContinuousTimeEvolverBase<ValidatedTag>::_evolution_step_impl(
    const HybridEnclosure& set, const Real& final_time, const Semantics& semantics,
    HybridEvolutionStepResult& result, std::optional<AdaptiveStepProposal> step_history,
    const std::shared_ptr<const ValidatedIntegrationStep>& previous,
    const std::shared_ptr<const CoordinatedIntegrationController>& accepted) const {
    HybridEnclosure starting_set = set;
    const auto& coordinated = configuration().coordinated_accuracy();
    if (coordinated || !configuration().enable_adaptive_step_proposal())
        step_history.reset();

    const DiscreteLocation& location = starting_set.location();
    const auto* inclusion = this->system().inclusion(location);
    this->_validate_mode(location, semantics);
    LOGGING_RUN_AT(1, auto transitions = this->_extract_transitions(location));

    LOGGING_PRINTLN_AT(1, "starting_set=" << starting_set);
    LOGGING_PRINTLN_AT(2, "starting_time=" << starting_set.time_function());
    if (definitely(starting_set.is_empty())) {
        LOGGING_PRINTLN_AT(1, "Empty starting_set " << starting_set);
        result.stop_reason = HybridEvolutionStopReason::EMPTY;
        return;
    }

    if (definitely(starting_set.time_range().lower_bound() >= final_time)) {
        // Equality at the closed horizon is normal, as is stopping a
        // branch already past it. Do not report either as a numerical error.
        LOGGING_PRINTLN_AT(1, "No continuous step at horizon: time="
                                  << starting_set.time_range() << ", final_time=" << final_time);
        result.stop_reason = HybridEvolutionStopReason::PAST_HORIZON;
        return;
    }

    // Compute the bounding box of the enclosure
    const ExactBoxType starting_bounding_box = cast_exact_box(starting_set.state_bounding_box());
    LOGGING_PRINTLN_AT(2, "starting_bounding_box=" << starting_bounding_box);

    const SizeType protected_parameters = starting_set.continuous_set().number_of_protected_parameters();
    // Allow the error axes introduced by reconditioning state, absolute time
    // and dwell time, so a structural step can actually relieve the pressure.
    const SizeType parameter_limit =
        (starting_set.continuous_set().configuration().reconditioning_num_blocks() + 1u) *
            starting_set.state_dimension() +
        protected_parameters + 2u;
    const bool parameter_pressure = inclusion != nullptr && starting_set.number_of_parameters() > parameter_limit;

    // Test to see if set requires reconditioning
    if (!coordinated && this->_configuration_ptr->enable_reconditioning() &&
        (parameter_pressure || possibly(norm(starting_set.state_function().errors()) > this->_configuration_ptr->maximum_spacial_error()) || possibly(starting_set.time_function().error() > this->_configuration_ptr->maximum_spacial_error()) || possibly(starting_set.continuous_set().dwell_time_function().error() > this->_configuration_ptr->maximum_spacial_error()))) {
        HybridEnclosure reconditioned_set = starting_set;
        this->_recondition(reconditioned_set);
        LOGGING_PRINTLN("RECONDITION location=" << location
                                                << " t=" << starting_set.time_range()
                                                << " parameters=" << starting_set.number_of_parameters()
                                                << "->" << reconditioned_set.number_of_parameters()
                                                << " radius=" << starting_set.continuous_set().radius()
                                                << "->" << reconditioned_set.continuous_set().radius()
                                                << " state_error=" << sup_norm(starting_set.state_function().errors())
                                                << "->" << sup_norm(reconditioned_set.state_function().errors())
                                                << " time_error=" << starting_set.time_function().error()
                                                << "->" << reconditioned_set.time_function().error());
        result.continue_with(reconditioned_set, HybridEvolutionSuccessorKind::RECONDITIONING);
        // A new numerical chart must not inherit its old step restriction.
        return;
    }

    // Handle a set that is too large, based on semantics
    if (possibly(starting_bounding_box.radius() > this->_configuration_ptr->maximum_enclosure_radius())) {
        if (semantics == Semantics::LOWER) {
            LOGGING_PRINTLN_AT(1, "Set too large, discarding");
            result.stop_reason = HybridEvolutionStopReason::LOWER_SIZE_LIMIT;
            return;
        }
    }

    const StepSizeType configured_step(configuration().maximum_step_size());
    if (!coordinated && configuration().enable_adaptive_step_proposal() && !step_history)
        step_history.emplace(configured_step);
    if (inclusion != nullptr) {
        this->_evolve_inclusion(starting_set, final_time, semantics, result, std::move(step_history), previous, accepted);
        return;
    }
    const bool standalone_carried = _uses_carried_continuation(location);
    const bool native_carried = static_cast<bool>(coordinated) || standalone_carried;
    const auto dimension = starting_set.state_dimension();
    const auto parameter_count = EvolutionDetail::hybrid_parameter_space(this->system(), location).dimension();
    const bool timed = this->system().time_variable(location).has_value();
    const bool clocked = timed || parameter_count != 0u;
    const auto field = this->system().dynamic_function(location);
    // Equation event analysis deliberately retains its look-ahead beyond
    // the horizon; timing selection restricts the published flow afterwards.
    const StepSizeType proposed_step = step_history ? step_history->propose(configured_step) : configured_step;
    const auto maximum_step = EvolutionDetail::limit_step_to_remaining_time(proposed_step, configured_step);

    const auto integration_domain = hull(starting_bounding_box,
                                         cast_exact_box(UpperBoxType(starting_set.state_function().range())));
    std::shared_ptr<CoordinatedIntegrationController> controller;
    const auto numerical = [&]() -> EvolutionDetail::AnchoredIntegrationStep {
        if (coordinated) {
            auto step = this->_compute_coordinated_step(starting_set, maximum_step, previous, accepted, controller);
            return {std::move(step), this->function_factory().create_identity(starting_set.parameter_domain())};
        }
        if (standalone_carried) {
            if (accepted)
                throw std::logic_error("Standalone carried continuation cannot inherit a coordinated controller");
            auto step = EvolutionDetail::compute_carried_equation_step(
                field, timed, parameter_count, starting_set.continuous_set(), previous.get(),
                StepSizeType(0u), maximum_step, *_native_integrator(location));
            return {std::move(step), this->function_factory().create_identity(starting_set.parameter_domain())};
        }
        if (clocked) {
            return EvolutionDetail::compute_clocked_equation_step(
                EvolutionDetail::prepare_equation_field(field, dimension, timed, parameter_count),
                starting_set.continuous_set(),
                starting_set.continuous_set().constant_parameter_function(parameter_count),
                maximum_step, *this->_integrator_ptr);
        }
        return {this->_compute_integration_step(field, integration_domain, maximum_step),
                starting_set.state_function()};
    }();
    const auto& step = numerical.step;
    // The field's declared conditioning layout must agree with the
    // producer. Numerical time origins and time-axis positions are
    // representation details normalized by the common chart adapter.
    if (!native_carried && !clocked && (step.has_explicit_time() || step.constant_parameter_domain().dimension() != 0u))
        throw std::invalid_argument("Hybrid event analysis requires an autonomous local state flow");
    if (!native_carried && clocked && (!step.has_explicit_time() || step.constant_parameter_domain().dimension() != parameter_count + 1u))
        throw std::invalid_argument("Hybrid event analysis requires the original clock and parameter conditioning coordinates");
    const auto dynamic = clocked
                           ? EvolutionDetail::clocked_crossing_field(field, dimension, timed, parameter_count)
                           : field;
    Map<DiscreteEvent, EffectiveScalarMultivariateFunction> guard_functions;
    for (const auto& entry: transitions) {
        const auto& transition = entry.second;
        guard_functions.insert(entry.first, clocked
                                                ? EvolutionDetail::clocked_crossing_guard(
                                                      transition.guard_function, dimension,
                                                      enclosure_has_time_argument(transition.source_arguments), parameter_count)
                                                : transition.guard_function);
    }
    LOGGING_PRINTLN_AT(1, "guards=" << guard_functions);

    // The geometric consumer is independent of the numerical producer.
    // A window already on the source parameters uses the very same chart
    // as coordinated continuation, even on the ordinary integrator path.
    struct WindowConsumption {
        bool unfiltered_full_step;
        bool advance_window;
    };
    const auto consume = [&](const HybridEnclosure& source, const ValidatedIntegrationStep& window,
                             const ValidatedVectorMultivariateFunctionPatch& arguments,
                             const StepSizeType& window_cap, bool carried, bool internal_window,
                             HybridEvolutionStepResult& publication) {
        const auto physical = carried
                                ? EvolutionDetail::carried_equation_reach(source.continuous_set(), window, window_cap)
                                : EvolutionDetail::local_equation_reach(source.continuous_set(), window, arguments, window_cap);
        const FlowFunctionModel flow_model([&]() {
            if (!clocked)
                return physical;
            if (!carried)
                return EvolutionDetail::clocked_crossing_flow(physical, this->function_factory(), parameter_count);
            const auto duration = physical.domain()[physical.argument_size() - 1u];
            const auto clock = embed(source.time_function(), duration) +
                               this->function_factory().create_coordinate(physical.domain(), source.number_of_parameters());
            // A clocked equation need not have trajectory-constant parameters.
            // Avoid embedding a zero-output Taylor map in that case.
            if (parameter_count == 0u)
                return join(physical, clock);
            const auto parameters = embed(source.continuous_set().constant_parameter_function(parameter_count), duration);
            return EvolutionDetail::clocked_crossing_flow(physical, clock, parameters);
        }());
        if (!carried && !clocked && (!subset(integration_domain, flow_model.space_domain()) || !subset(integration_domain, window.evolve_model().domain())))
            throw std::invalid_argument("Hybrid equation maps do not cover the autonomous integration domain");
        const EvolutionDetail::HybridEquationGuardChart chart{physical, arguments, static_cast<bool>(carried), &step};
        const bool use_chart = clocked || static_cast<bool>(carried);
        LOGGING_PRINTLN_AT(1, "flow_model.domain()=" << flow_model.domain() << " flow_model.range()=" << flow_model.range());

        // Compute possibly active events
        Set<DiscreteEvent> active_events = use_chart
                                             ? this->_compute_active_events(dynamic, guard_functions, flow_model, source, &chart)
                                             : this->_compute_active_events(dynamic, guard_functions, flow_model, source);
        if (!active_events.empty()) {
            Map<DiscreteEvent, EventKind> active_events_log_data;
            for (Set<DiscreteEvent>::ConstIterator event_iter = active_events.begin(); event_iter != active_events.end(); ++event_iter) {
                active_events_log_data.insert(*event_iter, transitions[*event_iter].event_kind);
            }
            LOGGING_PRINTLN_AT(1, "active_events: " << active_events_log_data);
        }

        // Compute the kind of crossing (increasing, convex, etc);
        Map<DiscreteEvent, CrossingData> crossings = use_chart
                                                       ? EvolutionDetail::analyze_crossings(active_events, dynamic, guard_functions, flow_model,
                                                                                            source, arguments, *this->_solver_ptr)
                                                       : this->_compute_crossings(active_events, dynamic, guard_functions, flow_model, source);
        // Crossing computation is read-only; prune conservative candidates here,
        // after iteration has finished, using the events that can actually cross.
        active_events = crossings.keys();
        LOGGING_PRINTLN_AT(1, "crossings=" << crossings);

        // Compute end conditions for flow
        const auto source_chart = carried
                                    ? (clocked ? join(join(source.state_function(), source.time_function()),
                                                      source.continuous_set().constant_parameter_function(parameter_count))
                                               : source.state_function())
                                    : this->function_factory().create_identity(flow_model.space_domain());
        const bool no_crossings = crossings.empty();
        TimingData timing_data = use_chart
                                   ? EvolutionDetail::estimate_hybrid_timing(
                                         Real(final_time), flow_model, crossings, transitions, source, physical,
                                         arguments, source_chart,
                                         dynamic, guard_functions, this->function_factory(), *this->_solver_ptr,
                                         ALLOW_CREEP, ALLOW_UNWIND)
                                   : this->_estimate_timing(active_events, Real(final_time), flow_model, crossings, transitions, source);
        LOGGING_PRINTLN_AT(1, "timing_data: " << timing_data);

        // A genuine geometric shortening (including clock creep/unwind)
        // cannot advance to the next native slab's fixed origin. Publish
        // its ordinary checkpoint and discard the unused certificate tail.
        const auto elapsed = timing_data.parameter_dependent_evolution_time.range();
        const FloatDP full(window.time_step(), dp);
        const bool full_duration = elapsed.lower_bound().raw() == full && elapsed.upper_bound().raw() == full;
        const bool advance_window = internal_window && full_duration &&
                                    timing_data.finishing_kind != FinishingKind::AT_FINAL_TIME;
        if (use_chart)
            this->_apply_evolution_step(source, window, flow_model, timing_data, crossings,
                                        dynamic, transitions, semantics, publication, &chart, advance_window);
        else
            this->_apply_evolution_step(source, window, flow_model, timing_data, crossings,
                                        dynamic, transitions, semantics, publication);
        return WindowConsumption{
            no_crossings && timing_data.finishing_kind == FinishingKind::BEFORE_FINAL_TIME && full_duration,
            advance_window};
    };

    bool unfiltered_full_step = false;
    const auto argument_count = numerical.arguments.result_size();
    const bool simple_chart = step.reach_models().size() == 1u && step.has_evolve_model() &&
                              step.reach_models().front().argument_size() == argument_count + 1u &&
                              step.evolve_model().argument_size() == argument_count;
    if (simple_chart) {
        unfiltered_full_step = consume(starting_set, step, numerical.arguments, maximum_step,
                                       native_carried, false, result)
                                   .unfiltered_full_step;
    } else {
        const auto windows = EvolutionDetail::equation_step_windows(
            starting_set.continuous_set(), step, numerical.arguments, maximum_step, native_carried);
        // Process a full numerical certificate transactionally. Internal
        // boundaries do not schedule new integrations or publish artificial
        // intermediate orbit points. Event/reset successors are independent.
        HybridEvolutionStepResult completed;
        List<HybridEnclosure> pending{starting_set};
        unfiltered_full_step = true;
        for (SizeType i = 0u; i != windows.size() && !pending.empty(); ++i) {
            const auto& window = windows[i];
            const bool internal_window = i + 1u != windows.size();
            List<HybridEnclosure> next;
            double processed = 0.0;
            for (const auto& source: pending) {
                HybridEvolutionStepResult publication;
                const auto arguments = this->function_factory().create_identity(source.parameter_domain());
                const auto consumed = consume(source, window, arguments, window.time_step(),
                                              true, internal_window, publication);
                unfiltered_full_step = unfiltered_full_step && consumed.unfiltered_full_step;
                processed = std::max(processed, publication.continuous_evolution_time);
                // LOWER may not select a witness from an uncertain filtered
                // prefix. Reuse the existing whole-tube flow certificate
                // before transferring an internally guarded continuation.
                bool prefix_certified = true;
                if (consumed.advance_window && semantics == Semantics::LOWER && !consumed.unfiltered_full_step) {
                    const auto applied = EvolutionDetail::apply_integration_step(
                        source.continuous_set(), window, EvolutionDetail::IntegrationStepCoordinates::PARAMETERS, semantics);
                    prefix_certified = EvolutionDetail::lower_flow_step_certified(source, applied, transitions) &&
                                       definitely(apply(applied.evolved.time_function(), applied.evolved.reduced_domain()).upper_bound() <= final_time);
                }
                const auto contribution_offset = completed.contributions.size();
                for (auto& final: publication.horizon_finals) {
                    final.contribution_ordinal += contribution_offset;
                    completed.horizon_finals.push_back(std::move(final));
                }
                for (auto& contribution: publication.contributions)
                    completed.contributions.push_back(std::move(contribution));
                for (auto& successor: publication.successors) {
                    if (consumed.advance_window && successor.kind == HybridEvolutionSuccessorKind::CONTINUATION) {
                        if (prefix_certified)
                            next.append(std::move(successor.work.enclosure));
                    } else {
                        completed.successors.push_back(std::move(successor));
                    }
                }
                if (publication.stop_reason == HybridEvolutionStopReason::TIME_LIMIT)
                    completed.stop_reason = HybridEvolutionStopReason::TIME_LIMIT;
            }
            completed.continuous_evolution_time += processed;
            pending = std::move(next);
            if (internal_window && pending.size() != 1u)
                unfiltered_full_step = false;
        }
        if (!completed.successors.empty())
            completed.stop_reason = HybridEvolutionStopReason::NONE;
        result = std::move(completed);
    }
    if (native_carried) {
        // Only the original accepted numerical step can be carried across
        // work items, never an intermediate processing-window certificate.
        if (unfiltered_full_step) {
            const auto native_step = std::make_shared<ValidatedIntegrationStep>(step);
            for (auto& successor: result.successors) {
                if (successor.kind == HybridEvolutionSuccessorKind::CONTINUATION &&
                    successor.work.enclosure.parameter_domain() == starting_set.parameter_domain() &&
                    step.evolve_model().domain() == successor.work.enclosure.parameter_domain()) {
                    successor.work.previous_carried_step = native_step;
                    successor.work.controller = controller;
                }
            }
        }
    }
    if (!coordinated)
        carry_step_history(result, std::move(step_history), configured_step, maximum_step, step.time_step());
}

Void HybridContinuousTimeEvolverBase<ValidatedTag>::_evolve_inclusion(
    const HybridEnclosure& initial, const Real& final_time,
    Semantics semantics, HybridEvolutionStepResult& result,
    std::optional<AdaptiveStepProposal> step_history,
    const std::shared_ptr<const ValidatedIntegrationStep>& previous,
    const std::shared_ptr<const CoordinatedIntegrationController>& accepted) const {
    const auto& inclusion = *this->system().inclusion(initial.location());
    const auto& coordinated = configuration().coordinated_accuracy();
    const bool standalone_carried = _uses_carried_continuation(initial.location());
    const bool native_carried = static_cast<bool>(coordinated) || standalone_carried;
    HybridEnclosure starting_set = initial;
    // Both semantics use the same inclusion field and structured
    // numerical map. UPPER may additionally construct outer jump
    // candidates; LOWER transports the uninterrupted actual behavior
    // without fabricating jumps from outer guard intersections.
    const auto transitions = this->_extract_transitions(initial.location());
    const auto horizon = FloatDPBounds(final_time, dp);
    const StepSizeType remaining = StepSizeType(
                                       semantics == Semantics::LOWER ? horizon.lower_raw() : horizon.upper_raw()) -
                                   StepSizeType(initial.time_range().lower_bound().raw());
    const StepSizeType configured_step(this->configuration().maximum_step_size());
    const StepSizeType proposed_step = step_history ? step_history->propose(remaining) : configured_step;
    const auto maximum_step = EvolutionDetail::limit_step_to_remaining_time(proposed_step, remaining);
    std::shared_ptr<CoordinatedIntegrationController> controller;
    // Both numerical paths retain the physical clock and parameter maps.
    const auto numerical = [&]() -> EvolutionDetail::AnchoredIntegrationStep {
        if (coordinated) {
            auto step = this->_compute_coordinated_step(starting_set, maximum_step, previous, accepted, controller);
            return {std::move(step), this->function_factory().create_identity(starting_set.parameter_domain())};
        }
        if (standalone_carried) {
            if (accepted)
                throw std::logic_error("Standalone carried continuation cannot inherit a coordinated controller");
            auto continuous = starting_set.continuous_set();
            auto step = EvolutionDetail::compute_carried_inclusion_step(
                inclusion, continuous, previous.get(), maximum_step, *_native_integrator(initial.location()));
            return {std::move(step), this->function_factory().create_identity(starting_set.parameter_domain())};
        }
        const auto& source = starting_set.continuous_set();
        const auto parameters = source.constant_parameter_function(inclusion.parameter_space().dimension());
        if (inclusion.has_explicit_time()) {
            return this->_inclusion_integrator_ptr
                     ? EvolutionDetail::compute_clocked_inclusion_step(inclusion, source, parameters, maximum_step, *this->_inclusion_integrator_ptr)
                     : EvolutionDetail::compute_clocked_inclusion_step(inclusion, source, parameters, maximum_step, *this->_taylor_inclusion_integrator_ptr);
        }
        const auto step = this->_inclusion_integrator_ptr
                            ? EvolutionDetail::compute_inclusion_step(inclusion, source, parameters, StepSizeType(0u), maximum_step, *this->_inclusion_integrator_ptr)
                            : EvolutionDetail::compute_inclusion_step(inclusion, source, parameters, StepSizeType(0u), maximum_step, *this->_taylor_inclusion_integrator_ptr);
        return {step, join(source.state_function(), parameters)};
    }();
    const auto& step = numerical.step;
    // Both methods enclose the original inclusion flow with structured maps.
    // LOWER retains an OUTER enclosure of the incoming reachable subset,
    // not an INNER approximation. The existing full-tube event proof decides
    // whether the subset can be published as a legal hybrid continuation.
    const auto& source = starting_set.continuous_set();
    // Fresh inclusion input axes remain on their respective reach and
    // independent endpoint charts. Never use the equation suffix abstraction.
    const auto applied = native_carried
                           ? EvolutionDetail::apply_integration_step(source, step, EvolutionDetail::IntegrationStepCoordinates::PARAMETERS, semantics)
                           : EvolutionDetail::apply_integration_step(source, step, numerical.arguments, semantics);
    const double processed_time = std::min(step.time_step().get_d(), remaining.get_d());
    if (semantics == Semantics::LOWER) {
        if (!EvolutionDetail::publish_lower_certified_step(
                this->system(), starting_set, applied, transitions, final_time, processed_time, result))
            // Failed certification is not a model error or a horizon state.
            result.stop_reason = HybridEvolutionStopReason::NO_CONTINUATION;
    } else {
        result = EvolutionDetail::publish_outer_step(
            starting_set, applied, transitions, final_time, processed_time);
    }
    if (native_carried) {
        // Only a single, uninterrupted, unfiltered full endpoint can
        // inherit the numerical continuation. Its chart may have grown
        // with fresh input axes; compare with the independent native endpoint,
        // not with the prepared source domain.
        if (result.successors.size() == 1u &&
            EvolutionDetail::lower_flow_step_certified(starting_set, applied, transitions) &&
            definitely(apply(applied.evolved.time_function(), applied.evolved.reduced_domain()).upper_bound() < final_time)) {
            auto& successor = result.successors.front();
            const auto& endpoint = successor.work.enclosure.continuous_set();
            if (successor.kind == HybridEvolutionSuccessorKind::CONTINUATION &&
                endpoint.parameter_domain() == step.evolve_model().domain() &&
                endpoint.reduced_domain() == applied.evolved.reduced_domain() &&
                endpoint.number_of_constraints() == applied.evolved.number_of_constraints()) {
                successor.work.previous_carried_step = std::make_shared<ValidatedIntegrationStep>(step);
                successor.work.controller = controller;
            }
        }
    }
    if (!coordinated)
        carry_step_history(result, std::move(step_history), configured_step, maximum_step, step.time_step());
}

Void HybridContinuousTimeEvolverBase<ValidatedTag>::
    _apply_evolution_step(const HybridEnclosure& starting_set,
                          const ValidatedIntegrationStep& step,
                          const ValidatedVectorMultivariateFunctionPatch& flow,
                          const TimingData& timing_data,
                          const Map<DiscreteEvent, CrossingData>& crossings,
                          const EffectiveVectorMultivariateFunction& dynamic,
                          const Map<DiscreteEvent, TransitionData>& transitions,
                          const Semantics& semantics,
                          HybridEvolutionStepResult& result) const {
    _apply_evolution_step(starting_set, step, flow, timing_data, crossings,
                          dynamic, transitions, semantics, result, nullptr);
}

Void HybridContinuousTimeEvolverBase<ValidatedTag>::_apply_evolution_step(
    const HybridEnclosure& starting_set, const ValidatedIntegrationStep& step,
    const ValidatedVectorMultivariateFunctionPatch& flow, const TimingData& timing_data,
    const Map<DiscreteEvent, CrossingData>& crossings,
    const EffectiveVectorMultivariateFunction& dynamic,
    const Map<DiscreteEvent, TransitionData>& transitions, const Semantics& semantics,
    HybridEvolutionStepResult& result, const EvolutionDetail::HybridEquationGuardChart* chart, bool internal_window) const {
    LOGGING_SCOPE_CREATE;

    // The sole caller, _evolution_step, has already rejected an empty set.
    // Flow/crossing/timing estimation does not mutate starting_set.
    EvolutionStepData _step_data;

    // Compute events enabling transitions and events blocking continuous evolution
    Set<DiscreteEvent> active_events = crossings.keys();
    Set<DiscreteEvent> activating_events = intersection(Ariadne::activating_events(transitions), active_events);
    Set<DiscreteEvent> blocking_events = intersection(Ariadne::blocking_events(transitions), active_events);

    LOGGING_PRINTLN("activating_events=" << activating_events);
    LOGGING_PRINTLN("blocking_events=" << blocking_events);

    const ValidatedScalarMultivariateFunctionPatch evolve_step_time = timing_data.parameter_dependent_evolution_time;
    const ValidatedScalarMultivariateFunctionPatch reach_step_time = embed(starting_set.parameter_domain(), timing_data.evolution_time_coordinate);

    LOGGING_PRINTLN_AT(1, "evolve_step_time=" << evolve_step_time << "\n")
    LOGGING_PRINTLN_AT(1, "reach_step_time=" << reach_step_time << "\n")

    // An outer source cannot select a LOWER witness by slicing at the
    // final horizon, even when its arrival time is exact. Uncertainty
    // in the state or fixed parameters can also straddle that horizon.
    // Use the existing correlated first-entry and final elapsed maps.
    Set<DiscreteEvent> horizon_uncertified_jumps;
    bool horizon_endpoint_certified = true;
    if (semantics == Semantics::LOWER &&
        timing_data.finishing_kind == FinishingKind::AT_FINAL_TIME) {
        const auto& arguments = chart ? chart->initial_arguments : starting_set.state_function();
        for (const auto& event: blocking_events) {
            const auto* entry = crossings[event].crossing_time();
            if (!entry)
                continue;
            const auto contact_minus_horizon = unchecked_compose(entry->time(), arguments) - evolve_step_time;
            const auto bounds = apply(contact_minus_horizon, starting_set.continuous_set().reduced_domain());
            if (!definitely(bounds.lower_bound() >= hybrid_zero))
                horizon_endpoint_certified = false;
            if (!definitely(bounds.upper_bound() <= hybrid_zero))
                horizon_uncertified_jumps.insert(event);
        }
    }

    // Compute the reach and evolve sets, without introducing bounds due to the final time.
    List<HybridEnclosure> reach_sets = {starting_set};
    List<HybridEnclosure> evolve_sets = {starting_set};

    const auto elapsed = timing_data.parameter_dependent_evolution_time.range();
    const FloatDP full_duration(step.time_step(), dp);
    const bool unrestricted_clocked_lower = chart && semantics == Semantics::LOWER && crossings.empty();
    const bool independent_endpoint = (semantics == Semantics::UPPER || unrestricted_clocked_lower) &&
                                      elapsed.lower_bound().raw() == full_duration && elapsed.upper_bound().raw() == full_duration;
    if (independent_endpoint) {
        // At the certified endpoint use its independent map, rather than a
        // slice of a possibly wider tube. With no crossings, the same
        // endpoint transports the clocked LOWER witness without filtering.
        // Preserve hybrid labels and history.
        const auto applied = chart && chart->carried
                               ? EvolutionDetail::apply_integration_step(starting_set.continuous_set(), step,
                                                                         EvolutionDetail::IntegrationStepCoordinates::PARAMETERS, semantics)
                               : (chart ? EvolutionDetail::apply_integration_step(starting_set.continuous_set(), step,
                                                                                  chart->initial_arguments, semantics)
                                        : EvolutionDetail::apply_integration_step(starting_set.continuous_set(), step,
                                                                                  EvolutionDetail::IntegrationStepCoordinates::STATE, semantics));
        reach_sets.front().replace_continuous_set(applied.reach.front());
        evolve_sets.front().replace_continuous_set(applied.evolved);
        if (timing_data.finishing_kind == FinishingKind::AT_FINAL_TIME) {
            evolve_sets.front().set_time(timing_data.final_time);
        }
    } else {
        // Event-limited or parameter-dependent stopping times lie within the
        // tube; the endpoint certificate only covers the complete duration.
        if (chart) {
            auto continuous = starting_set.continuous_set();
            continuous.apply_parameter_reach_step(chart->physical_flow,
                                                  timing_data.parameter_dependent_evolution_time, chart->initial_arguments);
            reach_sets.front().replace_continuous_set(continuous);
            _apply_evolve_step(evolve_sets.front(), chart->physical_flow, timing_data, chart->initial_arguments);
        } else {
            _apply_reach_step(reach_sets.front(), flow, timing_data);
            _apply_evolve_step(evolve_sets.front(), flow, timing_data);
        }
    }

    // A derived window or a shortened endpoint has no independent native
    // directional endpoint of its own. Use the original reach hull, except
    // at the final full window where the original endpoint is certified.
    // Direct full steps already attached their precise slab/endpoint bounds.
    if (chart && chart->native_step != nullptr &&
        (!independent_endpoint || chart->native_step != &step)) {
        auto reach = reach_sets.front().continuous_set();
        EvolutionDetail::retain_directional_reach_hull(reach, *chart->native_step);
        reach_sets.front().replace_continuous_set(reach);
        auto evolved = evolve_sets.front().continuous_set();
        if (independent_endpoint && !internal_window)
            EvolutionDetail::retain_directional_bounds(evolved, *chart->native_step, std::nullopt);
        else
            EvolutionDetail::retain_directional_reach_hull(evolved, *chart->native_step);
        evolve_sets.front().replace_continuous_set(evolved);
    }

    // This one continuous computation can publish several outputs or successors.
    // Credit its elapsed flow span once; structural steps never reach this path.
    const double flow_duration = timing_data.parameter_dependent_evolution_time.range().upper_bound().raw().get_d();
    const double remaining_duration = timing_data.final_time.get_d() - starting_set.time_range().lower_bound().get_d();
    result.continuous_evolution_time = std::max(0.0, std::min(flow_duration, remaining_duration));

    LOGGING_PRINTLN_AT(1, "flow_reach_set=" << reach_sets.front() << "\n")
    LOGGING_PRINTLN_AT(1, "flow_evolve_set=" << evolve_sets.front() << "\n")

    // A rounded LOWER endpoint needs a whole-source continuation
    // certificate, not merely an endpoint surviving outer restrictions.
    // Certify the elapsed map inside the accepted flow domain and every
    // blocking predicate on the original tube, before applying guards.
    bool lower_horizon_continuation = semantics == Semantics::LOWER && horizon_endpoint_certified &&
                                      timing_data.finishing_kind == FinishingKind::AT_FINAL_TIME &&
                                      subset(cast_exact_interval(elapsed), timing_data.evolution_time_domain);
    if (lower_horizon_continuation) {
        for (const auto& reach: reach_sets) {
            for (const auto& entry: transitions) {
                if (!EvolutionDetail::lower_flow_predicate_certified(reach, entry.second))
                    lower_horizon_continuation = false;
            }
        }
    }

    // Apply constraints on reach and evolve sets due to invariants and urgent guards
    for (Set<DiscreteEvent>::ConstIterator event_iter = blocking_events.begin();
         event_iter != blocking_events.end(); ++event_iter) {
        const TransitionData& transition_data = transitions[*event_iter];
        const CrossingData& crossing_data = crossings[*event_iter];

        const EvolutionDetail::HybridGuardContext context{
            starting_set, flow, transition_data, crossing_data, semantics, this->function_factory(), chart};
        EvolutionDetail::apply_flow_guard(reach_sets, context, reach_step_time);
        if (!EvolutionDetail::defer_endpoint_guard(crossing_data)) {
            EvolutionDetail::apply_flow_guard(evolve_sets, context, evolve_step_time);
        }
    }

    // Every endpoint is coupled to its pre-deferred continuation checkpoint.
    // Deferred constraints modify only the reported component.
    auto endpoint_branches = EvolutionDetail::pair_endpoint_branches(evolve_sets);
    for (Set<DiscreteEvent>::ConstIterator event_iter = blocking_events.begin();
         event_iter != blocking_events.end(); ++event_iter) {
        const TransitionData& transition_data = transitions[*event_iter];
        const CrossingData& crossing_data = crossings[*event_iter];
        if (EvolutionDetail::defer_endpoint_guard(crossing_data)) {
            const EvolutionDetail::HybridGuardContext context{
                starting_set, flow, transition_data, crossing_data, semantics, this->function_factory(), chart};
            EvolutionDetail::restrict_reported_endpoints(endpoint_branches, context, evolve_step_time);
        }
    }

    // Retain the certified reach prefix and independent jump alternatives,
    // but do not claim a horizon endpoint selected from uncertain arrivals.
    if (!horizon_endpoint_certified)
        endpoint_branches.clear();

    // Publish continuous contributions before transitions and their resets.
    const auto publication = EvolutionDetail::publish_step_contributions(
        reach_sets, endpoint_branches, timing_data, result, internal_window,
        semantics == Semantics::UPPER ? &starting_set.time_function() : nullptr, lower_horizon_continuation);
    _step_data.progress = publication.progress;
    _step_data.finishing = publication.finishing;

    LOGGING_PRINTLN("Computing jump sets");

    // Compute jump sets
    for (Set<DiscreteEvent>::ConstIterator event_iter = activating_events.begin();
         event_iter != activating_events.end(); ++event_iter) {
        DiscreteEvent event = *event_iter;
        if (horizon_uncertified_jumps.contains(event))
            continue;

        // The native first-entry constraint is elapsed_a <= elapsed_b.
        // For LOWER, applying that constraint to an outer source does
        // not prove that the incoming reached subset satisfies it.
        // As in the original guard loop, all blocking events can
        // constrain a mandatory contact. When both have implicit maps,
        // certify their correlated ordering on the unchanged source.
        if (semantics == Semantics::LOWER &&
            EvolutionDetail::transition_policy(transitions[event].event_kind).blocks_flow &&
            crossings[event].crossing_time() != nullptr) {
            const auto& arguments = chart ? chart->initial_arguments : starting_set.state_function();
            const auto candidate_entry_time = unchecked_compose(crossings[event].crossing_time()->time(), arguments);
            bool unmasked = true;
            for (const auto& other: blocking_events) {
                if (other == event)
                    continue;
                const auto* entry = crossings[other].crossing_time();
                if (entry == nullptr)
                    continue; // Existing non-implicit geometry is audited separately.
                const auto difference = candidate_entry_time - unchecked_compose(entry->time(), arguments);
                const auto bounds = apply(difference, starting_set.continuous_set().reduced_domain());
                if (!definitely(bounds.upper_bound() <= hybrid_zero)) {
                    unmasked = false;
                    break;
                }
            }
            if (!unmasked)
                continue;
        }

        // Compute active set
        const EvolutionDetail::HybridGuardContext context{
            starting_set, flow, transitions[event], crossings[event], semantics, this->function_factory(), chart};
        auto candidate = EvolutionDetail::make_jump_candidate(context, dynamic, timing_data);
        List<HybridEnclosure> jump_sets{std::move(candidate.enclosure)};
        const auto jump_step_time = std::move(candidate.elapsed_time);

        // Apply maximum time bound, as this will be applied after the next flow step
        for (List<HybridEnclosure>::Iterator jump_set_iter = jump_sets.begin(); jump_set_iter != jump_sets.end(); ++jump_set_iter) {
            HybridEnclosure& _jump_set = *jump_set_iter;
            if (possibly(_jump_set.time_range().upper_bound() > timing_data.final_time)) {
                _jump_set.bound_time(timing_data.final_time);
                if (definitely(not _jump_set.is_empty())) {
                    ARIADNE_WARN("Explicitly bounding time in jump set");
                }
            }
        }

        LOGGING_PRINTLN_AT(1, "Applying guard to jump sets");
        // Apply blocking conditions for other active events
        for (Set<DiscreteEvent>::ConstIterator other_event_iter = blocking_events.begin();
             other_event_iter != blocking_events.end(); ++other_event_iter) {
            LOGGING_PRINTLN_AT(2, "jump_sets.size()=" << jump_sets.size());
            DiscreteEvent other_event = *other_event_iter;
            if (other_event != event) {
                const TransitionData& other_transition_data = transitions[other_event];
                const CrossingData& other_crossing_data = crossings[other_event];
                const EvolutionDetail::HybridGuardContext other_context{
                    starting_set, flow, other_transition_data, other_crossing_data, semantics, this->function_factory(), chart};
                EvolutionDetail::apply_flow_guard(jump_sets, other_context, jump_step_time);
            }
        }

        LOGGING_PRINTLN_AT(1, event << ": " << transitions[event].event_kind << ", " << crossings[event].summary());
        // Apply reset
        for (List<HybridEnclosure>::Iterator jump_set_iter = jump_sets.begin(); jump_set_iter != jump_sets.end(); ++jump_set_iter) {
            HybridEnclosure& _jump_set = *jump_set_iter;
            if (!definitely(_jump_set.is_empty())) {
                const DiscreteLocation& target = transitions[event].target;
                LOGGING_PRINTLN_AT(2, "target=" << target << ", auxiliary_space=" << this->system().continuous_auxiliary_space(target) << ", auxiliary_function=" << this->system().auxiliary_function(target));
                const TransitionData& transition = transitions[event];
                if (!EvolutionDetail::apply_admitted_transition_reset(
                        this->system(), _jump_set, transition, semantics))
                    continue;
                result.transition_to(_jump_set, event, transition.event_kind, crossings[event].summary());
                _step_data.events.insert(event);
                LOGGING_PRINTLN_AT(1, "jump_set=" << _jump_set);
            }
        }
    }

    if (result.successors.empty() && _step_data.finishing) {
        result.stop_reason = HybridEvolutionStopReason::TIME_LIMIT;
    }
    if (_step_data.finishing || !_step_data.progress || !_step_data.events.empty()) {
        LOGGING_PRINTLN_AT(2, timing_data.finishing_kind << " " << _step_data.events << (_step_data.progress ? " progress" : " no progress"));
    }
}

TimingData
    HybridContinuousTimeEvolverBase<ValidatedTag>::
        _estimate_timing(Set<DiscreteEvent>&,
                         Real final_time,
                         const FlowFunctionModel& flow,
                         Map<DiscreteEvent, CrossingData>&,
                         const Map<DiscreteEvent, TransitionData>&,
                         const HybridEnclosure& initial_set) const {
    // Compute the evolution time for the given step.
    LOGGING_SCOPE_CREATE;
    const StepSizeType step_size = static_cast<StepSizeType>(flow.domain()[flow.domain().size() - 1].upper_bound());
    TimingData result;
    result.step_kind = StepKind::CONSTANT_EVOLUTION_TIME;
    result.finishing_kind = FinishingKind::STRADDLE_FINAL_TIME;
    result.step_size = step_size;
    result.final_time = final_time;
    result.evolution_time_domain = ExactIntervalType(0, step_size);
    result.evolution_time_coordinate = this->function_factory().create_coordinate({result.evolution_time_domain}, 0u);
    result.parameter_dependent_evolution_time = this->function_factory().create_constant(initial_set.parameter_domain(), result.step_size);
    LOGGING_PRINTLN("timing_data=" << result);
    return result;
}

HybridContinuousTimeEvolverBaseConfiguration<ValidatedTag>::HybridContinuousTimeEvolverBaseConfiguration(HybridContinuousTimeEvolverBase<ValidatedTag>& evolver)
    : _evolver(evolver) {
    set_flow_accuracy(1e-5);
    set_maximum_step_size(1.0);
    set_maximum_enclosure_radius(100.0);
    set_maximum_spacial_error(1e-2);
    set_enable_reconditioning(true);
}

Void HybridContinuousTimeEvolverBaseConfiguration<ValidatedTag>::set_flow_accuracy(const ApproximateRealType value) {
    _evolver._integrator_ptr = std::shared_ptr<GradedTaylorSeriesIntegrator>(new GradedTaylorSeriesIntegrator(StepMaximumError(cast_exact(value))));
    _flow_accuracy = cast_exact(value);
}

OutputStream&
    HybridContinuousTimeEvolverBaseConfiguration<ValidatedTag>::_write(OutputStream& os) const {
    os << "HybridContinuousTimeEvolverBaseConfiguration<ValidatedTag>"
       << "(\n  flow_accuracy=" << flow_accuracy()
       << ",\n  maximum_step_size=" << maximum_step_size()
       << ",\n  enable_adaptive_step_proposal=" << enable_adaptive_step_proposal()
       << ",\n  initial_subdivision_depth=" << initial_subdivision_depth()
       << ",\n  maximum_enclosure_radius=" << maximum_enclosure_radius()
       << ",\n  maximum_spacial_error=" << maximum_spacial_error()
       << ",\n  enable_reconditioning=" << enable_reconditioning()
       << "\n)";
    return os;
}

HybridContinuousTimeEvolver<ValidatedTag>::HybridContinuousTimeEvolver(const SystemType& system)
    : HybridContinuousTimeEvolverBase<ValidatedTag>(system) {
    this->_configuration_ptr.reset(new HybridContinuousTimeEvolverConfiguration<ValidatedTag>(*this));
}

HybridContinuousTimeEvolver<ValidatedTag>::HybridContinuousTimeEvolver(
    const SystemType& system,
    const FunctionFactoryType& factory)
    : HybridContinuousTimeEvolverBase<ValidatedTag>(system, factory) {
    this->_configuration_ptr.reset(new HybridContinuousTimeEvolverConfiguration<ValidatedTag>(*this));
}

HybridContinuousTimeEvolver<ValidatedTag>::HybridContinuousTimeEvolver(const HybridContinuousTimeEvolver<ValidatedTag>& other)
    : HybridContinuousTimeEvolverBase<ValidatedTag>(other.system(), other.function_factory()) {
    this->_copy_configuration_from(other);
}

HybridContinuousTimeEvolver<ValidatedTag>& HybridContinuousTimeEvolver<ValidatedTag>::operator=(const HybridContinuousTimeEvolver<ValidatedTag>& other) {
    if (this != &other) {
        this->_sys_ptr.reset(other.system().clone());
        this->set_function_factory(other.function_factory());
        this->_copy_configuration_from(other);
    }
    return *this;
}

Void HybridContinuousTimeEvolver<ValidatedTag>::_copy_configuration_from(const HybridContinuousTimeEvolver<ValidatedTag>& other) {
    // The configuration stores its owning evolver by reference. Rebuild that
    // relationship so copies remain independent and outlive the original.
    auto integrator = std::shared_ptr<IntegratorInterface>(other._integrator_ptr->clone());
    auto solver = std::shared_ptr<EquationSolverInterface>(other._solver_ptr->clone());
    this->_configuration_ptr.reset(new HybridContinuousTimeEvolverConfiguration<ValidatedTag>(*this));
    const auto& source = other.configuration();
    auto& target = this->configuration();
    target.set_flow_accuracy(source.flow_accuracy());
    target.set_maximum_step_size(source.maximum_step_size());
    target.set_enable_adaptive_step_proposal(source.enable_adaptive_step_proposal());
    if (source.coordinated_accuracy())
        target.set_coordinated_accuracy(*source.coordinated_accuracy());
    target.set_maximum_reconditioning_parameters(source.maximum_reconditioning_parameters());
    target.set_maximum_enclosure_radius(source.maximum_enclosure_radius());
    target.set_initial_subdivision_depth(source.initial_subdivision_depth());
    target.set_maximum_spacial_error(source.maximum_spacial_error());
    target.set_enable_reconditioning(source.enable_reconditioning());
    this->_integrator_ptr = std::move(integrator);
    this->_inclusion_integrator_ptr = other._inclusion_integrator_ptr;
    this->_taylor_inclusion_integrator_ptr = other._taylor_inclusion_integrator_ptr;
    this->_solver_ptr = std::move(solver);
    this->ALLOW_CREEP = other.ALLOW_CREEP;
    this->ALLOW_UNWIND = other.ALLOW_UNWIND;
}

TimingData
    HybridContinuousTimeEvolver<ValidatedTag>::
        _estimate_timing(Set<DiscreteEvent>&,
                         Real final_time,
                         const FlowFunctionModel& flow,
                         Map<DiscreteEvent, CrossingData>& crossings,
                         const Map<DiscreteEvent, TransitionData>& transitions,
                         const HybridEnclosure& initial_set) const {
    return EvolutionDetail::estimate_hybrid_timing(
        final_time, flow, crossings, transitions, initial_set, this->system(),
        this->function_factory(), *this->_solver_ptr, ALLOW_CREEP, ALLOW_UNWIND);
}

HybridContinuousTimeEvolverConfiguration<ValidatedTag>::HybridContinuousTimeEvolverConfiguration(HybridContinuousTimeEvolver<ValidatedTag>& evolver)
    : HybridContinuousTimeEvolverBaseConfiguration<ValidatedTag>(evolver) {
}

HybridContinuousTimeEvolverFactory<ValidatedTag>::HybridContinuousTimeEvolverFactory()
    : HybridContinuousTimeEvolverFactory<ValidatedTag>(ValidatedFunctionPatchFactory(make_taylor_function_patch_factory())) {
}

HybridContinuousTimeEvolverFactory<ValidatedTag>::HybridContinuousTimeEvolverFactory(const ValidatedFunctionPatchFactory& factory)
    : _function_factory_ptr(factory.managed_pointer()) {
}

HybridContinuousTimeEvolver<ValidatedTag>*
    HybridContinuousTimeEvolverFactory<ValidatedTag>::create(const ContinuousTimeHybridAutomatonInterface& system) const {
    return new HybridContinuousTimeEvolver<ValidatedTag>(system, ValidatedFunctionPatchFactory(_function_factory_ptr));
}

} // namespace Ariadne
