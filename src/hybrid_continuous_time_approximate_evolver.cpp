/***************************************************************************
 *            hybrid_continuous_time_approximate_evolver.cpp
 *
 *  Copyright  2008-20  Luca Geretti, Mirko Albanese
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

/** @file src/hybrid_continuous_time_approximate_evolver.cpp
 *  @brief Implement hybrid evolver operations.
 */

#include "evolution/hybrid_continuous_time_approximate_evolver.hpp"

#include <stdexcept>

#include "algebra/algebra.hpp"
#include "evolution/hybrid_bounded_constraint_set.hpp"
#include "evolution/hybrid_orbit.hpp"
#include "evolution/hybrid_set.hpp"
#include "evolution/hybrid_time.hpp"
#include "evolution/initial_point_sampling.hpp"
#include "function/formula.hpp"
#include "function/function.hpp"
#include "function/functional.hpp"
#include "function/taylor_model.hpp"
#include "integration/runge_kutta_integrator.hpp"
#include "logging/logging.hpp"
#include "simulation_parameters.hpp"
#include "simulation_time.hpp"
#include "symbolic/assignment.hpp"
#include "symbolic/space.hpp"
#include "symbolic/valuation.hpp"
#include "system/continuous_time_hybrid_automaton_interface.hpp"
#include "system/odae.hpp"
#include "system/odai.hpp"
#include "utility/array.hpp"
#include "utility/container.hpp"
#include "utility/stlio.hpp"
#include "utility/tuple.hpp"

namespace Ariadne {

template<class T>
class Orbit;

namespace {
const RealSpace& simulation_parameter_space(const ContinuousTimeHybridAutomatonInterface& system, DiscreteLocation location) {
    if (const auto* equation = system.equation(location))
        return equation->parameter_space();
    if (const auto* inclusion = system.inclusion(location))
        return inclusion->parameter_space();
    static const RealSpace empty;
    return empty;
}
void validate_simulation_mode(const ContinuousTimeHybridAutomatonInterface& system, DiscreteLocation location, const RealValuation& values, const InputSamplingPolicy* policy) {
    if (const auto* inclusion = system.inclusion(location)) {
        EvolutionDetail::validate_simulation_inclusion(*inclusion, policy);
        EvolutionDetail::validate_simulation_parameters(inclusion->parameter_space(), inclusion->constant_parameter_domain(), values, false);
    }
    if (const auto* equation = system.equation(location))
        EvolutionDetail::validate_simulation_parameters(equation->parameter_space(), equation->constant_parameter_domain(), values, false);
}
template<class F>
F prepare_simulation_function(const F& function, const ContinuousTimeHybridAutomatonInterface& system, DiscreteLocation location, const RealValuation& values) {
    return EvolutionDetail::bind_simulation_parameters(function,
                                                       system.continuous_state_space(location).dimension() + (system.time_variable(location) ? 1u : 0u),
                                                       simulation_parameter_space(system, location), values);
}
EffectiveVectorMultivariateFunction prepare_simulation_dynamic(const ContinuousTimeHybridAutomatonInterface& system, DiscreteLocation location, const RealValuation& values) {
    if (const auto* inclusion = system.inclusion(location))
        return EvolutionDetail::prepare_simulation_inclusion(*inclusion, values, system.time_variable(location).has_value());
    return prepare_simulation_function(system.dynamic_function(location), system, location, values);
}
using HistoryEvolver = HybridContinuousTimeEvolver<ApproximateTag>;

EvolutionCheckpointId initialize_history(HistoryEvolver::Forest::TreeRun& tree,
                                         const HistoryEvolver::HybridApproximatePointType& point) {
    EvolutionTrajectory<HistoryEvolver::Checkpoint, HistoryEvolver::StepResult> seed;
    seed.entries.push_back({{HybridTime(0.0_x, 0), 0u, point}, std::nullopt, std::nullopt});
    EvolutionTrajectoryMetadata metadata;
    metadata.pending_entries = 1u;
    return {tree.history.create_root(std::move(seed), metadata), 0u};
}

HistoryEvolver::StepResult local_result(HistoryEvolver::StepKind kind) {
    return {kind, std::nullopt, std::nullopt, std::nullopt,
            Vector<FloatDPApproximation>(0u, FloatDPApproximation(0, dp)), {}};
}

EvolutionCheckpointId record_step(HistoryEvolver::Forest::TreeRun& tree, EvolutionCheckpointId id,
                                  HistoryEvolver::StepResult result, const HistoryEvolver::Checkpoint& next) {
    const bool reset = result.kind == HistoryEvolver::StepKind::RESET;
    result.successors.push_back(next);
    return publish_evolution_step(tree.history, tree.publication_order, id, std::move(result), reset).at(0u);
}

HistoryEvolver::StepKind termination_kind(const HybridTime& time, const HybridTime& limit,
                                          const List<DiscreteEvent>& events, const HybridTerminationCriterion& termination,
                                          bool reached_time_horizon, bool blocked) {
    using Kind = HistoryEvolver::StepKind;
    if (blocked)
        return Kind::INVARIANT_OR_PROGRESS;
    if (!events.empty() && termination.terminating_events().contains(events.back()))
        return Kind::TERMINATING_EVENT;
    const bool physical_limit = reached_time_horizon || definitely(time.continuous_time() >= limit.continuous_time());
    const bool jump_limit = time.discrete_time() >= limit.discrete_time();
    if (physical_limit && jump_limit)
        return Kind::TIME_AND_JUMP_LIMIT;
    if (physical_limit)
        return Kind::TIME_HORIZON;
    if (jump_limit)
        return Kind::JUMP_LIMIT;
    return Kind::LIMIT_UNRESOLVED;
}

void finish_history(HistoryEvolver::Forest::TreeRun& tree, EvolutionCheckpointId id, HistoryEvolver::StepKind kind) {
    publish_evolution_step(tree.history, tree.publication_order, id, local_result(kind), false);
}
} // namespace

HybridContinuousTimeEvolver<ApproximateTag>::HybridContinuousTimeEvolver(const SystemType& system)
    : HybridContinuousTimeEvolver(system, RealValuation{}) {}

HybridContinuousTimeEvolver<ApproximateTag>::HybridContinuousTimeEvolver(const SystemType& system, const RealValuation& parameters)
    : _sys_ptr(system.clone()), _configuration(new ConfigurationType()), _constant_parameters(parameters) {}

HybridContinuousTimeEvolver<ApproximateTag>::HybridContinuousTimeEvolver(const SystemType& system, const InputSamplingPolicy& policy, const RealValuation& parameters)
    : _sys_ptr(system.clone()), _configuration(new ConfigurationType()), _constant_parameters(parameters), _input_sampling(policy.clone()) {}

Map<DiscreteEvent, EffectiveScalarMultivariateFunction>
    HybridContinuousTimeEvolver<ApproximateTag>::_guard_functions(const DiscreteLocation& location) const {
    Set<DiscreteEvent> events = _sys_ptr->events(location);
    Map<DiscreteEvent, EffectiveScalarMultivariateFunction> guards;
    for (Set<DiscreteEvent>::ConstIterator iter = events.begin(); iter != events.end(); ++iter) {
        EventKind kind = _sys_ptr->event_kind(location, *iter);
        if (kind != EventKind::INVARIANT && kind != EventKind::PROGRESS)
            guards.insert(*iter, prepare_simulation_function(_sys_ptr->guard_function(location, *iter), *_sys_ptr, location, _constant_parameters));
    }
    return guards;
}

Bool HybridContinuousTimeEvolver<ApproximateTag>::_satisfies_invariants(const DiscreteLocation& location, const Point<FloatDPApproximation>& point, const FloatDPApproximation& time) const {
    Set<DiscreteEvent> events = _sys_ptr->events(location);
    for (const auto& event: events) {
        EventKind kind = _sys_ptr->event_kind(location, event);
        if (kind == EventKind::INVARIANT || kind == EventKind::PROGRESS) {
            // Both predicates are supplied by invariant_function with p(x)<=0.
            auto predicate = prepare_simulation_function(_sys_ptr->invariant_function(location, event), *_sys_ptr, location, _constant_parameters);
            if (probably(evaluate(predicate, EvolutionDetail::simulation_arguments(Vector<FloatDPApproximation>(point), _sys_ptr->time_variable(location).has_value(), time)) > 0)) {
                return false;
            }
        }
    }
    return true;
}

template<class X>
Point<X> make_point(const HybridPoint<X>& hpt, const RealSpace& sspc) {
    if (hpt.space() == sspc) {
        return hpt.point();
    }
    const Map<RealVariable, X> values = hpt.values();
    Point<X> pt(sspc.dimension(), [&](SizeType i) { return values[sspc.variable(i)]; });
    return pt;
}

template<class X>
Void make_point_list(const HybridPoint<X>& list, Vector<Point<X>>& return_point_list, const RealSpace& sspc, SizeType index) {
    if (list.space() == sspc) {
        return_point_list[index] = list.point();
    } else {
        const Map<RealVariable, X> values = list.values();
        Point<X> pt(sspc.dimension(), [&](SizeType j) { return values[sspc.variable(j)]; });
        return_point_list[index] = pt;
    }
}

template<class X>
HybridPoint<X> make_hybrid_state_auxiliary_point(const DiscreteLocation& location, const Point<X>& spt,
                                                 const RealSpace& sspc, const RealSpace& aspc, const RealSpace& saspc, const EffectiveVectorMultivariateFunction& auxiliary_function, bool timed = false, X time = X(0, dp)) {
    Point<X> sapt(saspc.dimension(), spt.zero_element());
    Point<X> apt = evaluate(auxiliary_function, EvolutionDetail::simulation_arguments(Vector<X>(spt), timed, time));
    for (SizeType i = 0; i != sapt.size(); ++i) {
        RealVariable var = saspc.variable(i);
        sapt[i] = sspc.contains(var) ? spt[sspc[var]] : apt[aspc[var]];
    }
    return HybridPoint<X>(location, saspc, sapt);
}

template<class X>
Vector<HybridPoint<X>> make_hybrid_state_auxiliary_point_list(const Vector<DiscreteLocation>& location, const Vector<Point<X>>& mpt,
                                                              const Vector<RealSpace>& sspc, const Vector<RealSpace>& aspc, const Vector<RealSpace>& saspc, const Vector<EffectiveVectorMultivariateFunction>& auxiliary_function, const ContinuousTimeHybridAutomatonInterface& system) {
    Vector<HybridPoint<X>> point_list(mpt.size(), HybridPoint<X>());
    for (SizeType index = 0; index < point_list.size(); index++) {
        Point<X> sapt(saspc[index].dimension(), mpt[index].zero_element());
        Point<X> apt = evaluate(auxiliary_function[index], EvolutionDetail::simulation_arguments(Vector<X>(mpt[index]), system.time_variable(location[index]).has_value(), X(0, dp)));
        for (SizeType i = 0; i != sapt.size(); ++i) {
            RealVariable var = saspc[index].variable(i);
            sapt[i] = sspc[index].contains(var) ? mpt.at(index)[sspc.at(index)[var]] : apt[aspc.at(index)[var]];
        }

        point_list[index] = HybridPoint<X>(location[index], saspc[index], sapt);
    }

    return point_list;
}

inline FloatDPApproximation evaluate(const EffectiveScalarMultivariateFunction& f, const Vector<FloatDPApproximation>& x) { return f(x); }
inline Vector<FloatDPApproximation> evaluate(const EffectiveVectorMultivariateFunction& f, const Vector<FloatDPApproximation>& x) { return f(x); }

/*
auto HybridContinuousTimeEvolver<ApproximateTag>::orbit(const HybridBoundedConstraintSet& initial_set, const TerminationType& termination) const
    -> Orbit<HybridApproximatePointType>
{
    DiscreteLocation first_location = *initial_set.locations().begin();
    RealSpace spc = this->_sys_ptr->continuous_state_space(first_location);
    Point<FloatDPApproximation> pt = initial_set.euclidean_set(first_location,spc).bounding_box().midpoint();
    return orbit(HybridApproximatePointType(first_location,spc,pt),termination);
}
*/

auto HybridContinuousTimeEvolver<ApproximateTag>::orbit(const HybridRealPoint& init_pt, const TerminationType& termination) const
    -> Orbit<HybridApproximatePointType> {
    return orbit(HybridApproximatePointType(init_pt, dp), termination);
}

auto HybridContinuousTimeEvolver<ApproximateTag>::orbit(const HybridApproximatePointType& init_pt,
                                                        const TerminationType& termination) const
    -> Orbit<HybridApproximatePointType> {
    return evolution_history(init_pt, termination).into_single_orbit();
}

auto HybridContinuousTimeEvolver<ApproximateTag>::orbit_flat(const HybridApproximatePointType& init_pt,
                                                        const TerminationType& termination) const
    -> Orbit<HybridApproximatePointType> {
    return _simulate_single(init_pt, termination, nullptr).value();
}

auto HybridContinuousTimeEvolver<ApproximateTag>::_simulate_single(
    const HybridApproximatePointType& init_pt, const TerminationType& termination, EvolutionRun* history) const
    -> std::optional<OrbitType> {
    LOGGING_SCOPE_CREATE;

    const ContinuousTimeHybridAutomatonInterface& system = *_sys_ptr;

    HybridTime t(0.0_x, 0);
    Dyadic h(cast_exact(configuration().step_size()));
    HybridTime tmax(termination.maximum_time(), termination.maximum_steps());

    DiscreteLocation location = init_pt.location();
    validate_simulation_mode(system, location, _constant_parameters, _input_sampling.get());
    RealSpace continuous_state_space = system.continuous_state_space(location);
    RealSpace continuous_auxiliary_space = system.continuous_auxiliary_space(location);
    RealSpace continuous_state_auxiliary_space = system.state_auxiliary_space()[location];
    EffectiveVectorMultivariateFunction auxiliary_function = prepare_simulation_function(system.auxiliary_function(location), system, location, _constant_parameters);
    ApproximatePointType point = make_point(init_pt, continuous_state_space);
    ApproximatePointType next_point;
    List<DiscreteEvent> event_trace;

    const auto initial = make_hybrid_state_auxiliary_point(location, point, continuous_state_space,
                                                            continuous_auxiliary_space, continuous_state_auxiliary_space,
                                                            auxiliary_function, system.time_variable(location).has_value());
    std::optional<OrbitType> orbit;
    std::optional<EvolutionCheckpointId> id;
    if (history != nullptr) {
        history->forest.roots.resize(1u);
        id = initialize_history(history->forest.roots[0u], initial);
    } else {
        orbit.emplace(initial, this->time_domain_type());
    }

    EffectiveVectorMultivariateFunction dynamic = prepare_simulation_dynamic(system, location, _constant_parameters);
    Map<DiscreteEvent, EffectiveScalarMultivariateFunction> guards = _guard_functions(location);

    RungeKutta4Integrator integrator(configuration().step_size().get_d());

    SizeType continuous_step = 0u;
    bool reached_time_horizon = false;
    bool blocked = false;
    while (!reached_time_horizon && possibly(t < tmax) && (event_trace.empty() || !termination.terminating_events().contains(event_trace.back()))) {
        std::streamsize old_precision = std::clog.precision();
        LOGGING_PRINTLN_AT(1,
                           "t=" << std::setw(4) << std::left << t.continuous_time().compute_get(Effort(0u), double_precision)
                                << " #e=" << std::left << t.discrete_time()
                                << " p=" << point
                                << " l=" << std::left << location
                                << " e=" << std::left << event_trace
                                << std::setprecision(old_precision));

        if (not _satisfies_invariants(location, point, FloatDPApproximation(t.continuous_time(), dp))) {
            LOGGING_PRINTLN("invariant/progress condition not satisfied, stopping evolution.");
            blocked = true;
            break;
        }

        Bool enabled = false;
        DiscreteEvent event;
        for (Map<DiscreteEvent, EffectiveScalarMultivariateFunction>::ConstIterator guard_iter = guards.begin(); guard_iter != guards.end(); ++guard_iter) {
            if (probably(evaluate(guard_iter->second, EvolutionDetail::simulation_arguments(Vector<FloatDPApproximation>(point), system.time_variable(location).has_value(), FloatDPApproximation(t.continuous_time(), dp))) > 0)) {
                enabled = true;
                event = guard_iter->first;
                break;
            }
        }

        auto local = local_result(enabled ? StepKind::RESET : StepKind::FLOW);
        if (enabled) {
            local.event = event;
            DiscreteLocation target = system.target(location, event);
            EffectiveVectorMultivariateFunction reset = prepare_simulation_function(system.reset_function(location, event), system, location, _constant_parameters);
            const auto reset_arguments = EvolutionDetail::simulation_arguments(Vector<FloatDPApproximation>(point), system.time_variable(location).has_value(), FloatDPApproximation(t.continuous_time(), dp));
            validate_simulation_mode(system, target, _constant_parameters, _input_sampling.get());
            location = target;
            continuous_state_space = system.continuous_state_space(location);
            continuous_auxiliary_space = system.continuous_auxiliary_space(location);
            continuous_state_auxiliary_space = system.state_auxiliary_space()[location];
            auxiliary_function = prepare_simulation_function(system.auxiliary_function(location), system, location, _constant_parameters);
            next_point = reset(reset_arguments);
            event_trace.push_back(event);

            LOGGING_PRINTLN_AT(1, "event " << event << " enabled: next point " << next_point << ", on location " << target);

            dynamic = prepare_simulation_dynamic(system, location, _constant_parameters);
            guards = _guard_functions(location);

            t._discrete_time += 1;
        } else {
            reached_time_horizon = !probably(FloatDPApproximation(t.continuous_time(), dp) + FloatDPApproximation(h, dp) < FloatDPApproximation(tmax.continuous_time(), dp));
            const Real duration = reached_time_horizon ? tmax.continuous_time() - t.continuous_time() : Real(h);
            const FloatDPApproximation dt(duration, dp);
            local.duration = duration;
            local.numerical_duration = dt;
            const auto step_field = EvolutionDetail::sample_simulation_field(dynamic, system.inclusion(location), _input_sampling.get(),
                                                                             InputSamplingContext{0u, continuous_step, FloatDPApproximation(t.continuous_time(), dp), dt},
                                                                             history != nullptr ? &local.inputs : nullptr);
            next_point = system.time_variable(location)
                           ? integrator.step(step_field, point, FloatDPApproximation(t.continuous_time(), dp), dt)
                           : integrator.step(step_field, point, dt);
            ++continuous_step;
            t._continuous_time = reached_time_horizon ? tmax.continuous_time() : t._continuous_time + duration;
        }
        point = next_point;
        const auto sample = make_hybrid_state_auxiliary_point(location, point,
                                                              continuous_state_space, continuous_auxiliary_space, continuous_state_auxiliary_space,
                                                              auxiliary_function, system.time_variable(location).has_value(), FloatDPApproximation(t.continuous_time(), dp));
        if (history != nullptr)
            id = record_step(history->forest.roots[0u], id.value(), std::move(local), {t, continuous_step, sample});
        else
            orbit->insert(t, sample);
    }
    if (history != nullptr)
        finish_history(history->forest.roots[0u], id.value(), termination_kind(t, tmax, event_trace, termination, reached_time_horizon, blocked));

    return orbit;
}

auto HybridContinuousTimeEvolver<ApproximateTag>::orbit(const HybridBoundedConstraintSet& initial_set, const TerminationType& termination) const
    -> OrbitListType {
    DiscreteLocation first_location = *initial_set.locations().begin();
    RealSpace spc = this->_sys_ptr->continuous_state_space(first_location);
    Box<UpperIntervalType> box = initial_set.bounding_box().euclidean_set(first_location);
    HybridUpperBox Hbox = HybridUpperBox(first_location, spc, box);
    return orbit(Hbox, first_location, this->_sys_ptr->state_space(), termination);
}
/*
auto HybridContinuousTimeEvolver<ApproximateTag>::orbit(const Vector<HybridRealPoint>& initial_set, const TerminationType& termination) const
    -> Orbit<HybridApproximateListPointType>
{
    HybridApproximateListPointType point_list = HybridApproximateListPointType(initial_set.size(),HybridApproximatePointType(initial_set.at(0),dp));
    for(SizeType i=0; i<initial_set.size(); i++)
    {
        point_list.at(i) = HybridApproximatePointType(initial_set.at(i),dp);
    }
    return orbit(point_list,termination);
}
*/

auto HybridContinuousTimeEvolver<ApproximateTag>::orbit(const HybridUpperBox& initial_box, DiscreteLocation loc, HybridSpace space, const TerminationType& termination) const
    -> Orbit<HybridApproximateListPointType> {
    const auto box = initial_box.euclidean_set(space[loc]);
    const auto samples = EvolutionDetail::sample_hybrid_initial_points(
        box, loc, this->_sys_ptr->continuous_state_space(loc), _configuration->sampling_counts());
    return orbit(samples, termination);
}

auto HybridContinuousTimeEvolver<ApproximateTag>::orbit(const HybridApproximateListPointType& init_list,
                                                        const TerminationType& termination) const
    -> Orbit<HybridApproximateListPointType> {
    return evolution_history(init_list, termination).into_orbit();
}

auto HybridContinuousTimeEvolver<ApproximateTag>::orbit_flat(const HybridApproximateListPointType& init_list,
                                                        const TerminationType& termination) const
    -> Orbit<HybridApproximateListPointType> {
    return _simulate_list(init_list, termination, nullptr).value();
}

auto HybridContinuousTimeEvolver<ApproximateTag>::_simulate_list(
    const HybridApproximateListPointType& init_list, const TerminationType& termination, EvolutionRun* history) const
    -> std::optional<OrbitListType> {
    LOGGING_SCOPE_CREATE;

    const ContinuousTimeHybridAutomatonInterface& system = *_sys_ptr;

    Vector<HybridTime> t(init_list.size(), HybridTime(0.0_x, 0));
    Dyadic h(cast_exact(configuration().step_size()));
    HybridTime tmax(termination.maximum_time(), termination.maximum_steps());

    Vector<ApproximatePointType> point_list(init_list.size(), ApproximatePointType());

    Vector<ApproximatePointType> next_point(init_list.size(), ApproximatePointType());
    Vector<List<DiscreteEvent>> event_trace(init_list.size(), List<DiscreteEvent>());
    Vector<SizeType> continuous_steps(init_list.size(), 0u);

    Vector<RealSpace> continuous_state_space(init_list.size(), RealSpace());
    Vector<RealSpace> continuous_auxiliary_space(init_list.size(), RealSpace());
    Vector<RealSpace> continuous_state_auxiliary_space(init_list.size(), RealSpace());
    Vector<EffectiveVectorMultivariateFunction> auxiliary_function(init_list.size(), EffectiveVectorMultivariateFunction());
    Vector<DiscreteLocation> location(init_list.size(), DiscreteLocation());

    for (SizeType i = 0; i < init_list.size(); i++) {
        location[i] = init_list[i].location();
        validate_simulation_mode(system, location[i], _constant_parameters, _input_sampling.get());
        continuous_state_space[i] = system.continuous_state_space(location[i]);
        continuous_auxiliary_space[i] = system.continuous_auxiliary_space(location[i]);
        continuous_state_auxiliary_space[i] = system.state_auxiliary_space()[location[i]];
        auxiliary_function[i] = prepare_simulation_function(system.auxiliary_function(location[i]), system, location[i], _constant_parameters);
        make_point_list(init_list[i], point_list, continuous_state_space[i], i);
    }

    const auto initial = make_hybrid_state_auxiliary_point_list(location, point_list, continuous_state_space,
                                                                   continuous_auxiliary_space, continuous_state_auxiliary_space, auxiliary_function, system);
    std::optional<OrbitListType> orbitList;
    std::vector<EvolutionCheckpointId> ids;
    if (history != nullptr) {
        history->forest.roots.resize(initial.size());
        for (SizeType i = 0u; i != initial.size(); ++i)
            ids.push_back(initialize_history(history->forest.roots[i], initial[i]));
    } else {
        orbitList.emplace(initial, this->time_domain_type());
    }

    for (SizeType i = 0; i < init_list.size(); i++) {
        bool reached_time_horizon = false;
        bool blocked = false;
        while (!reached_time_horizon && possibly(t[i] < tmax) && (event_trace[i].empty() || !termination.terminating_events().contains(event_trace[i].back()))) {
            EffectiveVectorMultivariateFunction dynamic = prepare_simulation_dynamic(system, location[i], _constant_parameters);
            Map<DiscreteEvent, EffectiveScalarMultivariateFunction> guards = _guard_functions(location[i]);

            RungeKutta4Integrator integrator(configuration().step_size().get_d());

            std::streamsize old_precision = std::clog.precision();
            LOGGING_PRINTLN_AT(1,
                               "t=" << std::setw(4) << std::left << t[i].continuous_time().compute_get(Effort(0u), double_precision)
                                    << " #e=" << std::left << t[i].discrete_time()
                                    << " p=" << point_list[i]
                                    << " l=" << std::left << location[i]
                                    << " e=" << std::left << event_trace[i]
                                    << std::setprecision(old_precision));

            if (not _satisfies_invariants(location[i], point_list[i], FloatDPApproximation(t[i].continuous_time(), dp))) {
                LOGGING_PRINTLN("invariant/progress condition not satisfied, stopping evolution.");
                blocked = true;
                break;
            }

            Bool enabled = false;
            DiscreteEvent event;

            for (Map<DiscreteEvent, EffectiveScalarMultivariateFunction>::ConstIterator guard_iter = guards.begin(); guard_iter != guards.end(); ++guard_iter) {
                if (probably(evaluate(guard_iter->second, EvolutionDetail::simulation_arguments(Vector<FloatDPApproximation>(point_list[i]), system.time_variable(location[i]).has_value(), FloatDPApproximation(t[i].continuous_time(), dp))) > 0)) {
                    enabled = true;
                    event = guard_iter->first;
                    break;
                }
            }

            auto local = local_result(enabled ? StepKind::RESET : StepKind::FLOW);
            if (enabled) {
                local.event = event;
                DiscreteLocation target = system.target(location[i], event);
                EffectiveVectorMultivariateFunction reset = prepare_simulation_function(system.reset_function(location[i], event), system, location[i], _constant_parameters);
                const auto reset_arguments = EvolutionDetail::simulation_arguments(Vector<FloatDPApproximation>(point_list[i]), system.time_variable(location[i]).has_value(), FloatDPApproximation(t[i].continuous_time(), dp));
                validate_simulation_mode(system, target, _constant_parameters, _input_sampling.get());
                location[i] = target;
                continuous_state_space[i] = system.continuous_state_space(location[i]);
                continuous_auxiliary_space[i] = system.continuous_auxiliary_space(location[i]);
                continuous_state_auxiliary_space[i] = system.state_auxiliary_space()[location[i]];
                auxiliary_function[i] = prepare_simulation_function(system.auxiliary_function(location[i]), system, location[i], _constant_parameters);
                next_point[i] = reset(reset_arguments);
                event_trace[i].push_back(event);

                LOGGING_PRINTLN_AT(1, "event " << event << " enabled: next point " << next_point[i] << ", on location " << target);

                dynamic = prepare_simulation_dynamic(system, location[i], _constant_parameters);
                guards = _guard_functions(location[i]);

                t[i]._discrete_time += 1;
            } else {
                reached_time_horizon = !probably(FloatDPApproximation(t[i].continuous_time(), dp) + FloatDPApproximation(h, dp) < FloatDPApproximation(tmax.continuous_time(), dp));
                const Real duration = reached_time_horizon ? tmax.continuous_time() - t[i].continuous_time() : Real(h);
                const FloatDPApproximation dt(duration, dp);
                local.duration = duration;
                local.numerical_duration = dt;
                const auto step_field = EvolutionDetail::sample_simulation_field(dynamic, system.inclusion(location[i]), _input_sampling.get(),
                                                                                 InputSamplingContext{i, continuous_steps[i], FloatDPApproximation(t[i].continuous_time(), dp), dt},
                                                                                 history != nullptr ? &local.inputs : nullptr);
                next_point[i] = system.time_variable(location[i])
                                  ? integrator.step(step_field, point_list[i], FloatDPApproximation(t[i].continuous_time(), dp), dt)
                                  : integrator.step(step_field, point_list[i], dt);
                ++continuous_steps[i];
                t[i]._continuous_time = reached_time_horizon ? tmax.continuous_time() : t[i]._continuous_time + duration;
            }

            point_list[i] = next_point[i];

            const auto sample = make_hybrid_state_auxiliary_point(location[i], point_list[i], continuous_state_space[i], continuous_auxiliary_space[i], continuous_state_auxiliary_space[i], auxiliary_function[i], system.time_variable(location[i]).has_value(), FloatDPApproximation(t[i].continuous_time(), dp));
            if (history != nullptr)
                ids[i] = record_step(history->forest.roots[i], ids[i], std::move(local), {t[i], continuous_steps[i], sample});
            else
                orbitList->insert(t[i], sample, i);
        }
        if (history != nullptr)
            finish_history(history->forest.roots[i], ids[i], termination_kind(t[i], tmax, event_trace[i], termination, reached_time_horizon, blocked));
    }

    return orbitList;
}

auto HybridContinuousTimeEvolver<ApproximateTag>::evolution_history(const HybridApproximatePointType& initial, const TerminationType& termination) const -> EvolutionRun {
    EvolutionRun run;
    _simulate_single(initial, termination, &run);
    return run;
}

auto HybridContinuousTimeEvolver<ApproximateTag>::evolution_history(const HybridRealPoint& initial, const TerminationType& termination) const -> EvolutionRun {
    return evolution_history(HybridApproximatePointType(initial, dp), termination);
}

auto HybridContinuousTimeEvolver<ApproximateTag>::evolution_history(const HybridApproximateListPointType& initial, const TerminationType& termination) const -> EvolutionRun {
    EvolutionRun run;
    _simulate_list(initial, termination, &run);
    return run;
}

auto HybridContinuousTimeEvolver<ApproximateTag>::evolution_history(const HybridUpperBox& box, DiscreteLocation loc, HybridSpace space, const TerminationType& termination) const -> EvolutionRun {
    return evolution_history(EvolutionDetail::sample_hybrid_initial_points(
        box.euclidean_set(space[loc]), loc, _sys_ptr->continuous_state_space(loc), _configuration->sampling_counts()), termination);
}

auto HybridContinuousTimeEvolver<ApproximateTag>::evolution_history(const HybridBoundedConstraintSet& initial, const TerminationType& termination) const -> EvolutionRun {
    const auto loc = *initial.locations().begin();
    const auto space = _sys_ptr->continuous_state_space(loc);
    const HybridUpperBox box(loc, space, initial.bounding_box().euclidean_set(loc));
    return evolution_history(box, loc, _sys_ptr->state_space(), termination);
}

auto HybridContinuousTimeEvolver<ApproximateTag>::EvolutionRun::project_orbit(SizeType initial_index) const -> OrbitType {
    const auto& tree = forest.roots.at(initial_index);
    const auto root = tree.history.root().value();
    OrbitType orbit(tree.history.object(root).entries.at(0u).work.point, time_domain_type());
    for (const auto& id: tree.publication_order) {
        const auto& entry = tree.history.object(id.trajectory).entries.at(id.entry);
        if (!entry.result)
            throw std::logic_error("Cannot project an incomplete approximate hybrid trajectory");
        if (!(id.trajectory == root && id.entry == 0u))
            orbit.insert(entry.work.time, entry.work.point);
    }
    return orbit;
}

auto HybridContinuousTimeEvolver<ApproximateTag>::EvolutionRun::project_orbit() const -> OrbitListType {
    HybridApproximateListPointType initial(forest.roots.size(), HybridApproximatePointType());
    for (SizeType i = 0u; i != forest.roots.size(); ++i) {
        const auto& tree = forest.roots[i];
        initial[i] = tree.history.object(tree.history.root().value()).entries.at(0u).work.point;
    }
    OrbitListType orbit(initial, time_domain_type());
    for (SizeType i = 0u; i != forest.roots.size(); ++i) {
        const auto& tree = forest.roots[i];
        const auto root = tree.history.root().value();
        for (const auto& id: tree.publication_order) {
            const auto& entry = tree.history.object(id.trajectory).entries.at(id.entry);
            if (!entry.result)
                throw std::logic_error("Cannot project an incomplete approximate hybrid trajectory");
            if (!(id.trajectory == root && id.entry == 0u))
                orbit.insert(entry.work.time, entry.work.point, i);
        }
    }
    return orbit;
}

HybridContinuousTimeEvolverConfiguration<ApproximateTag>::HybridContinuousTimeEvolverConfiguration() : _step_size(0.125, double_precision), _sampling_counts() {}

OutputStream& HybridContinuousTimeEvolverConfiguration<ApproximateTag>::_write(OutputStream& os) const {
    os << "HybridContinuousTimeEvolverConfiguration<ApproximateTag>("
       << "\n  step_size=" << step_size()
       << "\n  sampling_counts=" << sampling_counts()
       << ")\n";
    return os;
}

} // namespace Ariadne

