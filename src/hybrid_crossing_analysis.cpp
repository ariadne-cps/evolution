/***************************************************************************
 *            hybrid_crossing_analysis.cpp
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

/** @file src/hybrid_crossing_analysis.cpp
 *  @brief Analyze equation crossing geometry and numerical evidence.
 */

#include "hybrid_crossing_analysis.hpp"

#include <stdexcept>

#include "continuous_integration.hpp"
#include "evolution/hybrid_set.hpp"
#include "function/function.hpp"
#include "hybrid_transition_handlers.hpp"
#include "logging/logging.hpp"
#include "set/function_set.hpp"

#include "equation-solving/equation_solver.hpp"

namespace Ariadne::EvolutionDetail {
namespace {
const FloatDP analysis_zero(0, dp);

// Evaluate the numerical chart at the solver's elapsed-time map while
// retaining the original enclosure parameterization. This is a query
// only: no synthetic mode, state variable, or work item is constructed.
ValidatedVectorMultivariateFunctionPatch chart_at(
    const ValidatedVectorMultivariateFunctionPatch& flow,
    const ValidatedVectorMultivariateFunctionPatch& initial_arguments,
    const ValidatedScalarMultivariateFunctionPatch& elapsed) {
    return compose(flow, join(initial_arguments, elapsed));
}
} // namespace

EffectiveVectorMultivariateFunction clocked_crossing_field(
    const EffectiveVectorMultivariateFunction& field,
    SizeType n, bool timed, SizeType p) {
    if (field.result_size() != n || field.argument_size() != n + (timed ? 1u : 0u) + p)
        throw std::invalid_argument("Invalid equation field for clocked crossing chart");
    const auto physical = prepare_equation_field(field, n, timed, p);
    // For a purely autonomous parameter-free field, the ordinary field
    // preparation deliberately does not insert a clock. This helper is
    // only for the existing clocked/parameterized numerical producer.
    if (!timed && p == 0u)
        throw std::invalid_argument("Clocked crossing chart requires time or parameters");
    const auto coordinates = EffectiveScalarMultivariateFunction::coordinates(n + 1u + p);
    const auto zero = coordinates[n] * 0;
    List<EffectiveScalarMultivariateFunction> components;
    for (SizeType i = 0u; i != n; ++i)
        components.append(physical[i]);
    components.append(zero + 1);
    for (SizeType i = 0u; i != p; ++i)
        components.append(zero);
    return EffectiveVectorMultivariateFunction(components);
}

EffectiveScalarMultivariateFunction clocked_crossing_guard(
    const EffectiveScalarMultivariateFunction& guard,
    SizeType n, bool timed, SizeType p) {
    if (guard.argument_size() != n + (timed ? 1u : 0u) + p)
        throw std::invalid_argument("Invalid guard for clocked crossing chart");
    if (timed)
        return guard;
    const auto coordinates = EffectiveScalarMultivariateFunction::coordinates(n + 1u + p);
    List<EffectiveScalarMultivariateFunction> arguments;
    for (SizeType i = 0u; i != n; ++i)
        arguments.append(coordinates[i]);
    for (SizeType i = 0u; i != p; ++i)
        arguments.append(coordinates[n + 1u + i]);
    return compose(guard, EffectiveVectorMultivariateFunction(arguments));
}

EnclosureFunctionArguments equation_guard_chart_layout(SizeType state_dimension, SizeType output_dimension) {
    if (output_dimension < state_dimension)
        throw std::invalid_argument("Hybrid guard chart has too few physical outputs");
    if (output_dimension == state_dimension)
        return EnclosureFunctionArguments::STATE;
    return output_dimension == state_dimension + 1u
               ? EnclosureFunctionArguments::STATE_TIME
               : EnclosureFunctionArguments::STATE_TIME_PARAMETERS;
}

ValidatedVectorMultivariateFunctionPatch clocked_crossing_flow(
    const ValidatedVectorMultivariateFunctionPatch& physical,
    const ValidatedScalarMultivariateFunctionPatch& clock,
    const ValidatedVectorMultivariateFunctionPatch& parameters) {
    if (physical.domain() != clock.domain() || physical.domain() != parameters.domain())
        throw std::invalid_argument("Hybrid crossing maps must share the reach domain");
    return join(join(physical, clock), parameters);
}

ValidatedVectorMultivariateFunctionPatch clocked_crossing_flow(
    const ValidatedVectorMultivariateFunctionPatch& physical,
    const ValidatedFunctionPatchFactory& factory, SizeType p) {
    const SizeType n = physical.result_size();
    const SizeType m = n + 1u + p;
    // The existing integration adapter normalizes the local duration
    // to the last axis. All other axes are initial numerical arguments.
    if (physical.argument_size() != m + 1u ||
        physical.domain()[m].lower_bound() != 0)
        throw std::invalid_argument("Invalid local reach layout for clocked crossing chart");
    const auto domain = physical.domain();
    const auto clock = factory.create_coordinate(domain, n) + factory.create_coordinate(domain, m);
    const auto parameters = factory.create_projection(domain, range(n + 1u, m));
    return clocked_crossing_flow(physical, clock, parameters);
}

Map<DiscreteEvent, CrossingData> analyze_crossings(
    const Set<DiscreteEvent>& active_events,
    const EffectiveVectorMultivariateFunction& dynamic,
    const Map<DiscreteEvent, EffectiveScalarMultivariateFunction>& guards,
    const ValidatedVectorMultivariateFunctionPatch& flow,
    const HybridEnclosure& initial_set, const EquationSolverInterface& solver) {
    return analyze_crossings(active_events, dynamic, guards, flow, initial_set,
                             initial_set.state_function(), solver);
}

Map<DiscreteEvent, CrossingData> analyze_crossings(
    const Set<DiscreteEvent>& active_events,
    const EffectiveVectorMultivariateFunction& dynamic,
    const Map<DiscreteEvent, EffectiveScalarMultivariateFunction>& guards,
    const ValidatedVectorMultivariateFunctionPatch& flow,
    const HybridEnclosure& initial_set,
    const ValidatedVectorMultivariateFunctionPatch& initial_arguments,
    const EquationSolverInterface& solver) {
    LOGGING_SCOPE_CREATE;
    if (flow.argument_size() == 0u ||
        dynamic.argument_size() != flow.result_size() ||
        dynamic.result_size() != flow.result_size() ||
        initial_arguments.result_size() != flow.argument_size() - 1u ||
        initial_arguments.domain() != initial_set.parameter_domain())
        throw std::invalid_argument("Incompatible equation crossing chart");

    Map<DiscreteEvent, CrossingData> crossings;

    ExactBoxType flow_spacial_domain = project(flow.domain(), range(0, flow.argument_size() - 1u));
    ExactIntervalType flow_time_domain = flow.domain()[flow.argument_size() - 1u];
    UpperBoxType flow_bounds = flow.range();
    for (Set<DiscreteEvent>::ConstIterator event_iter = active_events.begin();
         event_iter != active_events.end(); ++event_iter) {
        const DiscreteEvent event = *event_iter;
        LOGGING_PRINTLN_AT(1, "event=" << event);
        const EffectiveScalarMultivariateFunction& guard = guards[event];
        LOGGING_PRINTLN_AT(2, "guard=" << guard);

        // Compute the value of the guard function g over the flow of $\dot(x)=f(x)$
        UpperIntervalType guard_range = apply(guard, flow_bounds);
        LOGGING_PRINTLN_AT(2, "guard_range=" << guard_range);
        // Compute the derivative of the guard function g along flow lines of $\dot(x)=f(x)$
        // This is given by the Lie derivative at a point x, defined as $L_{f}g(x) = (\nabla g\cdot f)(x)$
        EffectiveScalarMultivariateFunction guard_derivative = lie_derivative(guard, dynamic);
        UpperIntervalType guard_derivative_range = apply(guard_derivative, flow_bounds);
        LOGGING_PRINTLN_AT(2, "guard_derivative_range=" << guard_derivative_range);
        if (definitely(guard_derivative_range.lower_bound() > analysis_zero)) {
            // If the derivative $L_{f}g$is strictly positive over the bounding box for the flow,
            // then the guard function is strictly increasing.
            // There is at most one crossing with the guard, and the time of this
            // crossing must be the time of the event along the trajectory.
            // The crossing time $\gamma(x_0)$ given the initial state can usually be computed
            // by solving the equation $g(\phi(x_0,\gamma(x_0))) = 0$
            ValidatedScalarMultivariateFunctionPatch crossing_time;
            try {
                crossing_time = solver.implicit(compose(guard, flow), flow_spacial_domain, flow_time_domain);
                if (possibly(crossing_time.error() > 1e-8_pr)) {
                    LOGGING_PRINTLN_AT(2, event << ": crossing_time: error=" << crossing_time.error() << ", range=" << crossing_time.range());
                }
                crossings[event] = CrossingData(CrossingGeometry::INCREASING, CrossingTimeCertificate(crossing_time));
                LOGGING_PRINTLN_AT(2, "crossing_time=" << crossing_time);
            } catch (const EquationSolverException& e) {
                // If the crossing time cannot be computed, then we can still
                // use the fact that the crossing occurs as soon as $g(x(t))=0$.
                LOGGING_PRINTLN_AT(2, "Error in computing crossing time for event " << *event_iter << ": " << e.what());
                crossings[event] = CrossingData(CrossingGeometry::INCREASING);
            } catch (const std::runtime_error& e) {
                LOGGING_PRINTLN_AT(2, "Unexpected error in computing crossing time for event " << *event_iter << ": " << e.what());
                throw;
            }
        } else if (definitely(guard_derivative_range.upper_bound() < analysis_zero)) {
            // If the guard derivative is strictly negative over the bounding box for the flow,
            // then the guard function is strictly decreasing.
            // This means that the event is either initially active, or does not occur.
            // There is no need to compute a crossing time.
            crossings[event] = CrossingData(CrossingGeometry::DECREASING);
        } else {
            // If the derivative of the guard function along flow lines cannot be shown
            // to have a definite sign over the entire flow box, then try to compute
            // the sign of the second derivative $L_{f}^{2}g(x)=L_{f}L_{f}g(x)$.
            ValidatedScalarMultivariateFunction guard_second_derivative = lie_derivative(guard_derivative, dynamic);
            UpperIntervalType guard_second_derivative_bounds_range = apply(guard_second_derivative, flow_bounds);
            UpperIntervalType guard_second_derivative_flow_range = compose(guard_second_derivative, flow).range();
            UpperIntervalType guard_second_derivative_range = intersection(guard_second_derivative_bounds_range, guard_second_derivative_flow_range);
            LOGGING_PRINTLN_AT(2, "guard_second_derivative_range=" << guard_second_derivative_range);
            if (definitely(guard_second_derivative_range.lower_bound() > analysis_zero)) {
                // If the second derivative is positive, then either
                //    (i) the event is immediately active
                //   (ii) the event is never active, or
                //  (iii) the event is initially inactive, but becomes active
                //        due to a transverse crossing.
                //   (iv) the initial state is on the boundary of the guard
                //        set, possibly with the flow tangent to this set
                // It is hard compute the crossing time, even in case (iii),
                // due to the singularity due to the tangency in (iv). However,
                // we do know that in (iii), the event occurs when $t>0$ and
                // $g(\phi(x_0,t))=0$. The crossing time is not computed.
                crossings[event] = CrossingData(CrossingGeometry::CONVEX);
            } else if (definitely(guard_second_derivative_range.upper_bound() < analysis_zero)) {
                // If the second derivative is negative, then the guard
                // values $g(x(t))$ are concave along flow lines. There are
                // five main cases:
                //   (i) The event is initially active.
                //  (ii) The event is not initially active, but later becomes active.
                // (iii) The event is never active, but would become active if
                //       flowing backwards in time.
                //  (iv) The event is never active, and the maximum value of
                //       the guard along the flow lines is zero.
                // Additionally, there is the degenerate case
                //  (vi) At some point in the (forward) flow, the state touches
                //       the guard set at a point of tangency.
                // Due to the presence of the tangency, the event time is
                // not a smooth function of the initial state. Further, since
                // some trajectories cross the boundary of the guard set twice,
                // the condition $g(x(t))=0$ is not sufficient for determining
                // the jump time. A necessary and sufficient condition,
                // assuming the event is not initially active, is that
                // $g(x)=0$ and $L_{f}g(x)\geq 0$. Alternatively, we can compute
                // the <em>critical time</em> $|mu(x_0) at which the guard value
                // reaches a maximum. A necessary and sufficient condition
                // is then $g(\phi(x_0,t))=0$ and $t<= \mu(x_0)$.
                //   Note that while $g(\phi(x_0,t))=0$ and $L_{f}f(\phi(x_0,t))\geq0$ is a
                // necessary and sufficient condition for a crossing, there
                // is no necessary and sufficient condition for no crossing
                // which does not involve the critical time. A necessary and
                // sufficient condition for no crossing involving the critical
                // time is $(g(\phi(x_0,t))<=0 /\ t<=\mu(x_0)) \/ g(\phi(x_0,\mu(x_0)))<=0$
                try {
                    ValidatedScalarMultivariateFunctionPatch critical_time = solver.implicit(compose(guard_derivative, flow), flow_spacial_domain, flow_time_domain);
                    UpperIntervalType critical_time_range = critical_time.range();
                    LOGGING_PRINTLN_AT(2, "critical_time_range=" << critical_time_range);
                    if (possibly(critical_time.error() > 1e-8_pr)) {
                        LOGGING_PRINTLN_AT(2, event << ": critical_time: error=" << critical_time.error() << ", range=" << critical_time.range());
                    }

                    const auto critical_chart = chart_at(
                        flow, initial_arguments, compose(critical_time, initial_arguments));
                    // Same constrained-image bounding and correlated guard
                    // range as main, on the numerical rather than physical
                    // chart. Constraints and reduced domain are retained.
                    const ValidatedConstrainedImageSet critical_image(
                        initial_set.parameter_domain(), critical_chart, initial_set.constraints());
                    UpperBoxType evolve_bounds_at_critical_time = critical_image.bounding_box();
                    UpperIntervalType guard_range_at_critical_time = intersection(
                        apply(guard, evolve_bounds_at_critical_time),
                        apply(compose(guard, critical_chart), initial_set.continuous_set().reduced_domain()));
                    LOGGING_PRINTLN_AT(2, "evolve_bounds_at_critical_time=" << evolve_bounds_at_critical_time);
                    LOGGING_PRINTLN_AT(2, "guard_range_at_critical_time=" << guard_range_at_critical_time);
                    if (definitely(guard_range_at_critical_time.upper_bound() < 0)) {
                        // No crossing
                        // Omit this event from the returned crossing map.
                    } else if (definitely(guard_range_at_critical_time.lower_bound() > 0)) {
                        LOGGING_PRINTLN_AT(2, "guard range eventually positive");
                        // Transverse crossing
                        // FIXME: Find a more reliable way of solving the implicit equation for the crossing time
                        //   which takes into account the fact that the derivative over the domain goes negative
                        static const Rational INTERVAL_REDUCTION_FACTOR(15, 16);
                        ValidatedScalarMultivariateFunctionPatch reduced_critical_time = INTERVAL_REDUCTION_FACTOR * critical_time;
                        // Diagnostic ranges use the same numerical argument
                        // chart as the actual implicit solve.
                        const auto reduced_chart = chart_at(
                            flow, initial_arguments, compose(reduced_critical_time, initial_arguments));
                        const auto upper_elapsed = initial_set.continuous_set().configuration().function_factory().create_constant(
                            initial_set.parameter_domain(), cast_exact(reduced_critical_time.range().upper_bound()));
                        const auto upper_chart = chart_at(flow, initial_arguments, upper_elapsed);
                        const auto reduced_domain = initial_set.continuous_set().reduced_domain();
                        // Input coordinates need not be physical states. Read
                        // the physical chart at elapsed zero for diagnostics.
                        const auto source_elapsed = initial_set.continuous_set().configuration().function_factory().create_constant(
                            initial_set.parameter_domain(), Real(0));
                        const auto source_chart = chart_at(flow, initial_arguments, source_elapsed);
                        LOGGING_PRINTLN_AT(2, "guard_range_at_initial_time=" << apply(compose(guard, source_chart), reduced_domain));
                        LOGGING_PRINTLN_AT(2, "guard_range_at_reduced_critical_time=" << apply(compose(guard, reduced_chart), reduced_domain));
                        LOGGING_PRINTLN_AT(2, "guard_derivative_range_at_initial_time=" << apply(compose(guard_derivative, source_chart), reduced_domain));
                        LOGGING_PRINTLN_AT(2, "guard_derivative_range_at_upper_reduced_critical_time=" << apply(compose(guard_derivative, upper_chart), reduced_domain));
                        LOGGING_PRINTLN_AT(2, "guard_derivative_range_at_reduced_critical_time=" << apply(compose(guard_derivative, reduced_chart), reduced_domain));
                        UpperIntervalType crossing_flow_time_range(0, critical_time_range.upper_bound());
                        LOGGING_PRINTLN_AT(2, "crossing_flow_time_range=" << crossing_flow_time_range);
                        ExactIntervalType crossing_flow_time_domain = cast_exact_interval(INTERVAL_REDUCTION_FACTOR * UpperIntervalType(0, critical_time_range.upper_bound()));
                        LOGGING_PRINTLN_AT(2, "crossing_flow_time_domain=" << crossing_flow_time_domain);
                        try {
                            // Use the configured solver without changing its settings.
                            ValidatedScalarMultivariateFunctionPatch crossing_time = solver.implicit(compose(guard, flow), flow_spacial_domain, crossing_flow_time_domain);
                            UpperIntervalType crossing_time_range = crossing_time.range();
                            LOGGING_PRINTLN_AT(2, "crossing_time_range=" << crossing_time_range);
                            crossings[event] = CrossingData(CrossingGeometry::CONCAVE, CrossingTimeCertificate(crossing_time));
                        } catch (const EquationSolverException& e) {
                            LOGGING_PRINTLN_AT(2, "Error in computing crossing time over reduced time interval for event " << *event_iter << ": " << e.what());
                            // Retain the maximum certificate to block continuous evolution at critical time.
                            crossings[event] = CrossingData(GuardMaximumCertificate(
                                critical_time, guard_range_at_critical_time, evolve_bounds_at_critical_time, flow.result_size()));
                        }
                    } else {
                        crossings[event] = CrossingData(GuardMaximumCertificate(
                            critical_time, guard_range_at_critical_time, evolve_bounds_at_critical_time, flow.result_size()));
                    }
                } catch (const EquationSolverException& e) {
                    LOGGING_PRINTLN_AT(2, "Error in computing critical time for event " << *event_iter << ":\n  " << e.what());
                    crossings[event] = CrossingData(CrossingGeometry::CONCAVE);
                } catch (const std::runtime_error& e) {
                    LOGGING_PRINTLN_AT(2, "Unexpected error in computing critical time for event " << *event_iter << ":\n  " << e.what());
                    crossings[event] = CrossingData(CrossingGeometry::CONCAVE);
                }
            } else {
                // The crossing cannot be shown to be one of the kinds mentioned
                // above. A theoretically exact expression for the crossing
                // set is generally not available.
                crossings[event] = CrossingData(CrossingGeometry::UNRESOLVED);
            }
        }
    }
    if (!crossings.empty()) {
        LOGGING_PRINTLN("crossings: " << crossings);
    }
    return crossings;
}

// The existing bridge certificate is evidence for the same first-contact
// obligation as the original crossing geometry. It does not construct
// a reset, choose a trajectory or publish a result.
bool certify_tube_first_contact(
    const HybridEnclosure& initial, const HybridEnclosure& tube,
    const HybridEnclosure& endpoint, const TransitionData& crossing,
    const Map<DiscreteEvent, TransitionData>& transitions) {
    const auto at_start = initial.range_of(crossing.guard_function, crossing.source_arguments);
    const auto at_finish = endpoint.range_of(crossing.guard_function, crossing.source_arguments);
    // A certified nonnegative endpoint also guarantees a real
    // first zero (possibly at the step endpoint) by continuity.
    // Strict positivity would unnecessarily exclude closed
    // boundary contacts where the guard is exactly zero.
    if (!definitely(at_start.upper_bound() < 0) ||
        !definitely(at_finish.lower_bound() >= 0))
        return false;
    bool no_competing_blocker = true;
    for (const auto& other_entry: transitions) {
        if (other_entry.first == crossing.event)
            continue;
        const auto& other = other_entry.second;
        if (!transition_policy(other.event_kind).blocks_flow)
            continue;
        bool safe = lower_flow_predicate_certified(tube, other);
        if (!safe) {
            // Before the FIRST zero of the selected guard g_a, its
            // value is strictly negative. A whole-tube proof that
            // g_a - g_i >= 0 keeps a source INVARIANT g_i <= 0
            // admissible up to AND AT this first contact, including
            // a coincident boundary. For two URGENT events, the native
            // first-entry handler also permits equality at contact:
            // g_b <= g_a < 0 strictly before contact, and g_b <= 0
            // at contact. Neither reset has priority, so each event
            // is certified independently. Retain the strict sufficient
            // certificate for IMPACT/PROGRESS competitors pending the
            // corresponding directional/progression evidence audit.
            //
            // Inconclusive numerical bounds do not establish a LOWER jump.
            const auto separation = tube.range_of(
                crossing.guard_function - other.guard_function,
                crossing.source_arguments);
            const bool closed_contact = other.event_kind == EventKind::INVARIANT ||
                                        (crossing.event_kind == EventKind::URGENT && other.event_kind == EventKind::URGENT);
            safe = closed_contact
                     ? definitely(separation.lower_bound() >= 0)
                     : definitely(separation.lower_bound() > 0);
        }
        if (!safe) {
            no_competing_blocker = false;
            break;
        }
    }
    return no_competing_blocker;
}

} // namespace Ariadne::EvolutionDetail
