#!/usr/bin/env python3
"""Installed-library examples matching the eight dynamical-system families in C++."""

import pyariadne_evolution as a


def exact_box(lower, upper):
    """Construct a one-dimensional box with exactly representable endpoints."""
    return a.FloatDPExactBox([
        (a.FloatDP(a.ExactDouble(lower), a.dp), a.FloatDP(a.ExactDouble(upper), a.dp))])


def main():
    x = a.RealVariable("x")
    decay = a.OrdinaryDifferentialAlgebraicEquation([a.dot(x) << -x])
    initial = a.RealExpressionBoundedConstraintSet(
        [(a.dec_(0.9) <= x) & (x <= a.dec_(1.1))], [])

    sampled = a.ContinuousTimeEvolver[a.ApproximateTag](decay)
    sampled.configuration().set_step_size(0.05)
    sampled.configuration().set_sampling_count(x, 1)
    simulated = sampled.orbit(initial, a.Real(1) / 10)
    print(f"Approximate continuous equation: {len(simulated)} trajectory(s)")

    # The global clock is an explicit argument of the nonautonomous field.
    t = a.RealVariable("t")
    timed_flow = a.OrdinaryDifferentialAlgebraicEquation(
        [a.dot(x) << (t - x)], a.RealVariablesBox({}), time=t)
    timed = a.ContinuousTimeEvolver[a.ApproximateTag](timed_flow)
    timed.configuration().set_step_size(0.03125)
    timed_sample = timed.orbit(initial, a.Real(1) / 16)
    print(f"Approximate nonautonomous equation: {len(timed_sample)} trajectory(s)")

    # Validated evolution encloses sets rather than sampling trajectories.
    integrator = a.TaylorPicardIntegrator(1e-5)
    validated = a.ContinuousTimeEvolver[a.ValidatedTag](decay, integrator)
    validated.configuration().set_maximum_step_size(0.05)
    validated.configuration().set_maximum_enclosure_radius(1.0)
    for semantics, name in ((a.Semantics.UPPER, "UPPER"), (a.Semantics.LOWER, "LOWER")):
        orbit = validated.orbit(initial, a.Real(1) / 20, semantics)
        print(f"Validated continuous equation {name}: {len(orbit.final())} final enclosure(s)")

    # Explicit numerical methods and input sampling for a disturbed flow.
    u = a.RealVariable("u")
    inputs = a.RealVariablesBox({u: (-1, 1)})
    disturbed = a.OrdinaryDifferentialAlgebraicInclusion([a.dot(x) << (u - x)], inputs)
    reach_method = a.InputApproximation(a.ZeroApproximation())
    endpoint_method = a.InputApproximation(a.ConstantApproximation())
    inclusion = a.ContinuousTimeEvolver[a.ValidatedTag](
        disturbed, integrator, reach_method, endpoint_method)
    inclusion.configuration().set_maximum_step_size(0.03125)
    inclusion_orbit = inclusion.orbit(initial, a.Real(1) / 16, a.Semantics.UPPER)
    print(f"Validated continuous inclusion UPPER: {len(inclusion_orbit.final())} final enclosure(s)")

    sampled_inclusion = a.ContinuousTimeEvolver[a.ApproximateTag](
        disturbed, a.MidpointInputSampling())
    sampled_inclusion.configuration().set_step_size(0.03125)
    sampled_orbit = sampled_inclusion.orbit(initial, a.Real(1) / 16)
    print(f"Approximate continuous inclusion: {len(sampled_orbit)} trajectory(s)")

    # Contracting discrete equation: point sampling and both validated semantics.
    contraction = a.DifferenceAlgebraicEquation([a.next(x) << x / 2])
    sampled_discrete = a.DiscreteTimeEvolver[a.ApproximateTag](contraction)
    sampled_ticks = sampled_discrete.orbit(exact_box(1.0, 1.0), a.Integer(1))
    print(f"Approximate discrete equation: {len(sampled_ticks)} trajectory(s)")

    validated_discrete = a.DiscreteTimeEvolver[a.ValidatedTag](contraction)
    validated_discrete.configuration().set_maximum_enclosure_radius(1.0)
    for semantics, name in ((a.Semantics.UPPER, "UPPER"), (a.Semantics.LOWER, "LOWER")):
        orbit = validated_discrete.orbit(initial, a.Integer(1), semantics)
        print(f"Validated discrete equation {name}: {len(orbit.final())} final enclosure(s)")

    # For a frozen checkpoint, use a.load_neural_function(directory).
    controller = a.make_function(a.NeuralParameterSnapshot(
        a.NeuralNetwork(1, [a.NeuralDenseLayerSpec(1, a.NeuralActivation.Identity)]),
        [0.5, 0.5]))
    feedback = a.apply(controller, a.RealVectorExpression([a.RealExpression(x)]))
    neural_output = a.RealVariable("neural_output")
    neural_map = a.DifferenceAlgebraicEquation(
        [a.next(x) << neural_output], [a.let(neural_output) << feedback[0]])
    neural_evolver = a.DiscreteTimeEvolver[a.ValidatedTag](neural_map)
    neural_orbit = neural_evolver.orbit(initial, a.Integer(2), a.Semantics.UPPER)
    print(f"Validated neural map UPPER: {len(neural_orbit.final())} final enclosure(s)")

    discrete_inclusion = a.DifferenceAlgebraicInclusion([a.next(x) << (x + u)], inputs)
    discrete_initial = exact_box(0.0, 0.0)
    sampled_discrete_inclusion = a.DiscreteTimeEvolver[a.ApproximateTag](
        discrete_inclusion, a.MidpointInputSampling())
    sampled_ticks = sampled_discrete_inclusion.orbit(discrete_initial, a.Integer(2))
    print(f"Approximate discrete inclusion: {len(sampled_ticks)} trajectory(s)")

    validated_discrete_inclusion = a.DiscreteTimeInclusionEvolver(discrete_inclusion)
    discrete_included = validated_discrete_inclusion.orbit(
        validated_discrete_inclusion.enclosure(discrete_initial), a.Integer(2), a.Semantics.UPPER)
    print(f"Validated discrete inclusion UPPER: {len(discrete_included.final())} final enclosure(s)")

    # Discrete-only topology of a continuous-time hybrid model.
    idle, active = a.DiscreteLocation(0), a.DiscreteLocation(1)
    activate, deactivate = a.DiscreteEvent("activate"), a.DiscreteEvent("deactivate")
    automaton = a.ContinuousTimeHybridAutomaton()
    automaton.new_mode(idle)
    automaton.new_mode(active)
    automaton.new_transition(idle, activate, active)
    automaton.new_transition(active, deactivate, idle)
    approximate_hybrid = a.HybridContinuousTimeEvolver[a.ApproximateTag](automaton)
    budget = a.HybridTime(a.Real(1), a.Integer(2))
    print(f"Hybrid transition model: {automaton.number_of_modes()} modes, "
          f"budget {budget.continuous_time()}, {budget.discrete_time()}")

    # A permissive discrete tick can follow either the map or the reset.
    space = a.RealSpace([x])
    tick_automaton = a.DiscreteTimeHybridAutomaton()
    tick_automaton.new_mode(idle, a.DifferenceAlgebraicEquation([a.next(x) << (x + 1)]))
    tick_automaton.new_mode(active, a.DifferenceAlgebraicEquation([a.next(x) << x]))
    tick_automaton.new_permissive_transition(
        idle, activate, active, [a.next(x) << (x + 2)], x >= 0, x <= 3)
    tick_initial_point = a.HybridApproximatePoint(
        a.HybridRealPoint(idle, space, a.Point[a.Real]([a.Real(1)])))
    approximate_tick = a.HybridDiscreteTimeEvolver[a.ApproximateTag](tick_automaton)
    sampled_branches = approximate_tick.orbit(tick_initial_point, a.Integer(1))
    print(f"Approximate hybrid discrete branches: {sampled_branches.number_of_trajectories()} trajectory(s)")

    validated_tick = a.HybridDiscreteTimeEvolver[a.ValidatedTag](tick_automaton)
    tick_initial_set = a.HybridEnclosure(
        idle, validated_discrete.enclosure(exact_box(0.875, 1.125)))
    tick_termination = a.HybridDiscreteTimeTerminationCriterion(a.Integer(0), a.Integer(1))
    validated_branches = validated_tick.orbit(tick_initial_set, tick_termination, a.Semantics.UPPER)
    print(f"Validated hybrid discrete UPPER branches: {len(validated_branches.final())} final enclosure(s)")

    # The auxiliary a=x+u determines the guard, invariant and reset.
    auxiliary = a.RealVariable("a")
    auxiliary_tick = a.DiscreteTimeHybridAutomaton()
    auxiliary_tick.new_mode(idle, a.DifferenceAlgebraicInclusion(
        [a.next(x) << (x + u)], [a.let(auxiliary) << (x + u)], inputs))
    auxiliary_tick.new_mode(active, a.DifferenceAlgebraicEquation([a.next(x) << x]))
    auxiliary_tick.new_permissive_transition(
        idle, activate, active, [a.next(x) << (auxiliary + 3)],
        auxiliary >= 0, auxiliary <= 0)

    sampled_auxiliary = a.HybridDiscreteTimeEvolver[a.ApproximateTag](
        auxiliary_tick, a.MidpointInputSampling())
    sampled_auxiliary_orbit = sampled_auxiliary.orbit(tick_initial_point, a.Integer(1))
    print(f"Approximate hybrid discrete inclusion: "
          f"{sampled_auxiliary_orbit.number_of_trajectories()} trajectory(s)")

    validated_auxiliary = a.HybridDiscreteTimeEvolver[a.ValidatedTag](auxiliary_tick)
    auxiliary_initial = a.HybridEnclosure(
        idle, validated_discrete.enclosure(exact_box(0.0, 1.0)))
    auxiliary_orbit = validated_auxiliary.orbit(auxiliary_initial, tick_termination, a.Semantics.UPPER)
    print(f"Validated hybrid inclusion with auxiliary guard/reset: "
          f"{len(auxiliary_orbit.final())} final enclosure(s)")

    # Continuous hybrid evolution, with no enabled event in this mode.
    flow_automaton = a.ContinuousTimeHybridAutomaton()
    flow_automaton.new_mode(idle, [a.dot(x) << -x])
    flow_point = tick_initial_point
    flow_budget = a.HybridTime(a.Real(1) / 20, a.Integer(1))
    flow_termination = a.HybridTerminationCriterion(flow_budget)
    sampled_flow = a.HybridContinuousTimeEvolver[a.ApproximateTag](flow_automaton)
    sampled_flow.configuration().set_step_size(0.05)
    sampled_flow_orbit = sampled_flow.orbit(flow_point, flow_termination)
    print(f"Approximate hybrid continuous equation: {len(sampled_flow_orbit)} curve(s)")

    validated_flow = a.HybridContinuousTimeEvolver[a.ValidatedTag](flow_automaton)
    validated_flow.set_integrator(a.TaylorPicardIntegrator(1e-5))
    validated_flow.configuration().set_maximum_step_size(0.05)
    validated_flow.configuration().set_maximum_enclosure_radius(1.0)
    hybrid_initial = a.HybridExactBox(
        idle, flow_automaton.continuous_state_space(idle), exact_box(0.875, 1.125))
    hybrid_orbit = validated_flow.orbit(hybrid_initial, flow_termination, a.Semantics.UPPER)
    print(f"Validated hybrid continuous equation: {len(hybrid_orbit.final())} final enclosure(s)")

    inclusion_automaton = a.ContinuousTimeHybridAutomaton()
    inclusion_automaton.new_mode(idle, disturbed)
    inclusion_budget = a.HybridTime(a.Real(1) / 16, a.Integer(1))
    inclusion_termination = a.HybridTerminationCriterion(inclusion_budget)
    sampled_hybrid_inclusion = a.HybridContinuousTimeEvolver[a.ApproximateTag](
        inclusion_automaton, a.MidpointInputSampling())
    sampled_hybrid_inclusion.configuration().set_step_size(0.03125)
    sampled_hybrid_orbit = sampled_hybrid_inclusion.orbit(flow_point, inclusion_termination)
    print(f"Approximate hybrid continuous inclusion: {len(sampled_hybrid_orbit)} curve(s)")

    hybrid_inclusion = a.HybridContinuousTimeEvolver[a.ValidatedTag](inclusion_automaton)
    hybrid_inclusion.set_integrator(integrator, reach_method, endpoint_method)
    hybrid_inclusion.configuration().set_maximum_step_size(0.03125)
    hybrid_included = hybrid_inclusion.orbit(hybrid_initial, inclusion_termination, a.Semantics.UPPER)
    print(f"Validated hybrid continuous inclusion: {len(hybrid_included.final())} final enclosure(s)")

    # First-order PDE: the same two-dimensional, three-component
    # constant-coefficient hyperbolic problem as in the C++ tutorial.
    rho, c = a.Real(1) / 2, a.Real(1)
    mass = a.RealMatrix([[rho, 0, 0], [0, rho, 0], [0, 0, 1]])
    b0 = a.RealMatrix([[0, 0, 1], [0, 0, 0], [rho * c * c, 0, 0]])
    b1 = a.RealMatrix([[0, 0, 0], [0, 0, 1], [0, rho * c * c, 0]])
    eigenvalues = a.RealVector([c, 0, -c])
    det = a.sqrt(1 + rho * rho * c * c)
    c1, cr = 1 / det, rho * c / det
    t0 = a.RealMatrix([[c1, 0, c1], [0, 1, 0], [cr, 0, -cr]])
    t1 = a.RealMatrix([[0, 1, 0], [c1, 0, c1], [cr, 0, -cr]])
    coords = a.EffectiveVectorMultivariateFunction.identity(2)
    zero = a.EffectiveScalarMultivariateFunction.constant(2, a.Real(0))
    forcing = a.EffectiveVectorMultivariateFunction.zeros(3, 3)
    profile = a.EffectiveVectorMultivariateFunction(
        [a.sin(coords[0]), a.sin(coords[1]), zero])
    pde = a.FirstOrderPDE(mass, forcing)
    pde.add_direction(b0, eigenvalues, t0).add_direction(b1, eigenvalues, t1)
    solution = a.first_order_pde(pde, profile, a.double_precision)
    print(f"First-order PDE: {solution.uts.size(0)} x "
          f"{solution.uts.size(1)} x {solution.uts.size(2)} grid samples")


if __name__ == "__main__":
    main()
