import pyariadne_evolution as a

def test_evolution_bindings():
    names = ("Semantics", "Enclosure", "ContinuousTimeEvolver", "ApproximateTag", "ValidatedTag",
             "OrdinaryDifferentialAlgebraicEquation", "OrdinaryDifferentialAlgebraicInclusion",
             "DiscreteTimeEvolver", "DiscreteTimeValidatedEvolverConfiguration", "HybridTime",
             "HybridEnclosure", "HybridBoundedConstraintSet", "HybridContinuousTimeEvolver", "recombine",
             "EnclosureRecombinerInterface", "EnclosureRecombiner",
             "ReferenceEnclosureRecombiner", "EnclosureRecombinationContext",
             "EnclosureRecombinationResult", "EnclosureRecombinationOutput")
    for name in names:
        assert hasattr(a, name), f"Missing evolution binding: {name}"
    assert a.Semantics.UPPER != a.Semantics.LOWER
    assert not hasattr(a, "VectorField")
    assert not hasattr(a, "DifferentialInclusion")
    for old_name in ("VectorFieldEvolver", "DifferenceAlgebraicEquationEvolver", "GeneralHybridEvolver"):
        assert not hasattr(a, old_name)


def test_paradigm_contracts():
    import unittest
    approximate = a.ContinuousTimeEvolver[a.ApproximateTag]
    validated = a.ContinuousTimeEvolver[a.ValidatedTag]
    assert approximate is not validated
    assert a.DiscreteTimeEvolver[a.ValidatedTag] is a.DiscreteTimeValidatedEvolver
    assert a.HybridContinuousTimeEvolver[a.ApproximateTag] is a.HybridContinuousTimeApproximateEvolver
    case = unittest.TestCase()
    assert a.DiscreteTimeEvolver[a.ApproximateTag] is a.DiscreteTimeApproximateEvolver
    assert a.DiscreteTimeEvolver[a.ApproximateTag] is not a.DiscreteTimeEvolver[a.ValidatedTag]
    x = a.RealVariable("x")
    equation = a.OrdinaryDifferentialAlgebraicEquation([a.dot(x) << x])
    initial = a.RealExpressionBoundedConstraintSet([(a.dec_(0.9) <= x) & (x <= a.dec_(1.1))], [])
    sampled = approximate(equation)
    assert sampled.orbit(initial, a.Real(1)/16).time_domain_type() == a.TimeDomainType.CONTINUOUS
    with case.assertRaises(TypeError):
        sampled.orbit(initial, a.Real(1)/16, a.Semantics.UPPER)
    certified = validated(equation, a.TaylorPicardIntegrator(1e-5))
    configuration = certified.configuration()
    assert configuration.recombination_group_size() == 0
    configuration.set_recombination_group_size(2)
    configuration.set_recombination_context(a.EnclosureRecombinationContext(2.0))
    assert configuration.recombination_group_size() == 2
    assert configuration.recombination_context().maximum_enclosure_radius == 2.0
    with case.assertRaises(TypeError):
        certified.orbit(initial, a.Real(1)/16)


def test_difference_algebraic_equation_configuration():
    from pyariadne_evolution import DifferenceAlgebraicEquation, DiscreteTimeEvolver, ValidatedTag, RealVariable, next
    x = RealVariable("x")
    evolver = DiscreteTimeEvolver[ValidatedTag](DifferenceAlgebraicEquation([next(x) << x / 2]))
    config = evolver.configuration()
    config.set_maximum_enclosure_radius(1.0)
    assert config.recombination_group_size() == 0
    config.set_recombination_group_size(2)
    assert config.recombination_group_size() == 2
    config.set_recombination_context(a.EnclosureRecombinationContext(2.0))
    assert config.recombination_context().maximum_enclosure_radius == 2.0
    assert str(config)


def test_continuous_recombination():
    x = a.RealVariable("x")
    evolver = a.DiscreteTimeEvolver[a.ValidatedTag](a.DifferenceAlgebraicEquation([a.next(x) << x / 2]))
    evolver.configuration().set_maximum_enclosure_radius(1.0)
    initial = a.RealExpressionBoundedConstraintSet(
        [(a.dec_(0.9) <= x) & (x <= a.dec_(1.1))], [])
    orbit = evolver.orbit(initial, a.Integer(1), a.Semantics.UPPER)
    source = orbit.final()[0]
    result = a.recombine([source, source])
    assert isinstance(result, a.Enclosure)
    assert result.state_set() is not None
    assert isinstance(a.recombine([source]), a.Enclosure)
    concrete = a.ReferenceEnclosureRecombiner()
    handle = a.EnclosureRecombiner(concrete)
    handle = a.EnclosureRecombiner(handle)
    assert isinstance(concrete.clone(), a.ReferenceEnclosureRecombiner)
    del concrete
    batch = handle.recombine([source, source])
    assert len(batch.outputs) == 1
    assert batch.outputs[0].source_indices == [0, 1]
    assert isinstance(batch.outputs[0].enclosure, a.Enclosure)
    assert batch.discarded_sources == []
    assert batch.radius_limit_satisfied
    assert str(handle) == "ParallelReferenceEnclosureRecombiner()"
    assert a.EnclosureRecombinationContext().maximum_enclosure_radius is None
    small = a.EnclosureRecombinationContext(0.01)
    assert small.maximum_enclosure_radius == 0.01
    constrained = handle.recombine([source, source], small)
    assert not constrained.radius_limit_satisfied
    assert constrained.outputs[0].source_indices == [0, 1]
    assert handle.recombine([source], a.EnclosureRecombinationContext(1.0)).radius_limit_satisfied
    assert handle.recombine([]).outputs == []
    assert handle.recombine([]).discarded_sources == []
    try:
        a.recombine([])
    except RuntimeError:
        pass
    else:
        raise AssertionError("An empty source list must be rejected")


def test_ordinary_equation_consumers():
    import unittest
    x, t, p, output = (a.RealVariable(name) for name in ("x", "t", "p", "output"))
    equation = a.OrdinaryDifferentialAlgebraicEquation(
        [a.dot(x) << 1], [a.let(output) << (2*x)])
    integrator = a.TaylorPicardIntegrator(1e-5)
    evolver = a.ContinuousTimeEvolver[a.ValidatedTag](equation, integrator)
    initial = a.RealExpressionBoundedConstraintSet([(0 <= x) & (x <= 0)], [])
    orbit = evolver.orbit(initial, a.Real(1)/16, a.Semantics.UPPER)
    assert orbit.time_domain_type() == a.TimeDomainType.CONTINUOUS
    assert orbit.semantics() == a.Semantics.UPPER
    with unittest.TestCase().assertRaises(ValueError):
        evolver.orbit(initial, a.Real(1)/16, a.Semantics.NONE)
    assert orbit.final().size() > 0
    assert orbit.final()[0].state_set().dimension() == 1
    assert orbit.final()[0].state_auxiliary_set().dimension() == 2
    assert orbit.final()[0].range_of(output - 2*x) is not None
    assert orbit.final().range_of(output - 2*x) is not None
    assert orbit.reach().range_of(x + 0) is not None
    for solver in (a.ExponentialSeriesIntegrator(tolerance=1e-6),
                   a.PosteriorTaylorIntegrator(tolerance=1e-6)):
        native = a.ContinuousTimeEvolver[a.ValidatedTag](equation, solver)
        native.configuration().set_maximum_step_size(0.03125)
        result = native.orbit(initial, a.Real(1)/16, a.Semantics.UPPER)
        assert result.reach().size() >= 2
        assert result.final().size() == 1
        assert result.final()[0].state_auxiliary_set().dimension() == 2
    assert isinstance(a.ContinuousTimeEvolver[a.ApproximateTag](equation), a.ContinuousTimeEvolver[a.ApproximateTag])
    timed = a.OrdinaryDifferentialAlgebraicEquation(
        [a.dot(x) << (t - x)], a.RealVariablesBox({}), time=t)
    timed_evolver = a.ContinuousTimeEvolver[a.ValidatedTag](timed, integrator)
    timed_evolver.configuration().set_maximum_step_size(0.03125)
    timed_orbit = timed_evolver.orbit(initial, a.Real(1)/16, a.Semantics.UPPER)
    assert timed_orbit.final().size() > 0
    assert timed_orbit.reach().size() >= 2
    parameterised = a.OrdinaryDifferentialAlgebraicEquation(
        [a.dot(x) << (p - x)], a.RealVariablesBox({p: (0, 1)}))
    parameterised_evolver = a.ContinuousTimeEvolver[a.ValidatedTag](parameterised, integrator)
    parameterised_evolver.configuration().set_maximum_step_size(0.03125)
    parameterised_orbit = parameterised_evolver.orbit(initial, a.Real(1)/16, a.Semantics.UPPER)
    assert parameterised_orbit.final().size() > 0
    assert parameterised_orbit.reach().size() >= 2
    parameterised_lower = parameterised_evolver.orbit(initial, a.Real(1)/16, a.Semantics.LOWER)
    assert parameterised_lower.time_domain_type() == a.TimeDomainType.CONTINUOUS
    assert parameterised_lower.semantics() == a.Semantics.LOWER
    assert parameterised_lower.final().size() == 1
    assert parameterised_lower.final()[0].state_set().dimension() == 1
    assert parameterised_lower.reach().size() >= 2
    resumed = parameterised_evolver.orbit(parameterised_lower.final()[0], a.Real(1)/16, a.Semantics.LOWER)
    assert resumed.final().size() == 1
    timed_evolver = a.ContinuousTimeEvolver[a.ApproximateTag](timed)
    timed_evolver.configuration().set_step_size(0.03125)
    timed_evolver.orbit(initial, a.Real(1)/16)
    for field in (parameterised,):
        with unittest.TestCase().assertRaises(ValueError):
            a.ContinuousTimeEvolver[a.ApproximateTag](field)


def test_common_inclusion_consumers():
    import unittest
    x, t, p, u = (a.RealVariable(name) for name in ("x", "t", "p", "u"))
    system = a.OrdinaryDifferentialAlgebraicInclusion(
        [a.dot(x) << (t + p + u)], a.RealVariablesBox({u: (-1, 1)}),
        a.RealVariablesBox({p: (0, 1)}), time=t)
    integrator = a.TaylorPicardIntegrator(1e-6)
    selected = a.ContinuousTimeEvolver[a.ValidatedTag](
        system, integrator, a.InputApproximation(a.ZeroApproximation()),
        a.InputApproximation(a.ConstantApproximation()))
    boxes = a.ContinuousTimeEvolver[a.ValidatedTag](system, a.TaylorMultifunctionIntegrator())
    # Native equation solvers without the single-flow capability cannot be
    # selected as the backend of the high-order inclusion algorithm.
    for native in (a.ExponentialSeriesIntegrator(), a.PosteriorTaylorIntegrator()):
        with unittest.TestCase().assertRaises(TypeError):
            a.ContinuousTimeEvolver[a.ValidatedTag](
                system, native, a.InputApproximation(a.ZeroApproximation()),
                a.InputApproximation(a.ConstantApproximation()))
    initial = a.RealExpressionBoundedConstraintSet([(0 <= x) & (x <= 0)], [])
    for evolver in (selected, boxes):
        evolver.configuration().set_maximum_step_size(0.03125)
        result = evolver.orbit(initial, a.Real(1)/16, a.Semantics.UPPER)
        assert result.final().size() > 0
        assert result.final()[0].state_set().dimension() == 1
        assert result.reach().size() >= 2
        lower = evolver.orbit(initial, a.Real(1)/16, a.Semantics.LOWER)
        assert lower.final().size() == 1
        assert lower.final()[0].state_set().dimension() == 1
        assert lower.reach().size() >= 2
        resumed = evolver.orbit(lower.final()[0], a.Real(1)/32, a.Semantics.LOWER)
        assert resumed.final().size() == 1
        held = evolver.orbit(lower.final()[0], a.Real(0), a.Semantics.LOWER)
        assert held.final().size() == 1


def test_ordinary_approximate_evolution():
    import unittest

    x, u, p = (a.RealVariable(name) for name in ("x", "u", "p"))
    equation = a.DifferenceAlgebraicEquation([a.next(x) << x / 2])
    sampled = a.DiscreteTimeEvolver[a.ApproximateTag](equation)
    box = a.FloatDPExactBox([(a.FloatDP(1, a.dp), a.FloatDP(1, a.dp))])
    sampled_orbit = sampled.orbit(box, a.Integer(2))
    assert len(sampled_orbit) == 1
    assert sampled_orbit.time_domain_type() == a.TimeDomainType.DISCRETE
    assert sampled_orbit.semantics() == a.Semantics.NONE
    assert len(sampled.orbit(a.FloatDPUpperBox(box), a.Integer(2))) == 1
    with unittest.TestCase().assertRaises(TypeError):
        sampled.orbit(box, a.Integer(2), a.Semantics.UPPER)

    validated = a.DiscreteTimeEvolver[a.ValidatedTag](equation)
    seed = validated.enclosure(box)
    with unittest.TestCase().assertRaises(ValueError):
        validated.orbit(seed, a.Integer(2), a.Semantics.NONE)
    for semantics in (a.Semantics.UPPER, a.Semantics.LOWER):
        orbit = validated.orbit(seed, a.Integer(2), semantics)
        assert orbit.time_domain_type() == a.TimeDomainType.DISCRETE
        assert orbit.semantics() == semantics
        assert len(orbit.final()) == 1
        assert orbit.initial().state_set().dimension() == 1
        assert len(orbit.intermediate()) >= 1

    # Both input policies are explicit; no implicit selection of an input.
    model = a.OrdinaryDifferentialAlgebraicInclusion(
        [a.dot(x) << u], a.RealVariablesBox({u: (-1, 1)}))
    initial = a.RealExpressionBoundedConstraintSet([(0 <= x) & (x <= 0)], [])
    approximate = a.ContinuousTimeEvolver[a.ApproximateTag]
    midpoint = a.MidpointInputSampling()
    uniform = a.UniformInputSampling(17)
    assert uniform.seed() == 17
    assert isinstance(midpoint.clone(), a.MidpointInputSampling)
    for policy in (midpoint, uniform):
        evolver = approximate(model, policy)
        evolver.configuration().set_step_size(0.03125)
        assert len(evolver.orbit(initial, a.Real(1)/16)) == 1

    parameterized = a.OrdinaryDifferentialAlgebraicEquation(
        [a.dot(x) << p], a.RealVariablesBox({p: (0, 1)}))
    parameters = a.RealValuation()
    parameters.set(p, a.Real(1)/2)
    chosen = approximate(parameterized, parameters)
    assert len(chosen.constant_parameters()) == 1
    assert len(chosen.orbit(initial, a.Real(1)/16)) == 1


def test_hybrid_continuous_access():
    x = a.RealVariable("x")
    location = a.DiscreteLocation(1)
    system = a.ContinuousTimeHybridAutomaton()
    system.new_mode(location, [a.dot(x) << 1])
    space = a.RealSpace([x])
    termination = a.HybridTerminationCriterion(a.HybridTime(a.Real(1)/16, a.Integer(1)))

    sampled = a.HybridContinuousTimeEvolver[a.ApproximateTag](system)
    point = a.HybridRealPoint(location, space, a.Point[a.Real]([a.Real(0)]))
    assert len(sampled.orbit(point, termination)) > 0

    validated = a.HybridContinuousTimeEvolver[a.ValidatedTag](system)
    validated.configuration().set_maximum_step_size(0.03125)
    box = a.HybridExactBox(location, space, a.FloatDPExactBox([(a.FloatDP(0, a.dp), a.FloatDP(0, a.dp))]))
    orbit = validated.orbit(box, termination, a.Semantics.UPPER)
    assert len(orbit.final()) > 0
    assert orbit.final()[0].location() == location
    assert orbit.final()[0].range_of(x + 0) is not None
    assert orbit.final().range_of(x + 0) is not None

    constraints = a.RealExpressionBoundedConstraintSet([(0 <= x) & (x <= 0)], [])
    bounded = a.HybridBoundedConstraintSet(location, constraints)
    assert bounded.location() == location
    assert validated.enclosure(bounded).location() == location
    bounded_orbit = validated.orbit(bounded, termination, a.Semantics.UPPER)
    assert len(bounded_orbit.final()) > 0
    assert bounded_orbit.final()[0].location() == location


def test_discrete_inclusion_and_hybrid_access():
    x, u = (a.RealVariable(name) for name in ("x", "u"))
    inputs = a.RealVariablesBox({u: (-1, 1)})
    inclusion = a.DifferenceAlgebraicInclusion([a.next(x) << x + u], inputs)
    box = a.FloatDPExactBox([(a.FloatDP(0, a.dp), a.FloatDP(0, a.dp))])
    sampled = a.DiscreteTimeEvolver[a.ApproximateTag](inclusion, a.MidpointInputSampling())
    assert len(sampled.orbit(box, a.Integer(1))) > 0
    validated = a.DiscreteTimeInclusionEvolver(inclusion)
    assert len(validated.orbit(validated.enclosure(box), a.Integer(1), a.Semantics.UPPER).final()) > 0

    location = a.DiscreteLocation(1)
    system = a.DiscreteTimeHybridAutomaton()
    system.new_mode(location, inclusion)
    hybrid_sampled = a.HybridDiscreteTimeEvolver[a.ApproximateTag](system, a.MidpointInputSampling())
    point = a.HybridApproximatePoint(a.HybridRealPoint(location, a.RealSpace([x]), a.Point[a.Real]([a.Real(0)])))
    assert hybrid_sampled.orbit(point, a.Integer(1)).number_of_trajectories() > 0
    hybrid_validated = a.HybridDiscreteTimeEvolver[a.ValidatedTag](system)
    initial = a.HybridEnclosure(location, validated.enclosure(box))
    termination = a.HybridDiscreteTimeTerminationCriterion(a.Integer(0), a.Integer(1))
    assert len(hybrid_validated.orbit(initial, termination, a.Semantics.UPPER).final()) > 0


def test_first_order_pde_binding_access():
    # The installed tutorial exercises the solver; do not duplicate
    # the numerical PDE regression in Python.
    for name in ("FirstOrderPDE", "FirstOrderPDESolutionDP",
                 "FirstOrderPDESolutionMP", "FirstOrderPDEGridDP",
                 "FirstOrderPDEGridMP", "first_order_pde"):
        assert hasattr(a, name), f"Missing PDE binding: {name}"
    assert callable(a.first_order_pde)


def test_neural_function_evolution():
    import tempfile
    from pathlib import Path

    x, u = a.RealVariable("x"), a.RealVariable("u")
    snapshot = a.NeuralParameterSnapshot(
        a.NeuralNetwork(1, [a.NeuralDenseLayerSpec(1, a.NeuralActivation.Identity)]),
        [0.5, 0.5])
    with tempfile.TemporaryDirectory() as temporary:
        directory = str(Path(temporary) / "checkpoint")
        a.neural_save_snapshot_atomic(snapshot, directory)
        network = a.load_neural_function(directory)
    output = a.apply(network, a.RealVectorExpression([a.RealExpression(x)]))
    assert output.is_application()
    mapping = a.DifferenceAlgebraicEquation([a.next(x) << u], [a.let(u) << output[0]])
    evolver = a.DiscreteTimeEvolver[a.ValidatedTag](mapping)
    initial = a.RealExpressionBoundedConstraintSet([(0 <= x) & (x <= a.Real(1)/2)], [])
    orbit = evolver.orbit(initial, a.Integer(2), a.Semantics.UPPER)
    assert len(orbit.final()) == 1
    assert orbit.final()[0].state_set().dimension() == 1
    bounds = orbit.final().range_of(a.RealExpression(x))
    assert bounds.lower_bound().raw().get_d() <= 0.75
    assert bounds.upper_bound().raw().get_d() >= 0.875
    assert bounds.lower_bound().raw().get_d() > 0.749
    assert bounds.upper_bound().raw().get_d() < 0.876

    flow_network = a.make_function(a.NeuralParameterSnapshot(
        a.NeuralNetwork(1, [a.NeuralDenseLayerSpec(1, a.NeuralActivation.Identity)]),
        [1.0, 1.0]))
    feedback = a.apply(flow_network, a.RealVectorExpression([a.RealExpression(x)]))
    equation = a.OrdinaryDifferentialAlgebraicEquation(
        [a.dot(x) << (u - x)], [a.let(u) << feedback[0]])
    flow = a.ContinuousTimeEvolver[a.ValidatedTag](equation, a.TaylorPicardIntegrator(1e-5))
    flow.configuration().set_maximum_step_size(0.03125)
    point = a.RealExpressionBoundedConstraintSet([(0 <= x) & (x <= 0)], [])
    result = flow.orbit(point, a.Real(1)/16, a.Semantics.UPPER)
    assert len(result.final()) == 1
    bounds = result.final().range_of(a.RealExpression(x))
    assert bounds.lower_bound().raw().get_d() <= 0.0625
    assert bounds.upper_bound().raw().get_d() >= 0.0625
    assert bounds.lower_bound().raw().get_d() > 0.0624
    assert bounds.upper_bound().raw().get_d() < 0.0626


if __name__ == "__main__":
    test_neural_function_evolution()
    test_first_order_pde_binding_access()
    test_evolution_bindings()
    test_paradigm_contracts()
    test_difference_algebraic_equation_configuration()
    test_continuous_recombination()
    test_ordinary_equation_consumers()
    test_common_inclusion_consumers()
    test_ordinary_approximate_evolution()
    test_hybrid_continuous_access()
    test_discrete_inclusion_and_hybrid_access()
