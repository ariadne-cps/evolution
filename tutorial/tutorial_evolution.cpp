/***************************************************************************
 *            tutorial_evolution.cpp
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

/** @file tutorial/tutorial_evolution.cpp
 *  @brief Demonstrate continuous, discrete and hybrid evolution of dynamical systems.
 */

#include "ariadne-evolution.hpp"

using namespace Ariadne;

int main() {
    // Continuous-time system: a one-dimensional stable vector field.
    RealVariable x("x");
    List<DottedRealAssignment> dynamics;
    dynamics.append(dot(x) = -x);
    OrdinaryDifferentialAlgebraicEquation decay(dynamics);
    ContinuousTimeEvolver<ApproximateTag> approximate_continuous_evolver(decay);
    approximate_continuous_evolver.configuration().set_step_size(0.05);
    approximate_continuous_evolver.configuration().set_sampling_count(x, 1u);

    RealExpressionBoundedConstraintSet initial({0.9_dec <= x <= 1.1_dec});
    auto simulated = approximate_continuous_evolver.orbit(initial, 0.1_dec);
    std::cout << "Approximate continuous equation: " << simulated.curves().size()
              << " trajectory(s)\n";

    // Nonautonomous equation: the global clock t is a genuine field argument.
    const TimeVariable t;
    const OrdinaryDifferentialAlgebraicEquation timed_flow({dot(x) = t - x});
    ContinuousTimeEvolver<ApproximateTag> timed_approximate(timed_flow);
    timed_approximate.configuration().set_step_size(0.03125);
    auto timed_sample = timed_approximate.orbit(initial, Real(0.0625_x));
    std::cout << "Approximate nonautonomous equation: "
              << timed_sample.curves().size() << " trajectory(s)\n";

    // Validated continuous evolution: an enclosure, not a sampled trajectory.
    // The short time horizon keeps the demonstration inexpensive.
    TaylorPicardIntegrator integrator(StepMaximumError(1e-5));
    ContinuousTimeEvolver<ValidatedTag> validated(decay, integrator);
    validated.configuration().set_maximum_step_size(0.05);
    validated.configuration().set_maximum_enclosure_radius(1.0);
    auto validated_orbit = validated.orbit(initial, Real(0.05_dec), Semantics::UPPER);
    std::cout << "Validated continuous equation UPPER: " << validated_orbit.final().size()
              << " final enclosure(s)\n";
    const auto validated_lower = validated.orbit(initial, Real(0.05_dec), Semantics::LOWER);
    std::cout << "Validated continuous equation LOWER: " << validated_lower.final().size()
              << " final enclosure(s)\n";

    // The same evolver and Orbit type handle measurable uncertain inputs.
    // Exactly one tube-rigorous reach method and one endpoint method are chosen.
    RealVariable u("u");
    OrdinaryDifferentialAlgebraicInclusion disturbed(
        {dot(x) = u - x}, RealVariablesBox({-1 <= u <= 1}));
    ContinuousTimeEvolver<ValidatedTag> inclusion(disturbed, integrator, ZeroApproximation(), ConstantApproximation());
    inclusion.configuration().set_maximum_step_size(0.03125);
    const auto inclusion_orbit = inclusion.orbit(initial, Real(0.0625_x), Semantics::UPPER);
    std::cout << "Validated continuous inclusion UPPER: "
              << inclusion_orbit.final().size() << " final enclosure(s)\n";

    ContinuousTimeEvolver<ApproximateTag> sampled_continuous_inclusion(
        disturbed, MidpointInputSampling());
    sampled_continuous_inclusion.configuration().set_step_size(0.03125);
    auto sampled_inclusion_orbit = sampled_continuous_inclusion.orbit(initial, Real(0.0625_x));
    std::cout << "Approximate continuous inclusion: "
              << sampled_inclusion_orbit.curves().size() << " trajectory(s)\n";

    // Discrete-time system: one step of a contracting difference equation.
    List<PrimedRealAssignment> updates;
    updates.append(next(x) = 0.5_dec * x);
    DifferenceAlgebraicEquation contraction(updates);
    DiscreteTimeEvolver<ApproximateTag> sampled_discrete_equation(contraction);
    const ExactBoxType equation_point({
        {1.0_x, 1.0_x}
    });
    auto sampled_equation_ticks = sampled_discrete_equation.orbit(equation_point, Integer(1));
    std::cout << "Approximate discrete equation: " << sampled_equation_ticks.curves().size()
              << " trajectory(s)\n";

    DiscreteTimeEvolver<ValidatedTag> validated_discrete_evolver(contraction);
    validated_discrete_evolver.configuration().set_maximum_enclosure_radius(1.0);
    auto discrete = validated_discrete_evolver.orbit(initial, DifferenceAlgebraicEquation::TimeType(1), Semantics::UPPER);
    std::cout << "Validated discrete equation UPPER: " << discrete.final().size()
              << " final enclosure(s)\n";
    const auto discrete_lower = validated_discrete_evolver.orbit(
        initial, Integer(1), Semantics::LOWER);
    std::cout << "Validated discrete equation LOWER: " << discrete_lower.final().size()
              << " final enclosure(s)\n";

    // A frozen neural controller is a mathematical Function, not a new
    // kind of dynamical system. For a checkpoint, use load_neural_function(directory).
    const auto controller = make_function(NeuralParameterSnapshot(
        NeuralNetwork(1, {
                             {1, NeuralActivation::Identity}
    }),
        {0.5, 0.5}));
    const auto feedback = Ariadne::apply(controller, RealVectorExpression({RealExpression(x)}));
    RealVariable neural_output("neural_output");
    const DifferenceAlgebraicEquation neural_map(
        List<PrimedRealAssignment>{next(x) = neural_output},
        List<RealAssignment>{let(neural_output) = feedback[0]});
    DiscreteTimeEvolver<ValidatedTag> neural_evolver(neural_map);
    const auto neural_orbit = neural_evolver.orbit(initial, Integer(2), Semantics::UPPER);
    std::cout << "Validated neural map UPPER: " << neural_orbit.final().size()
              << " final enclosure(s)\n";

    // The same structured inclusion can be sampled or fully enclosed.
    const DifferenceAlgebraicInclusion discrete_inclusion(
        List<PrimedRealAssignment>{next(x) = x + u},
        RealVariablesBox({-1 <= u <= 1}));
    DiscreteTimeEvolver<ApproximateTag> sampled_discrete_inclusion(
        discrete_inclusion, MidpointInputSampling());
    const ExactBoxType discrete_initial({
        {0.0_x, 0.0_x}
    });
    auto sampled_ticks = sampled_discrete_inclusion.orbit(discrete_initial, Integer(2));
    std::cout << "Approximate discrete inclusion: " << sampled_ticks.curves().size()
              << " trajectory(s)\n";

    DiscreteTimeInclusionEvolver validated_discrete_inclusion(discrete_inclusion);
    const auto discrete_included = validated_discrete_inclusion.orbit(
        validated_discrete_inclusion.enclosure(discrete_initial), Integer(2), Semantics::UPPER);
    std::cout << "Validated discrete inclusion UPPER: "
              << discrete_included.final().size() << " final enclosure(s)\n";

    // Discrete-only hybrid system: the same two-mode automaton as the
    // Python tutorial. The simulation budget counts time and jumps.
    const DiscreteLocation idle(0), active(1);
    const DiscreteEvent activate("activate"), deactivate("deactivate");
    ContinuousTimeHybridAutomaton automaton;
    automaton.new_mode(idle);
    automaton.new_mode(active);
    automaton.new_transition(idle, activate, active);
    automaton.new_transition(active, deactivate, idle);

    HybridContinuousTimeEvolver<ApproximateTag> approximate_hybrid_continuous_evolver(automaton);
    HybridTime budget(1.0_x, 2);
    std::cout << "Hybrid transition model: " << automaton.locations().size()
              << " modes, budget " << budget.continuous_time() << ", " << budget.discrete_time() << "\n";
    (void)approximate_hybrid_continuous_evolver;

    // A permissive discrete hybrid tick has both a map and a reset successor.
    DiscreteTimeHybridAutomaton tick_automaton;
    tick_automaton.new_mode(idle, DifferenceAlgebraicEquation(
                                      List<PrimedRealAssignment>{next(x) = x + 1}));
    tick_automaton.new_mode(active, DifferenceAlgebraicEquation(
                                        List<PrimedRealAssignment>{next(x) = x}));
    tick_automaton.new_permissive_transition(idle, activate, active,
                                             {next(x) = x + 2}, x >= 0, x <= 3);

    HybridDiscreteTimeEvolver<ApproximateTag> approximate_tick_evolver(tick_automaton);
    const HybridApproximatePoint tick_initial_point(
        idle, RealSpace({x}), FloatDPApproximationPoint({1.0_x}, dp));
    const auto sampled_branches = approximate_tick_evolver.orbit(tick_initial_point, Integer(1));
    std::cout << "Approximate hybrid discrete branches: "
              << sampled_branches.number_of_trajectories() << " trajectory(s)\n";

    HybridDiscreteTimeEvolver<ValidatedTag> validated_tick_evolver(tick_automaton);
    const HybridEnclosure tick_initial_set(
        idle, validated_discrete_evolver.enclosure(ExactBoxType({
                  {0.875_x, 1.125_x}
    })));
    const auto validated_branches = validated_tick_evolver.orbit(
        tick_initial_set, HybridDiscreteTimeTerminationCriterion(Integer(0), Integer(1)),
        Semantics::UPPER);
    std::cout << "Validated hybrid discrete UPPER branches: "
              << validated_branches.final().size() << " final enclosure(s)\n";

    // A single additional hybrid inclusion example shows why auxiliary
    // variables are not independent inputs: a[0]=x[0]+u[0] determines
    // both the permissive guard and the reset, with the full input box.
    const RealVariable a("a");
    DiscreteTimeHybridAutomaton auxiliary_tick_automaton;
    auxiliary_tick_automaton.new_mode(idle, DifferenceAlgebraicInclusion(
                                                List<PrimedRealAssignment>{next(x) = x + u},
                                                List<RealAssignment>{let(a) = x + u},
                                                RealVariablesBox({-1 <= u <= 1})));
    auxiliary_tick_automaton.new_mode(active, DifferenceAlgebraicEquation(
                                                  List<PrimedRealAssignment>{next(x) = x}));
    auxiliary_tick_automaton.new_permissive_transition(
        idle, activate, active, {next(x) = a + 3}, a >= 0, a <= 0);
    HybridDiscreteTimeEvolver<ApproximateTag> sampled_auxiliary_ticks(
        auxiliary_tick_automaton, MidpointInputSampling());
    const auto sampled_auxiliary_orbit = sampled_auxiliary_ticks.orbit(tick_initial_point, Integer(1));
    std::cout << "Approximate hybrid discrete inclusion: "
              << sampled_auxiliary_orbit.number_of_trajectories() << " trajectory(s)\n";

    HybridDiscreteTimeEvolver<ValidatedTag> auxiliary_tick_evolver(auxiliary_tick_automaton);
    const HybridEnclosure auxiliary_tick_initial(
        idle, validated_discrete_evolver.enclosure(ExactBoxType({
                  {0.0_x, 1.0_x}
    })));
    const auto auxiliary_tick_orbit = auxiliary_tick_evolver.orbit(
        auxiliary_tick_initial,
        HybridDiscreteTimeTerminationCriterion(Integer(0), Integer(1)), Semantics::UPPER);
    std::cout << "Validated hybrid inclusion with auxiliary guard/reset: "
              << auxiliary_tick_orbit.final().size() << " final enclosure(s)\n";

    // Hybrid validated evolution with continuous dynamics in a single mode.
    // No events are enabled: this isolates the continuous flow in a hybrid
    // enclosure, with a short maximum time and at most one discrete jump.
    ContinuousTimeHybridAutomaton flow_automaton;
    List<DottedRealAssignment> hybrid_dynamics;
    hybrid_dynamics.append(dot(x) = -x);
    flow_automaton.new_mode(idle, hybrid_dynamics);
    const HybridApproximatePoint flow_point(idle, RealSpace({x}), FloatDPApproximationPoint({1.0_x}, dp));
    const HybridTime flow_budget(Real(1 / 20_q), Integer(1));
    HybridContinuousTimeEvolver<ApproximateTag> sampled_flow(flow_automaton);
    sampled_flow.configuration().set_step_size(0.05);
    const auto sampled_flow_orbit = sampled_flow.orbit(flow_point, flow_budget);
    std::cout << "Approximate hybrid continuous equation: " << sampled_flow_orbit.size()
              << " curve(s)\n";

    HybridContinuousTimeEvolver<ValidatedTag> validated_hybrid_continuous_evolver(flow_automaton);
    validated_hybrid_continuous_evolver.set_integrator(TaylorPicardIntegrator(StepMaximumError(1e-5)));
    validated_hybrid_continuous_evolver.configuration().set_maximum_step_size(0.05);
    validated_hybrid_continuous_evolver.configuration().set_maximum_enclosure_radius(1.0);
    // ExactBoxType uses double-exact bounds: use dyadic values 7/8 and 9/8,
    // not non-dyadic decimal fractions.
    HybridExactBox hybrid_initial(idle, flow_automaton.continuous_state_space(idle),
                                  ExactBoxType{
                                      {0.875_x, 1.125_x}
    });
    auto hybrid_orbit = validated_hybrid_continuous_evolver.orbit(hybrid_initial, flow_budget, Semantics::UPPER);
    std::cout << "Validated hybrid continuous equation: " << hybrid_orbit.final().size()
              << " final enclosure(s)\n";

    // Inclusion modes use the same hybrid evolver and explicit numerical choices.
    // This mode has no outgoing events; its inputs may vary measurably in time.
    ContinuousTimeHybridAutomaton inclusion_automaton;
    inclusion_automaton.new_mode(idle, disturbed);
    const HybridTime inclusion_budget(0.0625_x, 1);
    HybridContinuousTimeEvolver<ApproximateTag> sampled_hybrid_inclusion(
        inclusion_automaton, MidpointInputSampling());
    sampled_hybrid_inclusion.configuration().set_step_size(0.03125);
    const auto sampled_hybrid_inclusion_orbit = sampled_hybrid_inclusion.orbit(flow_point, inclusion_budget);
    std::cout << "Approximate hybrid continuous inclusion: " << sampled_hybrid_inclusion_orbit.size()
              << " curve(s)\n";

    HybridContinuousTimeEvolver<ValidatedTag> hybrid_inclusion(inclusion_automaton);
    hybrid_inclusion.set_integrator(integrator, ZeroApproximation(), ConstantApproximation());
    hybrid_inclusion.configuration().set_maximum_step_size(0.03125);
    auto hybrid_included = hybrid_inclusion.orbit(hybrid_initial, inclusion_budget, Semantics::UPPER);
    std::cout << "Validated hybrid continuous inclusion: " << hybrid_included.final().size() << " final enclosure(s)\n";

    // First-order PDE: solve a small two-dimensional constant-coefficient
    // three-component hyperbolic system with smooth initial conditions.
    const Real rho = 1 / 2_q, c = 1;
    Matrix<Real> A = {
        {rho,   0, 0},
        {  0, rho, 0},
        {  0,   0, 1}
    };
    Matrix<Real> B0 = {
        {          0, 0, 1},
        {          0, 0, 0},
        {rho * c * c, 0, 0}
    };
    Matrix<Real> B1 = {
        {0,           0, 0},
        {0,           0, 1},
        {0, rho * c * c, 0}
    };
    Array<Matrix<Real>> Bs = {B0, B1};
    Array<DiagonalMatrix<Real>> Ds = {
        DiagonalMatrix<Real>(Array<Real>{c, 0, -c}),
        DiagonalMatrix<Real>(Array<Real>{c, 0, -c})};
    Real det = sqrt(1 + sqr(rho) * sqr(c));
    Real c1 = 1 / det, cr = (rho * c) / det;
    Matrix<Real> T0 = {
        {c1, 0,  c1},
        { 0, 1,   0},
        {cr, 0, -cr}
    };
    Matrix<Real> T1 = {
        { 0, 1,   0},
        {c1, 0,  c1},
        {cr, 0, -cr}
    };
    Array<Matrix<Real>> Ts = {T0, T1};
    auto coords = EffectiveVectorMultivariateFunction::identity(EuclideanDomain(2));
    auto zero = EffectiveScalarMultivariateFunction::zero(EuclideanDomain(2));
    EffectiveVectorMultivariateFunction forcing =
        EffectiveVectorMultivariateFunction::zeros(3, EuclideanDomain(3));
    EffectiveVectorMultivariateFunction profile = {sin(coords[0]), sin(coords[1]), zero};
    FirstOrderPDE pde(A, forcing);
    pde.add_direction(B0, Ds[0], T0).add_direction(B1, Ds[1], T1);
    auto solution = first_order_pde(pde, profile, double_precision);
    std::cout << "First-order PDE: " << solution.uts.size(0) << " x "
              << solution.uts.size(1) << " x " << solution.uts.size(2)
              << " grid samples\n";
    return 0;
}
