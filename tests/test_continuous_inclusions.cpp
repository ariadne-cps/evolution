/***************************************************************************
 *            test_continuous_inclusions.cpp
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

/** @file tests/test_continuous_inclusions.cpp
 *  @brief Verify continuous inclusions behavior.
 */

#include <memory>
#include <optional>
#include <sstream>

#include "evolution/continuous_time_evolver.hpp"
#include "function/taylor_function.hpp"
#include "function/taylor_model.hpp"
#include "integration/integrator.hpp"
#include "integration/selected_inclusion_integrator.hpp"
#include "integration/validated_integration_step.hpp"
#include "logging/test_runner.hpp"

#include "ariadne-testing.hpp"

using namespace Ariadne;

class TestContinuousInclusions : public Ariadne::Testing::ContextFixture {
  public:
    using ContextFixture::ContextFixture;

    Void test_explicit_reach_and_endpoint_choices() {
        RealVariable x("x"), u("u");
        const OrdinaryDifferentialAlgebraicInclusion system({dot(x) = u}, RealVariablesBox({-1 <= u <= 1}));
        TaylorPicardIntegrator integrator(step_maximum_error = 1e-6);
        for (const auto& reach: List<InputApproximation>{ZeroApproximation(), ConstantApproximation()}) {
            for (const auto& evolve: List<InputApproximation>{ZeroApproximation(), ConstantApproximation(),
                                                              AffineApproximation(), SinusoidalApproximation(), PiecewiseApproximation()}) {
                ContinuousTimeEvolver<ValidatedTag> evolver(system, integrator, reach, evolve);
                evolver.configuration().set_maximum_step_size(0.03125);
                const auto result = evolver.orbit(RealVariablesBox({-0.125_dec <= x <= 0.125_dec}),
                                                  Real(0.03125_x), Semantics::UPPER);
                ARIADNE_TESTING_PROVE(result.reach().size() > 0u);
                const auto final = cast_exact_box(result.final().bounding_box().euclidean_set());
                ARIADNE_TESTING_PROVE(subset(ExactBoxType({
                                                 {-0.15625_x, 0.15625_x}
                }),
                                             final));
                ARIADNE_TESTING_PROVE(subset(final, ExactBoxType({
                                                        {-0.1572265625_x, 0.1572265625_x}
                })));
            }
        }
        for (const auto& invalid: List<InputApproximation>{AffineApproximation(), SinusoidalApproximation(), PiecewiseApproximation()}) {
            ARIADNE_TESTING_EXPECT_THROWS(std::invalid_argument,
                                          ContinuousTimeEvolver<ValidatedTag>(system, integrator, invalid, ConstantApproximation()));
        }
    }

    Void test_ordinary_recombination_of_inclusion() {
        RealVariable x("x"), u("u");
        const OrdinaryDifferentialAlgebraicInclusion system({dot(x) = u}, RealVariablesBox({-1 <= u <= 1}));
        TaylorPicardIntegrator integrator(step_maximum_error = 1e-6);
        ContinuousTimeEvolver<ValidatedTag> evolver(system, integrator, ConstantApproximation(), ConstantApproximation());
        auto& config = evolver.configuration();
        config.set_maximum_step_size(0.0625);
        config.set_enable_reconditioning(false);
        config.set_initial_subdivision_depth(1u);
        config.set_recombination_group_size(2u);
        const auto initial = evolver.enclosure(ExactBoxType({
            {-0.125_x, 0.125_x}
        }));
        const auto orbit = evolver.orbit(initial, Real(0.125_x), Semantics::UPPER);
        const auto view = orbit.history().genealogy();
        ARIADNE_TESTING_REQUIRE(view.has_value());
        view->validate_structure();
        std::size_t edges = 0u;
        view->visit_edges([&](const GenealogyEdge& edge) {
            if (edge.operation == GenealogyOperation::RECOMBINATION)
                ++edges;
        });
        ARIADNE_TESTING_EXPECT_EQUAL(edges, 2u);
        ARIADNE_TESTING_REQUIRE(orbit.final().size() == 1u);
        ARIADNE_TESTING_PROVE(subset(ExactBoxType({
                                         {-0.25_x, 0.25_x}
        }),
                                     cast_exact_box(orbit.final()[0u].euclidean_set().bounding_box())));
    }

    Void test_reconditioning_has_no_winner_statistics() {
        RealVariable x("x"), u("u");
        const OrdinaryDifferentialAlgebraicInclusion system({dot(x) = u}, RealVariablesBox({-1 <= u <= 1}));
        TaylorPicardIntegrator integrator(step_maximum_error = 1e-6);
        ContinuousTimeEvolver<ValidatedTag> evolver(system, integrator, ZeroApproximation(), AffineApproximation());
        evolver.configuration().set_maximum_step_size(0.03125);
        const auto result = evolver.orbit(RealVariablesBox({-0.125_dec <= x <= 0.125_dec}), Real(0.25_x), Semantics::UPPER);
        const auto final = cast_exact_box(result.final().bounding_box().euclidean_set());
        ARIADNE_TESTING_PROVE(subset(ExactBoxType({
                                         {-0.375_x, 0.375_x}
        }),
                                     final));
        ARIADNE_TESTING_PROVE(subset(final, ExactBoxType({
                                                {-0.376953125_x, 0.376953125_x}
        })));
        ARIADNE_TESTING_PROVE(result.final()[0u].number_of_parameters() < 10u);
    }

    Void test_affine_dynamics_with_uncertain_inputs() {
        RealVariable x("x"), u("u");
        const OrdinaryDifferentialAlgebraicInclusion system({dot(x) = u - x}, RealVariablesBox({0.5_dec <= u <= 1.5_dec}));
        TaylorPicardIntegrator integrator(step_maximum_error = 1e-6);
        for (const auto& method: List<InputApproximation>{ConstantApproximation(), AffineApproximation()}) {
            ContinuousTimeEvolver<ValidatedTag> evolver(system, integrator, ConstantApproximation(), method);
            evolver.configuration().set_maximum_step_size(0.03125);
            const auto result = evolver.orbit(RealVariablesBox({-0.03125_dec <= x <= 0.03125_dec}), Real(0.125_x), Semantics::UPPER);
            const FloatDPBounds decay = exp(FloatDPBounds(-0.125_x, dp));
            const auto lo = -FloatDPBounds(0.03125_x, dp) * decay + FloatDPBounds(0.5_x, dp) * (FloatDPBounds(1, dp) - decay);
            const auto hi = FloatDPBounds(0.03125_x, dp) * decay + FloatDPBounds(1.5_x, dp) * (FloatDPBounds(1, dp) - decay);
            const UpperBoxType analytical({UpperIntervalType(lo.lower(), hi.upper())});
            const auto box = cast_exact_box(result.final().bounding_box().euclidean_set());
            ARIADNE_TESTING_PROVE(subset(cast_exact_box(analytical), box));
            ARIADNE_TESTING_PROVE(subset(box, ExactBoxType({
                                                  {0.025390625_x, 0.2099609375_x}
            })));
        }
    }

    Void test_switching_inputs_are_independent_between_steps() {
        RealVariable x("x"), y("y"), u("u");
        const OrdinaryDifferentialAlgebraicInclusion system({dot(x) = u, dot(y) = x}, RealVariablesBox({-1 <= u <= 1}));
        TaylorPicardIntegrator integrator(step_maximum_error = 1e-6);
        ContinuousTimeEvolver<ValidatedTag> evolver(system, integrator, ConstantApproximation(), ConstantApproximation());
        evolver.configuration().set_maximum_step_size(0.0625);
        evolver.configuration().set_enable_reconditioning(false);
        const auto result = evolver.orbit(RealVariablesBox({x == 0, y == 0}), Real(0.125_x), Semantics::UPPER);
        const auto& final = result.final()[0u];
        ARIADNE_TESTING_EXPECT_EQUAL(final.state_dimension(), 2u);
        ARIADNE_TESTING_EXPECT_EQUAL(final.number_of_parameters(), 4u);
        // u=+1 in the first half and -1 in the second gives x(H)=0,
        // y(H)=H^2/4. A single frozen input cannot produce this point.
        const Vector<FloatDPBounds> switching({FloatDPBounds(0, dp), FloatDPBounds(0, dp),
                                               FloatDPBounds(1, dp), FloatDPBounds(-1, dp)});
        const auto values = final.state_function()(switching);
        ARIADNE_TESTING_PROVE(refines(FloatDPBounds(0, dp), values[0u]));
        ARIADNE_TESTING_PROVE(refines(FloatDPBounds(0.00390625_x, dp), values[1u]));
    }

    Void test_uniform_initial_error_is_preserved_without_reconditioning() {
        RealVariable x("x"), u("u");
        const OrdinaryDifferentialAlgebraicInclusion system({dot(x) = u}, RealVariablesBox({-1 <= u <= 1}));
        TaylorPicardIntegrator integrator(step_maximum_error = 1e-6);
        ContinuousTimeEvolver<ValidatedTag> evolver(system, integrator, ZeroApproximation(), ConstantApproximation());
        evolver.configuration().set_enable_reconditioning(false);
        evolver.configuration().set_maximum_step_size(0.03125);
        const ExactBoxType domain({
            {0.0_x, 0.0_x}
        });
        auto model = ValidatedVectorMultivariateTaylorFunctionModelDP::identity(domain, ThresholdSweeper<FloatDP>(dp, 1e-10));
        model[0u].set_error(FloatDPError(0x1p-10_x, dp));
        const LabelledEnclosure initial(Enclosure(domain, model, EnclosureConfiguration(integrator.function_factory())), RealSpace({x}));
        const auto result = evolver.orbit(initial, Real(0.0625_x), Semantics::UPPER);
        const auto box = cast_exact_box(result.final().bounding_box().euclidean_set());
        ARIADNE_TESTING_PROVE(subset(ExactBoxType({
                                         {-0.0634765625_x, 0.0634765625_x}
        }),
                                     box));
        ARIADNE_TESTING_PROVE(subset(box, ExactBoxType({
                                              {-0.064453125_x, 0.064453125_x}
        })));
    }

    Void test_timed_constant_parameters_survive_input_choices() {
        RealVariable x("x"), t("t"), p("p"), u("u");
        const OrdinaryDifferentialAlgebraicInclusion system({dot(x) = t + p + u},
                                                            RealVariablesBox({-0.125_dec <= u <= 0.125_dec}), RealVariablesBox({0.125_dec <= p <= 0.25_dec}), t);
        TaylorPicardIntegrator integrator(step_maximum_error = 1e-6);
        ContinuousTimeEvolver<ValidatedTag> evolver(system, integrator, ZeroApproximation(), ConstantApproximation());
        // Input-approximation errors are certified separately from the ODE
        // solver's Taylor error. Resolve them with a smaller maximum step;
        // retain the same analytical endpoint and tight outer tolerance.
        evolver.configuration().set_maximum_step_size(0.0078125);
        evolver.configuration().set_enable_reconditioning(false);
        for (Semantics semantics: {Semantics::UPPER, Semantics::LOWER}) {
            const auto result = evolver.orbit(RealVariablesBox({x == 0}), Real(0.09375_x), semantics);
            const auto& final = result.final()[0u];
            ARIADNE_TESTING_EXPECT_EQUAL(final.state_dimension(), 1u);
            ARIADNE_TESTING_EXPECT_EQUAL(final.number_of_parameters(), 14u);
            const auto box = cast_exact_box(final.euclidean_set().bounding_box());
            ARIADNE_TESTING_NOTE(box);
            ARIADNE_TESTING_NOTE(final.state_function());
            ARIADNE_TESTING_PROVE(subset(ExactBoxType({
                                             {0.00439453125_x, 0.03955078125_x}
            }),
                                         box));
            ARIADNE_TESTING_PROVE(subset(box, ExactBoxType({
                                                  {0.00390625_x, 0.0400390625_x}
            })));
            Vector<FloatDPBounds> low(14u, FloatDPBounds(0, dp));
            Vector<FloatDPBounds> high = low;
            low[1u] = FloatDPBounds(0.125_x, dp);
            high[1u] = FloatDPBounds(0.25_x, dp);
            const auto delta = final.state_function()(high) - final.state_function()(low);
            ARIADNE_TESTING_PROVE(refines(FloatDPBounds(0.01171875_x, dp), delta[0u]));
            ARIADNE_TESTING_PROVE(refines(FloatDPBounds(0.09375_x, dp), final.time_function()(low)));
        }
    }

    Void test_autonomous_parameters_keep_the_declared_state() {
        RealVariable x("x"), p("p"), u("u");
        const OrdinaryDifferentialAlgebraicInclusion system({dot(x) = p + u},
                                                            RealVariablesBox({-1 <= u <= 1}), RealVariablesBox({-0.5_dec <= p <= 0.5_dec}));
        TaylorPicardIntegrator integrator(step_maximum_error = 1e-6);
        ContinuousTimeEvolver<ValidatedTag> evolver(system, integrator, ZeroApproximation(), ConstantApproximation());
        evolver.configuration().set_maximum_step_size(0.0078125);
        evolver.configuration().set_enable_reconditioning(false);
        for (Semantics semantics: {Semantics::UPPER, Semantics::LOWER}) {
            const auto result = evolver.orbit(RealVariablesBox({x == 0}), Real(0.09375_x), semantics);
            ARIADNE_TESTING_PROVE(!evolver.system().has_explicit_time());
            ARIADNE_TESTING_EXPECT_EQUAL(result.final()[0u].state_dimension(), 1u);
            const auto box = cast_exact_box(result.final().bounding_box().euclidean_set());
            ARIADNE_TESTING_NOTE(box);
            ARIADNE_TESTING_NOTE(result.final()[0u].state_function());
            ARIADNE_TESTING_PROVE(subset(ExactBoxType({
                                             {-0.140625_x, 0.140625_x}
            }),
                                         box));
            ARIADNE_TESTING_PROVE(subset(box, ExactBoxType({
                                                  {-0.1416015625_x, 0.1416015625_x}
            })));
        }
    }

    Void test_lower_constant_parameters_and_switching_inputs_survive_resume() {
        const RealVariable x("x"), y("y"), p("p"), u("u");
        const TimeVariable t;
        TaylorPicardIntegrator integrator(step_maximum_error = 1e-7);
        for (bool timed: {false, true}) {
            const RealExpression clock = timed ? RealExpression(t) : RealExpression(0);
            const OrdinaryDifferentialAlgebraicInclusion system(
                {dot(x) = p + clock + u, dot(y) = x}, RealVariablesBox({-1 <= u <= 1}),
                RealVariablesBox({2 <= p <= 3}),
                timed ? std::optional<RealVariable>(t) : std::nullopt);
            ContinuousTimeEvolver<ValidatedTag> evolver(
                system, integrator, ConstantApproximation(), ConstantApproximation());
            evolver.configuration().set_maximum_step_size(0.0625);
            evolver.configuration().set_enable_reconditioning(false);
            auto current = evolver.enclosure(ExactBoxType({
                {0, 0},
                {0, 0}
            }));
            current.set_time_function(integrator.function_factory().create_constant(
                current.parameter_domain(), Real(timed ? 2 : 0)));
            for (Nat period = 1u; period != 3u; ++period) {
                const auto source_domain = current.parameter_domain();
                const auto source_box = cast_exact_box(current.state_function().range());
                const auto result = evolver.orbit(current, Real(0.125_x), Semantics::LOWER);
                ARIADNE_TESTING_REQUIRE(result.final().size() == 1u);
                ARIADNE_TESTING_EXPECT_EQUAL(current.parameter_domain(), source_domain);
                ARIADNE_TESTING_EXPECT_EQUAL(cast_exact_box(current.state_function().range()), source_box);
                current = result.final()[0u];
                ARIADNE_TESTING_EXPECT_EQUAL(current.state_dimension(), 2u);
                ARIADNE_TESTING_EXPECT_EQUAL(current.constant_parameter_space(), RealSpace({p}));
                ARIADNE_TESTING_EXPECT_EQUAL(current.constant_parameter_count(), 1u);
                ARIADNE_TESTING_EXPECT_EQUAL(current.number_of_parameters(), 3u + 2u * period);
                ARIADNE_TESTING_PROVE(subset(ExactIntervalType(2, 3),
                                             cast_exact_interval(current.constant_parameter_function(1u).get(0u).range())));
                SizeType inputs = 0u, physical_parameters = 0u;
                for (SizeType i = 0u; i != current.number_of_parameters(); ++i) {
                    if (current.variable_kinds()[i] == EnclosureVariableKind::PARAMETER)
                        ++physical_parameters;
                    if (current.variable_kinds()[i] != EnclosureVariableKind::INPUT)
                        continue;
                    ++inputs;
                    ARIADNE_TESTING_PROVE(current.parameter_domain()[i].lower_bound().raw().get_d() <= -1.0);
                    ARIADNE_TESTING_PROVE(current.parameter_domain()[i].upper_bound().raw().get_d() >= 1.0);
                }
                ARIADNE_TESTING_EXPECT_EQUAL(physical_parameters, 1u);
                ARIADNE_TESTING_EXPECT_EQUAL(inputs, 2u * period);
                const FloatDPBounds duration(period == 1u ? 0.125_x : 0.25_x, dp);
                const FloatDPBounds origin(timed ? 2 : 0, dp);
                const FloatDPBounds input_area(period == 1u ? 0.00390625_x : 0.0078125_x, dp);
                // The same p persists in every step, while each pair of input
                // axes takes +1 then -1. Freezing either input or resampling p
                // would lose this analytic state/history correlation.
                for (int physical: {2, 3}) {
                    Vector<FloatDPBounds> point(current.number_of_parameters(), FloatDPBounds(0, dp));
                    point[2u] = FloatDPBounds(physical, dp);
                    for (SizeType i = 3u; i != point.size(); ++i)
                        point[i] = FloatDPBounds(i % 2u == 1u ? 1 : -1, dp);
                    const auto values = current.state_function()(point);
                    const auto drift = FloatDPBounds(physical, dp) + origin;
                    const auto expected_x = drift * duration + (timed ? duration * duration / 2 : FloatDPBounds(0, dp));
                    const auto expected_y = drift * duration * duration / 2 + input_area +
                                            (timed ? duration * duration * duration / 6 : FloatDPBounds(0, dp));
                    ARIADNE_TESTING_PROVE(refines(expected_x, values[0u]));
                    ARIADNE_TESTING_PROVE(refines(expected_y, values[1u]));
                    ARIADNE_TESTING_PROVE(refines(origin + duration, current.time_function()(point)));
                }
                const auto held = evolver.orbit(current, Real(0), Semantics::LOWER);
                ARIADNE_TESTING_REQUIRE(held.final().size() == 1u);
                ARIADNE_TESTING_EXPECT_EQUAL(held.final()[0u].number_of_parameters(), current.number_of_parameters());
            }
        }
    }

    Void test_first_order_taylor_paths_and_zero_free_inputs() {
        RealVariable x("x"), t("t"), p("p"), u("u");
        const TaylorMultifunctionIntegrator integrator;
        const OrdinaryDifferentialAlgebraicInclusion system({dot(x) = t + p + u},
                                                            RealVariablesBox({-0.125_dec <= u <= 0.125_dec}), RealVariablesBox({0.125_dec <= p <= 0.25_dec}), t);
        ContinuousTimeEvolver<ValidatedTag> evolver(system, integrator);
        evolver.configuration().set_maximum_step_size(0.0625);
        const auto result = evolver.orbit(RealVariablesBox({x == 0}), Real(0.09375_x), Semantics::UPPER);
        const auto box = cast_exact_box(result.final().bounding_box().euclidean_set());
        ARIADNE_TESTING_PROVE(subset(ExactBoxType({
                                         {0.00439453125_x, 0.03955078125_x}
        }),
                                     box));
        ARIADNE_TESTING_PROVE(subset(box, ExactBoxType({
                                              {0.0_x, 0.044921875_x}
        })));
        const auto lower = evolver.orbit(RealVariablesBox({x == 0}), Real(0.09375_x), Semantics::LOWER);
        ARIADNE_TESTING_REQUIRE(lower.final().size() == 1u);
        ARIADNE_TESTING_EXPECT_EQUAL(lower.reach().size(), 2u);
        const auto& lower_final = lower.final()[0u];
        const auto lower_box = cast_exact_box(lower_final.bounding_box().euclidean_set());
        ARIADNE_TESTING_PROVE(subset(ExactBoxType({
                                         {0.00439453125_x, 0.00439453125_x}
        }),
                                     lower_box));
        ARIADNE_TESTING_EXPECT_EQUAL(lower_final.constant_parameter_space(), RealSpace({p}));
        ARIADNE_TESTING_EXPECT_EQUAL(lower_final.constant_parameter_count(), 1u);
        SizeType velocity_count = 0u;
        for (const auto kind: lower_final.variable_kinds()) {
            if (kind == EnclosureVariableKind::INPUT)
                ++velocity_count;
        }
        ARIADNE_TESTING_EXPECT_EQUAL(velocity_count, 2u);
        const auto resumed = evolver.orbit(lower_final, Real(0.03125_x), Semantics::LOWER);
        ARIADNE_TESTING_REQUIRE(resumed.final().size() == 1u);
        ARIADNE_TESTING_EXPECT_EQUAL(resumed.final()[0u].constant_parameter_count(), 1u);
        const auto held = evolver.orbit(lower_final, Real(0), Semantics::LOWER);
        ARIADNE_TESTING_REQUIRE(held.final().size() == 1u);
        ARIADNE_TESTING_EXPECT_EQUAL(held.final()[0u].number_of_parameters(), lower_final.number_of_parameters());
        const OrdinaryDifferentialAlgebraicInclusion deterministic({dot(x) = 1}, RealVariablesBox{});
        ContinuousTimeEvolver<ValidatedTag> deterministic_evolver(deterministic, integrator);
        const auto deterministic_result = deterministic_evolver.orbit(RealVariablesBox({x == 0}), Real(0.0625_x), Semantics::LOWER);
        ARIADNE_TESTING_PROVE(subset(ExactBoxType({
                                         {0.0625_x, 0.0625_x}
        }),
                                     cast_exact_box(deterministic_result.final().bounding_box().euclidean_set())));
    }

    Void test_structured_lower_inclusion_preserves_switching_inputs() {
        const RealVariable x("x"), y("y"), u("u");
        const OrdinaryDifferentialAlgebraicInclusion system(
            {dot(x) = u, dot(y) = x}, RealVariablesBox({-1 <= u <= 1}));
        TaylorPicardIntegrator integrator(step_maximum_error = 1e-6);
        ContinuousTimeEvolver<ValidatedTag> evolver(
            system, integrator, ConstantApproximation(), ConstantApproximation());
        evolver.configuration().set_maximum_step_size(0.0625);
        evolver.configuration().set_enable_reconditioning(false);

        const auto initial = RealVariablesBox({x == 0, y == 0});
        const auto lower = evolver.orbit(initial, Real(0.125_x), Semantics::LOWER);
        const auto upper = evolver.orbit(initial, Real(0.125_x), Semantics::UPPER);
        ARIADNE_TESTING_REQUIRE(lower.final().size() == 1u);
        ARIADNE_TESTING_REQUIRE(upper.final().size() == 1u);
        ARIADNE_TESTING_PROVE(lower.reach().size() > 0u);
        const auto& lower_final = lower.final()[0u];
        const auto& upper_final = upper.final()[0u];
        ARIADNE_TESTING_EXPECT_EQUAL(lower_final.state_dimension(), 2u);
        ARIADNE_TESTING_EXPECT_EQUAL(lower_final.number_of_parameters(), 4u);
        ARIADNE_TESTING_EXPECT_EQUAL(
            lower_final.number_of_parameters(), upper_final.number_of_parameters());
        ARIADNE_TESTING_EXPECT_EQUAL(lower_final.number_of_constraints(), 0u);

        // Two independent full input choices, without freezing u:
        // u[0]=+1, u[1]=-1 gives x[2]=0 and y[2]=1/256.
        // The enclosure must contain the same actual trajectory for
        // LOWER, not merely a numerical input-midpoint witness.
        const Vector<FloatDPBounds> switching({FloatDPBounds(0, dp), FloatDPBounds(0, dp),
                                               FloatDPBounds(1, dp), FloatDPBounds(-1, dp)});
        const auto lower_values = lower_final.state_function()(switching);
        const auto upper_values = upper_final.state_function()(switching);
        ARIADNE_TESTING_PROVE(refines(FloatDPBounds(0, dp), lower_values[0u]));
        ARIADNE_TESTING_PROVE(refines(FloatDPBounds(0.00390625_x, dp), lower_values[1u]));
        ARIADNE_TESTING_PROVE(refines(FloatDPBounds(0, dp), upper_values[0u]));
        ARIADNE_TESTING_PROVE(refines(FloatDPBounds(0.00390625_x, dp), upper_values[1u]));
        for (const auto semantics: {Semantics::UPPER, Semantics::LOWER}) {
            const auto& flat = semantics == Semantics::UPPER ? upper : lower;
            const auto run = evolver.evolution_history(flat.initial(), Real(0.125_x), semantics);
            const auto root = run.history.root().value();
            const auto& entries = run.history.object(root).entries;
            ARIADNE_TESTING_REQUIRE(entries.size() == 3u);
            ARIADNE_TESTING_PROVE(run.history.children(root).empty());
            ARIADNE_TESTING_PROVE(run.history.metadata(root).complete());
            ARIADNE_TESTING_EXPECT_EQUAL(entries[2u].work.second.number_of_parameters(), 4u);
            ARIADNE_TESTING_PROVE(entries[2u].work.second.variable_kinds()[2u] == EnclosureVariableKind::INPUT);
            ARIADNE_TESTING_PROVE(entries[2u].work.second.variable_kinds()[3u] == EnclosureVariableKind::INPUT);
            const auto projected = run.project_orbit();
            std::ostringstream flat_text, projected_text;
            flat_text << flat;
            projected_text << projected;
            ARIADNE_TESTING_EXPECT_EQUAL(projected_text.str(), flat_text.str());
            const auto values = projected.final()[0u].state_function()(switching);
            ARIADNE_TESTING_PROVE(refines(FloatDPBounds(0, dp), values[0u]));
            ARIADNE_TESTING_PROVE(refines(FloatDPBounds(0.00390625_x, dp), values[1u]));
        }
    }

    Void test_lower_preserves_unsplit_initial_enclosure() {
        const RealVariable x("x"), u("u");
        const OrdinaryDifferentialAlgebraicInclusion system(
            {dot(x) = u}, RealVariablesBox({-1 <= u <= 1}));
        TaylorPicardIntegrator integrator(step_maximum_error = 1e-6);
        ContinuousTimeEvolver<ValidatedTag> evolver(
            system, integrator, ZeroApproximation(), ConstantApproximation());
        evolver.configuration().set_maximum_enclosure_radius(0.01);
        const auto source = RealVariablesBox({-0.25_dec <= x <= 0.25_dec});

        // At zero horizon there is no numerical step. A large
        // numerical LOWER source must remain a single enclosure,
        // not be partitioned into purported independent witnesses.
        const auto lower = evolver.orbit(source, Real(0), Semantics::LOWER);
        ARIADNE_TESTING_REQUIRE(lower.final().size() == 1u);
        const auto original = cast_exact_box(
            lower.final()[0u].bounding_box().euclidean_set());
        ARIADNE_TESTING_PROVE(subset(ExactBoxType({
                                         {-0.25_x, 0.25_x}
        }),
                                     original));
        ARIADNE_TESTING_EXPECT_EQUAL(lower.final()[0u].number_of_parameters(), 1u);

        const TaylorMultifunctionIntegrator box_integrator;
        ContinuousTimeEvolver<ValidatedTag> boxes(system, box_integrator);
        boxes.configuration().set_maximum_step_size(0.0625);
        const auto box_lower = boxes.orbit(RealVariablesBox({x == 0}), Real(0.125_x), Semantics::LOWER);
        ARIADNE_TESTING_REQUIRE(box_lower.final().size() == 1u);
        ARIADNE_TESTING_EXPECT_EQUAL(box_lower.reach().size(), 2u);
        ARIADNE_TESTING_PROVE(subset(ExactBoxType({
                                         {0.125_x, 0.125_x}
        }),
                                     cast_exact_box(box_lower.final()[0u].bounding_box().euclidean_set())));
        const auto box_zero = boxes.orbit(RealVariablesBox({x == 0}), Real(0), Semantics::LOWER);
        ARIADNE_TESTING_REQUIRE(box_zero.final().size() == 1u);
        ARIADNE_TESTING_EXPECT_EQUAL(box_zero.final()[0u].number_of_parameters(), 1u);
    }

    Void test_pointwise_interval_field_and_domain_rejection() {
        RealVariable x("x");
        const ExactBoxType domain({
            {-1.0_x, 1.0_x}
        });
        const auto uncertain = ValidatedIntervalTaylorFunctionModel<FloatDP>::constant(
            domain, FloatDPUpperInterval(-1, 1, dp), ThresholdSweeper<FloatDP>(dp, 1e-10));
        const OrdinaryDifferentialAlgebraicInclusion system(RealSpace({x}),
                                                            ValidatedVectorIntervalTaylorFunctionModel<FloatDP>({uncertain}));
        const TaylorMultifunctionIntegrator boxes;
        ContinuousTimeEvolver<ValidatedTag> evolver(system, boxes);
        evolver.configuration().set_maximum_step_size(0.0625);
        const auto result = evolver.orbit(RealVariablesBox({x == 0}), Real(0.09375_x), Semantics::UPPER);
        const auto box = cast_exact_box(result.final().bounding_box().euclidean_set());
        ARIADNE_TESTING_PROVE(subset(ExactBoxType({
                                         {-0.09375_x, 0.09375_x}
        }),
                                     box));
        ARIADNE_TESTING_PROVE(subset(box, ExactBoxType({
                                              {-0.0947265625_x, 0.0947265625_x}
        })));
        const auto lower = evolver.orbit(RealVariablesBox({x == 0}), Real(0.09375_x), Semantics::LOWER);
        ARIADNE_TESTING_REQUIRE(lower.final().size() == 1u);
        ARIADNE_TESTING_PROVE(subset(ExactBoxType({
                                         {-0.09375_x, 0.09375_x}
        }),
                                     cast_exact_box(lower.final()[0u].bounding_box().euclidean_set())));
        ARIADNE_TESTING_EXPECT_THROWS(std::invalid_argument,
                                      evolver.orbit(RealVariablesBox({x == 2}), Real(0.03125_x), Semantics::UPPER));
        TaylorPicardIntegrator base(step_maximum_error = 1e-6);
        ContinuousTimeEvolver<ValidatedTag> structured(system, base, ZeroApproximation(), ConstantApproximation());
        structured.configuration().set_maximum_step_size(0.0625);
        const auto structured_result = structured.orbit(RealVariablesBox({x == 0}), Real(0.09375_x), Semantics::UPPER);
        const auto structured_box = cast_exact_box(structured_result.final().bounding_box().euclidean_set());
        ARIADNE_TESTING_PROVE(subset(ExactBoxType({
                                         {-0.09375_x, 0.09375_x}
        }),
                                     structured_box));
        ARIADNE_TESTING_PROVE(subset(structured_box, ExactBoxType({
                                                         {-0.0947265625_x, 0.0947265625_x}
        })));
    }

    Void test_coordinated_inclusion_continuations() {
        check_coordinated_inclusion_continuations(false);
    }

    Void test_directional_coordinated_inclusion_continuations() {
        check_coordinated_inclusion_continuations(true);
    }

    Void test_interval_coordinated_inclusion_continuations() {
        check_coordinated_inclusion_continuations(true, false);
    }

    Void test_standalone_directional_inclusion_continuations() {
        check_coordinated_inclusion_continuations(true, true, false);
        check_coordinated_inclusion_continuations(true, false, false);
    }

    Void check_coordinated_inclusion_continuations(bool directional, bool symbolic = true, bool coordinated = true) {
        // Same carried chart, clock and physical parameter correlation for
        // both numerical methods, both semantics and supported affine modes.
        RealVariable x("x"), t("t"), p("p"), u("u");
        const OrdinaryDifferentialAlgebraicInclusion system(
            {dot(x) = t + p + u}, RealVariablesBox({Real(-0.125_x) <= u <= Real(0.125_x)}),
            RealVariablesBox({Real(0.875_x) <= p <= Real(1.125_x)}), t);
        const Sweeper<FloatDP> graded = GradedPolicySweeper<FloatDP>(
            dp, 6u, GradedSweepMode::Threshold, FloatDP(0x1p-30_x, dp));
        const ValidatedFunctionPatchFactory factory(make_taylor_function_patch_factory(graded));
        TaylorMultifunctionIntegrator first_order;
        TaylorSeriesIntegrator base(step_maximum_error = 1e-8, order = 8);
        SelectedParametricMultifunctionIntegrator high_order(base, ZeroApproximation(), ConstantApproximation());
        const FloatDP budget(0x1p-16_x, dp);
        const std::vector<FloatDP> targets{budget};
        const CoordinatedAccuracyConfiguration settings{
            CoordinatedAccuracyTargets{targets, targets},
            2u, false, std::nullopt
        };
        for (auto* solver: {static_cast<IntegratorBase*>(&first_order), static_cast<IntegratorBase*>(&high_order)}) {
            solver->set_function_factory(factory);
            if (symbolic)
                solver->set_remainder_policy(SymbolicRemainderPolicy(32u));
            else
                solver->set_remainder_policy(IntervalRemainderPolicy{});
            if (directional)
                solver->set_directional_directions(Matrix<FloatDPBounds>(1u, 1u, FloatDPBounds(1u, dp)));
            for (const bool affine: {false, true}) {
                if (affine)
                    solver->set_affine_preconditioning(AffinePreconditioningStrategy::QR, ExactDouble(1e-5));
                else
                    solver->clear_affine_preconditioning();
                auto evolver = solver == &first_order
                                 ? ContinuousTimeEvolver<ValidatedTag>(system, first_order)
                                 : ContinuousTimeEvolver<ValidatedTag>(system, high_order);
                evolver.configuration().set_maximum_step_size(0.03125);
                if (coordinated)
                    evolver.configuration().set_coordinated_accuracy(settings);
                auto initial = evolver.enclosure(ExactBoxType({
                    {-0.125_x, 0.125_x}
                }));
                const auto domain = initial.parameter_domain();
                const auto coordinate = factory.create_coordinate(domain, 0u);
                initial.set_time_function(coordinate + Real(2));
                auto parameters = factory.create_zeros(1u, domain);
                parameters.set(0u, Real(1) - coordinate);
                initial.bind_constant_parameters(RealSpace({
                                                     p
                }),
                                                 ExactBoxType({{0.875_x, 1.125_x}}), parameters);
                for (const bool reconditioning: {false, true}) {
                    if (reconditioning && !coordinated)
                        continue; // standalone legacy reconditioning has a separate checkpoint contract
                    evolver.configuration().set_enable_reconditioning(reconditioning);
                    evolver.configuration().set_maximum_spacial_error(0.001953125);
                    for (const auto semantics: {Semantics::UPPER, Semantics::LOWER}) {
                        const auto orbit = evolver.orbit(initial, Real(0.0625_x), semantics);
                        ARIADNE_TESTING_REQUIRE(orbit.final().size() == 1u);
                        ARIADNE_TESTING_REQUIRE(orbit.reach().size() == 2u);
                        ARIADNE_TESTING_REQUIRE(orbit.intermediate().size() == 2u);
                        const auto& final = orbit.final()[0u];
                        ARIADNE_TESTING_EXPECT_EQUAL(final.parameter_domain()[0u], domain[0u]);
                        ARIADNE_TESTING_EXPECT_EQUAL(final.constant_parameter_space(), RealSpace({p}));
                        ARIADNE_TESTING_EXPECT_EQUAL(final.number_of_constraints(), initial.number_of_constraints());
                        if (!reconditioning)
                            ARIADNE_TESTING_EXPECT_EQUAL(final.number_of_parameters(), symbolic && solver == &first_order ? 1u : 3u);
                        // Fresh interval velocity axes need not contain zero.
                        // Probe each suffix at an admissible exact endpoint.
                        Vector<FloatDPBounds> sample(final.number_of_parameters(), FloatDPBounds(0u, dp));
                        const auto final_domain = final.parameter_domain();
                        for (SizeType i = 1u; i != final.number_of_parameters(); ++i)
                            sample[i] = FloatDPBounds(final_domain[i].lower_bound(), dp);
                        sample[0u] = FloatDPBounds(0.125_x, dp);
                        const auto clock = final.time_function()(sample);
                        const auto parameter = final.constant_parameter_function(1u)(sample)[0u];
                        ARIADNE_TESTING_PROVE(refines(clock, FloatDPBounds(2.1875_x, dp)));
                        ARIADNE_TESTING_PROVE(refines(FloatDPBounds(2.1875_x, dp), clock));
                        ARIADNE_TESTING_PROVE(refines(parameter, FloatDPBounds(0.875_x, dp)));
                        ARIADNE_TESTING_PROVE(refines(FloatDPBounds(0.875_x, dp), parameter));
                        ARIADNE_TESTING_PROVE(refines(final.dwell_time_function()(sample), FloatDPBounds(0.0625_x, dp)));
                        const auto box = cast_exact_box(final.euclidean_set().bounding_box());
                        // t+p=3+elapsed. Both constant extreme inputs are
                        // actual trajectories, not numerical budget charges.
                        ARIADNE_TESTING_PROVE(subset(ExactBoxType({
                                                         {0.056640625_x, 0.322265625_x}
                        }),
                                                     box));
                        ARIADNE_TESTING_PROVE(subset(box, ExactBoxType({
                                                              {0.015625_x, 0.375_x}
                        })));
                    }
                }
            }
        }
    }

    Void test_owned_components_and_configuration() {
        RealVariable x("x"), u("u");
        const auto make = [&]() {
            OrdinaryDifferentialAlgebraicInclusion system({dot(x) = u}, RealVariablesBox({-1 <= u <= 1}));
            TaylorPicardIntegrator integrator(step_maximum_error = 1e-6);
            return ContinuousTimeEvolver<ValidatedTag>(system, integrator, ZeroApproximation(), ConstantApproximation());
        };
        const auto evolver = make();
        std::unique_ptr<ContinuousTimeEvolver<ValidatedTag>> clone(evolver.clone());
        clone->configuration().set_maximum_step_size(0.03125);
        const auto result = clone->orbit(RealVariablesBox({x == 0}), Real(0.0625_x), Semantics::UPPER);
        ARIADNE_TESTING_EXPECT_EQUAL(result.reach().size(), 2u);
        std::ostringstream text;
        text << clone->configuration();
        ARIADNE_TESTING_PROVE(text.str().find("maximum_step_size=") != std::string::npos);
        auto source = clone->enclosure(ExactBoxType({
            {0.0_x, 0.0_x}
        }));
        ExactBoxType protected_coordinates(6u);
        for (SizeType i = 0u; i != protected_coordinates.dimension(); ++i) {
            protected_coordinates[i] = ExactIntervalType(-1.0_x, 1.0_x);
        }
        source.adjoin_parameters(protected_coordinates, EnclosureVariableKind::PARAMETER);
        const auto protected_result = clone->orbit(source, Real(0.0625_x), Semantics::UPPER);
        for (SizeType i = 1u; i != 7u; ++i) {
            ARIADNE_TESTING_EXPECT_EQUAL(protected_result.final()[0u].variable_kinds()[i], EnclosureVariableKind::PARAMETER);
        }
    }

    Void test_interval_bound_covers_the_selected_numerical_field() {
        struct Probe : ContinuousTimeEvolver<ValidatedTag> {
            using ContinuousTimeEvolver<ValidatedTag>::_inclusion_step;
            using ContinuousTimeEvolver<ValidatedTag>::ContinuousTimeEvolver;
        };
        RealVariable x("x");
        const ExactBoxType domain({
            {0.5_x, 1.5_x}
        });
        const ThresholdSweeper<FloatDP> sweeper(dp, 1e-10);
        using Model = ValidatedIntervalTaylorFunctionModel<FloatDP>;
        const auto uncertainty = Model::constant(domain, FloatDPUpperInterval(-1, 1, dp), sweeper);
        const auto coordinate = Model::coordinate(domain, 0u, sweeper);
        const auto one = Model::constant(domain, FloatDPUpperInterval(1, 1, dp), sweeper);
        const Model component = uncertainty * (coordinate - one);
        const OrdinaryDifferentialAlgebraicInclusion system(RealSpace({x}),
                                                            ValidatedVectorIntervalTaylorFunctionModel<FloatDP>({component}));
        TaylorPicardIntegrator base(step_maximum_error = 1e-6);
        Probe evolver(system, base, ZeroApproximation(), ConstantApproximation());
        const auto initial = evolver.enclosure(ExactBoxType({
            {1.0_x, 1.0_x}
        }));
        // Original c*(x-1) vanishes at x=1. Expanding it into independent
        // interval coefficients admits x'=x+1, whose tube leaves the model
        // domain before h=1/4. A bound on only the original field is unsound.
        const auto step = evolver._inclusion_step(initial, StepSizeType(0u), StepSizeType(0.25_x));
        ARIADNE_TESTING_PROVE(step.time_step() <= StepSizeType(0.125_x));
        ARIADNE_TESTING_PROVE(step.time_step() > StepSizeType(0u));
        ARIADNE_TESTING_EXPECT_EQUAL(evolver.system().dimension(), 1u);
    }
};

int main(int argc, char** argv) {
    ARIADNE_TESTING_SUITE("test_continuous_inclusions");
    ARIADNE_TESTING_ADD_TEST(TestContinuousInclusions, test_explicit_reach_and_endpoint_choices);
    ARIADNE_TESTING_ADD_TEST(TestContinuousInclusions, test_ordinary_recombination_of_inclusion);
    ARIADNE_TESTING_ADD_TEST(TestContinuousInclusions, test_reconditioning_has_no_winner_statistics);
    ARIADNE_TESTING_ADD_TEST(TestContinuousInclusions, test_affine_dynamics_with_uncertain_inputs);
    ARIADNE_TESTING_ADD_TEST(TestContinuousInclusions, test_switching_inputs_are_independent_between_steps);
    ARIADNE_TESTING_ADD_TEST(TestContinuousInclusions, test_uniform_initial_error_is_preserved_without_reconditioning);
    ARIADNE_TESTING_ADD_TEST(TestContinuousInclusions, test_timed_constant_parameters_survive_input_choices);
    ARIADNE_TESTING_ADD_TEST(TestContinuousInclusions, test_autonomous_parameters_keep_the_declared_state);
    ARIADNE_TESTING_ADD_TEST(TestContinuousInclusions, test_lower_constant_parameters_and_switching_inputs_survive_resume);
    ARIADNE_TESTING_ADD_TEST(TestContinuousInclusions, test_first_order_taylor_paths_and_zero_free_inputs);
    ARIADNE_TESTING_ADD_TEST(TestContinuousInclusions, test_structured_lower_inclusion_preserves_switching_inputs);
    ARIADNE_TESTING_ADD_TEST(TestContinuousInclusions, test_lower_preserves_unsplit_initial_enclosure);
    ARIADNE_TESTING_ADD_TEST(TestContinuousInclusions, test_pointwise_interval_field_and_domain_rejection);
    ARIADNE_TESTING_ADD_TEST(TestContinuousInclusions, test_coordinated_inclusion_continuations);
    ARIADNE_TESTING_ADD_TEST(TestContinuousInclusions, test_directional_coordinated_inclusion_continuations);
    ARIADNE_TESTING_ADD_TEST(TestContinuousInclusions, test_interval_coordinated_inclusion_continuations);
    ARIADNE_TESTING_ADD_TEST(TestContinuousInclusions, test_standalone_directional_inclusion_continuations);
    ARIADNE_TESTING_ADD_TEST(TestContinuousInclusions, test_owned_components_and_configuration);
    ARIADNE_TESTING_ADD_TEST(TestContinuousInclusions, test_interval_bound_covers_the_selected_numerical_field);
    return Ariadne::Testing::run_logging_suite(ariadne_test_suite, argc, argv);
}
