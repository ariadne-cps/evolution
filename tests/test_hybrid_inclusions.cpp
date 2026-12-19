/***************************************************************************
 *            test_hybrid_inclusions.cpp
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

/** @file tests/test_hybrid_inclusions.cpp
 *  @brief Verify hybrid inclusions behavior.
 */

#include <memory>
#include <optional>

#include "evolution/hybrid_continuous_time_evolver.hpp"
#include "evolution/hybrid_evolution_tree.hpp"
#include "evolution/hybrid_continuous_trajectory_evidence.hpp"
#include "function/taylor_model.hpp"
#include "integration/integrator.hpp"
#include "integration/selected_inclusion_integrator.hpp"
#include "logging/test_runner.hpp"
#include "system/continuous_time_hybrid_automaton.hpp"
#include "system/odae.hpp"
#include "system/odai.hpp"

#include "ariadne-testing.hpp"

using namespace Ariadne;

class TestHybridInclusions : public Testing::ContextFixture {
  public:
    using ContextFixture::ContextFixture;

    Void test_autonomous_inclusion_with_both_explicit_solver_choices() {
        const DiscreteLocation q(1);
        const RealVariable x("x"), u("u");
        ContinuousTimeHybridAutomaton system;
        system.new_mode(q, OrdinaryDifferentialAlgebraicInclusion({dot(x) = u}, RealVariablesBox({-1 <= u <= 1})));
        for (bool box_method: {false, true}) {
            HybridContinuousTimeEvolver<ValidatedTag> evolver(system);
            TaylorPicardIntegrator base(step_maximum_error = 1e-6);
            if (box_method)
                evolver.set_integrator(TaylorMultifunctionIntegrator());
            else
                evolver.set_integrator(base, ZeroApproximation(), ConstantApproximation());
            evolver.configuration().set_maximum_step_size(0.03125);
            auto initial = evolver.enclosure(HybridExactBox(q, RealSpace({
                                                                   x
            }),
                                                            ExactBoxType({{-0.125_x, 0.125_x}})));
            initial.set_time_function(evolver.function_factory().create_constant(initial.parameter_domain(), Real(2)));
            const auto orbit = evolver.orbit(initial, HybridTime(2.125_x, 1), Semantics::UPPER);
            ARIADNE_TESTING_REQUIRE(orbit.final().size() > 0u);
            ARIADNE_TESTING_PROVE(orbit.reach().size() >= 4u);
            for (const auto& final: orbit.final()) {
                const auto box = cast_exact_box(final.state_bounding_box());
                ARIADNE_TESTING_PROVE(subset(ExactBoxType({
                                                 {-0.25_x, 0.25_x}
                }),
                                             box));
                ARIADNE_TESTING_PROVE(subset(box, ExactBoxType({
                                                      {-0.2509765625_x, 0.2509765625_x}
                })));
                ARIADNE_TESTING_EXPECT_EQUAL(final.location(), q);
                ARIADNE_TESTING_EXPECT_EQUAL(final.state_dimension(), 1u);
                ARIADNE_TESTING_PROVE(final.previous_events().empty());
                ARIADNE_TESTING_PROVE(subset(cast_exact_interval(final.time_range()), ExactIntervalType(2.125_x, 2.125_x)));
                ARIADNE_TESTING_PROVE(subset(cast_exact_interval(final.dwell_time_range()), ExactIntervalType(0.125_x, 0.125_x)));
            }
        }
    }

    Void test_reconditioning_protects_carried_parameters() {
        const DiscreteLocation q(1);
        const RealVariable x("x"), u("u");
        ContinuousTimeHybridAutomaton system;
        system.new_mode(q, OrdinaryDifferentialAlgebraicInclusion({dot(x) = u}, RealVariablesBox({-1 <= u <= 1})));
        HybridContinuousTimeEvolver<ValidatedTag> evolver(system);
        TaylorPicardIntegrator base(step_maximum_error = 1e-6);
        evolver.set_integrator(base, ZeroApproximation(), AffineApproximation());
        evolver.configuration().set_maximum_step_size(0.03125);
        auto initial = evolver.enclosure(HybridExactBox(q, RealSpace({
                                                               x
        }),
                                                        ExactBoxType({{0, 0}})));
        auto source = initial.continuous_set();
        const ExactBoxType passive({
            {-1, 1},
            {-1, 1},
            {-1, 1},
            {-1, 1},
            {-1, 1},
            {-1, 1}
        });
        source.adjoin_parameters(passive, EnclosureVariableKind::PARAMETER);
        initial.replace_continuous_set(source);
        const auto orbit = evolver.orbit(initial, HybridTime(0.5_x, 1), Semantics::UPPER);
        ARIADNE_TESTING_REQUIRE(orbit.final().size() > 0u);
        for (const auto& final: orbit.final()) {
            SizeType protected_axes = 0u;
            for (auto kind: final.continuous_set().variable_kinds())
                if (kind == EnclosureVariableKind::PARAMETER)
                    ++protected_axes;
            ARIADNE_TESTING_EXPECT_EQUAL(protected_axes, 6u);
            // The pressure limit allows state/time error axes. An affine
            // endpoint can append two fresh input axes on the final step.
            const SizeType limit = (source.configuration().reconditioning_num_blocks() + 1u) + 6u + 2u + 2u;
            ARIADNE_TESTING_PROVE(final.number_of_parameters() <= limit);
            const auto box = cast_exact_box(final.state_bounding_box());
            ARIADNE_TESTING_PROVE(subset(ExactBoxType({
                                             {-0.5_x, 0.5_x}
            }),
                                         box));
            ARIADNE_TESTING_PROVE(subset(box, ExactBoxType({
                                                  {-0.5009765625_x, 0.5009765625_x}
            })));
        }
    }

    Void test_reset_into_inclusion_with_varying_arrival_time() {
        const DiscreteLocation source(1), target(2);
        const DiscreteEvent enter("enter");
        const RealVariable s("s"), x("x"), y("y"), u("u"), output("output");
        ContinuousTimeHybridAutomaton system;
        system.new_mode(source, OrdinaryDifferentialAlgebraicEquation({dot(s) = 1}, {let(output) = 2 * s}));
        system.new_mode(target, OrdinaryDifferentialAlgebraicInclusion(
                                    {dot(x) = u, dot(y) = 0}, RealVariablesBox({-1 <= u <= 1})));
        system.new_transition(source, enter, target, {next(x) = 0, next(y) = 1}, output >= 0.125_x, EventKind::URGENT);
        for (const Dyadic& horizon: {Dyadic(0.125_x), Dyadic(0.5_x)}) {
            const auto radius = horizon - Dyadic(0.03125_x);
            for (bool tree: {false, true}) {
                HybridContinuousTimeEvolver<ValidatedTag> evolver(system);
                TaylorPicardIntegrator base(step_maximum_error = 1e-6);
                evolver.set_integrator(base, ZeroApproximation(), ConstantApproximation());
                evolver.configuration().set_maximum_step_size(0.03125);
                if (tree)
                    evolver.set_evolution_backend_factory(TreeHybridEvolutionBackendFactory());
                const auto orbit = evolver.orbit(HybridExactBox(source, RealSpace({
                                                                            s
                }),
                                                                ExactBoxType({{0, 0.03125_x}})),
                                                 HybridTime(Real(horizon), 2), Semantics::UPPER);
                ARIADNE_TESTING_REQUIRE(orbit.final().size() > 0u);
                std::optional<ExactBoxType> union_box;
                for (const auto& final: orbit.final()) {
                    ARIADNE_TESTING_EXPECT_EQUAL(final.location(), target);
                    ARIADNE_TESTING_EXPECT_EQUAL(final.state_dimension(), 2u);
                    ARIADNE_TESTING_EXPECT_EQUAL(final.previous_events().size(), 1u);
                    ARIADNE_TESTING_EXPECT_EQUAL(final.previous_events().back(), enter);
                    const auto box = cast_exact_box(final.state_bounding_box());
                    union_box = union_box ? hull(*union_box, box) : box;
                    ARIADNE_TESTING_PROVE(subset(box, ExactBoxType({ExactIntervalType(-radius - Dyadic(0.015625_x), radius + Dyadic(0.015625_x)), ExactIntervalType(0.99999904632568359375_x, 1.00000095367431640625_x)})));
                    ARIADNE_TESTING_PROVE(subset(cast_exact_interval(final.time_range()),
                                                 ExactIntervalType(horizon - Dyadic(0x1p-20_x), horizon + Dyadic(0x1p-20_x))));
                }
                ARIADNE_TESTING_REQUIRE(union_box.has_value());
                // Arrival spans [1/32,1/16]; the largest input duration is horizon-1/32.
                ARIADNE_TESTING_PROVE(subset(ExactBoxType({ExactIntervalType(-radius, radius), ExactIntervalType(1, 1)}), *union_box));
            }
        }
    }

    Void test_interval_taylor_modes_use_the_same_cycle() {
        const DiscreteLocation q(1);
        const RealVariable x("x");
        const ExactBoxType domain({
            {-1, 1}
        });
        const auto field = ValidatedIntervalTaylorFunctionModel<FloatDP>::constant(
            domain, FloatDPUpperInterval(-1, 1, dp), ThresholdSweeper<FloatDP>(dp, 1e-10));
        ContinuousTimeHybridAutomaton system;
        system.new_mode(q, OrdinaryDifferentialAlgebraicInclusion(RealSpace({x}),
                                                                  ValidatedVectorIntervalTaylorFunctionModel<FloatDP>({field})));
        for (bool boxes: {false, true}) {
            HybridContinuousTimeEvolver<ValidatedTag> evolver(system);
            TaylorPicardIntegrator base(step_maximum_error = 1e-6);
            if (boxes)
                evolver.set_integrator(TaylorMultifunctionIntegrator());
            else
                evolver.set_integrator(base, ZeroApproximation(), ConstantApproximation());
            evolver.configuration().set_maximum_step_size(0.03125);
            const auto orbit = evolver.orbit(HybridExactBox(q, RealSpace({
                                                                   x
            }),
                                                            ExactBoxType({{0, 0}})),
                                             HybridTime(0.125_x, 1), Semantics::UPPER);
            ARIADNE_TESTING_REQUIRE(orbit.final().size() > 0u);
            for (const auto& final: orbit.final()) {
                const auto box = cast_exact_box(final.state_bounding_box());
                ARIADNE_TESTING_PROVE(subset(ExactBoxType({
                                                 {-0.125_x, 0.125_x}
                }),
                                             box));
                ARIADNE_TESTING_PROVE(subset(box, ExactBoxType({
                                                      {-0.1259765625_x, 0.1259765625_x}
                })));
            }
            ARIADNE_TESTING_EXPECT_THROWS(std::invalid_argument,
                                          evolver.orbit(HybridExactBox(q, RealSpace({
                                                                              x
            }),
                                                                       ExactBoxType({{2, 2}})),
                                                        HybridTime(0.125_x, 1), Semantics::UPPER));
        }
    }

    Void test_box_horizon_slice_and_copy_ownership() {
        const DiscreteLocation q(1);
        const RealVariable x("x");
        auto make = [&]() {
            ContinuousTimeHybridAutomaton system;
            system.new_mode(q, OrdinaryDifferentialAlgebraicInclusion({dot(x) = 1}, RealVariablesBox({})));
            HybridContinuousTimeEvolver<ValidatedTag> evolver(system);
            evolver.set_integrator(TaylorMultifunctionIntegrator());
            evolver.configuration().set_maximum_step_size(0.03125);
            return evolver;
        };
        auto original = make();
        std::unique_ptr<HybridContinuousTimeEvolver<ValidatedTag>> clone(original.clone());
        original = make();
        const auto orbit = clone->orbit(HybridExactBox(q, RealSpace({
                                                              x
        }),
                                                       ExactBoxType({{0, 0}})),
                                        HybridTime(Real(1 / 10_q), 1), Semantics::UPPER);
        ARIADNE_TESTING_REQUIRE(orbit.final().size() > 0u);
        for (const auto& final: orbit.final()) {
            const auto box = cast_exact_box(final.state_bounding_box());
            const FloatDPBounds analytic(Real(1 / 10_q), dp);
            ARIADNE_TESTING_PROVE(subset(ExactBoxType({ExactIntervalType(analytic.lower_raw(), analytic.upper_raw())}), box));
            ARIADNE_TESTING_PROVE(subset(box, ExactBoxType({
                                                  {0.09375_x, 0.1005859375_x}
            })));
            ARIADNE_TESTING_PROVE(subset(cast_exact_interval(final.time_range()),
                                         ExactIntervalType(0.0999755859375_x, 0.100006103515625_x)));
        }
    }

    Void test_state_invariants_filter_inclusion_reach_and_endpoints() {
        const DiscreteLocation q(1);
        const RealVariable x("x"), u("u");
        const DiscreteEvent bound("bound");
        ContinuousTimeHybridAutomaton system;
        system.new_mode(q, OrdinaryDifferentialAlgebraicInclusion(
                               {dot(x) = u}, RealVariablesBox({-1 <= u <= 1})));
        system.new_invariant(q, x <= 0, bound);
        for (bool box_method: {false, true}) {
            HybridContinuousTimeEvolver<ValidatedTag> evolver(system);
            TaylorPicardIntegrator base(step_maximum_error = 1e-6);
            if (box_method)
                evolver.set_integrator(TaylorMultifunctionIntegrator());
            else
                evolver.set_integrator(base, ZeroApproximation(), ConstantApproximation());
            evolver.configuration().set_maximum_step_size(0.03125);
            auto initial = evolver.enclosure(HybridExactBox(q, RealSpace({
                                                                   x
            }),
                                                            ExactBoxType({{0, 0}})));
            const auto orbit = evolver.orbit(initial, HybridTime(0.125_x, 1), Semantics::UPPER);
            ARIADNE_TESTING_REQUIRE(orbit.final().size() > 0u);
            ARIADNE_TESTING_REQUIRE(orbit.reach().size() > 0u);
            for (const auto& final: orbit.final()) {
                ARIADNE_TESTING_EXPECT_EQUAL(final.location(), q);
                ARIADNE_TESTING_PROVE(final.previous_events().empty());
                ARIADNE_TESTING_PROVE(final.number_of_constraints() > 0u);
                ARIADNE_TESTING_PROVE(!definitely(final.is_empty()));
                ARIADNE_TESTING_PROVE(subset(cast_exact_interval(final.time_range()),
                                             ExactIntervalType(0.125_x, 0.125_x)));
            }
            for (const auto& reach: orbit.reach()) {
                ARIADNE_TESTING_EXPECT_EQUAL(reach.location(), q);
                ARIADNE_TESTING_PROVE(reach.number_of_constraints() > 0u);
            }
        }
    }

    Void test_inclusion_invariants_preserve_closed_zero_horizon() {
        const DiscreteLocation q(1);
        const RealVariable x("x"), u("u");
        ContinuousTimeHybridAutomaton system;
        system.new_mode(q, OrdinaryDifferentialAlgebraicInclusion(
                               {dot(x) = u}, RealVariablesBox({-1 <= u <= 1})));
        system.new_invariant(q, x <= 0, DiscreteEvent("bound"));
        HybridContinuousTimeEvolver<ValidatedTag> evolver(system);
        evolver.set_integrator(TaylorMultifunctionIntegrator());
        const auto crossing = evolver.orbit(HybridExactBox(q, RealSpace({
                                                                  x
        }),
                                                           ExactBoxType({{-0.125_x, 0.125_x}})),
                                            HybridTime(0u, 1), Semantics::UPPER);
        ARIADNE_TESTING_REQUIRE(crossing.final().size() > 0u);
        for (const auto& final: crossing.final()) {
            ARIADNE_TESTING_PROVE(!definitely(final.is_empty()));
            ARIADNE_TESTING_PROVE(final.number_of_constraints() > 0u);
            ARIADNE_TESTING_PROVE(final.previous_events().empty());
        }
    }

    Void test_upper_inclusion_transitions_use_guarded_reach() {
        const DiscreteLocation source(1), target(2);
        const RealVariable x("x"), u("u");
        for (EventKind kind: {EventKind::URGENT, EventKind::PERMISSIVE}) {
            ContinuousTimeHybridAutomaton system;
            system.new_mode(source, OrdinaryDifferentialAlgebraicInclusion(
                                        {dot(x) = u}, RealVariablesBox({-1 <= u <= 1})));
            system.new_mode(target, OrdinaryDifferentialAlgebraicEquation({dot(x) = 0}));
            const DiscreteEvent event(kind == EventKind::URGENT ? "urgent" : "permissive");
            system.new_transition(source, event, target, {next(x) = 0}, x >= 0.03125_x, kind);
            for (bool boxes: {false, true}) {
                HybridContinuousTimeEvolver<ValidatedTag> evolver(system);
                TaylorPicardIntegrator base(step_maximum_error = 1e-6);
                if (boxes)
                    evolver.set_integrator(TaylorMultifunctionIntegrator());
                else
                    evolver.set_integrator(base, ZeroApproximation(), ConstantApproximation());
                evolver.configuration().set_maximum_step_size(0.03125);
                const auto orbit = evolver.orbit(HybridExactBox(source, RealSpace({
                                                                            x
                }),
                                                                ExactBoxType({{0, 0}})),
                                                 HybridTime(0.125_x, 1), Semantics::UPPER);
                // Both kinds admit a feasible crossing witness u=1 at t=1/32,
                // but an outer candidate is not a first-entry certificate.
                Bool jumped = false;
                for (const auto& final: orbit.final()) {
                    if (final.location() == target) {
                        jumped = true;
                        ARIADNE_TESTING_EXPECT_EQUAL(final.previous_events().size(), 1u);
                        ARIADNE_TESTING_EXPECT_EQUAL(final.previous_events().back(), event);
                        ARIADNE_TESTING_PROVE(definitely(final.inside(
                            HybridExactBox(target, RealSpace({
                                                       x
                        }),
                                           ExactBoxType({{-0x1p-10_x, 0x1p-10_x}})))));
                    }
                }
                ARIADNE_TESTING_PROVE(jumped);
                ARIADNE_TESTING_REQUIRE(orbit.reach().size() > 0u);
                // The ordinary continuous branch remains represented even
                // if some of its points may also spuriously jump.
                Bool source_reach = false;
                for (const auto& reach: orbit.reach())
                    source_reach = source_reach || reach.location() == source;
                ARIADNE_TESTING_PROVE(source_reach);
            }
        }
    }

    Void test_upper_inclusion_progress_blocks_flow_without_reset() {
        const DiscreteLocation q(1);
        const RealVariable x("x"), u("u");
        const DiscreteEvent progress("progress");
        ContinuousTimeHybridAutomaton system;
        system.new_mode(q, OrdinaryDifferentialAlgebraicInclusion(
                               {dot(x) = u}, RealVariablesBox({-1 <= u <= 1})));
        system.new_guard(q, progress, x >= 0.03125_x, EventKind::PROGRESS);
        for (bool boxes: {false, true}) {
            HybridContinuousTimeEvolver<ValidatedTag> evolver(system);
            TaylorPicardIntegrator base(step_maximum_error = 1e-6);
            if (boxes)
                evolver.set_integrator(TaylorMultifunctionIntegrator());
            else
                evolver.set_integrator(base, ZeroApproximation(), ConstantApproximation());
            evolver.configuration().set_maximum_step_size(0.03125);
            const auto initial = evolver.enclosure(
                HybridExactBox(q, RealSpace({
                                      x
            }),
                               ExactBoxType({{0, 0}})));
            const auto orbit = evolver.orbit(initial, HybridTime(0.125_x, 1), Semantics::UPPER);
            ARIADNE_TESTING_REQUIRE(orbit.reach().size() > 0u);
            for (const auto& reach: orbit.reach()) {
                ARIADNE_TESTING_EXPECT_EQUAL(reach.location(), q);
                ARIADNE_TESTING_PROVE(reach.previous_events().empty());
                ARIADNE_TESTING_PROVE(reach.number_of_constraints() > 0u);
            }
            for (const auto& final: orbit.final()) {
                ARIADNE_TESTING_EXPECT_EQUAL(final.location(), q);
                ARIADNE_TESTING_PROVE(final.previous_events().empty());
                ARIADNE_TESTING_PROVE(final.number_of_constraints() > 0u);
            }
            const auto at_zero = evolver.orbit(initial, HybridTime(0u, 1), Semantics::UPPER);
            ARIADNE_TESTING_REQUIRE(at_zero.final().size() > 0u);
            for (const auto& final: at_zero.final()) {
                ARIADNE_TESTING_PROVE(final.previous_events().empty());
                ARIADNE_TESTING_PROVE(!definitely(final.is_empty()));
            }
        }
    }

    Void test_upper_inclusion_competing_urgent_guards_keep_both_boundary_jumps() {
        const DiscreteLocation source(1), left(2), right(3);
        const RealVariable x("x"), u("u");
        const DiscreteEvent first("first"), second("second");
        ContinuousTimeHybridAutomaton system;
        system.new_mode(source, OrdinaryDifferentialAlgebraicInclusion(
                                    {dot(x) = u}, RealVariablesBox({-1 <= u <= 1})));
        system.new_mode(left, OrdinaryDifferentialAlgebraicEquation({dot(x) = 0}));
        system.new_mode(right, OrdinaryDifferentialAlgebraicEquation({dot(x) = 0}));
        system.new_transition(source, first, left, {next(x) = 0}, x >= 0.03125_x, EventKind::URGENT);
        system.new_transition(source, second, right, {next(x) = 0}, x >= 0.03125_x, EventKind::URGENT);
        for (bool boxes: {false, true}) {
            HybridContinuousTimeEvolver<ValidatedTag> evolver(system);
            TaylorPicardIntegrator base(step_maximum_error = 1e-6);
            if (boxes)
                evolver.set_integrator(TaylorMultifunctionIntegrator());
            else
                evolver.set_integrator(base, ZeroApproximation(), ConstantApproximation());
            evolver.configuration().set_maximum_step_size(0.03125);
            const auto orbit = evolver.orbit(HybridExactBox(source, RealSpace({
                                                                        x
            }),
                                                            ExactBoxType({{0, 0}})),
                                             HybridTime(0.125_x, 1), Semantics::UPPER);
            bool found_first = false, found_second = false;
            for (const auto& final: orbit.final()) {
                if (final.location() == left) {
                    found_first = true;
                    ARIADNE_TESTING_EXPECT_EQUAL(final.previous_events().back(), first);
                } else if (final.location() == right) {
                    found_second = true;
                    ARIADNE_TESTING_EXPECT_EQUAL(final.previous_events().back(), second);
                }
            }
            ARIADNE_TESTING_PROVE(found_first && found_second);
            ARIADNE_TESTING_REQUIRE(orbit.reach().size() > 0u);
        }
    }

    Void test_upper_inclusion_permissive_guard_does_not_block_flow() {
        const DiscreteLocation source(1), target(2);
        const RealVariable x("x"), u("u");
        const DiscreteEvent event("optional");
        ContinuousTimeHybridAutomaton system;
        system.new_mode(source, OrdinaryDifferentialAlgebraicInclusion(
                                    {dot(x) = u}, RealVariablesBox({-1 <= u <= 1})));
        system.new_mode(target, OrdinaryDifferentialAlgebraicEquation({dot(x) = 0}));
        system.new_transition(source, event, target, {next(x) = 0},
                              x >= 0.03125_x, EventKind::PERMISSIVE);
        for (bool boxes: {false, true}) {
            HybridContinuousTimeEvolver<ValidatedTag> evolver(system);
            TaylorPicardIntegrator base(step_maximum_error = 1e-6);
            if (boxes)
                evolver.set_integrator(TaylorMultifunctionIntegrator());
            else
                evolver.set_integrator(base, ZeroApproximation(), ConstantApproximation());
            evolver.configuration().set_maximum_step_size(0.03125);
            const auto orbit = evolver.orbit(HybridExactBox(source, RealSpace({
                                                                        x
            }),
                                                            ExactBoxType({{0, 0}})),
                                             HybridTime(0.125_x, 1), Semantics::UPPER);
            bool source_final = false, target_final = false;
            for (const auto& final: orbit.final()) {
                source_final = source_final || final.location() == source;
                target_final = target_final || final.location() == target;
            }
            ARIADNE_TESTING_PROVE(source_final);
            ARIADNE_TESTING_PROVE(target_final);
        }
    }

    Void test_structured_lower_inclusion_preserves_complete_input_flow() {
        const DiscreteLocation q(1);
        const RealVariable x("x"), u("u");
        ContinuousTimeHybridAutomaton system;
        system.new_mode(q, OrdinaryDifferentialAlgebraicInclusion(
                               {dot(x) = u}, RealVariablesBox({-1 <= u <= 1})));
        HybridContinuousTimeEvolver<ValidatedTag> evolver(system);
        TaylorPicardIntegrator base(step_maximum_error = 1e-6);
        evolver.set_integrator(base, ZeroApproximation(), ConstantApproximation());
        evolver.configuration().set_maximum_step_size(0.03125);
        evolver.configuration().set_enable_reconditioning(false);
        const auto initial = evolver.enclosure(HybridExactBox(
            q, RealSpace({
                   x
        }),
            ExactBoxType({{-0.125_x, 0.125_x}})));
        const auto lower = evolver.orbit(initial, HybridTime(0.125_x, 1), Semantics::LOWER);
        const auto upper = evolver.orbit(initial, HybridTime(0.125_x, 1), Semantics::UPPER);
        ARIADNE_TESTING_REQUIRE(lower.final().size() == 1u);
        ARIADNE_TESTING_REQUIRE(upper.final().size() == 1u);
        ARIADNE_TESTING_PROVE(lower.reach().size() >= 4u);
        const auto& lower_final = lower.final()[0u];
        ARIADNE_TESTING_PROVE(lower_final.location() == q);
        ARIADNE_TESTING_PROVE(lower_final.previous_events().empty());
        ARIADNE_TESTING_EXPECT_EQUAL(lower_final.state_dimension(), 1u);
        const auto lower_box = cast_exact_box(lower_final.state_bounding_box());
        const auto upper_box = cast_exact_box(upper.final()[0u].state_bounding_box());
        ARIADNE_TESTING_PROVE(subset(ExactBoxType({
                                         {-0.25_x, 0.25_x}
        }),
                                     lower_box));
        ARIADNE_TESTING_PROVE(subset(ExactBoxType({
                                         {-0.25_x, 0.25_x}
        }),
                                     upper_box));
        ARIADNE_TESTING_PROVE(subset(cast_exact_interval(lower_final.time_range()),
                                     ExactIntervalType(0.125_x, 0.125_x)));
        const auto& parameter_kinds = lower_final.continuous_set().variable_kinds();
        const auto& parameters = lower_final.continuous_set().parameter_domain();
        SizeType full_inputs = 0u;
        for (SizeType i = 0u; i != parameter_kinds.size(); ++i) {
            if (parameter_kinds[i] != EnclosureVariableKind::INPUT)
                continue;
            ++full_inputs;
            ARIADNE_TESTING_PROVE(parameters[i].lower_bound().raw().get_d() <= -1.0);
            ARIADNE_TESTING_PROVE(parameters[i].upper_bound().raw().get_d() >= 1.0);
        }
        ARIADNE_TESTING_PROVE(full_inputs >= 4u);
        ARIADNE_TESTING_EXPECT_EQUAL(initial.continuous_set().number_of_parameters(), 1u);

        // The first-order Taylor integrator provides the same legal inclusion
        // flow under LOWER. Its independent velocity axes are conservative
        // outer numerical coordinates, never selected input samples.
        HybridContinuousTimeEvolver<ValidatedTag> box_evolver(system);
        box_evolver.set_integrator(TaylorMultifunctionIntegrator());
        box_evolver.configuration().set_maximum_step_size(0.03125);
        const auto zero = box_evolver.orbit(initial, HybridTime(0u, 1), Semantics::LOWER);
        ARIADNE_TESTING_REQUIRE(zero.final().size() == 1u);
        ARIADNE_TESTING_PROVE(zero.final()[0u].previous_events().empty());
        const auto box_lower = box_evolver.orbit(
            initial, HybridTime(0.125_x, 1), Semantics::LOWER);
        ARIADNE_TESTING_REQUIRE(box_lower.final().size() == 1u);
        ARIADNE_TESTING_PROVE(box_lower.reach().size() >= 4u);
        const auto& box_final = box_lower.final()[0u];
        ARIADNE_TESTING_PROVE(box_final.location() == q);
        ARIADNE_TESTING_PROVE(box_final.previous_events().empty());
        ARIADNE_TESTING_PROVE(subset(
            ExactBoxType({
                {-0.25_x, 0.25_x}
        }),
            cast_exact_box(box_final.state_bounding_box())));
        ARIADNE_TESTING_PROVE(subset(
            cast_exact_interval(box_final.time_range()),
            ExactIntervalType(0.125_x, 0.125_x)));
        bool saw_velocity = false;
        for (const auto kind: box_final.continuous_set().variable_kinds())
            saw_velocity = saw_velocity || kind == EnclosureVariableKind::INPUT;
        ARIADNE_TESTING_PROVE(saw_velocity);
        ARIADNE_TESTING_EXPECT_EQUAL(initial.continuous_set().number_of_parameters(), 1u);
    }

    Void test_lower_inclusion_ignores_optional_jump_but_rejects_blockers() {
        const DiscreteLocation source(1), target(2);
        const RealVariable x("x"), u("u");
        const DiscreteEvent optional("optional");
        ContinuousTimeHybridAutomaton system;
        system.new_mode(source, OrdinaryDifferentialAlgebraicInclusion(
                                    {dot(x) = u}, RealVariablesBox({-1 <= u <= 1})));
        system.new_mode(target, OrdinaryDifferentialAlgebraicEquation({dot(x) = 0}));
        system.new_transition(source, optional, target, {next(x) = 0},
                              x >= 0.03125_x, EventKind::PERMISSIVE);
        HybridContinuousTimeEvolver<ValidatedTag> evolver(system);
        TaylorPicardIntegrator base(step_maximum_error = 1e-6);
        evolver.set_integrator(base, ZeroApproximation(), ConstantApproximation());
        evolver.configuration().set_maximum_step_size(0.03125);
        const auto initial = HybridExactBox(
            source, RealSpace({
                        x
        }),
            ExactBoxType({{0, 0}}));

        // Never taking an optional jump is a legal behavior. Even if
        // its guard becomes possible during a step, LOWER can retain
        // uninterrupted flow with the whole input box.
        const auto lower = evolver.orbit(initial, HybridTime(0.125_x, 1), Semantics::LOWER);
        ARIADNE_TESTING_REQUIRE(lower.final().size() == 1u);
        const auto& final = lower.final()[0u];
        ARIADNE_TESTING_PROVE(final.location() == source);
        ARIADNE_TESTING_PROVE(final.previous_events().empty());
        const auto box = cast_exact_box(final.state_bounding_box());
        ARIADNE_TESTING_PROVE(subset(ExactBoxType({
                                         {-0.125_x, 0.125_x}
        }),
                                     box));

        // A blocking URGENT transition may invalidate uninterrupted
        // flow and cannot be ignored without an independent event proof.
        ContinuousTimeHybridAutomaton urgent;
        urgent.new_mode(source, OrdinaryDifferentialAlgebraicInclusion(
                                    {dot(x) = u}, RealVariablesBox({-1 <= u <= 1})));
        urgent.new_mode(target, OrdinaryDifferentialAlgebraicEquation({dot(x) = 0}));
        urgent.new_transition(source, optional, target, {next(x) = 0},
                              x >= 0, EventKind::URGENT);
        HybridContinuousTimeEvolver<ValidatedTag> blocked(urgent);
        blocked.set_integrator(base, ZeroApproximation(), ConstantApproximation());
        ARIADNE_TESTING_EXPECT_EQUAL((blocked.orbit(initial, HybridTime(0.125_x, 1), Semantics::LOWER)).final().size(), 0u);
        const auto blocked_zero = blocked.orbit(
            initial, HybridTime(0u, 1), Semantics::LOWER);
        ARIADNE_TESTING_PROVE(blocked_zero.initial().location() == source);

        ContinuousTimeHybridAutomaton constrained;
        constrained.new_mode(source, OrdinaryDifferentialAlgebraicInclusion(
                                         {dot(x) = u}, RealVariablesBox({-1 <= u <= 1})));
        constrained.new_invariant(source, x <= 0, DiscreteEvent("bound"));
        HybridContinuousTimeEvolver<ValidatedTag> invariant(constrained);
        invariant.set_integrator(base, ZeroApproximation(), ConstantApproximation());
        ARIADNE_TESTING_EXPECT_EQUAL((invariant.orbit(initial, HybridTime(0.125_x, 1), Semantics::LOWER)).final().size(), 0u);
    }

    Void test_lower_inclusion_certified_whole_tube_invariants() {
        const DiscreteLocation q(1);
        const RealVariable x("x"), u("u");
        const DiscreteEvent bound("bound");
        ContinuousTimeHybridAutomaton system;
        system.new_mode(q, OrdinaryDifferentialAlgebraicInclusion(
                               {dot(x) = u}, RealVariablesBox({-1 <= u <= 1})));
        system.new_invariant(q, x <= 0, bound);
        HybridContinuousTimeEvolver<ValidatedTag> evolver(system);
        TaylorPicardIntegrator base(step_maximum_error = 1e-6);
        evolver.set_integrator(base, ZeroApproximation(), ConstantApproximation());
        evolver.configuration().set_maximum_step_size(0.03125);
        evolver.configuration().set_enable_reconditioning(false);

        // The WHOLE x=-1 source and its complete input-dependent reach
        // tube remain strictly inside x<=0 for all times in [0,1/8].
        const auto safe_source = HybridExactBox(
            q, RealSpace({
                   x
        }),
            ExactBoxType({{-1.0_x, -1.0_x}}));
        const auto lower = evolver.orbit(
            safe_source, HybridTime(0.125_x, 1), Semantics::LOWER);
        ARIADNE_TESTING_REQUIRE(lower.final().size() == 1u);
        ARIADNE_TESTING_PROVE(lower.reach().size() >= 4u);
        const auto& final = lower.final()[0u];
        ARIADNE_TESTING_PROVE(final.location() == q);
        ARIADNE_TESTING_PROVE(final.previous_events().empty());
        const auto bounds = cast_exact_box(final.state_bounding_box());
        ARIADNE_TESTING_PROVE(subset(
            ExactBoxType({
                {-1.125_x, -0.875_x}
        }),
            bounds));
        ARIADNE_TESTING_PROVE(subset(
            cast_exact_interval(final.time_range()),
            ExactIntervalType(0.125_x, 0.125_x)));
        const auto& kinds = final.continuous_set().variable_kinds();
        const auto& parameter_box = final.continuous_set().parameter_domain();
        SizeType free_input_boxes = 0u;
        for (SizeType i = 0u; i < kinds.size(); ++i) {
            if (kinds[i] != EnclosureVariableKind::INPUT)
                continue;
            ++free_input_boxes;
            ARIADNE_TESTING_PROVE(parameter_box[i].lower_bound().raw().get_d() <= -1.0);
            ARIADNE_TESTING_PROVE(parameter_box[i].upper_bound().raw().get_d() >= 1.0);
        }
        ARIADNE_TESTING_PROVE(free_input_boxes >= 4u);

        // Equality at the INITIAL invariant boundary is legal at t=0,
        // but the full input box can subsequently violate x<=0:
        // no fabricated LOWER subbox or input choice is permitted.
        const auto boundary = HybridExactBox(
            q, RealSpace({
                   x
        }),
            ExactBoxType({{0, 0}}));
        const auto zero = evolver.orbit(
            boundary, HybridTime(0u, 1), Semantics::LOWER);
        ARIADNE_TESTING_REQUIRE(zero.final().size() == 1u);
        ARIADNE_TESTING_EXPECT_EQUAL((evolver.orbit(boundary, HybridTime(0.125_x, 1), Semantics::LOWER)).final().size(), 0u);

        // At zero horizon an invalid invariant slice is represented by
        // an empty result, rather than pre-emptively rejecting the source.
        const auto invalid = HybridExactBox(
            q, RealSpace({
                   x
        }),
            ExactBoxType({{0.25_x, 0.25_x}}));
        const auto invalid_zero = evolver.orbit(
            invalid, HybridTime(0u, 1), Semantics::LOWER);
        ARIADNE_TESTING_EXPECT_EQUAL(invalid_zero.final().size(), 0u);
    }

    Void test_lower_inclusion_certainly_inactive_blockers() {
        const DiscreteLocation q(1), target(2);
        const RealVariable x("x"), u("u");
        const auto safe = HybridExactBox(
            q, RealSpace({
                   x
        }),
            ExactBoxType({{-1.0_x, -1.0_x}}));
        const auto near_crossing = HybridExactBox(
            q, RealSpace({
                   x
        }),
            ExactBoxType({{-0.0625_x, -0.0625_x}}));
        const auto active = HybridExactBox(
            q, RealSpace({
                   x
        }),
            ExactBoxType({{0, 0}}));

        // These guards have identical flow-blocking semantics when
        // certainly inactive, despite differing transition/reset rules.
        for (EventKind kind: {
                 EventKind::URGENT, EventKind::PROGRESS, EventKind::IMPACT}) {
            ContinuousTimeHybridAutomaton system;
            system.new_mode(q, OrdinaryDifferentialAlgebraicInclusion(
                                   {dot(x) = u}, RealVariablesBox({-1 <= u <= 1})));
            const DiscreteEvent event("blocker");
            if (kind == EventKind::PROGRESS) {
                system.new_guard(q, event, x >= 0, kind);
            } else {
                system.new_mode(target, OrdinaryDifferentialAlgebraicEquation({dot(x) = 0}));
                system.new_transition(q, event, target, {next(x) = x},
                                      x >= 0, kind);
            }
            HybridContinuousTimeEvolver<ValidatedTag> evolver(system);
            TaylorPicardIntegrator integrator(step_maximum_error = 1e-6);
            evolver.set_integrator(
                integrator, ZeroApproximation(), ConstantApproximation());
            evolver.configuration().set_maximum_step_size(0.03125);
            evolver.configuration().set_enable_reconditioning(false);

            // All x(t) lie inside [-9/8,-7/8] while all independent
            // numerical inputs range over their COMPLETE [-1,1] box.
            // No blocker can activate, so ordinary flow is legal.
            const auto lower = evolver.orbit(
                safe, HybridTime(0.125_x, 1), Semantics::LOWER);
            ARIADNE_TESTING_REQUIRE(lower.final().size() == 1u);
            ARIADNE_TESTING_PROVE(lower.reach().size() >= 4u);
            const auto& final = lower.final()[0u];
            ARIADNE_TESTING_PROVE(final.location() == q);
            ARIADNE_TESTING_PROVE(final.previous_events().empty());
            ARIADNE_TESTING_EXPECT_EQUAL(
                final.time_range().lower_bound().raw().get_d(), 0.125);
            ARIADNE_TESTING_PROVE(subset(
                ExactBoxType({
                    {-1.125_x, -0.875_x}
            }),
                cast_exact_box(final.state_bounding_box())));
            const auto& kinds = final.continuous_set().variable_kinds();
            const auto& parameters = final.continuous_set().parameter_domain();
            SizeType full_inputs = 0u;
            for (SizeType i = 0u; i < kinds.size(); ++i) {
                if (kinds[i] != EnclosureVariableKind::INPUT)
                    continue;
                ++full_inputs;
                ARIADNE_TESTING_PROVE(
                    parameters[i].lower_bound().raw().get_d() <= -1.0);
                ARIADNE_TESTING_PROVE(
                    parameters[i].upper_bound().raw().get_d() >= 1.0);
            }
            ARIADNE_TESTING_PROVE(full_inputs >= 4u);

            // A source strictly below the guard does NOT prove that
            // the complete following tube stays below it.
            ARIADNE_TESTING_EXPECT_EQUAL((evolver.orbit(near_crossing,
                                                        HybridTime(0.125_x, 1), Semantics::LOWER))
                                             .final()
                                             .size(),
                                         0u);
            // An initial slice at t=0 requires no flow certificate.
            // Active blockers still prevent uncertified positive-time flow.
            const auto active_zero = evolver.orbit(
                active, HybridTime(0u, 1), Semantics::LOWER);
            ARIADNE_TESTING_PROVE(active_zero.initial().location() == q);
        }
    }

    Void test_lower_inclusion_full_source_urgent_reset_without_flow() {
        const DiscreteLocation source(1), target(2), alternate(3);
        const RealVariable x("x"), u("u");
        const DiscreteEvent first("first"), second("second");
        ContinuousTimeHybridAutomaton system;
        system.new_mode(source, OrdinaryDifferentialAlgebraicInclusion(
                                    {dot(x) = u}, RealVariablesBox({-1 <= u <= 1})));
        system.new_mode(target, OrdinaryDifferentialAlgebraicEquation({dot(x) = 0}));
        system.new_mode(alternate, OrdinaryDifferentialAlgebraicEquation({dot(x) = 0}));
        system.new_transition(source, first, target, {next(x) = x + 2},
                              x >= 0, EventKind::URGENT);
        system.new_transition(source, second, alternate, {next(x) = x + 4},
                              x >= 0, EventKind::URGENT);
        HybridContinuousTimeEvolver<ValidatedTag> evolver(system);
        TaylorPicardIntegrator base(step_maximum_error = 1e-6);
        evolver.set_integrator(base, ZeroApproximation(), ConstantApproximation());
        evolver.configuration().set_maximum_step_size(0.03125);
        evolver.configuration().set_enable_reconditioning(false);

        // Both guards hold STRICTLY on the complete original source.
        // Each immediate reset is a real legal behavior, independent
        // of the blocked ordinary progression. Do not order events.
        const auto initial = HybridExactBox(
            source, RealSpace({
                        x
        }),
            ExactBoxType({{1, 1}}));
        const auto orbit = evolver.orbit(
            initial, HybridTime(0.125_x, 2), Semantics::LOWER);
        ARIADNE_TESTING_REQUIRE(orbit.final().size() == 2u);
        bool found_first = false;
        bool found_second = false;
        for (const auto& final: orbit.final()) {
            ARIADNE_TESTING_REQUIRE(final.previous_events().size() == 1u);
            ARIADNE_TESTING_PROVE(subset(
                cast_exact_interval(final.time_range()),
                ExactIntervalType(0.125_x, 0.125_x)));
            if (final.location() == target) {
                found_first = true;
                ARIADNE_TESTING_EXPECT_EQUAL(final.previous_events()[0u], first);
                ARIADNE_TESTING_PROVE(subset(
                    ExactBoxType({
                        {3, 3}
                }),
                    cast_exact_box(final.state_bounding_box())));
            } else if (final.location() == alternate) {
                found_second = true;
                ARIADNE_TESTING_EXPECT_EQUAL(final.previous_events()[0u], second);
                ARIADNE_TESTING_PROVE(subset(
                    ExactBoxType({
                        {5, 5}
                }),
                    cast_exact_box(final.state_bounding_box())));
            } else {
                ARIADNE_TESTING_REQUIRE(false);
            }
        }
        ARIADNE_TESTING_PROVE(found_first && found_second);

        // An outer guard touching the boundary is UNKNOWN, not a
        // whole-source reset certificate. Do not choose a favourable
        // input or numerical child to make an urgent reset fire.
        const auto boundary = HybridExactBox(
            source, RealSpace({
                        x
        }),
            ExactBoxType({{0, 0}}));
        ARIADNE_TESTING_EXPECT_EQUAL((evolver.orbit(boundary, HybridTime(0.125_x, 2),
                                                    Semantics::LOWER))
                                         .final()
                                         .size(),
                                     0u);

        // An IMPACT guard being true is not a direction witness.
        // Reuse the same full-source initial state, but no fabricated
        // impact reset may be emitted without derivative evidence.
        ContinuousTimeHybridAutomaton impact;
        impact.new_mode(source, OrdinaryDifferentialAlgebraicInclusion(
                                    {dot(x) = u}, RealVariablesBox({-1 <= u <= 1})));
        impact.new_mode(target, OrdinaryDifferentialAlgebraicEquation({dot(x) = 0}));
        impact.new_transition(source, first, target, {next(x) = x + 2},
                              x >= 0, EventKind::IMPACT);
        HybridContinuousTimeEvolver<ValidatedTag> impact_evolver(impact);
        impact_evolver.set_integrator(
            base, ZeroApproximation(), ConstantApproximation());
        ARIADNE_TESTING_EXPECT_EQUAL((impact_evolver.orbit(initial, HybridTime(0.125_x, 2),
                                                           Semantics::LOWER))
                                         .final()
                                         .size(),
                                     0u);
    }

    Void test_lower_inclusion_certified_reset_beside_uncertain_progress() {
        const DiscreteLocation source(1), target(2), alternate(3);
        const RealVariable x("x"), u("u");
        const DiscreteEvent first("first"), second("second"), progress("progress");
        TaylorPicardIntegrator base(step_maximum_error = 1e-6);
        ContinuousTimeHybridAutomaton unblocked;
        unblocked.new_mode(source, OrdinaryDifferentialAlgebraicInclusion(
                                       {dot(x) = u}, RealVariablesBox({-1 <= u <= 1})));
        HybridContinuousTimeEvolver<ValidatedTag> flow(unblocked);
        flow.set_integrator(base, ZeroApproximation(), ConstantApproximation());
        flow.configuration().set_maximum_step_size(0.03125);
        flow.configuration().set_enable_reconditioning(false);
        const auto carried = flow.orbit(
            HybridExactBox(source, RealSpace({
                                       x
        }),
                           ExactBoxType({{0, 0}})),
            HybridTime(0.125_x, 1), Semantics::LOWER);
        ARIADNE_TESTING_REQUIRE(carried.final().size() == 1u);
        SizeType full_inputs = 0u;
        const auto& carried_set = carried.final()[0u].continuous_set();
        for (SizeType i = 0u; i != carried_set.number_of_parameters(); ++i) {
            if (carried_set.variable_kinds()[i] != EnclosureVariableKind::INPUT)
                continue;
            ++full_inputs;
            ARIADNE_TESTING_PROVE(carried_set.parameter_domain()[i].lower_bound().raw().get_d() <= -1.0);
            ARIADNE_TESTING_PROVE(carried_set.parameter_domain()[i].upper_bound().raw().get_d() >= 1.0);
        }
        ARIADNE_TESTING_PROVE(full_inputs >= 4u);

        for (EventKind reset_kind: {EventKind::PERMISSIVE, EventKind::URGENT}) {
            ContinuousTimeHybridAutomaton system;
            system.new_mode(source, OrdinaryDifferentialAlgebraicInclusion(
                                        {dot(x) = u}, RealVariablesBox({-1 <= u <= 1})));
            system.new_mode(target, OrdinaryDifferentialAlgebraicEquation({dot(x) = 0}));
            system.new_mode(alternate, OrdinaryDifferentialAlgebraicEquation({dot(x) = 0}));
            system.new_invariant(source, x <= 2, DiscreteEvent("bound"));
            system.new_guard(source, progress, x >= 0, EventKind::PROGRESS);
            system.new_transition(source, first, target, {next(x) = x + 2},
                                  x + 1 >= 0, reset_kind);
            system.new_transition(source, second, alternate, {next(x) = x + 4},
                                  x + 1 >= 0, reset_kind);
            for (bool tree: {false, true}) {
                HybridContinuousTimeEvolver<ValidatedTag> evolver(system);
                evolver.set_integrator(base, ZeroApproximation(), ConstantApproximation());
                evolver.configuration().set_enable_reconditioning(false);
                if (tree)
                    evolver.set_evolution_backend_factory(TreeHybridEvolutionBackendFactory());
                const auto active = evolver.enclosure(HybridExactBox(
                    source, RealSpace({
                                x
                }),
                    ExactBoxType({{1, 1}})));
                // The carried enclosure contains a reached subset after full-input
                // propagation. Its PROGRESS guard is UNKNOWN; do not select a
                // numerical child or discard its independent input history.
                for (bool history: {false, true}) {
                    const auto& initial = history ? carried.final()[0u] : active;
                    const auto source_box = cast_exact_box(initial.state_bounding_box());
                    const auto source_domain = initial.continuous_set().parameter_domain();
                    const auto source_kinds = initial.continuous_set().variable_kinds();
                    const auto source_constraints = initial.number_of_constraints();
                    const auto orbit = evolver.orbit(
                        initial, HybridTime(0.25_x, 1), Semantics::LOWER);
                    ARIADNE_TESTING_REQUIRE(orbit.final().size() == 2u);
                    bool found_first = false, found_second = false;
                    for (const auto& final: orbit.final()) {
                        ARIADNE_TESTING_REQUIRE(final.previous_events().size() == 1u);
                        ARIADNE_TESTING_EXPECT_EQUAL(final.continuous_set().parameter_domain(), source_domain);
                        ARIADNE_TESTING_EXPECT_EQUAL(final.continuous_set().variable_kinds(), source_kinds);
                        ARIADNE_TESTING_PROVE(subset(cast_exact_interval(final.time_range()),
                                                     cast_exact_interval(initial.time_range())));
                        const auto box = cast_exact_box(final.state_bounding_box());
                        if (final.location() == target) {
                            found_first = true;
                            ARIADNE_TESTING_EXPECT_EQUAL(final.previous_events()[0u], first);
                            ARIADNE_TESTING_PROVE(subset(
                                history ? ExactBoxType({
                                              {1.875_x, 2.125_x}
                            })
                                        : ExactBoxType({{3, 3}}),
                                box));
                            ARIADNE_TESTING_PROVE(subset(box, history
                                                                  ? ExactBoxType({
                                                                        {1.8740234375_x, 2.1259765625_x}
                            })
                                                                  : ExactBoxType({{2.9990234375_x, 3.0009765625_x}})));
                        } else if (final.location() == alternate) {
                            found_second = true;
                            ARIADNE_TESTING_EXPECT_EQUAL(final.previous_events()[0u], second);
                            ARIADNE_TESTING_PROVE(subset(
                                history ? ExactBoxType({
                                              {3.875_x, 4.125_x}
                            })
                                        : ExactBoxType({{5, 5}}),
                                box));
                            ARIADNE_TESTING_PROVE(subset(box, history
                                                                  ? ExactBoxType({
                                                                        {3.8740234375_x, 4.1259765625_x}
                            })
                                                                  : ExactBoxType({{4.9990234375_x, 5.0009765625_x}})));
                        } else {
                            ARIADNE_TESTING_REQUIRE(false);
                        }
                    }
                    ARIADNE_TESTING_PROVE(found_first && found_second);
                    ARIADNE_TESTING_EXPECT_EQUAL(initial.continuous_set().parameter_domain(), source_domain);
                    ARIADNE_TESTING_EXPECT_EQUAL(cast_exact_box(initial.state_bounding_box()), source_box);
                    ARIADNE_TESTING_EXPECT_EQUAL(initial.number_of_constraints(), source_constraints);
                }
            }
        }
    }

    Void test_lower_inclusion_permissive_reset_requires_whole_source_certificates() {
        const DiscreteLocation source(1), target(2);
        const RealVariable x("x"), u("u");
        const DiscreteEvent jump("jump"), progress("progress");
        const auto initial = HybridExactBox(
            source, RealSpace({
                        x
        }),
            ExactBoxType({{-0.125_x, 0.125_x}}));
        TaylorPicardIntegrator base(step_maximum_error = 1e-6);
        for (bool tree: {false, true}) {
            for (EventKind other: {EventKind::PERMISSIVE, EventKind::INVARIANT,
                                   EventKind::URGENT, EventKind::IMPACT}) {
                ContinuousTimeHybridAutomaton system;
                system.new_mode(source, OrdinaryDifferentialAlgebraicInclusion(
                                            {dot(x) = u}, RealVariablesBox({-1 <= u <= 1})));
                system.new_mode(target, OrdinaryDifferentialAlgebraicEquation({dot(x) = 0}));
                system.new_guard(source, progress, x >= 0, EventKind::PROGRESS);
                // An uncertain optional guard, an uncertified source
                // invariant and an unresolved initial IMPACT are still
                // rejected. An uncertain competing URGENT guard cannot
                // veto an independently certified immediate reset.
                if (other == EventKind::PERMISSIVE) {
                    system.new_transition(source, jump, target, {next(x) = x + 2},
                                          x >= 0, EventKind::PERMISSIVE);
                } else {
                    system.new_transition(source, jump, target, {next(x) = x + 2},
                                          x + 1 >= 0, EventKind::PERMISSIVE);
                    if (other == EventKind::INVARIANT)
                        system.new_invariant(source, x <= 0, DiscreteEvent("bound"));
                    else
                        system.new_transition(source, DiscreteEvent("blocker"), target,
                                              {next(x) = x},
                                              other == EventKind::URGENT ? x >= 0 : x + 1 >= 0,
                                              other);
                }
                HybridContinuousTimeEvolver<ValidatedTag> evolver(system);
                evolver.set_integrator(base, ZeroApproximation(), ConstantApproximation());
                if (tree)
                    evolver.set_evolution_backend_factory(TreeHybridEvolutionBackendFactory());
                const auto lower = evolver.orbit(initial, HybridTime(0.25_x, 1), Semantics::LOWER);
                if (other != EventKind::URGENT) {
                    ARIADNE_TESTING_EXPECT_EQUAL(lower.final().size(), 0u);
                    continue;
                }
                // The certain optional reset is legal at the initial
                // time, without a positive-duration prefix or a choice
                // of input. The uncertain urgent reset and flow remain
                // unproved; neither may be published in LOWER.
                ARIADNE_TESTING_REQUIRE(lower.final().size() == 1u);
                const auto& final = lower.final()[0u];
                ARIADNE_TESTING_PROVE(final.location() == target);
                ARIADNE_TESTING_REQUIRE(final.previous_events().size() == 1u);
                ARIADNE_TESTING_EXPECT_EQUAL(final.previous_events()[0u], jump);
                ARIADNE_TESTING_EXPECT_EQUAL(final.time_range().lower_bound().raw().get_d(), 0.0);
                ARIADNE_TESTING_EXPECT_EQUAL(final.time_range().upper_bound().raw().get_d(), 0.0);
                ARIADNE_TESTING_PROVE(subset(ExactIntervalType(1.875_x, 2.125_x),
                                             cast_exact_interval(final.state_bounding_box()[0u])));
                const auto upper = evolver.orbit(initial, HybridTime(0.25_x, 1), Semantics::UPPER);
                bool has_optional = false, has_urgent = false;
                for (const auto& candidate: upper.final()) {
                    if (candidate.previous_events().size() != 1u)
                        continue;
                    has_optional = has_optional || candidate.previous_events()[0u] == jump;
                    has_urgent = has_urgent || candidate.previous_events()[0u] == DiscreteEvent("blocker");
                }
                ARIADNE_TESTING_PROVE(has_optional && has_urgent);
            }
        }
    }

    Void test_initial_reset_parity_with_uncertain_urgent() {
        const DiscreteLocation source(1), target(2), competitor(3);
        const RealVariable x("x"), u("u");
        const TimeVariable t;
        const DiscreteEvent jump("jump"), blocker("blocker");
        const auto initial = HybridExactBox(source, RealSpace({
                                                        x
        }),
                                            ExactBoxType({{-0.125_x, 0.125_x}}));
        TaylorPicardIntegrator base(step_maximum_error = 1e-6);
        for (Nat producer: {0u, 1u, 2u})
            for (bool tree: {false, true})
                for (EventKind kind: {EventKind::URGENT, EventKind::PERMISSIVE}) {
                    ContinuousTimeHybridAutomaton system;
                    if (producer == 0u)
                        system.new_mode(source, OrdinaryDifferentialAlgebraicEquation({dot(x) = 0}));
                    else if (producer == 1u)
                        system.new_mode(source, OrdinaryDifferentialAlgebraicEquation(
                                                    {dot(x) = 0}, RealVariablesBox(), t));
                    else
                        system.new_mode(source, OrdinaryDifferentialAlgebraicInclusion(
                                                    {dot(x) = u}, RealVariablesBox({0 <= u <= 0})));
                    system.new_mode(target, OrdinaryDifferentialAlgebraicEquation({dot(x) = 0}));
                    system.new_mode(competitor, OrdinaryDifferentialAlgebraicEquation({dot(x) = 0}));
                    system.new_transition(source, jump, target, {next(x) = x + 2}, x + 1 >= 0, kind);
                    system.new_transition(source, blocker, competitor, {next(x) = x},
                                          x >= 0, EventKind::URGENT);
                    HybridContinuousTimeEvolver<ValidatedTag> evolver(system);
                    if (producer == 2u)
                        evolver.set_integrator(base, ZeroApproximation(), ConstantApproximation());
                    else
                        evolver.set_integrator(base);
                    evolver.configuration().set_maximum_step_size(0.03125);
                    evolver.configuration().set_enable_reconditioning(false);
                    if (tree)
                        evolver.set_evolution_backend_factory(TreeHybridEvolutionBackendFactory());
                    const auto seed = evolver.enclosure(initial);
                    for (auto semantics: {Semantics::UPPER, Semantics::LOWER}) {
                        const auto orbit = evolver.orbit(seed, HybridTime(0.03125_x, 1), semantics);
                        bool found = false;
                        for (const auto& final: orbit.final()) {
                            // On an arbitrary outer source the actual
                            // witness may have x>0. Restricting to x<=0
                            // cannot establish uninterrupted LOWER flow.
                            // The certain immediate reset remains legal.
                            if (semantics == Semantics::LOWER) {
                                ARIADNE_TESTING_EXPECT_EQUAL(final.location(), target);
                                ARIADNE_TESTING_REQUIRE(final.previous_events().size() == 1u);
                                ARIADNE_TESTING_EXPECT_EQUAL(final.previous_events()[0u], jump);
                            }
                            if (final.location() != target || final.previous_events().size() != 1u ||
                                final.previous_events()[0u] != jump)
                                continue;
                            if (!definitely(final.time_range().lower_bound() >= 0) ||
                                !definitely(final.time_range().upper_bound() <= 0))
                                continue;
                            found = true;
                            ARIADNE_TESTING_PROVE(subset(ExactIntervalType(1.875_x, 2.125_x),
                                                         cast_exact_interval(final.state_bounding_box()[0u])));
                            ARIADNE_TESTING_EXPECT_EQUAL(final.parameter_domain(), seed.parameter_domain());
                        }
                        ARIADNE_TESTING_PROVE(found);
                    }
                }
    }

    Void test_lower_inclusion_certified_urgent_crossing() {
        const DiscreteLocation source(1), target(2);
        const RealVariable x("x"), u("u"), p("p");
        const TimeVariable t;
        const DiscreteEvent jump("crossing");
        for (Nat form: {0u, 1u, 2u, 3u, 4u}) {
            const bool timed = form == 1u || form >= 3u;
            const bool parameterized = form >= 2u;
            const bool joint_guard = form == 4u;
            const RealExpression drift = parameterized ? RealExpression(p) : RealExpression(1);
            const RealExpression clock = timed ? RealExpression(t) : RealExpression(0);
            const RealVariablesBox parameters = parameterized ? RealVariablesBox({1 <= p <= 2}) : RealVariablesBox();
            ContinuousTimeHybridAutomaton system;
            system.new_mode(source, OrdinaryDifferentialAlgebraicInclusion(
                                        {dot(x) = drift + clock + u}, RealVariablesBox({Real(-0.125_x) <= u <= Real(0.125_x)}),
                                        parameters, timed ? std::optional<RealVariable>(t) : std::nullopt));
            system.new_mode(target, OrdinaryDifferentialAlgebraicEquation(
                                        {dot(x) = 0}, parameters, timed ? std::optional<RealVariable>(t) : std::nullopt));
            system.new_invariant(source, x <= 1, DiscreteEvent("bound"));
            system.new_transition(source, jump, target, {next(x) = x + 1},
                                  joint_guard ? x + t >= p / 64 : x >= Real(0.015625_x), EventKind::URGENT);
            for (bool tree: {false, true}) {
                HybridContinuousTimeEvolver<ValidatedTag> evolver(system);
                evolver.set_integrator(TaylorPicardIntegrator(step_maximum_error = 1e-7),
                                       ConstantApproximation(), ConstantApproximation());
                evolver.configuration().set_maximum_step_size(0.03125);
                evolver.configuration().set_enable_reconditioning(false);
                if (tree)
                    evolver.set_evolution_backend_factory(TreeHybridEvolutionBackendFactory());
                const auto initial = evolver.enclosure(HybridExactBox(
                    source, RealSpace({
                                x
                }),
                    ExactBoxType({{form == 0u ? -0.00390625_x : 0.0_x, 0}})));
                const auto source_domain = initial.continuous_set().parameter_domain();
                const auto source_box = cast_exact_box(initial.state_bounding_box());
                const auto orbit = evolver.orbit(initial, HybridTime(0.125_x, 1), Semantics::LOWER);
                ARIADNE_TESTING_REQUIRE(orbit.final().size() == 1u);
                const auto& final = orbit.final()[0u];
                ARIADNE_TESTING_EXPECT_EQUAL(final.location(), target);
                ARIADNE_TESTING_REQUIRE(final.previous_events().size() == 1u);
                ARIADNE_TESTING_EXPECT_EQUAL(final.previous_events()[0u], jump);
                ARIADNE_TESTING_EXPECT_EQUAL(final.state_dimension(), 1u);
                // For the joint guard, p=1+1/256,u=0 has first contact
                // at t=1/128, x=t+t^2. Every actual source trajectory
                // is nevertheless certified, with full p and u domains.
                const ExactIntervalType witness = joint_guard
                                                    ? ExactIntervalType(1.00787353515625_x, 1.00787353515625_x)
                                                    : ExactIntervalType(1.015625_x, 1.015625_x);
                ARIADNE_TESTING_PROVE(subset(witness, cast_exact_interval(final.state_bounding_box()[0u])));
                ARIADNE_TESTING_PROVE(subset(cast_exact_interval(final.time_range()), ExactIntervalType(0, 0.03125_x)));
                if (joint_guard)
                    ARIADNE_TESTING_PROVE(subset(ExactIntervalType(0.0078125_x, 0.0078125_x),
                                                 cast_exact_interval(final.time_range())));
                if (parameterized) {
                    ARIADNE_TESTING_EXPECT_EQUAL(final.continuous_set().constant_parameter_space(), RealSpace({p}));
                    ARIADNE_TESTING_PROVE(subset(ExactIntervalType(1, 2),
                                                 cast_exact_interval(final.continuous_set().constant_parameter_function(1u).get(0u).range())));
                }
                SizeType input_axes = 0u;
                const auto& continuous = final.continuous_set();
                for (SizeType i = 0u; i != continuous.number_of_parameters(); ++i) {
                    if (continuous.variable_kinds()[i] != EnclosureVariableKind::INPUT)
                        continue;
                    ++input_axes;
                    ARIADNE_TESTING_PROVE(continuous.parameter_domain()[i].lower_bound().raw().get_d() <= -0.125);
                    ARIADNE_TESTING_PROVE(continuous.parameter_domain()[i].upper_bound().raw().get_d() >= 0.125);
                }
                ARIADNE_TESTING_PROVE(input_axes > 0u);
                ARIADNE_TESTING_EXPECT_EQUAL(initial.continuous_set().parameter_domain(), source_domain);
                ARIADNE_TESTING_EXPECT_EQUAL(cast_exact_box(initial.state_bounding_box()), source_box);
                ARIADNE_TESTING_PROVE(initial.previous_events().empty());
            }
        }
    }

    Void test_lower_inclusion_certified_impact_crossing() {
        const DiscreteLocation source(1), target(2);
        const RealVariable x("x"), u("u"), p("p");
        const TimeVariable t;
        const DiscreteEvent event("certified_impact");
        const RealVariablesBox inputs({Real(-0.125_x) <= u <= Real(0.125_x)});

        // All admitted physical parameter and input histories cross
        // x=1/64 from below within one 1/32 numerical step.
        for (bool timed: {false, true})
            for (bool boxes: {false, true})
                for (bool tree: {false, true}) {
                    ContinuousTimeHybridAutomaton system;
                    const RealVariablesBox parameters = timed
                                                          ? RealVariablesBox({1 <= p <= 2})
                                                          : RealVariablesBox();
                    if (timed)
                        system.new_mode(source, OrdinaryDifferentialAlgebraicInclusion(
                                                    {dot(x) = p + u + t}, inputs, parameters, t));
                    else
                        system.new_mode(source, OrdinaryDifferentialAlgebraicInclusion(
                                                    {dot(x) = 1 + u}, inputs));
                    system.new_mode(target, OrdinaryDifferentialAlgebraicEquation(
                                                {dot(x) = 0}, parameters,
                                                timed ? std::optional<RealVariable>(t) : std::nullopt));
                    system.new_transition(source, event, target,
                                          {next(x) = x + 2}, x >= Real(0.015625_x), EventKind::IMPACT);

                    HybridContinuousTimeEvolver<ValidatedTag> evolver(system);
                    if (boxes)
                        evolver.set_integrator(TaylorMultifunctionIntegrator());
                    else
                        evolver.set_integrator(
                            TaylorPicardIntegrator(step_maximum_error = 1e-7),
                            ConstantApproximation(), ConstantApproximation());
                    evolver.configuration().set_maximum_step_size(0.03125);
                    evolver.configuration().set_enable_reconditioning(false);
                    if (tree)
                        evolver.set_evolution_backend_factory(TreeHybridEvolutionBackendFactory());

                    const auto initial = evolver.enclosure(HybridExactBox(
                        source, RealSpace({
                                    x
                    }),
                        ExactBoxType({{0, 0}})));
                    const auto orbit = evolver.orbit(
                        initial, HybridTime(0.125_x, 1), Semantics::LOWER);
                    ARIADNE_TESTING_REQUIRE(orbit.final().size() == 1u);
                    const auto& final = orbit.final()[0u];
                    ARIADNE_TESTING_PROVE(final.location() == target);
                    ARIADNE_TESTING_REQUIRE(final.previous_events().size() == 1u);
                    ARIADNE_TESTING_PROVE(final.previous_events()[0u] == event);
                    ARIADNE_TESTING_PROVE(subset(
                        ExactIntervalType(2.015625_x, 2.015625_x),
                        cast_exact_interval(final.state_bounding_box()[0u])));
                    ARIADNE_TESTING_PROVE(
                        final.time_range().lower_bound().raw().get_d() >= 0.0);
                    ARIADNE_TESTING_PROVE(
                        final.time_range().upper_bound().raw().get_d() <= 0.03125);
                    if (timed) {
                        const auto& continuous = final.continuous_set();
                        ARIADNE_TESTING_EXPECT_EQUAL(
                            continuous.constant_parameter_space(), RealSpace({p}));
                        ARIADNE_TESTING_PROVE(subset(
                            ExactIntervalType(1, 2),
                            cast_exact_interval(continuous.constant_parameter_function(1u)
                                                    .get(0u)
                                                    .range())));
                    }
                    // Selected-input maps carry physical input coordinates;
                    // first-order Taylor maps instead carry certified mean
                    // velocities. Neither method selects a particular input.
                    bool saw_input = false;
                    const auto& continuous = final.continuous_set();
                    for (SizeType i = 0u; i != continuous.number_of_parameters(); ++i) {
                        if (continuous.variable_kinds()[i] != EnclosureVariableKind::INPUT)
                            continue;
                        saw_input = true;
                        ARIADNE_TESTING_PROVE(
                            continuous.parameter_domain()[i].lower_bound().raw().get_d() <= (boxes ? 0.875 : -0.125));
                        ARIADNE_TESTING_PROVE(
                            continuous.parameter_domain()[i].upper_bound().raw().get_d() >= (boxes ? (timed ? 2.125 : 1.125) : 0.125));
                    }
                    ARIADNE_TESTING_PROVE(saw_input);
                    ARIADNE_TESTING_PROVE(initial.previous_events().empty());
                }

        // Boundary-only contact with sign-indefinite free inputs is not
        // certified, even though an UPPER IMPACT candidate may exist.
        ContinuousTimeHybridAutomaton undecidable;
        undecidable.new_mode(source, OrdinaryDifferentialAlgebraicInclusion(
                                         {dot(x) = u}, RealVariablesBox({-1 <= u <= 1})));
        undecidable.new_mode(target, OrdinaryDifferentialAlgebraicEquation({dot(x) = 0}));
        undecidable.new_transition(source, event, target,
                                   {next(x) = x + 2}, x >= 0, EventKind::IMPACT);
        HybridContinuousTimeEvolver<ValidatedTag> rejected(undecidable);
        rejected.set_integrator(TaylorPicardIntegrator(step_maximum_error = 1e-7),
                                ZeroApproximation(), ConstantApproximation());
        ARIADNE_TESTING_EXPECT_EQUAL((rejected.orbit(HybridExactBox(source, RealSpace({
                                                                                x
        }),
                                                                    ExactBoxType({{0, 0}})),
                                                     HybridTime(0.125_x, 1), Semantics::LOWER))
                                         .final()
                                         .size(),
                                     0u);
    }

    Void test_lower_certified_first_contact_precedes_later_blockers() {
        const DiscreteLocation source(1), target(2), late_target(3);
        const RealVariable x("x"), u("u");
        const TimeVariable t;
        const DiscreteEvent first("first"), later("later");

        // For each complete physical trajectory x'=1 or x'=1+u(t),
        // u in [-1/8,1/8], the first guard x=1/64 precedes x=3/128.
        // The entire numerical tube crosses BOTH guards: checking only
        // whether the competitor is inactive over that tube is too strong.
        for (auto first_kind: {EventKind::URGENT, EventKind::IMPACT})
            for (auto later_kind: {EventKind::URGENT, EventKind::IMPACT, EventKind::PROGRESS})
                for (Nat form: {0u, 1u, 2u})
                    for (bool tree: {false, true}) {
                        const bool inclusion = form != 0u;
                        const bool boxes = form == 2u;
                        ContinuousTimeHybridAutomaton system;
                        if (inclusion)
                            system.new_mode(source, OrdinaryDifferentialAlgebraicInclusion(
                                                        {dot(x) = 1 + u}, RealVariablesBox({Real(-0.125_x) <= u <= Real(0.125_x)}),
                                                        RealVariablesBox(), t));
                        else
                            system.new_mode(source, OrdinaryDifferentialAlgebraicEquation(
                                                        {dot(x) = 1}, RealVariablesBox(), t));
                        system.new_mode(target, OrdinaryDifferentialAlgebraicEquation(
                                                    {dot(x) = 0}, RealVariablesBox(), t));
                        system.new_mode(late_target, OrdinaryDifferentialAlgebraicEquation(
                                                         {dot(x) = 0}, RealVariablesBox(), t));
                        system.new_transition(source, first, target, {next(x) = x + 2},
                                              x >= Real(0.015625_x), first_kind);
                        if (later_kind == EventKind::PROGRESS)
                            system.new_guard(source, later,
                                             x >= Real(0.0234375_x), EventKind::PROGRESS);
                        else
                            system.new_transition(source, later, late_target, {next(x) = x + 4},
                                                  x >= Real(0.0234375_x), later_kind);

                        HybridContinuousTimeEvolver<ValidatedTag> evolver(system);
                        TaylorPicardIntegrator base(step_maximum_error = 1e-7);
                        if (boxes)
                            evolver.set_integrator(TaylorMultifunctionIntegrator());
                        else if (inclusion)
                            evolver.set_integrator(base, ConstantApproximation(), ConstantApproximation());
                        else
                            evolver.set_integrator(base);
                        evolver.configuration().set_maximum_step_size(0.03125);
                        evolver.configuration().set_enable_reconditioning(false);
                        if (tree)
                            evolver.set_evolution_backend_factory(TreeHybridEvolutionBackendFactory());
                        const auto initial = evolver.enclosure(HybridExactBox(
                            source, RealSpace({
                                        x
                        }),
                            ExactBoxType({{0, 0}})));
                        const auto orbit = evolver.orbit(initial, HybridTime(0.125_x, 1), Semantics::LOWER);
                        ARIADNE_TESTING_REQUIRE(orbit.final().size() == 1u);
                        const auto& final = orbit.final()[0u];
                        ARIADNE_TESTING_EXPECT_EQUAL(final.location(), target);
                        ARIADNE_TESTING_REQUIRE(final.previous_events().size() == 1u);
                        ARIADNE_TESTING_EXPECT_EQUAL(final.previous_events()[0u], first);
                        ARIADNE_TESTING_PROVE(subset(
                            ExactIntervalType(2.015625_x, 2.015625_x),
                            cast_exact_interval(final.state_bounding_box()[0u])));
                        ARIADNE_TESTING_PROVE(subset(
                            cast_exact_interval(final.time_range()),
                            ExactIntervalType(0, 0.03125_x)));
                    }

        // Equal guard surfaces permit either reset at the same first contact.
        // The same closed first-contact criterion must retain both
        // alternatives with either equation or inclusion evidence.
        for (Nat form: {0u, 1u, 2u})
            for (bool tree: {false, true}) {
                const bool inclusion = form != 0u;
                const bool boxes = form == 2u;
                ContinuousTimeHybridAutomaton simultaneous;
                if (inclusion)
                    simultaneous.new_mode(source, OrdinaryDifferentialAlgebraicInclusion(
                                                      {dot(x) = 1 + u}, RealVariablesBox({Real(-0.125_x) <= u <= Real(0.125_x)}),
                                                      RealVariablesBox(), t));
                else
                    simultaneous.new_mode(source, OrdinaryDifferentialAlgebraicEquation(
                                                      {dot(x) = 1}, RealVariablesBox(), t));
                simultaneous.new_mode(target, OrdinaryDifferentialAlgebraicEquation(
                                                  {dot(x) = 0}, RealVariablesBox(), t));
                simultaneous.new_mode(late_target, OrdinaryDifferentialAlgebraicEquation(
                                                       {dot(x) = 0}, RealVariablesBox(), t));
                simultaneous.new_transition(source, first, target, {next(x) = x + 2},
                                            x >= Real(0.015625_x), EventKind::URGENT);
                simultaneous.new_transition(source, later, late_target, {next(x) = x + 4},
                                            x >= Real(0.015625_x), EventKind::URGENT);
                HybridContinuousTimeEvolver<ValidatedTag> evolver(simultaneous);
                TaylorPicardIntegrator base(step_maximum_error = 1e-7);
                if (boxes)
                    evolver.set_integrator(TaylorMultifunctionIntegrator());
                else if (inclusion)
                    evolver.set_integrator(base, ConstantApproximation(), ConstantApproximation());
                else
                    evolver.set_integrator(base);
                evolver.configuration().set_maximum_step_size(0.03125);
                if (tree)
                    evolver.set_evolution_backend_factory(TreeHybridEvolutionBackendFactory());
                const auto initial = HybridExactBox(source, RealSpace({
                                                                x
                }),
                                                    ExactBoxType({{0, 0}}));
                {
                    const auto orbit = evolver.orbit(initial, HybridTime(0.125_x, 1), Semantics::LOWER);
                    ARIADNE_TESTING_REQUIRE(orbit.final().size() == 2u);
                    bool found_first = false, found_other = false;
                    for (const auto& final: orbit.final()) {
                        ARIADNE_TESTING_REQUIRE(final.previous_events().size() == 1u);
                        const bool first_branch = final.location() == target;
                        ARIADNE_TESTING_PROVE(first_branch || final.location() == late_target);
                        ARIADNE_TESTING_EXPECT_EQUAL(final.previous_events()[0u], first_branch ? first : later);
                        found_first = found_first || first_branch;
                        found_other = found_other || !first_branch;
                        const ExactIntervalType expected = first_branch
                                                             ? ExactIntervalType(2.015625_x, 2.015625_x)
                                                             : ExactIntervalType(4.015625_x, 4.015625_x);
                        ARIADNE_TESTING_PROVE(subset(expected, cast_exact_interval(final.state_bounding_box()[0u])));
                        ARIADNE_TESTING_PROVE(subset(ExactIntervalType(0.015625_x, 0.015625_x),
                                                     cast_exact_interval(final.time_range())));
                        ARIADNE_TESTING_PROVE(subset(cast_exact_interval(final.time_range()),
                                                     ExactIntervalType(0, 0.03125_x)));
                    }
                    ARIADNE_TESTING_PROVE(found_first && found_other);
                }
            }
    }

    Void test_lower_first_contact_at_closed_source_invariant_boundary() {
        const DiscreteLocation source(1), target(2), competitor_target(3);
        const RealVariable x("x"), u("u"), p("p");
        const TimeVariable t;
        const DiscreteEvent first("first"), invariant("closed_boundary"), competitor("competitor");

        // A source invariant x <= b includes its closed boundary. A
        // certified URGENT/IMPACT jump at x=b must remain LOWER-valid:
        // the original source trajectory is admissible through first contact
        // even though the full numerical step continues past the boundary.
        for (auto kind: {EventKind::URGENT, EventKind::IMPACT})
            for (Nat form: {0u, 1u, 2u})
                for (bool parameters: {false, true})
                    for (bool tree: {false, true}) {
                        const bool inclusion = form != 0u;
                        const bool boxes = form == 2u;
                        const RealVariablesBox physical = parameters
                                                            ? RealVariablesBox({2 <= p <= 3})
                                                            : RealVariablesBox();
                        const RealExpression drift = parameters ? RealExpression(p + t) : RealExpression(1);
                        const RealExpression boundary = parameters
                                                          ? RealExpression(t + p / 256)
                                                          : RealExpression(1 / 64_q);
                        const RealExpression reset_value = parameters
                                                             ? RealExpression(x - t - p / 256 + 2)
                                                             : RealExpression(x + 2);

                        ContinuousTimeHybridAutomaton system;
                        if (inclusion)
                            system.new_mode(source, OrdinaryDifferentialAlgebraicInclusion(
                                                        {dot(x) = drift + u},
                                                        RealVariablesBox({Real(-0.125_x) <= u <= Real(0.125_x)}),
                                                        physical, t));
                        else
                            system.new_mode(source, OrdinaryDifferentialAlgebraicEquation(
                                                        {dot(x) = drift}, physical, t));
                        system.new_mode(target, OrdinaryDifferentialAlgebraicEquation(
                                                    {dot(x) = 0}, physical, t));
                        system.new_invariant(source, x <= boundary, invariant);
                        system.new_transition(source, first, target,
                                              {next(x) = reset_value}, x >= boundary, kind);

                        HybridContinuousTimeEvolver<ValidatedTag> evolver(system);
                        TaylorPicardIntegrator base(step_maximum_error = 1e-7);
                        if (boxes)
                            evolver.set_integrator(TaylorMultifunctionIntegrator());
                        else if (inclusion)
                            evolver.set_integrator(base, ConstantApproximation(), ConstantApproximation());
                        else
                            evolver.set_integrator(base);
                        evolver.configuration().set_maximum_step_size(0.03125);
                        evolver.configuration().set_enable_reconditioning(false);
                        if (tree)
                            evolver.set_evolution_backend_factory(TreeHybridEvolutionBackendFactory());

                        const auto initial = evolver.enclosure(HybridExactBox(
                            source, RealSpace({
                                        x
                        }),
                            ExactBoxType({{0, 0}})));
                        const auto orbit = evolver.orbit(initial, HybridTime(0.125_x, 1), Semantics::LOWER);
                        // Numerical enclosure bounds may fail to prove
                        // nonstrict guard/invariant separation at a coincident
                        // boundary. In LOWER this means no certified jump,
                        // not an exception or an invented horizon state.
                        // Every published jump still has to satisfy all
                        // state, event, time and parameter checks below.
                        ARIADNE_TESTING_REQUIRE(orbit.final().size() <= 1u);
                        if (orbit.final().size() == 0u) {
                            ARIADNE_TESTING_PROVE(orbit.initial().location() == source);
                            ARIADNE_TESTING_PROVE(orbit.initial().previous_events().empty());
                            continue;
                        }
                        const auto& final = orbit.final()[0u];
                        ARIADNE_TESTING_EXPECT_EQUAL(final.location(), target);
                        ARIADNE_TESTING_REQUIRE(final.previous_events().size() == 1u);
                        ARIADNE_TESTING_EXPECT_EQUAL(final.previous_events()[0u], first);
                        const ExactIntervalType expected = parameters
                                                             ? ExactIntervalType(2, 2)
                                                             : ExactIntervalType(2.015625_x, 2.015625_x);
                        ARIADNE_TESTING_PROVE(subset(
                            expected, cast_exact_interval(final.state_bounding_box()[0u])));
                        ARIADNE_TESTING_PROVE(subset(
                            cast_exact_interval(final.time_range()), ExactIntervalType(0, 0.03125_x)));
                        if (parameters) {
                            ARIADNE_TESTING_EXPECT_EQUAL(
                                final.continuous_set().constant_parameter_space(), RealSpace({p}));
                            ARIADNE_TESTING_PROVE(subset(
                                ExactIntervalType(2, 3),
                                cast_exact_interval(final.continuous_set()
                                                        .constant_parameter_function(1u)
                                                        .get(0u)
                                                        .range())));
                        }
                        ARIADNE_TESTING_PROVE(initial.previous_events().empty());
                    }

        // The closed invariant admits both simultaneous URGENT resets.
        // Both numerical producers must certify each alternative
        // independently, including equality at the invariant boundary.
        for (Nat form: {0u, 1u, 2u})
            for (bool tree: {false, true}) {
                const bool inclusion = form != 0u;
                const bool boxes = form == 2u;
                ContinuousTimeHybridAutomaton system;
                if (inclusion)
                    system.new_mode(source, OrdinaryDifferentialAlgebraicInclusion(
                                                {dot(x) = 1 + u}, RealVariablesBox({Real(-0.125_x) <= u <= Real(0.125_x)}),
                                                RealVariablesBox(), t));
                else
                    system.new_mode(source, OrdinaryDifferentialAlgebraicEquation(
                                                {dot(x) = 1}, RealVariablesBox(), t));
                system.new_mode(target, OrdinaryDifferentialAlgebraicEquation(
                                            {dot(x) = 0}, RealVariablesBox(), t));
                system.new_mode(competitor_target, OrdinaryDifferentialAlgebraicEquation(
                                                       {dot(x) = 0}, RealVariablesBox(), t));
                system.new_invariant(source, x <= Real(1 / 64_q), invariant);
                system.new_transition(source, first, target, {next(x) = x + 2},
                                      x >= Real(1 / 64_q), EventKind::URGENT);
                system.new_transition(source, competitor, competitor_target,
                                      {next(x) = x + 4},
                                      x >= Real(1 / 64_q), EventKind::URGENT);
                HybridContinuousTimeEvolver<ValidatedTag> evolver(system);
                TaylorPicardIntegrator base(step_maximum_error = 1e-7);
                if (boxes)
                    evolver.set_integrator(TaylorMultifunctionIntegrator());
                else if (inclusion)
                    evolver.set_integrator(base, ConstantApproximation(), ConstantApproximation());
                else
                    evolver.set_integrator(base);
                evolver.configuration().set_maximum_step_size(0.03125);
                if (tree)
                    evolver.set_evolution_backend_factory(TreeHybridEvolutionBackendFactory());
                const auto initial = HybridExactBox(source, RealSpace({
                                                                x
                }),
                                                    ExactBoxType({{0, 0}}));
                {
                    const auto orbit = evolver.orbit(initial, HybridTime(0.125_x, 1), Semantics::LOWER);
                    ARIADNE_TESTING_REQUIRE(orbit.final().size() == 2u);
                    bool found_first = false, found_other = false;
                    for (const auto& final: orbit.final()) {
                        ARIADNE_TESTING_REQUIRE(final.previous_events().size() == 1u);
                        const bool first_branch = final.location() == target;
                        ARIADNE_TESTING_PROVE(first_branch || final.location() == competitor_target);
                        ARIADNE_TESTING_EXPECT_EQUAL(final.previous_events()[0u], first_branch ? first : competitor);
                        found_first = found_first || first_branch;
                        found_other = found_other || !first_branch;
                        const ExactIntervalType expected = first_branch
                                                             ? ExactIntervalType(2.015625_x, 2.015625_x)
                                                             : ExactIntervalType(4.015625_x, 4.015625_x);
                        ARIADNE_TESTING_PROVE(subset(expected, cast_exact_interval(final.state_bounding_box()[0u])));
                        ARIADNE_TESTING_PROVE(subset(ExactIntervalType(0.015625_x, 0.015625_x),
                                                     cast_exact_interval(final.time_range())));
                        ARIADNE_TESTING_PROVE(subset(cast_exact_interval(final.time_range()),
                                                     ExactIntervalType(0, 0.03125_x)));
                    }
                    ARIADNE_TESTING_PROVE(found_first && found_other);
                }
            }
    }

    Void test_lower_first_contact_before_later_source_invariant() {
        const DiscreteLocation source(1), target(2);
        const RealVariable x("x"), u("u"), p("p");
        const TimeVariable t;
        const DiscreteEvent first("first"), invariant("source_invariant");

        // A whole numerical step passes both the first crossing and the
        // source-invariant boundary. Only the prefix before the first
        // crossing matters for a LOWER first-contact reset. Each input
        // history and each physical parameter crosses in the same order.
        for (auto kind: {EventKind::URGENT, EventKind::IMPACT})
            for (Nat form: {0u, 1u, 2u})
                for (bool parameters: {false, true})
                    for (bool tree: {false, true}) {
                        const bool inclusion = form != 0u;
                        const bool boxes = form == 2u;
                        const RealVariablesBox physical = parameters
                                                            ? RealVariablesBox({2 <= p <= 3})
                                                            : RealVariablesBox();
                        const RealExpression drift = parameters ? RealExpression(p + t) : RealExpression(1);
                        const RealExpression first_boundary = parameters
                                                                ? RealExpression(t + p / 256)
                                                                : RealExpression(1 / 64_q);
                        const RealExpression later_boundary = parameters
                                                                ? RealExpression(t + p / 128)
                                                                : RealExpression(3 / 128_q);
                        const RealExpression reset_value = parameters
                                                             ? RealExpression(x - t - p / 256 + 2)
                                                             : RealExpression(x + 2);
                        ContinuousTimeHybridAutomaton system;
                        if (inclusion)
                            system.new_mode(source, OrdinaryDifferentialAlgebraicInclusion(
                                                        {dot(x) = drift + u},
                                                        RealVariablesBox({Real(-0.125_x) <= u <= Real(0.125_x)}),
                                                        physical, t));
                        else
                            system.new_mode(source, OrdinaryDifferentialAlgebraicEquation(
                                                        {dot(x) = drift}, physical, t));
                        system.new_mode(target, OrdinaryDifferentialAlgebraicEquation(
                                                    {dot(x) = 0}, physical, t));
                        system.new_invariant(source, x <= later_boundary, invariant);
                        system.new_transition(source, first, target,
                                              {next(x) = reset_value},
                                              x >= first_boundary, kind);

                        HybridContinuousTimeEvolver<ValidatedTag> evolver(system);
                        TaylorPicardIntegrator base(step_maximum_error = 1e-7);
                        if (boxes)
                            evolver.set_integrator(TaylorMultifunctionIntegrator());
                        else if (inclusion)
                            evolver.set_integrator(base, ConstantApproximation(), ConstantApproximation());
                        else
                            evolver.set_integrator(base);
                        evolver.configuration().set_maximum_step_size(0.03125);
                        evolver.configuration().set_enable_reconditioning(false);
                        if (tree)
                            evolver.set_evolution_backend_factory(TreeHybridEvolutionBackendFactory());

                        const auto initial = evolver.enclosure(HybridExactBox(
                            source, RealSpace({
                                        x
                        }),
                            ExactBoxType({{0, 0}})));
                        const auto orbit = evolver.orbit(initial, HybridTime(0.125_x, 1), Semantics::LOWER);
                        ARIADNE_TESTING_REQUIRE(orbit.final().size() == 1u);
                        const auto& final = orbit.final()[0u];
                        ARIADNE_TESTING_EXPECT_EQUAL(final.location(), target);
                        ARIADNE_TESTING_REQUIRE(final.previous_events().size() == 1u);
                        ARIADNE_TESTING_EXPECT_EQUAL(final.previous_events()[0u], first);
                        const ExactIntervalType expected = parameters
                                                             ? ExactIntervalType(2, 2)
                                                             : ExactIntervalType(2.015625_x, 2.015625_x);
                        ARIADNE_TESTING_PROVE(subset(
                            expected, cast_exact_interval(final.state_bounding_box()[0u])));
                        ARIADNE_TESTING_PROVE(subset(
                            cast_exact_interval(final.time_range()), ExactIntervalType(0, 0.03125_x)));
                        if (parameters) {
                            ARIADNE_TESTING_EXPECT_EQUAL(
                                final.continuous_set().constant_parameter_space(), RealSpace({p}));
                            ARIADNE_TESTING_PROVE(subset(
                                ExactIntervalType(2, 3),
                                cast_exact_interval(final.continuous_set()
                                                        .constant_parameter_function(1u)
                                                        .get(0u)
                                                        .range())));
                        }
                        ARIADNE_TESTING_PROVE(initial.previous_events().empty());
                    }

        // If the original source invariant becomes invalid BEFORE the
        // requested first contact, there is no certified LOWER reset.
        // This negative check uses both the clock and the full physical
        // parameter range; an outer intersection cannot repair it.
        for (Nat form: {0u, 1u, 2u})
            for (bool tree: {false, true}) {
                const bool inclusion = form != 0u;
                const bool boxes = form == 2u;
                const RealVariablesBox physical({2 <= p <= 3});
                ContinuousTimeHybridAutomaton system;
                if (inclusion)
                    system.new_mode(source, OrdinaryDifferentialAlgebraicInclusion(
                                                {dot(x) = p + t + u},
                                                RealVariablesBox({Real(-0.125_x) <= u <= Real(0.125_x)}),
                                                physical, t));
                else
                    system.new_mode(source, OrdinaryDifferentialAlgebraicEquation(
                                                {dot(x) = p + t}, physical, t));
                system.new_mode(target, OrdinaryDifferentialAlgebraicEquation(
                                            {dot(x) = 0}, physical, t));
                system.new_invariant(source, x <= t + p / 512, invariant);
                system.new_transition(source, first, target,
                                      {next(x) = x - t - p / 256 + 2},
                                      x >= t + p / 256, EventKind::URGENT);
                HybridContinuousTimeEvolver<ValidatedTag> evolver(system);
                TaylorPicardIntegrator base(step_maximum_error = 1e-7);
                if (boxes)
                    evolver.set_integrator(TaylorMultifunctionIntegrator());
                else if (inclusion)
                    evolver.set_integrator(base, ConstantApproximation(), ConstantApproximation());
                else
                    evolver.set_integrator(base);
                evolver.configuration().set_maximum_step_size(0.03125);
                if (tree)
                    evolver.set_evolution_backend_factory(TreeHybridEvolutionBackendFactory());
                const auto initial = HybridExactBox(source, RealSpace({
                                                                x
                }),
                                                    ExactBoxType({{0, 0}}));
                if (inclusion)
                    ARIADNE_TESTING_EXPECT_EQUAL((evolver.orbit(initial, HybridTime(0.125_x, 1), Semantics::LOWER)).final().size(), 0u);
                else {
                    const auto orbit = evolver.orbit(initial, HybridTime(0.125_x, 1), Semantics::LOWER);
                    ARIADNE_TESTING_EXPECT_EQUAL(orbit.final().size(), 0u);
                }
            }
    }

    Void test_lower_inclusion_crossing_requires_universal_certificates() {
        const DiscreteLocation source(1), target(2), alternate(3);
        const RealVariable x("x"), u("u");
        const DiscreteEvent jump("crossing"), other("other");
        for (bool tree: {false, true}) {
            for (EventKind competitor: {EventKind::URGENT, EventKind::PROGRESS,
                                        EventKind::INVARIANT, EventKind::IMPACT}) {
                ContinuousTimeHybridAutomaton system;
                system.new_mode(source, OrdinaryDifferentialAlgebraicInclusion(
                                            {dot(x) = 1 + u}, RealVariablesBox({Real(-0.125_x) <= u <= Real(0.125_x)})));
                system.new_mode(target, OrdinaryDifferentialAlgebraicEquation({dot(x) = 0}));
                system.new_mode(alternate, OrdinaryDifferentialAlgebraicEquation({dot(x) = 0}));
                system.new_transition(source, jump, target, {next(x) = x + 1},
                                      x >= Real(0.015625_x), EventKind::URGENT);
                if (competitor == EventKind::INVARIANT)
                    system.new_invariant(source, x <= Real(0.0078125_x), other);
                else if (competitor == EventKind::PROGRESS)
                    system.new_guard(source, other, x >= Real(0.0078125_x), competitor);
                else
                    system.new_transition(source, other, alternate, {next(x) = x + 2},
                                          x >= Real(0.0078125_x), competitor);
                HybridContinuousTimeEvolver<ValidatedTag> evolver(system);
                evolver.set_integrator(TaylorPicardIntegrator(step_maximum_error = 1e-7),
                                       ConstantApproximation(), ConstantApproximation());
                evolver.configuration().set_maximum_step_size(0.03125);
                if (tree)
                    evolver.set_evolution_backend_factory(TreeHybridEvolutionBackendFactory());
                const auto initial = HybridExactBox(source, RealSpace({
                                                                x
                }),
                                                    ExactBoxType({{0, 0}}));
                if (competitor == EventKind::URGENT || competitor == EventKind::IMPACT) {
                    // The competing crossing x=1/128 is provably earlier
                    // than the original x=1/64. It is the only published
                    // LOWER branch; no event priority is assumed.
                    const auto orbit = evolver.orbit(initial, HybridTime(0.125_x, 1), Semantics::LOWER);
                    ARIADNE_TESTING_REQUIRE(orbit.final().size() == 1u);
                    const auto& final = orbit.final()[0u];
                    ARIADNE_TESTING_EXPECT_EQUAL(final.location(), alternate);
                    ARIADNE_TESTING_REQUIRE(final.previous_events().size() == 1u);
                    ARIADNE_TESTING_EXPECT_EQUAL(final.previous_events()[0u], other);
                    ARIADNE_TESTING_PROVE(subset(
                        ExactIntervalType(2.0078125_x, 2.0078125_x),
                        cast_exact_interval(final.state_bounding_box()[0u])));
                } else {
                    // An earlier PROGRESS blocker or violated invariant
                    // makes the original crossing uncertifiable.
                    ARIADNE_TESTING_EXPECT_EQUAL((evolver.orbit(initial, HybridTime(0.125_x, 1), Semantics::LOWER)).final().size(), 0u);
                }
            }
            // Some inputs cross while others remain negative: an outer
            // candidate cannot establish a whole-source/input certificate.
            ContinuousTimeHybridAutomaton uncertain;
            uncertain.new_mode(source, OrdinaryDifferentialAlgebraicInclusion(
                                           {dot(x) = u}, RealVariablesBox({-1 <= u <= 1})));
            uncertain.new_mode(target, OrdinaryDifferentialAlgebraicEquation({dot(x) = 0}));
            uncertain.new_transition(source, jump, target, {next(x) = x + 1},
                                     x >= Real(0.015625_x), EventKind::URGENT);
            HybridContinuousTimeEvolver<ValidatedTag> evolver(uncertain);
            evolver.set_integrator(TaylorPicardIntegrator(step_maximum_error = 1e-7),
                                   ConstantApproximation(), ConstantApproximation());
            evolver.configuration().set_maximum_step_size(0.03125);
            if (tree)
                evolver.set_evolution_backend_factory(TreeHybridEvolutionBackendFactory());
            ARIADNE_TESTING_EXPECT_EQUAL((evolver.orbit(HybridExactBox(source, RealSpace({
                                                                                   x
            }),
                                                                       ExactBoxType({{0, 0}})),
                                                        HybridTime(0.125_x, 1), Semantics::LOWER))
                                             .final()
                                             .size(),
                                         0u);
        }
    }

    Void test_lower_urgent_crossing_respects_uncertain_arrival_horizon() {
        const DiscreteLocation source(1), target(2);
        const RealVariable x("x"), u("u");
        const TimeVariable t;
        const DiscreteEvent jump("crossing");
        // Include the autonomous equation as a reference: horizon admission
        // must not depend on the clock argument layout.
        for (Nat form: {0u, 1u, 2u})
            for (bool tree: {false, true}) {
                const bool inclusion = form == 2u;
                const bool timed = form != 0u;
                ContinuousTimeHybridAutomaton system;
                if (inclusion)
                    system.new_mode(source, OrdinaryDifferentialAlgebraicInclusion(
                                                {dot(x) = 1 + u}, RealVariablesBox({Real(-0.125_x) <= u <= Real(0.125_x)}),
                                                RealVariablesBox(), t));
                else if (timed)
                    system.new_mode(source, OrdinaryDifferentialAlgebraicEquation(
                                                {dot(x) = 1}, RealVariablesBox(), t));
                else
                    system.new_mode(source, OrdinaryDifferentialAlgebraicEquation({dot(x) = 1}));
                if (timed)
                    system.new_mode(target, OrdinaryDifferentialAlgebraicEquation(
                                                {dot(x) = 0}, RealVariablesBox(), t));
                else
                    system.new_mode(target, OrdinaryDifferentialAlgebraicEquation({dot(x) = 0}));
                system.new_transition(source, jump, target, {next(x) = x + 1},
                                      x >= Real(0.03125_x), EventKind::URGENT);
                HybridContinuousTimeEvolver<ValidatedTag> evolver(system);
                TaylorPicardIntegrator base(step_maximum_error = 1e-7);
                if (inclusion)
                    evolver.set_integrator(base, ConstantApproximation(), ConstantApproximation());
                else
                    evolver.set_integrator(base);
                evolver.configuration().set_maximum_step_size(0.0625);
                if (tree)
                    evolver.set_evolution_backend_factory(TreeHybridEvolutionBackendFactory());
                auto initial = evolver.enclosure(HybridExactBox(source, RealSpace({
                                                                            x
                }),
                                                                ExactBoxType({{0, 0}})));
                if (!inclusion) {
                    // The same horizon ambiguity arises from uncertainty
                    // in the source STATE at a fixed exact initial time.
                    // x'=1, g=x-1/32, T=1/32:
                    // x0=+1/64 jumps at 1/64; x0=-1/64 does not
                    // jump before T. The outer source may represent
                    // either actual incoming witness, not necessarily both.
                    const auto state_seed = [&](ExactIntervalType interval) {
                        return evolver.enclosure(HybridExactBox(source, RealSpace({x}),
                                                                ExactBoxType({interval})));
                    };
                    const auto early_state = evolver.orbit(
                        state_seed(ExactIntervalType(0.015625_x, 0.015625_x)),
                        HybridTime(0.03125_x, 1), Semantics::LOWER);
                    ARIADNE_TESTING_REQUIRE(early_state.final().size() > 0u);
                    for (const auto& final: early_state.final()) {
                        ARIADNE_TESTING_EXPECT_EQUAL(final.location(), target);
                        ARIADNE_TESTING_REQUIRE(final.previous_events().size() == 1u);
                        ARIADNE_TESTING_EXPECT_EQUAL(final.previous_events()[0u], jump);
                    }
                    const auto late_state = evolver.orbit(
                        state_seed(ExactIntervalType(-0.015625_x, -0.015625_x)),
                        HybridTime(0.03125_x, 1), Semantics::LOWER);
                    ARIADNE_TESTING_REQUIRE(late_state.final().size() == 1u);
                    ARIADNE_TESTING_EXPECT_EQUAL(late_state.final()[0u].location(), source);
                    ARIADNE_TESTING_PROVE(late_state.final()[0u].previous_events().empty());
                    const auto mixed_state = state_seed(ExactIntervalType(-0.015625_x, 0.015625_x));
                    const auto ambiguous_lower = evolver.orbit(
                        mixed_state, HybridTime(0.03125_x, 1), Semantics::LOWER);
                    ARIADNE_TESTING_EXPECT_EQUAL(ambiguous_lower.final().size(), 0u);
                    const auto ambiguous_upper = evolver.orbit(
                        mixed_state, HybridTime(0.03125_x, 1), Semantics::UPPER);
                    bool found_flow = false, found_jump = false;
                    for (const auto& final: ambiguous_upper.final()) {
                        if (final.location() == source)
                            found_flow = true;
                        else if (final.location() == target && final.previous_events().size() == 1u &&
                                 final.previous_events()[0u] == jump)
                            found_jump = true;
                    }
                    ARIADNE_TESTING_PROVE(found_flow && found_jump);

                    // Either of these exact arrivals may be the only actual
                    // witness represented by the subsequent outer clock.
                    const auto early = evolver.orbit(initial, HybridTime(0.046875_x, 1), Semantics::LOWER);
                    ARIADNE_TESTING_REQUIRE(early.final().size() > 0u);
                    for (const auto& final: early.final()) {
                        ARIADNE_TESTING_EXPECT_EQUAL(final.location(), target);
                        ARIADNE_TESTING_REQUIRE(final.previous_events().size() == 1u);
                        ARIADNE_TESTING_EXPECT_EQUAL(final.previous_events()[0u], jump);
                    }
                    auto late_initial = initial;
                    late_initial.set_time_function(evolver.function_factory().create_constant(
                        late_initial.parameter_domain(), Real(0.03125_x)));
                    const auto late = evolver.orbit(late_initial, HybridTime(0.046875_x, 1), Semantics::LOWER);
                    ARIADNE_TESTING_REQUIRE(late.final().size() == 1u);
                    ARIADNE_TESTING_EXPECT_EQUAL(late.final()[0u].location(), source);
                    ARIADNE_TESTING_PROVE(late.final()[0u].previous_events().empty());
                }
                // Neither terminal branch alone is proved for the outer
                // arrival interval: selecting a time slice is not evidence.
                initial.set_time_function(evolver.function_factory().create_constant(
                                              initial.parameter_domain(), Real(0.03125_x)) +
                                          FloatDPBounds(-0.03125_x, 0.0_x, dp));
                if (inclusion) {
                    ARIADNE_TESTING_EXPECT_EQUAL((evolver.orbit(initial, HybridTime(0.046875_x, 1), Semantics::LOWER)).final().size(), 0u);
                } else {
                    const auto uncertified = evolver.orbit(initial, HybridTime(0.046875_x, 1), Semantics::LOWER);
                    ARIADNE_TESTING_EXPECT_EQUAL(uncertified.final().size(), 0u);
                }
                // Uncertain arrival is supported when the complete step
                // endpoint, hence every first contact, is within the horizon.
                const auto certified = evolver.orbit(initial, HybridTime(0.125_x, 1), Semantics::LOWER);
                ARIADNE_TESTING_REQUIRE(certified.final().size() == 1u);
                ARIADNE_TESTING_EXPECT_EQUAL(certified.final()[0u].location(), target);
                ARIADNE_TESTING_REQUIRE(certified.final()[0u].previous_events().size() == 1u);
                ARIADNE_TESTING_EXPECT_EQUAL(certified.final()[0u].previous_events()[0u], jump);
                ARIADNE_TESTING_PROVE(subset(cast_exact_interval(certified.final()[0u].time_range()),
                                             ExactIntervalType(0, 0.125_x)));
            }
    }

    Void test_native_and_clocked_first_contact_prefix_parity() {
        const DiscreteLocation source(1), target(2);
        const RealVariable x("x"), u("u");
        const TimeVariable t;
        const DiscreteEvent event("event");

        // R01/R02: all four producers describe exactly x'=1.
        // Native ODAE uses geometric crossing evidence; a singleton input
        // u in [0,0] does not introduce any additional physical trajectory.
        for (bool crossing: {false, true})
            for (Nat producer: {0u, 1u, 2u, 3u})
                for (bool tree: {false, true})
                    for (auto semantics: {Semantics::UPPER, Semantics::LOWER}) {
                        const bool clocked = producer == 1u || producer == 3u;
                        const bool inclusion = producer >= 2u;
                        ContinuousTimeHybridAutomaton system;
                        if (inclusion) {
                            const RealVariablesBox singleton({0 <= u <= 0});
                            if (clocked)
                                system.new_mode(source, OrdinaryDifferentialAlgebraicInclusion(
                                                            {dot(x) = 1 + u}, singleton, RealVariablesBox(), t));
                            else
                                system.new_mode(source, OrdinaryDifferentialAlgebraicInclusion(
                                                            {dot(x) = 1 + u}, singleton));
                        } else if (clocked) {
                            system.new_mode(source, OrdinaryDifferentialAlgebraicEquation(
                                                        {dot(x) = 1}, RealVariablesBox(), t));
                        } else {
                            system.new_mode(source, OrdinaryDifferentialAlgebraicEquation(
                                                        {dot(x) = 1}));
                        }
                        if (crossing) {
                            if (clocked)
                                system.new_mode(target, OrdinaryDifferentialAlgebraicEquation(
                                                            {dot(x) = 0}, RealVariablesBox(), t));
                            else
                                system.new_mode(target, OrdinaryDifferentialAlgebraicEquation(
                                                            {dot(x) = 0}));
                            system.new_transition(source, event, target, {next(x) = x + 2},
                                                  x >= Real(0.015625_x), EventKind::URGENT);
                        } else {
                            system.new_invariant(source, x <= Real(0.125_x), event);
                        }

                        HybridContinuousTimeEvolver<ValidatedTag> evolver(system);
                        TaylorPicardIntegrator base(step_maximum_error = 1e-7);
                        if (inclusion)
                            evolver.set_integrator(base, ConstantApproximation(), ConstantApproximation());
                        else
                            evolver.set_integrator(base);
                        evolver.configuration().set_maximum_step_size(0.03125);
                        evolver.configuration().set_enable_reconditioning(false);
                        if (tree)
                            evolver.set_evolution_backend_factory(TreeHybridEvolutionBackendFactory());
                        const auto initial = evolver.enclosure(HybridExactBox(
                            source, RealSpace({
                                        x
                        }),
                            ExactBoxType({{0, 0}})));
                        const auto orbit = evolver.orbit(initial,
                                                         HybridTime(crossing ? Real(0.125_x) : Real(0.03125_x), 1),
                                                         semantics);

                        // Strong positive witnessed result on both algorithms:
                        // a failed certificate is not silently hidden by
                        // asserting mere absence of an invalid transition.
                        ARIADNE_TESTING_REQUIRE(orbit.final().size() >= 1u);
                        bool witnessed = false;
                        for (const auto& final: orbit.final()) {
                            if (final.location() != (crossing ? target : source))
                                continue;
                            if (final.previous_events().size() != (crossing ? 1u : 0u))
                                continue;
                            if (crossing) {
                                ARIADNE_TESTING_EXPECT_EQUAL(final.previous_events()[0u], event);
                                ARIADNE_TESTING_PROVE(subset(
                                    ExactIntervalType(2.015625_x, 2.015625_x),
                                    cast_exact_interval(final.state_bounding_box()[0u])));
                                ARIADNE_TESTING_PROVE(subset(
                                    ExactIntervalType(0.015625_x, 0.015625_x),
                                    cast_exact_interval(final.time_range())));
                                ARIADNE_TESTING_PROVE(subset(
                                    cast_exact_interval(final.time_range()),
                                    ExactIntervalType(0, 0.03125_x)));
                            } else {
                                ARIADNE_TESTING_PROVE(subset(
                                    ExactIntervalType(0.03125_x, 0.03125_x),
                                    cast_exact_interval(final.state_bounding_box()[0u])));
                                ARIADNE_TESTING_PROVE(subset(
                                    cast_exact_interval(final.time_range()),
                                    ExactIntervalType(0.03125_x, 0.03125_x)));
                            }
                            witnessed = true;
                        }
                        ARIADNE_TESTING_PROVE(witnessed);
                        if (crossing) {
                            // The legal analytic prefix x(t)=t contains
                            // (t,x)=(1/128,1/128), strictly before the
                            // certified first contact at 1/64. A boundary
                            // section alone cannot represent this prefix.
                            const ExactIntervalType early(0.0078125_x, 0.0078125_x);
                            bool prefix_observed = false;
                            for (const auto& reach: orbit.reach()) {
                                if (reach.location() != source)
                                    continue;
                                if (definitely(subset(early, cast_exact_interval(reach.time_range()))) &&
                                    definitely(subset(early, cast_exact_interval(reach.range_of(RealExpression(x)))))) {
                                    prefix_observed = true;
                                    break;
                                }
                            }
                            ARIADNE_TESTING_PROVE(prefix_observed);
                        }
                        // No fabricated LOWER alternatives after the forced
                        // guard. UPPER may retain additional outer candidates.
                        if (crossing && semantics == Semantics::LOWER)
                            ARIADNE_TESTING_EXPECT_EQUAL(orbit.final().size(), 1u);
                        ARIADNE_TESTING_PROVE(initial.previous_events().empty());
                    }
    }

    Void test_clocked_equation_uses_original_first_entry_time() {
        const DiscreteLocation source(1), target(2);
        const RealVariable x("x"), p("p");
        const TimeVariable t;
        const DiscreteEvent event("first_entry");
        const RealVariablesBox physical({Real(0.015625_x) <= p <= Real(0.0234375_x)});
        for (bool timed: {false, true})
            for (bool tree: {false, true}) {
                ContinuousTimeHybridAutomaton system;
                if (timed) {
                    system.new_mode(source, OrdinaryDifferentialAlgebraicEquation({dot(x) = 1}, physical, t));
                    system.new_mode(target, OrdinaryDifferentialAlgebraicEquation({dot(x) = 0}, physical, t));
                    system.new_transition(source, event, target, {next(x) = x + 2}, t >= p, EventKind::URGENT);
                } else {
                    system.new_mode(source, OrdinaryDifferentialAlgebraicEquation({dot(x) = 1}, physical));
                    system.new_mode(target, OrdinaryDifferentialAlgebraicEquation({dot(x) = 0}, physical));
                    system.new_transition(source, event, target, {next(x) = x + 2}, x >= p, EventKind::URGENT);
                }
                HybridContinuousTimeEvolver<ValidatedTag> evolver(system);
                evolver.set_integrator(TaylorPicardIntegrator(step_maximum_error = 1e-7));
                evolver.configuration().set_maximum_step_size(0.03125);
                evolver.configuration().set_enable_reconditioning(false);
                if (tree)
                    evolver.set_evolution_backend_factory(TreeHybridEvolutionBackendFactory());
                const auto initial = evolver.enclosure(HybridExactBox(
                    source, RealSpace({
                                x
                }),
                    ExactBoxType({{0, 0}})));
                for (auto semantics: {Semantics::UPPER, Semantics::LOWER}) {
                    const auto orbit = evolver.orbit(initial, HybridTime(0.125_x, 1), semantics);
                    bool has_first_entry = false;
                    for (const auto& final: orbit.final()) {
                        if (final.location() != target || final.previous_events().size() != 1u ||
                            final.previous_events()[0u] != event ||
                            final.parameter_domain() != initial.parameter_domain())
                            continue;
                        // The original implicit crossing solver eliminates
                        // local duration. An outer guard intersection would
                        // leave a new independent temporal parameter.
                        const auto& continuous = final.continuous_set();
                        ARIADNE_TESTING_EXPECT_EQUAL(final.state_dimension(), 1u);
                        ARIADNE_TESTING_EXPECT_EQUAL(continuous.constant_parameter_space(), RealSpace({p}));
                        const auto parameter = continuous.constant_parameter_function(1u).get(0u);
                        const auto time_error = final.time_function() - parameter;
                        const auto state_error = final.state_function()[0u] - parameter - 2;
                        ARIADNE_TESTING_PROVE(subset(cast_exact_interval(time_error.range()),
                                                     ExactIntervalType(-0x1p-20_x, 0x1p-20_x)));
                        ARIADNE_TESTING_PROVE(subset(cast_exact_interval(state_error.range()),
                                                     ExactIntervalType(-0x1p-20_x, 0x1p-20_x)));
                        has_first_entry = true;
                    }
                    ARIADNE_TESTING_PROVE(has_first_entry);
                }
            }
    }

    Void test_upper_clocked_guard_ignores_carried_but_unused_parameters() {
        const DiscreteLocation source(1), middle(2), target(3);
        const RealVariable x("x"), p("p");
        const TimeVariable t;
        const DiscreteEvent enter("enter"), leave("leave");
        const RealVariablesBox physical({Real(0.015625_x) <= p <= Real(0.0234375_x)});
        ContinuousTimeHybridAutomaton system;
        system.new_mode(source, OrdinaryDifferentialAlgebraicEquation({dot(x) = 1}, physical, t));
        system.new_mode(middle, OrdinaryDifferentialAlgebraicEquation({dot(x) = 0}, RealVariablesBox(), t));
        system.new_mode(target, OrdinaryDifferentialAlgebraicEquation({dot(x) = 0}, physical, t));
        system.new_transition(source, enter, middle, {next(x) = x + 2}, t >= p, EventKind::URGENT);
        system.new_transition(middle, leave, target, {next(x) = x + 4}, t >= Real(0.0625_x), EventKind::URGENT);
        for (bool tree: {false, true}) {
            HybridContinuousTimeEvolver<ValidatedTag> evolver(system);
            evolver.set_integrator(TaylorPicardIntegrator(step_maximum_error = 1e-7));
            evolver.configuration().set_maximum_step_size(0.03125);
            evolver.configuration().set_enable_reconditioning(false);
            if (tree)
                evolver.set_evolution_backend_factory(TreeHybridEvolutionBackendFactory());
            const auto initial = evolver.enclosure(HybridExactBox(
                source, RealSpace({
                            x
            }),
                ExactBoxType({{0, 0}})));
            const auto orbit = evolver.orbit(initial, HybridTime(0.125_x, 2), Semantics::UPPER);
            bool reached = false;
            for (const auto& final: orbit.final()) {
                if (final.location() != target || final.previous_events().size() != 2u ||
                    final.previous_events()[0u] != enter || final.previous_events()[1u] != leave)
                    continue;
                ARIADNE_TESTING_EXPECT_EQUAL(final.state_dimension(), 1u);
                ARIADNE_TESTING_EXPECT_EQUAL(final.continuous_set().constant_parameter_space(), RealSpace({p}));
                const auto parameter = final.continuous_set().constant_parameter_function(1u).get(0u);
                const auto residual = final.state_function()[0u] - parameter - 6;
                ARIADNE_TESTING_PROVE(subset(cast_exact_interval(residual.range()),
                                             ExactIntervalType(-0x1p-20_x, 0x1p-20_x)));
                ARIADNE_TESTING_PROVE(subset(cast_exact_interval(final.time_range()),
                                             ExactIntervalType(0x1.fffep-5_x, 0x1.0001p-4_x)));
                reached = true;
            }
            ARIADNE_TESTING_PROVE(reached);
        }
    }

    Void test_explicit_time_dynamics_against_autonomous_clock_state() {
        const DiscreteLocation source(1), target(2);
        const RealVariable x("x"), z("z"), u("u");
        const TimeVariable t;
        const DiscreteEvent event("first_contact");
        // True nonautonomous dynamics x'=1+t, x(0)=0:
        // x(T)=T+T^2/2. The autonomous realization uses z'=1, x'=1+z.
        // Singleton u=0 makes the ODAI variants physically identical.
        // The real first crossing at T=1/64 occurs at x=129/8192.
        const ExactIntervalType prefix_x(0.03173828125_x, 0.03173828125_x);
        const ExactIntervalType contact_x(2.0157470703125_x, 2.0157470703125_x);
        const ExactIntervalType contact_time(0.015625_x, 0.015625_x);
        for (bool crossing: {false, true})
            for (Nat producer: {0u, 1u, 2u, 3u})
                for (bool tree: {false, true})
                    for (auto semantics: {Semantics::UPPER, Semantics::LOWER}) {
                        const bool autonomous = producer == 0u || producer == 2u;
                        const bool inclusion = producer >= 2u;
                        ContinuousTimeHybridAutomaton system;
                        if (autonomous) {
                            if (inclusion)
                                system.new_mode(source, OrdinaryDifferentialAlgebraicInclusion(
                                                            {dot(x) = 1 + z + u, dot(z) = 1},
                                                            RealVariablesBox({0 <= u <= 0})));
                            else
                                system.new_mode(source, OrdinaryDifferentialAlgebraicEquation(
                                                            {dot(x) = 1 + z, dot(z) = 1}));
                        } else {
                            if (inclusion)
                                system.new_mode(source, OrdinaryDifferentialAlgebraicInclusion(
                                                            {dot(x) = 1 + t + u}, RealVariablesBox({0 <= u <= 0}),
                                                            RealVariablesBox(), t));
                            else
                                system.new_mode(source, OrdinaryDifferentialAlgebraicEquation(
                                                            {dot(x) = 1 + t}, RealVariablesBox(), t));
                        }
                        if (crossing) {
                            if (autonomous) {
                                system.new_mode(target, OrdinaryDifferentialAlgebraicEquation(
                                                            {dot(x) = 0, dot(z) = 1}));
                                system.new_transition(source, event, target,
                                                      {next(x) = x + 2, next(z) = z},
                                                      z >= Real(0.015625_x), EventKind::URGENT);
                            } else {
                                system.new_mode(target, OrdinaryDifferentialAlgebraicEquation(
                                                            {dot(x) = 0}, RealVariablesBox(), t));
                                system.new_transition(source, event, target,
                                                      {next(x) = x + 2},
                                                      t >= Real(0.015625_x), EventKind::URGENT);
                            }
                        } else {
                            system.new_invariant(source, x <= Real(0.125_x), event);
                        }
                        HybridContinuousTimeEvolver<ValidatedTag> evolver(system);
                        TaylorPicardIntegrator base(step_maximum_error = 1e-7);
                        if (inclusion)
                            evolver.set_integrator(
                                base, ConstantApproximation(), ConstantApproximation());
                        else
                            evolver.set_integrator(base);
                        evolver.configuration().set_maximum_step_size(0.03125);
                        evolver.configuration().set_enable_reconditioning(false);
                        if (tree)
                            evolver.set_evolution_backend_factory(
                                TreeHybridEvolutionBackendFactory());
                        const auto initial = autonomous
                                               ? evolver.enclosure(HybridExactBox(
                                                     source, RealSpace({
                                                                 x, z
                        }),
                                                     ExactBoxType({{0, 0}, {0, 0}})))
                                               : evolver.enclosure(HybridExactBox(
                                                     source, RealSpace({x}), ExactBoxType({{0, 0}})));
                        const auto orbit = evolver.orbit(initial,
                                                         HybridTime(crossing ? Real(0.125_x) : Real(0.03125_x), 1),
                                                         semantics);
                        ARIADNE_TESTING_REQUIRE(orbit.final().size() >= 1u);
                        bool witnessed = false;
                        for (const auto& final: orbit.final()) {
                            if (final.location() != (crossing ? target : source))
                                continue;
                            if (final.previous_events().size() != (crossing ? 1u : 0u))
                                continue;
                            if (crossing) {
                                ARIADNE_TESTING_EXPECT_EQUAL(
                                    final.previous_events()[0u], event);
                                ARIADNE_TESTING_PROVE(subset(
                                    contact_x, cast_exact_interval(final.state_bounding_box()[0u])));
                                ARIADNE_TESTING_PROVE(subset(
                                    contact_time, cast_exact_interval(final.time_range())));
                                ARIADNE_TESTING_PROVE(subset(
                                    cast_exact_interval(final.time_range()),
                                    ExactIntervalType(0, 0.03125_x)));
                            } else {
                                ARIADNE_TESTING_PROVE(subset(
                                    prefix_x, cast_exact_interval(final.state_bounding_box()[0u])));
                                ARIADNE_TESTING_PROVE(subset(
                                    cast_exact_interval(final.time_range()),
                                    ExactIntervalType(0.03125_x, 0.03125_x)));
                            }
                            witnessed = true;
                        }
                        ARIADNE_TESTING_PROVE(witnessed);
                        if (crossing && semantics == Semantics::LOWER)
                            ARIADNE_TESTING_EXPECT_EQUAL(orbit.final().size(), 1u);
                        ARIADNE_TESTING_PROVE(initial.previous_events().empty());
                    }
    }

    Void test_clocked_odae_odai_certified_event_policy_parity() {
        const DiscreteLocation source(1), target(2);
        const RealVariable x("x"), u("u");
        const TimeVariable t;
        const DiscreteEvent event("event");

        // For each complete input history, dx/dt >= 7/8 and x(0)=0.
        // Over [0,1/32], x=1/64 is a certified first contact; x<1/8
        // is uniformly invariant-valid and keeps PROGRESS inactive.
        for (auto kind: {EventKind::URGENT, EventKind::IMPACT,
                         EventKind::INVARIANT, EventKind::PROGRESS})
            for (Nat form: {0u, 1u, 2u})
                for (bool tree: {false, true})
                    for (auto semantics: {Semantics::UPPER, Semantics::LOWER}) {
                        const bool crossing = kind == EventKind::URGENT || kind == EventKind::IMPACT;
                        // UPPER first-contact coverage is already tested by
                        // the conservative multiple-event candidate tests.
                        if (crossing && semantics == Semantics::UPPER)
                            continue;
                        const bool inclusion = form != 0u;
                        const bool boxes = form == 2u;
                        ContinuousTimeHybridAutomaton system;
                        if (inclusion)
                            system.new_mode(source, OrdinaryDifferentialAlgebraicInclusion(
                                                        {dot(x) = 1 + u},
                                                        RealVariablesBox({Real(-0.125_x) <= u <= Real(0.125_x)}),
                                                        RealVariablesBox(), t));
                        else
                            system.new_mode(source, OrdinaryDifferentialAlgebraicEquation(
                                                        {dot(x) = 1}, RealVariablesBox(), t));
                        if (crossing) {
                            system.new_mode(target, OrdinaryDifferentialAlgebraicEquation(
                                                        {dot(x) = 0}, RealVariablesBox(), t));
                            system.new_transition(source, event, target, {next(x) = x + 2},
                                                  x >= Real(0.015625_x), kind);
                        } else if (kind == EventKind::INVARIANT) {
                            system.new_invariant(source, x <= Real(0.125_x), event);
                        } else {
                            system.new_guard(source, event, x >= Real(0.125_x), EventKind::PROGRESS);
                        }

                        HybridContinuousTimeEvolver<ValidatedTag> evolver(system);
                        TaylorPicardIntegrator base(step_maximum_error = 1e-7);
                        if (boxes)
                            evolver.set_integrator(TaylorMultifunctionIntegrator());
                        else if (inclusion)
                            evolver.set_integrator(base, ConstantApproximation(), ConstantApproximation());
                        else
                            evolver.set_integrator(base);
                        evolver.configuration().set_maximum_step_size(0.03125);
                        evolver.configuration().set_enable_reconditioning(false);
                        if (tree)
                            evolver.set_evolution_backend_factory(TreeHybridEvolutionBackendFactory());

                        const auto initial = evolver.enclosure(HybridExactBox(
                            source, RealSpace({
                                        x
                        }),
                            ExactBoxType({{0, 0}})));
                        const auto orbit = evolver.orbit(initial,
                                                         HybridTime(crossing ? Real(0.125_x) : Real(0.03125_x), 1),
                                                         semantics);
                        ARIADNE_TESTING_REQUIRE(orbit.final().size() == 1u);
                        const auto& final = orbit.final()[0u];
                        ARIADNE_TESTING_EXPECT_EQUAL(final.location(), crossing ? target : source);
                        ARIADNE_TESTING_EXPECT_EQUAL(final.previous_events().size(), crossing ? 1u : 0u);
                        if (crossing) {
                            ARIADNE_TESTING_EXPECT_EQUAL(final.previous_events()[0u], event);
                            ARIADNE_TESTING_PROVE(subset(
                                ExactIntervalType(2.015625_x, 2.015625_x),
                                cast_exact_interval(final.state_bounding_box()[0u])));
                            ARIADNE_TESTING_PROVE(final.time_range().lower_bound().raw().get_d() >= 0.0);
                            ARIADNE_TESTING_PROVE(final.time_range().upper_bound().raw().get_d() <= 0.03125);
                        } else {
                            ARIADNE_TESTING_PROVE(subset(
                                ExactIntervalType(0.03125_x, 0.03125_x),
                                cast_exact_interval(final.state_bounding_box()[0u])));
                            ARIADNE_TESTING_PROVE(subset(
                                cast_exact_interval(final.time_range()),
                                ExactIntervalType(0.03125_x, 0.03125_x)));
                        }
                        ARIADNE_TESTING_PROVE(initial.previous_events().empty());
                    }
    }

    Void test_lower_certified_contact_requires_whole_reset_target_invariant() {
        const DiscreteLocation source(1), target(2);
        const RealVariable x("x"), u("u");
        const TimeVariable t;
        const DiscreteEvent event("crossing"), target_bound("target_bound");

        // For each admissible input history the original flow crosses
        // x=1/64, and the original reset reaches x=2+1/64. A target
        // invariant x<=3 holds for the entire reset image; x<=2
        // excludes the actual reset, so LOWER must not publish it.
        for (auto kind: {EventKind::URGENT, EventKind::IMPACT})
            for (Nat form: {0u, 1u, 2u})
                for (bool tree: {false, true})
                    for (bool target_valid: {false, true}) {
                        const bool inclusion = form != 0u;
                        const bool boxes = form == 2u;
                        ContinuousTimeHybridAutomaton system;
                        if (inclusion)
                            system.new_mode(source, OrdinaryDifferentialAlgebraicInclusion(
                                                        {dot(x) = 1 + u},
                                                        RealVariablesBox({Real(-0.125_x) <= u <= Real(0.125_x)}),
                                                        RealVariablesBox(), t));
                        else
                            system.new_mode(source, OrdinaryDifferentialAlgebraicEquation(
                                                        {dot(x) = 1}, RealVariablesBox(), t));
                        system.new_mode(target, OrdinaryDifferentialAlgebraicEquation(
                                                    {dot(x) = 0}, RealVariablesBox(), t));
                        system.new_transition(source, event, target, {next(x) = x + 2},
                                              x >= Real(0.015625_x), kind);
                        system.new_invariant(target, x <= (target_valid ? Real(3) : Real(2)), target_bound);

                        HybridContinuousTimeEvolver<ValidatedTag> evolver(system);
                        TaylorPicardIntegrator base(step_maximum_error = 1e-7);
                        if (boxes)
                            evolver.set_integrator(TaylorMultifunctionIntegrator());
                        else if (inclusion)
                            evolver.set_integrator(base, ConstantApproximation(), ConstantApproximation());
                        else
                            evolver.set_integrator(base);
                        evolver.configuration().set_maximum_step_size(0.03125);
                        evolver.configuration().set_enable_reconditioning(false);
                        if (tree)
                            evolver.set_evolution_backend_factory(TreeHybridEvolutionBackendFactory());

                        const auto initial = evolver.enclosure(HybridExactBox(
                            source, RealSpace({
                                        x
                        }),
                            ExactBoxType({{0, 0}})));
                        if (!target_valid && inclusion) {
                            ARIADNE_TESTING_EXPECT_EQUAL((evolver.orbit(initial, HybridTime(0.125_x, 1), Semantics::LOWER)).final().size(), 0u);
                            continue;
                        }
                        const auto orbit = evolver.orbit(
                            initial, HybridTime(0.125_x, 1), Semantics::LOWER);
                        if (!target_valid) {
                            ARIADNE_TESTING_EXPECT_EQUAL(orbit.final().size(), 0u);
                            continue;
                        }
                        ARIADNE_TESTING_REQUIRE(orbit.final().size() == 1u);
                        const auto& final = orbit.final()[0u];
                        ARIADNE_TESTING_EXPECT_EQUAL(final.location(), target);
                        ARIADNE_TESTING_REQUIRE(final.previous_events().size() == 1u);
                        ARIADNE_TESTING_EXPECT_EQUAL(final.previous_events()[0u], event);
                        ARIADNE_TESTING_PROVE(subset(
                            ExactIntervalType(2.015625_x, 2.015625_x),
                            cast_exact_interval(final.state_bounding_box()[0u])));
                        ARIADNE_TESTING_PROVE(final.time_range().lower_bound().raw().get_d() >= 0.0);
                        ARIADNE_TESTING_PROVE(final.time_range().upper_bound().raw().get_d() <= 0.03125);
                    }
    }

    Void test_lower_initial_invariant_admission_across_producers() {
        const DiscreteLocation source(1), target(2);
        const RealVariable x("x"), z("z"), u("u");
        const TimeVariable t;
        const DiscreteEvent reset("reset"), bound("source_bound");

        // All four declarations represent x'=1+t and z(0)=0 when
        // present. The closed invariant is x<=1+t. At the initial
        // time x=0 is legal and x=2 is certainly illegal.
        for (Nat producer: {0u, 1u, 2u, 3u})
            for (bool tree: {false, true})
                for (bool valid_source: {false, true})
                    for (Nat termination: {0u, 1u, 2u, 3u}) {
                        const bool autonomous = producer == 0u || producer == 2u;
                        const bool inclusion = producer >= 2u;
                        const bool jump = termination != 3u;
                        ContinuousTimeHybridAutomaton system;
                        if (autonomous) {
                            if (inclusion)
                                system.new_mode(source, OrdinaryDifferentialAlgebraicInclusion(
                                                            {dot(x) = 1 + z + u, dot(z) = 1}, RealVariablesBox({0 <= u <= 0})));
                            else
                                system.new_mode(source, OrdinaryDifferentialAlgebraicEquation(
                                                            {dot(x) = 1 + z, dot(z) = 1}));
                            system.new_invariant(source, x <= 1 + z, bound);
                            if (jump) {
                                system.new_mode(target, OrdinaryDifferentialAlgebraicEquation(
                                                            {dot(x) = 0, dot(z) = 1}));
                                system.new_transition(source, reset, target,
                                                      {next(x) = 4, next(z) = z}, z >= -1, EventKind::URGENT);
                            }
                        } else {
                            if (inclusion)
                                system.new_mode(source, OrdinaryDifferentialAlgebraicInclusion(
                                                            {dot(x) = 1 + t + u}, RealVariablesBox({0 <= u <= 0}),
                                                            RealVariablesBox(), t));
                            else
                                system.new_mode(source, OrdinaryDifferentialAlgebraicEquation(
                                                            {dot(x) = 1 + t}, RealVariablesBox(), t));
                            system.new_invariant(source, x <= 1 + t, bound);
                            if (jump) {
                                system.new_mode(target, OrdinaryDifferentialAlgebraicEquation(
                                                            {dot(x) = 0}, RealVariablesBox(), t));
                                system.new_transition(source, reset, target,
                                                      {next(x) = 4}, t >= -1, EventKind::URGENT);
                            }
                        }
                        HybridContinuousTimeEvolver<ValidatedTag> evolver(system);
                        TaylorPicardIntegrator base(step_maximum_error = 1e-7);
                        if (inclusion)
                            evolver.set_integrator(base, ConstantApproximation(), ConstantApproximation());
                        else
                            evolver.set_integrator(base);
                        evolver.configuration().set_maximum_step_size(0.03125);
                        evolver.configuration().set_enable_reconditioning(false);
                        if (tree)
                            evolver.set_evolution_backend_factory(TreeHybridEvolutionBackendFactory());
                        const auto x0 = valid_source ? 0.0_x : 2.0_x;
                        const auto initial = autonomous
                                               ? evolver.enclosure(HybridExactBox(
                                                     source, RealSpace({
                                                                 x, z
                        }),
                                                     ExactBoxType({{x0, x0}, {0, 0}})))
                                               : evolver.enclosure(HybridExactBox(
                                                     source, RealSpace({x}), ExactBoxType({{x0, x0}})));
                        const auto orbit = evolver.orbit(initial,
                                                         HybridTime(termination == 0u ? Real(0) : Real(0.03125_x),
                                                                    termination == 1u ? 0 : 1),
                                                         Semantics::LOWER);
                        if (!valid_source) {
                            // Even a zero jump budget cannot make an
                            // invariant-invalid mode admissible.
                            ARIADNE_TESTING_EXPECT_EQUAL(orbit.final().size(), 0u);
                            ARIADNE_TESTING_EXPECT_EQUAL(orbit.intermediate().size(), 0u);
                            ARIADNE_TESTING_EXPECT_EQUAL(orbit.reach().size(), 0u);
                            continue;
                        }
                        ARIADNE_TESTING_REQUIRE(orbit.final().size() == 1u);
                        const auto& final = orbit.final()[0u];
                        const bool reset_taken = termination == 2u;
                        ARIADNE_TESTING_EXPECT_EQUAL(final.location(), reset_taken ? target : source);
                        ARIADNE_TESTING_EXPECT_EQUAL(final.previous_events().size(), reset_taken ? 1u : 0u);
                        if (reset_taken) {
                            ARIADNE_TESTING_EXPECT_EQUAL(final.previous_events()[0u], reset);
                        }
                        const auto value = reset_taken ? 4.0_x : termination == 3u ? 0.03173828125_x
                                                                                   : 0.0_x;
                        const auto time = termination == 3u ? 0.03125_x : 0.0_x;
                        ARIADNE_TESTING_PROVE(subset(
                            ExactIntervalType(value, value),
                            cast_exact_interval(final.state_bounding_box()[0u])));
                        ARIADNE_TESTING_PROVE(subset(
                            ExactIntervalType(time, time),
                            cast_exact_interval(final.time_range())));
                    }
    }

    Void test_lower_reset_target_invariant_across_producers() {
        const DiscreteLocation source(1), target(2);
        const RealVariable x("x"), z("z"), u("u");
        const TimeVariable t;
        const DiscreteEvent event("reset"), bound("target_bound");

        // x'=1+t is equivalent to x'=1+z,z'=1; singleton u adds
        // no trajectory. Test both initial and continuous URGENT
        // contacts, and an immediate PERMISSIVE alternative.
        for (Nat scenario: {0u, 1u, 2u})
            for (Nat producer: {0u, 1u, 2u, 3u})
                for (bool tree: {false, true})
                    for (bool valid_target: {false, true}) {
                        const bool autonomous = producer == 0u || producer == 2u;
                        const bool inclusion = producer >= 2u;
                        const bool crossing = scenario == 1u;
                        const auto kind = scenario == 2u ? EventKind::PERMISSIVE : EventKind::URGENT;
                        const Real threshold = crossing ? Real(0.015625_x) : Real(-1);
                        const Real limit = valid_target ? Real(3) : Real(1);
                        ContinuousTimeHybridAutomaton system;
                        if (autonomous) {
                            if (inclusion)
                                system.new_mode(source, OrdinaryDifferentialAlgebraicInclusion(
                                                            {dot(x) = 1 + z + u, dot(z) = 1}, RealVariablesBox({0 <= u <= 0})));
                            else
                                system.new_mode(source, OrdinaryDifferentialAlgebraicEquation(
                                                            {dot(x) = 1 + z, dot(z) = 1}));
                            system.new_mode(target, OrdinaryDifferentialAlgebraicEquation(
                                                        {dot(x) = 0, dot(z) = 1}));
                            system.new_transition(source, event, target,
                                                  {next(x) = 2, next(z) = z}, z >= threshold, kind);
                            system.new_invariant(target, x <= limit + z, bound);
                        } else {
                            if (inclusion)
                                system.new_mode(source, OrdinaryDifferentialAlgebraicInclusion(
                                                            {dot(x) = 1 + t + u}, RealVariablesBox({0 <= u <= 0}),
                                                            RealVariablesBox(), t));
                            else
                                system.new_mode(source, OrdinaryDifferentialAlgebraicEquation(
                                                            {dot(x) = 1 + t}, RealVariablesBox(), t));
                            system.new_mode(target, OrdinaryDifferentialAlgebraicEquation(
                                                        {dot(x) = 0}, RealVariablesBox(), t));
                            system.new_transition(source, event, target,
                                                  {next(x) = 2}, t >= threshold, kind);
                            system.new_invariant(target, x <= limit + t, bound);
                        }
                        HybridContinuousTimeEvolver<ValidatedTag> evolver(system);
                        TaylorPicardIntegrator base(step_maximum_error = 1e-7);
                        if (inclusion)
                            evolver.set_integrator(base, ConstantApproximation(), ConstantApproximation());
                        else
                            evolver.set_integrator(base);
                        evolver.configuration().set_maximum_step_size(0.03125);
                        evolver.configuration().set_enable_reconditioning(false);
                        if (tree)
                            evolver.set_evolution_backend_factory(TreeHybridEvolutionBackendFactory());
                        const auto initial = autonomous
                                               ? evolver.enclosure(HybridExactBox(
                                                     source, RealSpace({
                                                                 x, z
                        }),
                                                     ExactBoxType({{0, 0}, {0, 0}})))
                                               : evolver.enclosure(HybridExactBox(
                                                     source, RealSpace({x}), ExactBoxType({{0, 0}})));
                        const auto orbit = evolver.orbit(initial, HybridTime(0.03125_x, 1), Semantics::LOWER);
                        // A reset to x=2 violates x<=1+t throughout this
                        // horizon. No target reach/intermediate/final may
                        // be published, even with an exhausted jump budget.
                        if (!valid_target) {
                            for (const auto& reached: orbit.reach())
                                ARIADNE_TESTING_PROVE(reached.location() != target);
                            for (const auto& reached: orbit.intermediate())
                                ARIADNE_TESTING_PROVE(reached.location() != target);
                            for (const auto& reached: orbit.final())
                                ARIADNE_TESTING_PROVE(reached.location() != target);
                            if (kind == EventKind::URGENT)
                                ARIADNE_TESTING_EXPECT_EQUAL(orbit.final().size(), 0u);
                            continue;
                        }
                        bool witnessed = false;
                        const ExactIntervalType expected_time(
                            crossing ? 0.015625_x : 0.0_x, crossing ? 0.015625_x : 0.0_x);
                        for (const auto& final: orbit.final()) {
                            if (final.location() != target)
                                continue;
                            ARIADNE_TESTING_REQUIRE(final.previous_events().size() == 1u);
                            ARIADNE_TESTING_EXPECT_EQUAL(final.previous_events()[0u], event);
                            ARIADNE_TESTING_PROVE(subset(
                                ExactIntervalType(2, 2), cast_exact_interval(final.state_bounding_box()[0u])));
                            if (subset(expected_time, cast_exact_interval(final.time_range())))
                                witnessed = true;
                        }
                        ARIADNE_TESTING_PROVE(witnessed);
                    }
    }

    Void test_native_odae_and_odai_share_permissive_reach_activation() {
        const DiscreteLocation source(1), target(2);
        const RealVariable x("x"), u("u");
        const TimeVariable t;
        const DiscreteEvent event("reach_optional");
        const ExactIntervalType endpoint_witness(2.03125_x, 2.03125_x);
        const ExactIntervalType intermediate_witness(2.015625_x, 2.015625_x);

        // Exercise both original ODAE paths (autonomous and with global
        // time) and the two ODAI integrators against the SAME optional
        // guard, original reset and hybrid event contract.
        for (Nat form: {0u, 1u, 2u, 3u}) {
            const bool inclusion = form >= 2u;
            const bool clocked = form == 1u || form == 3u;
            const auto time = clocked ? std::optional<RealVariable>(t) : std::nullopt;
            ContinuousTimeHybridAutomaton system;
            if (inclusion)
                system.new_mode(source, OrdinaryDifferentialAlgebraicInclusion(
                                            {dot(x) = 1 + u},
                                            RealVariablesBox({Real(-0.125_x) <= u <= Real(0.125_x)}),
                                            RealVariablesBox(), time));
            else
                system.new_mode(source, OrdinaryDifferentialAlgebraicEquation(
                                            {dot(x) = 1}, RealVariablesBox(), time));
            system.new_mode(target, OrdinaryDifferentialAlgebraicEquation(
                                        {dot(x) = 0}, RealVariablesBox(), time));
            system.new_transition(source, event, target, {next(x) = x + 2},
                                  x >= Real(0.015625_x), EventKind::PERMISSIVE);

            for (bool box: {false, true}) {
                if (box && !inclusion)
                    continue;
                for (bool tree: {false, true})
                    for (Semantics semantics: {Semantics::UPPER, Semantics::LOWER}) {
                        HybridContinuousTimeEvolver<ValidatedTag> evolver(system);
                        if (box)
                            evolver.set_integrator(TaylorMultifunctionIntegrator());
                        else if (inclusion)
                            evolver.set_integrator(
                                TaylorPicardIntegrator(step_maximum_error = 1e-7),
                                ConstantApproximation(), ConstantApproximation());
                        else
                            evolver.set_integrator(
                                TaylorPicardIntegrator(step_maximum_error = 1e-7));
                        evolver.configuration().set_maximum_step_size(0.03125);
                        evolver.configuration().set_enable_reconditioning(false);
                        if (tree)
                            evolver.set_evolution_backend_factory(
                                TreeHybridEvolutionBackendFactory());

                        const auto initial = HybridExactBox(
                            source, RealSpace({
                                        x
                        }),
                            ExactBoxType({{0, 0}}));
                        const auto orbit = evolver.orbit(
                            initial, HybridTime(0.03125_x, 1), semantics);
                        bool saw_no_jump = false, saw_reset = false;
                        for (const auto& final: orbit.final()) {
                            if (final.location() == source) {
                                saw_no_jump = true;
                                ARIADNE_TESTING_PROVE(final.previous_events().empty());
                                continue;
                            }
                            ARIADNE_TESTING_PROVE(final.location() == target);
                            ARIADNE_TESTING_REQUIRE(final.previous_events().size() == 1u);
                            ARIADNE_TESTING_PROVE(final.previous_events()[0u] == event);
                            const auto box_state =
                                cast_exact_interval(final.state_bounding_box()[0u]);
                            ARIADNE_TESTING_PROVE(subset(endpoint_witness, box_state));
                            // Native ODAE UPPER and alternative numerical
                            // UPPER paths both retain an interior optional
                            // reset. LOWER endpoint witnesses need not claim
                            // the same entire guard-active time family.
                            if (semantics == Semantics::UPPER)
                                ARIADNE_TESTING_PROVE(subset(
                                    intermediate_witness, box_state));
                            saw_reset = true;
                        }
                        ARIADNE_TESTING_PROVE(saw_no_jump && saw_reset);
                    }
            }
        }
    }

    Void test_lower_permissive_endpoints_keep_flow_and_all_certain_resets() {
        const DiscreteLocation source(1), first_target(2), second_target(3);
        const RealVariable x("x"), u("u"), p("p"), output("output");
        const TimeVariable t;
        const DiscreteEvent first("first"), second("second");
        const Dyadic duration(0.03125_x);
        for (Nat form: {0u, 1u, 2u, 3u, 4u, 5u, 6u}) {
            const bool inclusion = form < 4u;
            const bool timed = form == 1u || form == 3u || form == 4u || form == 6u;
            const bool parameterized = form == 2u || form == 3u || form >= 5u;
            const RealExpression drift = parameterized ? RealExpression(p) : RealExpression(1);
            const RealExpression clock = timed ? RealExpression(t) : RealExpression(0);
            const RealVariablesBox parameters = parameterized ? RealVariablesBox({1 <= p <= 2}) : RealVariablesBox();
            const auto time = timed ? std::optional<RealVariable>(t) : std::nullopt;
            ContinuousTimeHybridAutomaton system;
            if (inclusion)
                system.new_mode(source, OrdinaryDifferentialAlgebraicInclusion(
                                            {dot(x) = drift + clock + u}, RealVariablesBox({Real(-0.125_x) <= u <= Real(0.125_x)}), parameters, time));
            else
                system.new_mode(source, OrdinaryDifferentialAlgebraicEquation({dot(x) = drift + clock}, parameters, time));
            for (const auto& target: {first_target, second_target}) {
                system.new_mode(target, OrdinaryDifferentialAlgebraicEquation(
                                            {dot(x) = 0}, parameters, time, {let(output) = x + drift + clock}));
                system.new_invariant(target, x <= 10, DiscreteEvent("target_bound"));
            }
            system.new_invariant(source, x <= 1, DiscreteEvent("source_bound"));
            system.new_transition(source, first, first_target, {next(x) = x + 2},
                                  parameterized ? (timed ? x + t >= p / 64 : x >= p / 64) : x >= Real(0.015625_x), EventKind::PERMISSIVE);
            system.new_transition(source, second, second_target, {next(x) = x + 4},
                                  parameterized ? x >= p / 128 : x >= Real(0.0078125_x), EventKind::PERMISSIVE);
            for (bool tree: {false, true}) {
                HybridContinuousTimeEvolver<ValidatedTag> evolver(system);
                TaylorPicardIntegrator base(step_maximum_error = 1e-7);
                if (inclusion)
                    evolver.set_integrator(base, ConstantApproximation(), ConstantApproximation());
                else
                    evolver.set_integrator(base);
                evolver.configuration().set_maximum_step_size(0.03125);
                evolver.configuration().set_enable_reconditioning(false);
                if (tree)
                    evolver.set_evolution_backend_factory(TreeHybridEvolutionBackendFactory());
                const auto initial = evolver.enclosure(HybridExactBox(source, RealSpace({
                                                                                  x
                }),
                                                                      ExactBoxType({{0, 0}})));
                const auto original_domain = initial.continuous_set().parameter_domain();
                const auto orbit = evolver.orbit(initial, HybridTime(0.03125_x, 1), Semantics::LOWER);
                ARIADNE_TESTING_REQUIRE(orbit.final().size() == 3u);
                const HybridEnclosure* flowing = nullptr;
                for (const auto& final: orbit.final())
                    if (final.location() == source)
                        flowing = &final;
                ARIADNE_TESTING_REQUIRE(flowing != nullptr);
                ARIADNE_TESTING_PROVE(flowing->previous_events().empty());
                const Dyadic input_radius(inclusion ? 0.00390625_x : 0.0_x);
                const Dyadic clock_shift(timed ? 0.00048828125_x : 0.0_x);
                ARIADNE_TESTING_PROVE(subset(ExactIntervalType(duration - input_radius + clock_shift,
                                                               (parameterized ? 2 * duration : duration) + input_radius + clock_shift),
                                             cast_exact_interval(flowing->state_bounding_box()[0u])));
                bool found_first = false, found_second = false;
                for (const auto& final: orbit.final()) {
                    if (inclusion || final.location() == source) {
                        ARIADNE_TESTING_PROVE(subset(cast_exact_interval(final.time_range()), ExactIntervalType(duration, duration)));
                        ARIADNE_TESTING_EXPECT_EQUAL(final.continuous_set().parameter_domain(), flowing->continuous_set().parameter_domain());
                        ARIADNE_TESTING_EXPECT_EQUAL(final.continuous_set().variable_kinds(), flowing->continuous_set().variable_kinds());
                    } else {
                        // The native geometric candidate retains activation
                        // times within the step, including the endpoint.
                        ARIADNE_TESTING_PROVE(subset(cast_exact_interval(final.time_range()), ExactIntervalType(Dyadic(0), duration)));
                        ARIADNE_TESTING_PROVE(subset(ExactIntervalType(duration, duration), cast_exact_interval(final.time_range())));
                    }
                    if (parameterized) {
                        ARIADNE_TESTING_EXPECT_EQUAL(final.continuous_set().constant_parameter_space(), RealSpace({p}));
                        ARIADNE_TESTING_PROVE(subset(ExactIntervalType(1, 2),
                                                     cast_exact_interval(final.continuous_set().constant_parameter_function(1u).get(0u).range())));
                    }
                    if (final.location() == source)
                        continue;
                    ARIADNE_TESTING_REQUIRE(final.previous_events().size() == 1u);
                    const bool first_branch = final.location() == first_target;
                    ARIADNE_TESTING_PROVE(first_branch || final.location() == second_target);
                    found_first = found_first || first_branch;
                    found_second = found_second || !first_branch;
                    ARIADNE_TESTING_EXPECT_EQUAL(final.previous_events()[0u], first_branch ? first : second);
                    const auto physical = parameterized
                                            ? final.continuous_set().constant_parameter_function(1u).get(0u)
                                            : evolver.function_factory().create_constant(final.parameter_domain(), Real(1));
                    if (inclusion) {
                        const auto residual = final.state_function()[0u] - flowing->state_function()[0u] - (first_branch ? 2 : 4);
                        ARIADNE_TESTING_PROVE(subset(cast_exact_interval(residual.range()), ExactIntervalType(-0.00390625_x, 0.00390625_x)));
                    } else {
                        // Compare on the reset's own chart, not on the
                        // independent no-jump endpoint parameter domain.
                        const auto elapsed = final.time_function();
                        const auto residual = final.state_function()[0u] - physical * elapsed -
                                              (timed ? elapsed * elapsed / 2 : 0 * elapsed) - (first_branch ? 2 : 4);
                        ARIADNE_TESTING_PROVE(subset(cast_exact_interval(residual.range()), ExactIntervalType(-0.00390625_x, 0.00390625_x)));
                    }
                    const auto auxiliary_residual = final.auxiliary_function()[0u] - final.state_function()[0u] - physical -
                                                    (timed ? final.time_function() : 0 * final.time_function());
                    ARIADNE_TESTING_PROVE(subset(cast_exact_interval(auxiliary_residual.range()), ExactIntervalType(-0.00390625_x, 0.00390625_x)));
                }
                ARIADNE_TESTING_PROVE(found_first && found_second);
                ARIADNE_TESTING_EXPECT_EQUAL(initial.continuous_set().parameter_domain(), original_domain);
                ARIADNE_TESTING_PROVE(initial.previous_events().empty());
            }
        }
    }

    Void test_lower_permissive_endpoint_requires_guard_and_target_certificates() {
        const DiscreteLocation source(1), target(2);
        const RealVariable x("x"), u("u");
        const DiscreteEvent jump("jump");
        for (bool tree: {false, true})
            for (Nat condition: {0u, 1u, 2u}) {
                ContinuousTimeHybridAutomaton system;
                system.new_mode(source, OrdinaryDifferentialAlgebraicInclusion(
                                            {dot(x) = condition == 0u ? RealExpression(u) : 1 + u},
                                            RealVariablesBox({Real(-0.125_x) <= u <= Real(0.125_x)})));
                system.new_mode(target, OrdinaryDifferentialAlgebraicEquation({dot(x) = 0}));
                system.new_transition(source, jump, target, {next(x) = x + 2},
                                      condition == 0u ? x >= 0 : x >= Real(0.015625_x), EventKind::PERMISSIVE);
                if (condition != 0u)
                    system.new_invariant(target, x <= (condition == 1u ? Real(2.03125_x) : Real(1)), DiscreteEvent("bound"));
                HybridContinuousTimeEvolver<ValidatedTag> evolver(system);
                evolver.set_integrator(TaylorPicardIntegrator(step_maximum_error = 1e-7),
                                       ConstantApproximation(), ConstantApproximation());
                evolver.configuration().set_maximum_step_size(0.03125);
                if (tree)
                    evolver.set_evolution_backend_factory(TreeHybridEvolutionBackendFactory());
                const auto orbit = evolver.orbit(HybridExactBox(source, RealSpace({
                                                                            x
                }),
                                                                ExactBoxType({{0, 0}})),
                                                 HybridTime(0.03125_x, 1), Semantics::LOWER);
                ARIADNE_TESTING_REQUIRE(orbit.final().size() == 1u);
                ARIADNE_TESTING_EXPECT_EQUAL(orbit.final()[0u].location(), source);
                ARIADNE_TESTING_PROVE(orbit.final()[0u].previous_events().empty());
            }
    }

    Void test_lower_permissive_endpoint_respects_prefix_and_horizon() {
        const DiscreteLocation source(1), target(2);
        const RealVariable x("x"), u("u");
        const TimeVariable t;
        const DiscreteEvent jump("jump");
        for (bool tree: {false, true}) {
            for (bool inclusion: {false, true}) {
                ContinuousTimeHybridAutomaton system;
                if (inclusion)
                    system.new_mode(source, OrdinaryDifferentialAlgebraicInclusion(
                                                {dot(x) = 1 + u}, RealVariablesBox({Real(-0.125_x) <= u <= Real(0.125_x)}), RealVariablesBox(), t));
                else
                    system.new_mode(source, OrdinaryDifferentialAlgebraicEquation({dot(x) = 1}, RealVariablesBox(), t));
                system.new_mode(target, OrdinaryDifferentialAlgebraicEquation({dot(x) = 0}, RealVariablesBox(), t));
                system.new_transition(source, jump, target, {next(x) = x + 2},
                                      x >= Real(0.015625_x), EventKind::PERMISSIVE);
                HybridContinuousTimeEvolver<ValidatedTag> evolver(system);
                TaylorPicardIntegrator base(step_maximum_error = 1e-7);
                if (inclusion)
                    evolver.set_integrator(base, ConstantApproximation(), ConstantApproximation());
                else
                    evolver.set_integrator(base);
                evolver.configuration().set_maximum_step_size(0.0625);
                if (tree)
                    evolver.set_evolution_backend_factory(TreeHybridEvolutionBackendFactory());
                auto initial = evolver.enclosure(HybridExactBox(source, RealSpace({
                                                                            x
                }),
                                                                ExactBoxType({{0, 0}})));
                initial.set_time_function(evolver.function_factory().create_constant(initial.parameter_domain(), Real(0.03125_x)) +
                                          FloatDPBounds(-0.03125_x, 0.0_x, dp));
                const auto orbit = evolver.orbit(initial, HybridTime(0.046875_x, 1), Semantics::LOWER);
                if (inclusion) {
                    ARIADNE_TESTING_REQUIRE(orbit.final().size() == 1u);
                    ARIADNE_TESTING_EXPECT_EQUAL(orbit.final()[0u].location(), source);
                    ARIADNE_TESTING_PROVE(orbit.final()[0u].previous_events().empty());
                } else {
                    // For every arrival t0 in [0,1/32], the first optional
                    // activation at t0+1/64 is within the closed 3/64 horizon.
                    // Both staying and resetting are legal alternatives.
                    bool found_flow = false, found_jump = false;
                    for (const auto& final: orbit.final()) {
                        if (final.location() == source) {
                            found_flow = true;
                            ARIADNE_TESTING_PROVE(final.previous_events().empty());
                            ARIADNE_TESTING_PROVE(subset(ExactIntervalType(0.046875_x, 0.046875_x),
                                                         cast_exact_interval(final.time_range())));
                        } else {
                            found_jump = true;
                            ARIADNE_TESTING_EXPECT_EQUAL(final.location(), target);
                            ARIADNE_TESTING_REQUIRE(final.previous_events().size() == 1u);
                            ARIADNE_TESTING_EXPECT_EQUAL(final.previous_events()[0u], jump);
                            ARIADNE_TESTING_PROVE(subset(ExactIntervalType(2.015625_x, 2.015625_x),
                                                         cast_exact_interval(final.state_bounding_box()[0u])));
                            ARIADNE_TESTING_PROVE(subset(ExactIntervalType(0.046875_x, 0.046875_x),
                                                         cast_exact_interval(final.time_range())));
                        }
                    }
                    ARIADNE_TESTING_PROVE(found_flow && found_jump);
                }
            }
            // The complete numerical step passes both thresholds.
            // A PERMISSIVE reset before a blocker is legal, but must
            // not be published when an earlier blocker masks it.
            // URGENT also retains its own independent reset if reached.
            const DiscreteLocation mandatory_target(3);
            const DiscreteEvent blocker("blocker");
            for (bool boxes: {false, true})
                for (auto blocker_kind: {EventKind::PROGRESS, EventKind::INVARIANT, EventKind::URGENT})
                    for (bool optional_first: {false, true}) {
                        const Real blocker_threshold = optional_first ? Real(1 / 64_q) : Real(1 / 256_q);
                        ContinuousTimeHybridAutomaton blocked;
                        blocked.new_mode(source, OrdinaryDifferentialAlgebraicInclusion(
                                                     {dot(x) = 1 + u}, RealVariablesBox({Real(-0.125_x) <= u <= Real(0.125_x)})));
                        blocked.new_mode(target, OrdinaryDifferentialAlgebraicEquation({dot(x) = 0}));
                        blocked.new_mode(mandatory_target, OrdinaryDifferentialAlgebraicEquation({dot(x) = 0}));
                        if (blocker_kind == EventKind::PROGRESS)
                            blocked.new_guard(source, blocker, x >= blocker_threshold, blocker_kind);
                        else if (blocker_kind == EventKind::INVARIANT)
                            blocked.new_invariant(source, x <= blocker_threshold, blocker);
                        else
                            blocked.new_transition(source, blocker, mandatory_target,
                                                   {next(x) = x + 4}, x >= blocker_threshold, blocker_kind);
                        blocked.new_transition(source, jump, target, {next(x) = x + 2},
                                               x >= Real(1 / 128_q), EventKind::PERMISSIVE);
                        HybridContinuousTimeEvolver<ValidatedTag> evolver(blocked);
                        if (boxes)
                            evolver.set_integrator(TaylorMultifunctionIntegrator());
                        else
                            evolver.set_integrator(TaylorPicardIntegrator(step_maximum_error = 1e-7),
                                                   ConstantApproximation(), ConstantApproximation());
                        evolver.configuration().set_maximum_step_size(0.03125);
                        evolver.configuration().set_enable_reconditioning(false);
                        if (tree)
                            evolver.set_evolution_backend_factory(TreeHybridEvolutionBackendFactory());
                        const auto orbit = evolver.orbit(HybridExactBox(source, RealSpace({
                                                                                    x
                        }),
                                                                        ExactBoxType({{0, 0}})),
                                                         HybridTime(0.03125_x, 1), Semantics::LOWER);
                        const bool expect_mandatory = blocker_kind == EventKind::URGENT;
                        const SizeType expected_count = (optional_first ? 1u : 0u) + (expect_mandatory ? 1u : 0u);
                        ARIADNE_TESTING_REQUIRE(orbit.final().size() == expected_count);
                        bool found_optional = false, found_mandatory = false;
                        for (const auto& final: orbit.final()) {
                            ARIADNE_TESTING_REQUIRE(final.previous_events().size() == 1u);
                            const bool is_optional = final.location() == target;
                            ARIADNE_TESTING_PROVE(is_optional || final.location() == mandatory_target);
                            ARIADNE_TESTING_EXPECT_EQUAL(final.previous_events()[0u], is_optional ? jump : blocker);
                            found_optional = found_optional || is_optional;
                            found_mandatory = found_mandatory || !is_optional;
                            // u=0 supplies an analytic legal first contact.
                            const ExactIntervalType expected_state = is_optional
                                                                       ? ExactIntervalType(2.0078125_x, 2.0078125_x)
                                                                   : optional_first ? ExactIntervalType(4.015625_x, 4.015625_x)
                                                                                    : ExactIntervalType(4.00390625_x, 4.00390625_x);
                            const ExactIntervalType expected_time = is_optional
                                                                      ? ExactIntervalType(0.0078125_x, 0.0078125_x)
                                                                  : optional_first ? ExactIntervalType(0.015625_x, 0.015625_x)
                                                                                   : ExactIntervalType(0.00390625_x, 0.00390625_x);
                            ARIADNE_TESTING_PROVE(subset(expected_state, cast_exact_interval(final.state_bounding_box()[0u])));
                            ARIADNE_TESTING_PROVE(subset(expected_time, cast_exact_interval(final.time_range())));
                            ARIADNE_TESTING_PROVE(subset(cast_exact_interval(final.time_range()), ExactIntervalType(0, 0.03125_x)));
                        }
                        ARIADNE_TESTING_EXPECT_EQUAL(found_optional, optional_first);
                        ARIADNE_TESTING_EXPECT_EQUAL(found_mandatory, expect_mandatory);
                    }
        }
    }

    Void test_lower_permissive_endpoint_resets_preserve_later_continuations() {
        const DiscreteLocation source(1), target(2);
        const RealVariable x("x"), u("u");
        const DiscreteEvent jump("jump");
        ContinuousTimeHybridAutomaton system;
        system.new_mode(source, OrdinaryDifferentialAlgebraicInclusion(
                                    {dot(x) = 1 + u}, RealVariablesBox({Real(-0.125_x) <= u <= Real(0.125_x)})));
        system.new_mode(target, OrdinaryDifferentialAlgebraicEquation({dot(x) = 0}));
        system.new_transition(source, jump, target, {next(x) = x + 2},
                              x >= Real(0.015625_x), EventKind::PERMISSIVE);
        for (bool tree: {false, true}) {
            HybridContinuousTimeEvolver<ValidatedTag> evolver(system);
            evolver.set_integrator(TaylorPicardIntegrator(step_maximum_error = 1e-7),
                                   ConstantApproximation(), ConstantApproximation());
            evolver.configuration().set_maximum_step_size(0.03125);
            evolver.configuration().set_enable_reconditioning(false);
            if (tree)
                evolver.set_evolution_backend_factory(TreeHybridEvolutionBackendFactory());
            const auto orbit = evolver.orbit(HybridExactBox(source, RealSpace({
                                                                        x
            }),
                                                            ExactBoxType({{0, 0}})),
                                             HybridTime(0.0625_x, 2), Semantics::LOWER);
            ARIADNE_TESTING_REQUIRE(orbit.final().size() == 3u);
            bool source_final = false, early_reset = false, late_reset = false;
            for (const auto& final: orbit.final()) {
                ARIADNE_TESTING_PROVE(subset(cast_exact_interval(final.time_range()), ExactIntervalType(0.0625_x, 0.0625_x)));
                SizeType inputs = 0u;
                const auto& continuous = final.continuous_set();
                for (SizeType i = 0u; i != continuous.number_of_parameters(); ++i) {
                    if (continuous.variable_kinds()[i] != EnclosureVariableKind::INPUT)
                        continue;
                    ++inputs;
                    ARIADNE_TESTING_PROVE(continuous.parameter_domain()[i].lower_bound().raw().get_d() <= -0.125);
                    ARIADNE_TESTING_PROVE(continuous.parameter_domain()[i].upper_bound().raw().get_d() >= 0.125);
                }
                const auto box = cast_exact_interval(final.state_bounding_box()[0u]);
                if (final.location() == source) {
                    source_final = true;
                    ARIADNE_TESTING_PROVE(final.previous_events().empty());
                    ARIADNE_TESTING_EXPECT_EQUAL(inputs, 2u);
                    ARIADNE_TESTING_PROVE(subset(ExactIntervalType(0.0546875_x, 0.0703125_x), box));
                } else {
                    ARIADNE_TESTING_EXPECT_EQUAL(final.location(), target);
                    ARIADNE_TESTING_REQUIRE(final.previous_events().size() == 1u);
                    ARIADNE_TESTING_EXPECT_EQUAL(final.previous_events()[0u], jump);
                    if (inputs == 1u) {
                        early_reset = true;
                        ARIADNE_TESTING_PROVE(subset(ExactIntervalType(2.02734375_x, 2.03515625_x), box));
                        ARIADNE_TESTING_PROVE(subset(cast_exact_interval(final.dwell_time_range()), ExactIntervalType(0.03125_x, 0.03125_x)));
                    } else {
                        late_reset = true;
                        ARIADNE_TESTING_EXPECT_EQUAL(inputs, 2u);
                        ARIADNE_TESTING_PROVE(subset(ExactIntervalType(2.0546875_x, 2.0703125_x), box));
                        ARIADNE_TESTING_PROVE(subset(cast_exact_interval(final.dwell_time_range()), ExactIntervalType(0, 0)));
                    }
                }
            }
            ARIADNE_TESTING_PROVE(source_final && early_reset && late_reset);
            const auto run = orbit.history().get<HybridContinuousEvolutionRun>();
            ARIADNE_TESTING_REQUIRE(run != nullptr);
            SizeType paths = 0u;
            visit_hybrid_continuous_lower_paths(*run, Rational(1, 16), [&](const HybridContinuousPath& path) {
                ++paths;
                const auto id = path.checkpoints.front();
                const auto& seed = run->history->object(id.trajectory).entries.at(id.entry).work.enclosure;
                ARIADNE_TESTING_PROVE(hybrid_continuous_witness_seed_feasible(*run, Rational(1, 16), path, seed.continuous_set().reduced_domain()));
                return true;
            });
            ARIADNE_TESTING_EXPECT_EQUAL(paths, 3u);
        }
    }

    Void test_upper_competing_inclusion_events_cover_clock_parameters_and_targets() {
        const DiscreteLocation source(1), first_target(2), second_target(3), optional_target(4);
        const RealVariable x("x"), u("u"), w("w"), p("p"), output("output");
        const TimeVariable t;
        const DiscreteEvent first("first"), second("second"), optional("optional");
        const RealVariablesBox parameters({1 <= p <= 2});
        ContinuousTimeHybridAutomaton system;
        system.new_mode(source, OrdinaryDifferentialAlgebraicInclusion(
                                    {dot(x) = p + t + u}, RealVariablesBox({Real(-0.125_x) <= u <= Real(0.125_x)}), parameters, t));
        system.new_mode(first_target, OrdinaryDifferentialAlgebraicEquation(
                                          {dot(x) = 0}, parameters, t, {let(output) = x - p}));
        system.new_mode(second_target, OrdinaryDifferentialAlgebraicInclusion(
                                           {dot(x) = w}, RealVariablesBox({Real(-0.0625_x) <= w <= Real(0.0625_x)}), parameters, t));
        system.new_mode(optional_target, OrdinaryDifferentialAlgebraicEquation(
                                             {dot(x) = 0}, parameters, t));
        system.new_transition(source, first, first_target, {next(x) = x + p},
                              x >= p / 64, EventKind::URGENT);
        system.new_transition(source, second, second_target, {next(x) = x + 2 * p},
                              x >= Real(0.0234375_x), EventKind::URGENT);
        system.new_transition(source, optional, optional_target, {next(x) = x - p},
                              x >= Real(0.0078125_x), EventKind::PERMISSIVE);
        system.new_invariant(source, x <= p / 8, DiscreteEvent("source_bound"));
        for (const auto& target: {first_target, second_target, optional_target})
            system.new_invariant(target, p <= 2, DiscreteEvent("parameter_bound"));
        for (bool boxes: {false, true})
            for (bool tree: {false, true}) {
                HybridContinuousTimeEvolver<ValidatedTag> evolver(system);
                if (boxes)
                    evolver.set_integrator(TaylorMultifunctionIntegrator());
                else
                    evolver.set_integrator(TaylorPicardIntegrator(step_maximum_error = 1e-7),
                                           ConstantApproximation(), ConstantApproximation());
                evolver.configuration().set_maximum_step_size(0.015625);
                if (tree)
                    evolver.set_evolution_backend_factory(TreeHybridEvolutionBackendFactory());
                auto initial = evolver.enclosure(HybridExactBox(source, RealSpace({
                                                                            x
                }),
                                                                ExactBoxType({{0, 0}})));
                initial.set_time_function(evolver.function_factory().create_constant(initial.parameter_domain(), Real(2)));
                const auto source_domain = initial.continuous_set().parameter_domain();
                const auto orbit = evolver.orbit(initial, HybridTime(2.125_x, 2), Semantics::UPPER);
                std::optional<ExactIntervalType> first_states, second_states, optional_states;
                for (const auto& final: orbit.final()) {
                    ARIADNE_TESTING_EXPECT_EQUAL(final.state_dimension(), 1u);
                    ARIADNE_TESTING_REQUIRE(final.previous_events().size() == 1u);
                    ARIADNE_TESTING_PROVE(subset(cast_exact_interval(final.time_range()), ExactIntervalType(2.125_x, 2.125_x)));
                    ARIADNE_TESTING_EXPECT_EQUAL(final.continuous_set().constant_parameter_space(), RealSpace({p}));
                    ARIADNE_TESTING_EXPECT_EQUAL(final.continuous_set().constant_parameter_domain(), ExactBoxType({
                                                                                                         {1, 2}
                    }));
                    const auto state = cast_exact_interval(final.state_bounding_box()[0u]);
                    if (final.location() == first_target) {
                        ARIADNE_TESTING_EXPECT_EQUAL(final.previous_events()[0u], first);
                        first_states = first_states ? hull(*first_states, state) : state;
                        const auto physical = final.continuous_set().constant_parameter_function(1u).get(0u);
                        const auto residual = final.auxiliary_function()[0u] - final.state_function()[0u] + physical;
                        ARIADNE_TESTING_PROVE(subset(cast_exact_interval(residual.range()), ExactIntervalType(-0.015625_x, 0.015625_x)));
                    } else if (final.location() == second_target) {
                        ARIADNE_TESTING_EXPECT_EQUAL(final.previous_events()[0u], second);
                        second_states = second_states ? hull(*second_states, state) : state;
                    } else {
                        ARIADNE_TESTING_EXPECT_EQUAL(final.location(), optional_target);
                        ARIADNE_TESTING_EXPECT_EQUAL(final.previous_events()[0u], optional);
                        optional_states = optional_states ? hull(*optional_states, state) : state;
                    }
                }
                ARIADNE_TESTING_REQUIRE(first_states.has_value() && second_states.has_value() && optional_states.has_value());
                // u=0 reaches the first urgent boundary first for p=1,
                // and the second boundary first for p=2. The optional
                // guard is reached before either, for both parameter values.
                ARIADNE_TESTING_PROVE(subset(ExactIntervalType(1.015625_x, 1.015625_x), *first_states));
                ARIADNE_TESTING_PROVE(subset(ExactIntervalType(4.0234375_x, 4.0234375_x), *second_states));
                ARIADNE_TESTING_PROVE(subset(ExactIntervalType(-1.9921875_x, -0.9921875_x), *optional_states));
                ARIADNE_TESTING_EXPECT_EQUAL(initial.continuous_set().parameter_domain(), source_domain);
                ARIADNE_TESTING_PROVE(initial.previous_events().empty());
            }
    }

    Void test_upper_interval_taylor_events_cover_urgent_and_optional_branches() {
        const DiscreteLocation source(1), urgent_target(2), optional_target(3);
        const RealVariable x("x"), w("w");
        const DiscreteEvent urgent("urgent"), optional("optional");
        const ExactBoxType domain({
            {-1, 1}
        });
        const auto field = ValidatedIntervalTaylorFunctionModel<FloatDP>::constant(
            domain, FloatDPUpperInterval(0.875_x, 1.125_x, dp), ThresholdSweeper<FloatDP>(dp, 1e-10));
        ContinuousTimeHybridAutomaton system;
        system.new_mode(source, OrdinaryDifferentialAlgebraicInclusion(RealSpace({x}),
                                                                       ValidatedVectorIntervalTaylorFunctionModel<FloatDP>({field})));
        system.new_mode(urgent_target, OrdinaryDifferentialAlgebraicEquation({dot(x) = 0}));
        system.new_mode(optional_target, OrdinaryDifferentialAlgebraicInclusion(
                                             {dot(x) = w}, RealVariablesBox({Real(-0.0625_x) <= w <= Real(0.0625_x)})));
        system.new_transition(source, urgent, urgent_target, {next(x) = x + 1},
                              x >= Real(0.015625_x), EventKind::URGENT);
        system.new_transition(source, optional, optional_target, {next(x) = x - 1},
                              x >= Real(0.0078125_x), EventKind::PERMISSIVE);
        for (bool boxes: {false, true})
            for (bool tree: {false, true}) {
                HybridContinuousTimeEvolver<ValidatedTag> evolver(system);
                if (boxes)
                    evolver.set_integrator(TaylorMultifunctionIntegrator());
                else
                    evolver.set_integrator(TaylorPicardIntegrator(step_maximum_error = 1e-7),
                                           ConstantApproximation(), ConstantApproximation());
                evolver.configuration().set_maximum_step_size(0.03125);
                if (tree)
                    evolver.set_evolution_backend_factory(TreeHybridEvolutionBackendFactory());
                const auto orbit = evolver.orbit(HybridExactBox(source, RealSpace({
                                                                            x
                }),
                                                                ExactBoxType({{0, 0}})),
                                                 HybridTime(0.125_x, 2), Semantics::UPPER);
                std::optional<ExactIntervalType> urgent_states, optional_states;
                for (const auto& final: orbit.final()) {
                    ARIADNE_TESTING_REQUIRE(final.previous_events().size() == 1u);
                    ARIADNE_TESTING_PROVE(subset(cast_exact_interval(final.time_range()), ExactIntervalType(0.125_x, 0.125_x)));
                    const auto state = cast_exact_interval(final.state_bounding_box()[0u]);
                    if (final.location() == urgent_target) {
                        ARIADNE_TESTING_EXPECT_EQUAL(final.previous_events()[0u], urgent);
                        urgent_states = urgent_states ? hull(*urgent_states, state) : state;
                    } else {
                        ARIADNE_TESTING_EXPECT_EQUAL(final.location(), optional_target);
                        ARIADNE_TESTING_EXPECT_EQUAL(final.previous_events()[0u], optional);
                        optional_states = optional_states ? hull(*optional_states, state) : state;
                    }
                }
                ARIADNE_TESTING_REQUIRE(urgent_states.has_value() && optional_states.has_value());
                ARIADNE_TESTING_PROVE(subset(ExactIntervalType(1.015625_x, 1.015625_x), *urgent_states));
                ARIADNE_TESTING_PROVE(subset(ExactIntervalType(-0.9921875_x, -0.9921875_x), *optional_states));
            }
    }

    Void test_box_lower_inclusion_certified_hybrid_events() {
        const DiscreteLocation source(1), destination(2);
        const RealVariable x("x"), u("u");
        const DiscreteEvent invariant("safe"), jump("optional");
        ContinuousTimeHybridAutomaton system;
        system.new_mode(source, OrdinaryDifferentialAlgebraicInclusion(
                                    {dot(x) = u}, RealVariablesBox({-1 <= u <= 1})));
        system.new_mode(destination, OrdinaryDifferentialAlgebraicEquation({dot(x) = 0}));
        system.new_invariant(source, x <= 0, invariant);
        HybridContinuousTimeEvolver<ValidatedTag> evolver(system);
        evolver.set_integrator(TaylorMultifunctionIntegrator());
        evolver.configuration().set_maximum_step_size(0.03125);

        // A rigorously outer box tube is universally invariant-valid:
        // every original solution from x=-1 is still inside the result.
        const auto safe = HybridExactBox(
            source, RealSpace({
                        x
        }),
            ExactBoxType({{-1.0_x, -1.0_x}}));
        const auto lower = evolver.orbit(safe, HybridTime(0.125_x, 1), Semantics::LOWER);
        ARIADNE_TESTING_REQUIRE(lower.final().size() == 1u);
        ARIADNE_TESTING_PROVE(lower.final()[0u].location() == source);
        ARIADNE_TESTING_PROVE(subset(
            ExactBoxType({
                {-1.125_x, -0.875_x}
        }),
            cast_exact_box(lower.final()[0u].state_bounding_box())));

        // x=0 is not an admissible universal tube certificate for x<=0
        // with independent inputs [-1,1]. Do not select an input to pass.
        const auto boundary = HybridExactBox(
            source, RealSpace({
                        x
        }),
            ExactBoxType({{0.0_x, 0.0_x}}));
        ARIADNE_TESTING_EXPECT_EQUAL((evolver.orbit(boundary, HybridTime(0.125_x, 1), Semantics::LOWER)).final().size(), 0u);

        // A PERMISSIVE event with a universally true guard and valid
        // invariant gives both no-jump flow and independently reset
        // successors through the same box integration map.
        ContinuousTimeHybridAutomaton optional;
        optional.new_mode(source, OrdinaryDifferentialAlgebraicInclusion(
                                      {dot(x) = u}, RealVariablesBox({-1 <= u <= 1})));
        optional.new_mode(destination, OrdinaryDifferentialAlgebraicEquation({dot(x) = 0}));
        optional.new_transition(source, jump, destination, {next(x) = x + 3},
                                x >= 0, EventKind::PERMISSIVE);
        HybridContinuousTimeEvolver<ValidatedTag> both(optional);
        both.set_integrator(TaylorMultifunctionIntegrator());
        both.configuration().set_maximum_step_size(0.03125);
        const auto both_orbit = both.orbit(
            HybridExactBox(source, RealSpace({
                                       x
        }),
                           ExactBoxType({{1.0_x, 1.0_x}})),
            HybridTime(0.125_x, 2), Semantics::LOWER);
        bool saw_flow = false;
        bool saw_jump = false;
        for (const auto& final: both_orbit.final()) {
            if (final.location() == source) {
                saw_flow = true;
                ARIADNE_TESTING_PROVE(final.previous_events().empty());
                ARIADNE_TESTING_PROVE(subset(
                    ExactBoxType({
                        {0.875_x, 1.125_x}
                }),
                    cast_exact_box(final.state_bounding_box())));
            } else if (final.location() == destination) {
                saw_jump = true;
                ARIADNE_TESTING_REQUIRE(final.previous_events().size() == 1u);
                ARIADNE_TESTING_PROVE(final.previous_events()[0u] == jump);
            } else {
                ARIADNE_TESTING_REQUIRE(false);
            }
        }
        ARIADNE_TESTING_PROVE(saw_flow && saw_jump);
    }

    Void test_lower_inclusion_event_termination_precedes_flow_certificate() {
        const DiscreteLocation entry(1), inclusion(2);
        const RealVariable s("s"), x("x"), u("u");
        const DiscreteEvent enter("enter"), blocker("blocker");

        ContinuousTimeHybridAutomaton system;
        system.new_mode(entry, OrdinaryDifferentialAlgebraicEquation({dot(s) = 0}));
        system.new_mode(inclusion, OrdinaryDifferentialAlgebraicInclusion(
                                       {dot(x) = u}, RealVariablesBox({-1 <= u <= 1})));
        system.new_transition(entry, enter, inclusion, {next(x) = 1},
                              s >= 0, EventKind::URGENT);
        // Upon entry x=1, this PROGRESS guard is active. A subsequent
        // positive-duration LOWER flow cannot be justified, but a
        // previously requested event-limit stop requires NO new flow.
        system.new_guard(inclusion, blocker, x >= 0, EventKind::PROGRESS);

        for (bool boxes: {false, true})
            for (bool tree: {false, true}) {
                HybridContinuousTimeEvolver<ValidatedTag> evolver(system);
                if (boxes)
                    evolver.set_integrator(TaylorMultifunctionIntegrator());
                else
                    evolver.set_integrator(
                        TaylorPicardIntegrator(step_maximum_error = 1e-7),
                        ZeroApproximation(), ConstantApproximation());
                if (tree)
                    evolver.set_evolution_backend_factory(
                        TreeHybridEvolutionBackendFactory());
                const auto initial = HybridExactBox(
                    entry, RealSpace({
                               s
                }),
                    ExactBoxType({{1, 1}}));

                // The first real URGENT reset is at t=0 and already
                // consumes the sole permitted event. The returned
                // enclosure therefore remains LOWER-valid, regardless
                // of the post-reset blocker or numerical integrator.
                const auto by_steps = evolver.orbit(
                    initial, HybridTime(0.125_x, 1), Semantics::LOWER);
                ARIADNE_TESTING_REQUIRE(by_steps.final().size() == 1u);
                const auto& final = by_steps.final()[0u];
                ARIADNE_TESTING_PROVE(final.location() == inclusion);
                ARIADNE_TESTING_REQUIRE(final.previous_events().size() == 1u);
                ARIADNE_TESTING_PROVE(final.previous_events()[0u] == enter);
                ARIADNE_TESTING_PROVE(subset(
                    ExactBoxType({
                        {1, 1}
                }),
                    cast_exact_box(final.state_bounding_box())));
                ARIADNE_TESTING_PROVE(subset(
                    cast_exact_interval(final.time_range()), ExactIntervalType(0, 0)));

                // An explicit terminating-event criterion is a second
                // independent legitimate stop, even with a larger budget.
                Set<DiscreteEvent> terminating_events;
                terminating_events.insert(enter);
                const auto by_event = evolver.orbit(
                    initial, HybridTerminationCriterion(Real(0.125_x), Integer(3), terminating_events),
                    Semantics::LOWER);
                ARIADNE_TESTING_REQUIRE(by_event.final().size() == 1u);
                ARIADNE_TESTING_PROVE(by_event.final()[0u].location() == inclusion);
                ARIADNE_TESTING_REQUIRE(
                    by_event.final()[0u].previous_events().size() == 1u);
                ARIADNE_TESTING_PROVE(
                    by_event.final()[0u].previous_events()[0u] == enter);

                // Without either stop, positive-time evolution in the
                // same target must still refuse the uncertified blocker;
                // the reordering does not invent a flow witness.
                ARIADNE_TESTING_EXPECT_EQUAL((evolver.orbit(
                                                  initial, HybridTime(0.125_x, 2), Semantics::LOWER))
                                                 .final()
                                                 .size(),
                                             0u);
            }
    }

    Void test_lower_empty_constrained_source_does_not_require_guard_evidence() {
        const DiscreteLocation source(1), target(2);
        const RealVariable x("x"), u("u");
        const DiscreteEvent event("undecidable_on_outer_box");
        ContinuousTimeHybridAutomaton system;
        system.new_mode(source, OrdinaryDifferentialAlgebraicInclusion(
                                    {dot(x) = u}, RealVariablesBox({-1 <= u <= 1})));
        system.new_mode(target, OrdinaryDifferentialAlgebraicEquation({dot(x) = 0}));
        system.new_transition(source, event, target, {next(x) = x},
                              x >= 1 / 2_q, EventKind::URGENT);
        HybridContinuousTimeEvolver<ValidatedTag> evolver(system);
        evolver.set_integrator(TaylorPicardIntegrator(step_maximum_error = 1e-6),
                               ZeroApproximation(), ConstantApproximation());

        auto impossible = evolver.enclosure(HybridExactBox(
            source, RealSpace({
                        x
        }),
            ExactBoxType({{0.0_x, 1.0_x}})));
        Enclosure constrained = impossible.continuous_set();
        const auto coordinate = EffectiveScalarMultivariateFunction::coordinate(1u, 0u);
        constrained.new_positive_state_constraint(coordinate - Real(2));
        impossible.replace_continuous_set(constrained);
        ARIADNE_TESTING_PROVE(definitely(impossible.is_empty()));

        // The outer guard is undecidable, but an empty source does not
        // require either a valid jump or a valid flow witness.
        const auto at_zero = evolver.orbit(impossible, HybridTime(0u, 1), Semantics::LOWER);
        ARIADNE_TESTING_EXPECT_EQUAL(at_zero.final().size(), 0u);
        const auto at_positive = evolver.orbit(impossible, HybridTime(0.125_x, 1), Semantics::LOWER);
        ARIADNE_TESTING_EXPECT_EQUAL(at_positive.final().size(), 0u);
        ARIADNE_TESTING_EXPECT_EQUAL(impossible.number_of_constraints(), 1u);
    }

    Void test_unsupported_capabilities_fail_explicitly() {
        const DiscreteLocation q(1);
        const RealVariable x("x"), u("u"), t("t"), p("p");
        const auto initial = HybridExactBox(q, RealSpace({
                                                   x
        }),
                                            ExactBoxType({{0, 0}}));
        ContinuousTimeHybridAutomaton system;
        system.new_mode(q, OrdinaryDifferentialAlgebraicInclusion({dot(x) = u}, RealVariablesBox({-1 <= u <= 1})));
        HybridContinuousTimeEvolver<ValidatedTag> evolver(system);
        ARIADNE_TESTING_EXPECT_THROWS(std::invalid_argument, evolver.orbit(initial, HybridTime(0u, 1), Semantics::UPPER));
        evolver.set_integrator(TaylorMultifunctionIntegrator());
        ARIADNE_TESTING_REQUIRE(
            evolver.orbit(initial, HybridTime(0u, 1), Semantics::LOWER).final().size() == 1u);
        evolver.set_integrator(TaylorPicardIntegrator(step_maximum_error = 1e-6));
        ARIADNE_TESTING_EXPECT_THROWS(std::invalid_argument, evolver.orbit(initial, HybridTime(0.125_x, 1), Semantics::UPPER));
        // State-only invariants are now supported as necessary outer
        // restrictions. They need neither an entry time nor a Lie derivative.
        system.new_invariant(q, x <= 1, DiscreteEvent("bound"));
        HybridContinuousTimeEvolver<ValidatedTag> guarded(system);
        guarded.set_integrator(TaylorMultifunctionIntegrator());
        const auto initially_valid = guarded.orbit(initial, HybridTime(0u, 1), Semantics::UPPER);
        ARIADNE_TESTING_PROVE(initially_valid.final().size() > 0u);
        ARIADNE_TESTING_REQUIRE(
            guarded.orbit(initial, HybridTime(0u, 1), Semantics::LOWER).final().size() == 1u);
        // A state invariant does not establish a certified entry time or
        // LOWER reset capability; possible UPPER jumps use guarded reach.
        const DiscreteLocation target(2);
        ContinuousTimeHybridAutomaton jumping;
        jumping.new_mode(q, OrdinaryDifferentialAlgebraicInclusion(
                                {dot(x) = u}, RealVariablesBox({-1 <= u <= 1})));
        jumping.new_mode(target, OrdinaryDifferentialAlgebraicEquation({dot(x) = 0}));
        jumping.new_transition(q, DiscreteEvent("jump"), target, {next(x) = x},
                               x >= 0, EventKind::URGENT);
        HybridContinuousTimeEvolver<ValidatedTag> possible_jump(jumping);
        possible_jump.set_integrator(TaylorMultifunctionIntegrator());
        const auto at_zero = possible_jump.orbit(initial, HybridTime(0u, 1), Semantics::UPPER);
        // The initial urgent phase is allowed in UPPER. Its result is a
        // conservative event candidate, never a coverage certificate.
        ARIADNE_TESTING_PROVE(at_zero.final().size() > 0u);

        ContinuousTimeHybridAutomaton timed;
        timed.new_mode(q, OrdinaryDifferentialAlgebraicInclusion({dot(x) = t + p + u}, RealVariablesBox({-1 <= u <= 1}),
                                                                 RealVariablesBox({0 <= p <= 1}), t));
        HybridContinuousTimeEvolver<ValidatedTag> timed_evolver(timed);
        timed_evolver.set_integrator(TaylorMultifunctionIntegrator());
        const auto timed_parameters = timed_evolver.orbit(initial, HybridTime(0u, 1), Semantics::UPPER);
        ARIADNE_TESTING_REQUIRE(timed_parameters.final().size() == 1u);
        ARIADNE_TESTING_EXPECT_EQUAL(timed_parameters.final()[0u].continuous_set().constant_parameter_space(), RealSpace({p}));
        ARIADNE_TESTING_PROVE(subset(cast_exact_interval(timed_parameters.final()[0u].continuous_set().constant_parameter_function(1u).get(0u).range()), ExactIntervalType(0, 1)));
        const auto timed_lower_zero = timed_evolver.orbit(
            initial, HybridTime(0u, 1), Semantics::LOWER);
        ARIADNE_TESTING_REQUIRE(timed_lower_zero.final().size() == 1u);
        ARIADNE_TESTING_EXPECT_EQUAL(
            timed_lower_zero.final()[0u].continuous_set().constant_parameter_space(),
            RealSpace({p}));
    }
};

int main(int argc, char** argv) {
    ARIADNE_TESTING_SUITE("test_hybrid_inclusions");
    ARIADNE_TESTING_ADD_TEST(TestHybridInclusions, test_autonomous_inclusion_with_both_explicit_solver_choices);
    ARIADNE_TESTING_ADD_TEST(TestHybridInclusions, test_reconditioning_protects_carried_parameters);
    ARIADNE_TESTING_ADD_TEST(TestHybridInclusions, test_reset_into_inclusion_with_varying_arrival_time);
    ARIADNE_TESTING_ADD_TEST(TestHybridInclusions, test_interval_taylor_modes_use_the_same_cycle);
    ARIADNE_TESTING_ADD_TEST(TestHybridInclusions, test_box_horizon_slice_and_copy_ownership);
    ARIADNE_TESTING_ADD_TEST(TestHybridInclusions, test_upper_inclusion_transitions_use_guarded_reach);
    ARIADNE_TESTING_ADD_TEST(TestHybridInclusions, test_state_invariants_filter_inclusion_reach_and_endpoints);
    ARIADNE_TESTING_ADD_TEST(TestHybridInclusions, test_inclusion_invariants_preserve_closed_zero_horizon);
    ARIADNE_TESTING_ADD_TEST(TestHybridInclusions, test_upper_inclusion_progress_blocks_flow_without_reset);
    ARIADNE_TESTING_ADD_TEST(TestHybridInclusions, test_upper_inclusion_competing_urgent_guards_keep_both_boundary_jumps);
    ARIADNE_TESTING_ADD_TEST(TestHybridInclusions, test_upper_inclusion_permissive_guard_does_not_block_flow);
    ARIADNE_TESTING_ADD_TEST(TestHybridInclusions, test_structured_lower_inclusion_preserves_complete_input_flow);
    ARIADNE_TESTING_ADD_TEST(TestHybridInclusions, test_lower_inclusion_ignores_optional_jump_but_rejects_blockers);
    ARIADNE_TESTING_ADD_TEST(TestHybridInclusions, test_lower_inclusion_certified_whole_tube_invariants);
    ARIADNE_TESTING_ADD_TEST(TestHybridInclusions, test_box_lower_inclusion_certified_hybrid_events);
    ARIADNE_TESTING_ADD_TEST(TestHybridInclusions, test_lower_inclusion_event_termination_precedes_flow_certificate);
    ARIADNE_TESTING_ADD_TEST(TestHybridInclusions, test_lower_empty_constrained_source_does_not_require_guard_evidence);
    ARIADNE_TESTING_ADD_TEST(TestHybridInclusions, test_lower_inclusion_certainly_inactive_blockers);
    ARIADNE_TESTING_ADD_TEST(TestHybridInclusions, test_lower_inclusion_full_source_urgent_reset_without_flow);
    ARIADNE_TESTING_ADD_TEST(TestHybridInclusions, test_lower_inclusion_certified_reset_beside_uncertain_progress);
    ARIADNE_TESTING_ADD_TEST(TestHybridInclusions, test_lower_inclusion_permissive_reset_requires_whole_source_certificates);
    ARIADNE_TESTING_ADD_TEST(TestHybridInclusions, test_initial_reset_parity_with_uncertain_urgent);
    ARIADNE_TESTING_ADD_TEST(TestHybridInclusions, test_lower_inclusion_certified_urgent_crossing);
    ARIADNE_TESTING_ADD_TEST(TestHybridInclusions, test_lower_inclusion_certified_impact_crossing);
    ARIADNE_TESTING_ADD_TEST(TestHybridInclusions, test_lower_certified_first_contact_precedes_later_blockers);
    ARIADNE_TESTING_ADD_TEST(TestHybridInclusions, test_lower_first_contact_at_closed_source_invariant_boundary);
    ARIADNE_TESTING_ADD_TEST(TestHybridInclusions, test_lower_first_contact_before_later_source_invariant);
    ARIADNE_TESTING_ADD_TEST(TestHybridInclusions, test_lower_inclusion_crossing_requires_universal_certificates);
    ARIADNE_TESTING_ADD_TEST(TestHybridInclusions, test_lower_urgent_crossing_respects_uncertain_arrival_horizon);
    ARIADNE_TESTING_ADD_TEST(TestHybridInclusions, test_native_and_clocked_first_contact_prefix_parity);
    ARIADNE_TESTING_ADD_TEST(TestHybridInclusions, test_clocked_equation_uses_original_first_entry_time);
    ARIADNE_TESTING_ADD_TEST(TestHybridInclusions, test_upper_clocked_guard_ignores_carried_but_unused_parameters);
    ARIADNE_TESTING_ADD_TEST(TestHybridInclusions, test_explicit_time_dynamics_against_autonomous_clock_state);
    ARIADNE_TESTING_ADD_TEST(TestHybridInclusions, test_clocked_odae_odai_certified_event_policy_parity);
    ARIADNE_TESTING_ADD_TEST(TestHybridInclusions, test_lower_certified_contact_requires_whole_reset_target_invariant);
    ARIADNE_TESTING_ADD_TEST(TestHybridInclusions, test_lower_initial_invariant_admission_across_producers);
    ARIADNE_TESTING_ADD_TEST(TestHybridInclusions, test_lower_reset_target_invariant_across_producers);
    ARIADNE_TESTING_ADD_TEST(TestHybridInclusions, test_native_odae_and_odai_share_permissive_reach_activation);
    ARIADNE_TESTING_ADD_TEST(TestHybridInclusions, test_lower_permissive_endpoints_keep_flow_and_all_certain_resets);
    ARIADNE_TESTING_ADD_TEST(TestHybridInclusions, test_lower_permissive_endpoint_requires_guard_and_target_certificates);
    ARIADNE_TESTING_ADD_TEST(TestHybridInclusions, test_lower_permissive_endpoint_respects_prefix_and_horizon);
    ARIADNE_TESTING_ADD_TEST(TestHybridInclusions, test_lower_permissive_endpoint_resets_preserve_later_continuations);
    ARIADNE_TESTING_ADD_TEST(TestHybridInclusions, test_upper_competing_inclusion_events_cover_clock_parameters_and_targets);
    ARIADNE_TESTING_ADD_TEST(TestHybridInclusions, test_upper_interval_taylor_events_cover_urgent_and_optional_branches);
    ARIADNE_TESTING_ADD_TEST(TestHybridInclusions, test_unsupported_capabilities_fail_explicitly);
    return Testing::run_logging_suite(ariadne_test_suite, argc, argv);
}
