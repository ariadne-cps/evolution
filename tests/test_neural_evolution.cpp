/***************************************************************************
 *            test_neural_evolution.cpp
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

/** @file tests/test_neural_evolution.cpp
 *  @brief Evolve ordinary system declarations containing retained neural functions.
 */

#include "logging/test_runner.hpp"

#include "ariadne-evolution.hpp"
#include "ariadne-testing.hpp"

using namespace Ariadne;

class TestNeuralEvolution : public Testing::ContextFixture {
  public:
    using ContextFixture::ContextFixture;

    Void test_validated_neural_map() {
        RealVariable x("x"), u("u");
        const auto network = make_function(NeuralParameterSnapshot(
            NeuralNetwork(1, {
                                 {1, NeuralActivation::Identity},
                                 {1, NeuralActivation::Identity}
        }),
            {2.0, 0.0, 0.25, 0.5}));
        const auto output = Ariadne::apply(network, RealVectorExpression({RealExpression(x)}));
        ARIADNE_TESTING_PROVE(output.is_application());
        const DifferenceAlgebraicEquation mapping(
            List<PrimedRealAssignment>{next(x) = u}, List<RealAssignment>{let(u) = output[0]});
        DiscreteTimeEvolver<ValidatedTag> evolver(mapping);
        evolver.configuration().set_maximum_enclosure_radius(1.0);
        const auto initial = evolver.enclosure(ExactBoxType({
            {0.0_x, 0.5_x}
        }));
        const auto orbit = evolver.orbit(initial, Integer(2), Semantics::UPPER);
        ARIADNE_TESTING_REQUIRE(orbit.final().size() == 1u);
        // Independent oracle: N(x)=x/2+1/2, N(N(x))=x/4+3/4.
        const auto bounds = orbit.final()[0u].euclidean_set().bounding_box()[0u];
        ARIADNE_TESTING_PROVE(bounds.lower_bound().raw().get_d() <= 0.75);
        ARIADNE_TESTING_PROVE(bounds.upper_bound().raw().get_d() >= 0.875);
        ARIADNE_TESTING_PROVE(bounds.lower_bound().raw().get_d() > 0.749);
        ARIADNE_TESTING_PROVE(bounds.upper_bound().raw().get_d() < 0.876);
    }

    Void test_validated_neural_flow() {
        RealVariable x("x"), u("u");
        const auto network = make_function(NeuralParameterSnapshot(
            NeuralNetwork(1, {
                                 {1, NeuralActivation::Identity}
        }),
            {1.0, 1.0}));
        const auto output = Ariadne::apply(network, RealVectorExpression({RealExpression(x)}));
        const OrdinaryDifferentialAlgebraicEquation equation(
            List<DottedRealAssignment>{dot(x) = u - x}, List<RealAssignment>{let(u) = output[0]});
        TaylorPicardIntegrator integrator(StepMaximumError(1e-5));
        ContinuousTimeEvolver<ValidatedTag> evolver(equation, integrator);
        evolver.configuration().set_maximum_step_size(0.03125);
        evolver.configuration().set_maximum_enclosure_radius(1.0);
        const RealExpressionBoundedConstraintSet initial({0 <= x <= 0});
        const auto orbit = evolver.orbit(initial, Real(0.0625_x), Semantics::UPPER);
        ARIADNE_TESTING_REQUIRE(orbit.final().size() == 1u);
        // Independent oracle: x'=N(x)-x=1, x(0)=0.
        const auto bounds = orbit.final()[0u].euclidean_set().bounding_box()[0u];
        ARIADNE_TESTING_PROVE(bounds.lower_bound().raw().get_d() <= 0.0625);
        ARIADNE_TESTING_PROVE(bounds.upper_bound().raw().get_d() >= 0.0625);
        ARIADNE_TESTING_PROVE(bounds.lower_bound().raw().get_d() > 0.0624);
        ARIADNE_TESTING_PROVE(bounds.upper_bound().raw().get_d() < 0.0626);
    }
};

int main(int argc, char** argv) {
    ARIADNE_TESTING_SUITE("neural_evolution");
    ARIADNE_TESTING_ADD_TEST(TestNeuralEvolution, test_validated_neural_map);
    ARIADNE_TESTING_ADD_TEST(TestNeuralEvolution, test_validated_neural_flow);
    return Testing::run_logging_suite(ariadne_test_suite, argc, argv);
}
