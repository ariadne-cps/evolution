/***************************************************************************
 *            test_first_order_pde_evolution_header.cpp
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

/** @file tests/test_first_order_pde_evolution_header.cpp
 *  @brief Test first order pde evolution header behavior and numerical invariants.
 */

// Regression: the public PDE evolution header also compiles as the first include.
#include "evolution/first_order_pde.hpp"
#include "logging/test_runner.hpp"

#include "ariadne-evolution.hpp"
#include "ariadne-testing.hpp"
#include "neural-set/validated.hpp"

// NeuralValidatedEvaluator belongs to Neural Set, not Evolution's umbrella.
static_assert(sizeof(Ariadne::NeuralValidatedEvaluator) > 0);

class TestFirstOrderPDEEvolutionHeader : public Ariadne::Testing::ContextFixture {
  public:
    using ContextFixture::ContextFixture;

    void test_header_compiles() {
        ARIADNE_TESTING_PROVE(true);
    }
};

int main(int argc, char** argv) {
    ARIADNE_TESTING_SUITE("test_first_order_pde_evolution_header");
    ARIADNE_TESTING_ADD_TEST(TestFirstOrderPDEEvolutionHeader, test_header_compiles);
    return Ariadne::Testing::run_logging_suite(ariadne_test_suite, argc, argv);
}
