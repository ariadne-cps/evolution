/***************************************************************************
 *            affine_series_test_integrator.hpp
 *
 *  Copyright  2006-21  Pieter Collins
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

/** @file tests/affine_series_test_integrator.hpp
 *  @brief Common affine configuration for migrated graded-series consumer tests.
 */

#ifndef ARIADNE_EVOLUTION_AFFINE_SERIES_TEST_INTEGRATOR_HPP
#define ARIADNE_EVOLUTION_AFFINE_SERIES_TEST_INTEGRATOR_HPP

#include "integration/integrator.hpp"

namespace Ariadne {

inline GradedTaylorSeriesIntegrator make_affine_series_test_integrator(
    StepMaximumError error, AffinePreconditioningStrategy strategy = AffinePreconditioningStrategy::QR) {
    GradedTaylorSeriesIntegrator integrator(error);
    // Retain the retired specialized solver's fixed orders and tolerance.
    integrator.set_maximum_spacial_order(5u);
    integrator.set_minimum_spacial_order(5u);
    integrator.set_maximum_temporal_order(5u);
    integrator.set_minimum_temporal_order(5u);
    integrator.set_affine_preconditioning(strategy, integrator.step_maximum_error());
    return integrator;
}

} // namespace Ariadne

#endif
