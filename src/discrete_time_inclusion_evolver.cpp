/***************************************************************************
 *            discrete_time_inclusion_evolver.cpp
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

/** @file src/discrete_time_inclusion_evolver.cpp
 *  @brief Conservative whole-input images at successive integer ticks.
 */

#include "evolution/discrete_time_inclusion_evolver.hpp"

#include <stdexcept>

#include "discrete_time_input_binding.hpp"
#include "evolution/enclosure.hpp"
#include "function/function.hpp"
#include "function/functional.hpp"
#include "function/taylor_function.decl.hpp"
#include "logging/logging.hpp"
#include "utility/tuple.hpp"

namespace Ariadne {

DiscreteTimeInclusionEvolver::DiscreteTimeInclusionEvolver(const SystemType& system)
    : _system(system.clone()), _configuration(std::make_shared<ConfigurationType>()) {}

DiscreteTimeInclusionEvolver::DiscreteTimeInclusionEvolver(const DiscreteTimeInclusionEvolver& other)
    : _system(other._system->clone()),
      _configuration(std::make_shared<ConfigurationType>(*other._configuration)) {}

DiscreteTimeInclusionEvolver::FunctionFactoryType
    DiscreteTimeInclusionEvolver::function_factory() const {
    return ValidatedFunctionPatchFactory(make_taylor_function_patch_factory());
}

DiscreteTimeInclusionEvolver::EnclosureType
    DiscreteTimeInclusionEvolver::enclosure(const ExactBoxType& box) const {
    if (box.dimension() != this->system().dimension())
        throw std::invalid_argument("Ordinary discrete inclusion initial box dimension mismatch");
    return EnclosureType(box, this->system().state_space(),
                         EnclosureConfiguration(this->function_factory()));
}

DiscreteTimeInclusionEvolver::OrbitType
    DiscreteTimeInclusionEvolver::orbit(const RealExpressionBoundedConstraintSet& initial,
                                        const TerminationType& stop, Semantics semantics) const {
    return orbit(EnclosureType(initial.euclidean_set(this->system().state_space()),
                               this->system().state_space(),
                               EnclosureConfiguration(this->function_factory())),
                 stop, semantics);
}

DiscreteTimeInclusionEvolver::OrbitType
    DiscreteTimeInclusionEvolver::orbit(const EnclosureType& initial,
                                        const TerminationType& stop, Semantics semantics) const {
    return evolution_history(initial, stop, semantics).into_orbit();
}

DiscreteTimeInclusionEvolver::OrbitType
    DiscreteTimeInclusionEvolver::orbit_flat(const EnclosureType& initial,
                                        const TerminationType& stop, Semantics semantics) const {
    const auto seed = _prepare_initial(initial, stop, semantics);
    OrbitType result(seed, this->time_domain_type(), semantics);
    run_discrete_evolution_flat(result, [&](const DiscreteEvolutionCheckpoint& work) {
        return _local_step(work, stop, semantics);
    });
    return result;
}

DiscreteEvolutionRun DiscreteTimeInclusionEvolver::evolution_history(
    const EnclosureType& initial, const TerminationType& stop, Semantics semantics) const {
    const auto seed = _prepare_initial(initial, stop, semantics);
    return run_discrete_evolution_history(seed, semantics, [&](const DiscreteEvolutionCheckpoint& work) {
        return _local_step(work, stop, semantics);
    });
}

DiscreteTimeInclusionEvolver::EnclosureType DiscreteTimeInclusionEvolver::_prepare_initial(
    const EnclosureType& initial, const TerminationType& stop, Semantics semantics) const {
    if (semantics != Semantics::UPPER && semantics != Semantics::LOWER)
        throw std::invalid_argument("Unknown ordinary discrete inclusion evolution semantics");
    if (stop < Integer(0))
        throw std::invalid_argument("Ordinary discrete inclusion horizon must be nonnegative");
    const auto& model = this->system();
    const Bool has_auxiliary = model.auxiliary_space().dimension() != 0u;
    if (initial.state_space() != model.state_space() ||
        (initial.auxiliary_space().dimension() != 0u &&
         initial.auxiliary_space() != model.auxiliary_space()))
        throw std::invalid_argument("Ordinary discrete inclusion initial enclosure spaces mismatch");

    EnclosureType seed = initial;
    if (has_auxiliary) {
        if (seed.auxiliary_space().dimension() == 0u) {
            // At the initial tick, a[0] depends on an as-yet unchosen u[0].
            Enclosure extended = seed.euclidean_set();
            extended.adjoin_parameters(model.inputs(), EnclosureVariableKind::INPUT);
            seed = EnclosureType(extended, model.state_space());
        } else {
            // A supplied joint source retains its current input and history.
            EvolutionDetail::validate_discrete_current_input_binding(seed, model.inputs());
        }
        seed.set_auxiliary(model.auxiliary_space(), model.auxiliary_function(),
                           EnclosureFunctionArguments::STATE_INPUTS, model.number_of_inputs());
    } else if (seed.auxiliary_space().dimension() != 0u) {
        throw std::invalid_argument("Ordinary inclusion without outputs cannot accept auxiliary labels");
    }

    return seed;
}

DiscreteEvolutionStepResult DiscreteTimeInclusionEvolver::_local_step(
    const DiscreteEvolutionCheckpoint& work, const TerminationType& stop, Semantics semantics) const {
    LOGGING_SCOPE_CREATE;
    const auto& model = this->system();
    const Bool has_auxiliary = model.auxiliary_space().dimension() != 0u;
    const auto& tick = work.tick;
    const auto& source = work.enclosure;
    if (tick >= stop)
        return {DiscreteEvolutionStepKind::HORIZON, {{source, EvolutionSetKind::FINAL}}, {}, tick};
    const FloatDPUpperBound radius = source.euclidean_set().bounding_box().radius();
    if (semantics == Semantics::UPPER && _configuration->enable_subdivisions() &&
        decide(radius > _configuration->maximum_enclosure_radius())) {
        const auto pieces = source.split();
        return {DiscreteEvolutionStepKind::SUBDIVISION, {}, {{tick, pieces.first}, {tick, pieces.second}}};
    }
    if (semantics == Semantics::LOWER && _configuration->enable_premature_termination() &&
        decide(radius > _configuration->maximum_enclosure_radius())) {
        LOGGING_PRINTLN_AT(1, "Terminating ordinary discrete inclusion LOWER evolution at tick "
                                  << tick << " because the enclosure radius " << radius
                                  << " exceeds " << _configuration->maximum_enclosure_radius());
        return {DiscreteEvolutionStepKind::LOWER_SIZE_LIMIT, {}, {}};
    }

    // For modes without auxiliaries, the current tick's full input box
    // is introduced now. With auxiliaries, u[n] was already installed
    // at the source tick, where a[n]=g(x[n],u[n]) refers to it.
    Enclosure evolved = source.euclidean_set();
    if (!has_auxiliary)
        evolved.adjoin_parameters(model.inputs(), EnclosureVariableKind::INPUT);
    const auto inputs = evolved.input_parameter_function(model.number_of_inputs());
    const auto mapped = compose(model.update_function(),
                                join(evolved.state_function(), inputs));
    evolved.apply_parameterised_fixed_evolve_step(mapped, StepSizeType(1, 0u));
    if (has_auxiliary) {
        // u[n+1] is independent of u[n] and all earlier tick choices.
        // STATE_INPUTS resolves to these newest coordinates; retaining
        // the old INPUT axes keeps state/input/history correlations.
        evolved.adjoin_parameters(model.inputs(), EnclosureVariableKind::INPUT);
    }
    const EnclosureType successor(evolved, model.state_space(), model.auxiliary_space());
    return {DiscreteEvolutionStepKind::ADVANCE,
            {{successor, EvolutionSetKind::REACH}, {successor, EvolutionSetKind::INTERMEDIATE}},
            {{tick + TimeType(1), successor}}, tick + TimeType(1)};
}

} // namespace Ariadne
