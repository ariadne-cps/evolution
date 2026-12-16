/***************************************************************************
 *            discrete_time_approximate_evolver.cpp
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

/** @file src/discrete_time_approximate_evolver.cpp
 *  @brief Approximate discrete map iteration with paving-independent initial sampling.
 */

#include "evolution/discrete_time_approximate_evolver.hpp"

#include <cmath>
#include <stdexcept>
#include <vector>

#include "evolution/initial_point_sampling.hpp"
#include "function/function.hpp"
#include "function/functional.hpp"

namespace Ariadne {
namespace {

using Evolver = DiscreteTimeEvolver<ApproximateTag>;
using PointType = Evolver::ApproximatePointType;
using ValueVector = Vector<FloatDPApproximation>;

Point<FloatDPApproximation> canonical_state(const PointType& given,
                                            const RealSpace& state_space) {
    Point<FloatDPApproximation> state(state_space.dimension(), given.zero_element());
    for (SizeType i = 0u; i != state_space.dimension(); ++i) {
        if (!given.space().contains(state_space[i]))
            throw std::invalid_argument("Discrete approximate initial point is missing a state variable");
        state[i] = given[given.space()[state_space[i]]];
    }
    return state;
}

ValueVector combine_arguments(const Point<FloatDPApproximation>& state,
                              const ValueVector& inputs) {
    ValueVector arguments(state.dimension() + inputs.size(), state.zero_element());
    for (SizeType i = 0u; i != state.dimension(); ++i)
        arguments[i] = state[i];
    for (SizeType i = 0u; i != inputs.size(); ++i)
        arguments[state.dimension() + i] = inputs[i];
    return arguments;
}

PointType with_auxiliary(const DiscreteDynamics& system,
                         const EffectiveVectorMultivariateFunction& auxiliary,
                         const Point<FloatDPApproximation>& state,
                         const ValueVector& inputs) {
    const auto states = system.state_space();
    const auto auxiliaries = system.auxiliary_space();
    const auto output_space = system.state_auxiliary_space();
    const ValueVector values = evaluate(auxiliary, combine_arguments(state, inputs));
    Point<FloatDPApproximation> output(output_space.dimension(), state.zero_element());
    for (SizeType i = 0u; i != output_space.dimension(); ++i) {
        const auto variable = output_space[i];
        output[i] = states.contains(variable) ? state[states[variable]]
                                              : values[auxiliaries[variable]];
    }
    return PointType(output_space, output);
}

ValueVector sampled_inputs(const DifferenceAlgebraicInclusion* inclusion,
                           const InputSamplingPolicy* policy,
                           SizeType trajectory, SizeType step, FloatDP time) {
    if (inclusion == nullptr)
        return ValueVector(0u, FloatDPApproximation(0, dp));
    if (policy == nullptr)
        throw std::invalid_argument("Approximate discrete inclusion requires an explicit input policy");

    const InputSamplingContext context{
        trajectory, step,
        FloatDPApproximation(ExactDouble(time.get_d()), dp),
        FloatDPApproximation(1, dp)};
    const ValueVector inputs = policy->sample(inclusion->inputs(), context);
    if (inputs.size() != inclusion->number_of_inputs())
        throw std::invalid_argument("Discrete input policy produced the wrong dimension");
    for (SizeType i = 0u; i != inputs.size(); ++i) {
        const double value = inputs[i].raw().get_d();
        if (!std::isfinite(value) ||
            value < inclusion->inputs()[i].lower_bound().get_d() ||
            value > inclusion->inputs()[i].upper_bound().get_d())
            throw std::invalid_argument("Discrete input sample lies outside the declared input box");
    }
    return inputs;
}

} // namespace

DiscreteTimeEvolver<ApproximateTag>::DiscreteTimeEvolver(
    const DifferenceAlgebraicEquation& system)
    : _input_sampling(nullptr), _system(std::make_shared<SystemType>(system)),
      _configuration(std::make_shared<ConfigurationType>()) {}

DiscreteTimeEvolver<ApproximateTag>::DiscreteTimeEvolver(
    const DifferenceAlgebraicInclusion& system, const InputSamplingPolicy& policy)
    : _input_sampling(policy.clone()), _system(std::make_shared<SystemType>(system)),
      _configuration(std::make_shared<ConfigurationType>()) {}

DiscreteTimeEvolver<ApproximateTag>::DiscreteTimeEvolver(const DiscreteTimeEvolver& other)
    : _input_sampling(other._input_sampling ? other._input_sampling->clone() : nullptr),
      _system(other._system->clone()),
      _configuration(std::make_shared<ConfigurationType>(*other._configuration)) {}

auto DiscreteTimeEvolver<ApproximateTag>::orbit(
    const UpperBoxType& initial_box, const TerminationType& stop) const -> OrbitType {
    if (initial_box.dimension() != system().dimension())
        throw std::invalid_argument("Discrete approximate initial box dimension differs from the state space");
    return orbit(EvolutionDetail::sample_vector_field_initial_points(
                     initial_box, system().state_space(), _configuration->sampling_counts()),
                 stop);
}

auto DiscreteTimeEvolver<ApproximateTag>::orbit(
    const ExactBoxType& initial_box, const TerminationType& stop) const -> OrbitType {
    return orbit(UpperBoxType(initial_box), stop);
}

auto DiscreteTimeEvolver<ApproximateTag>::_prepare_initial(
    const InitialType& initial, const TerminationType& stop) const -> std::vector<Checkpoint> {
    if (stop < Integer(0))
        throw std::invalid_argument("Discrete approximate horizon must be nonnegative");

    const auto& dynamics = system();
    const auto* equation = dynamics.equation();
    const auto* inclusion = dynamics.inclusion();
    const auto& auxiliary = equation ? equation->auxiliary_function() : inclusion->auxiliary_function();
    const auto state_space = dynamics.state_space();

    // Preserve the original ordering: sample ALL initial inputs before
    // advancing any trajectory, including at a zero horizon.
    std::vector<Checkpoint> prepared;
    prepared.reserve(initial.size());
    for (const auto& given: initial) {
        const SizeType trajectory = prepared.size();
        const auto input = sampled_inputs(inclusion, _input_sampling.get(), trajectory, 0u, FloatDP(0, dp));
        prepared.push_back({Integer(0), 0u, FloatDP(0, dp),
                            with_auxiliary(dynamics, auxiliary, canonical_state(given, state_space), input), input});
    }
    return prepared;
}

auto DiscreteTimeEvolver<ApproximateTag>::_advance(
    const Checkpoint& current, SizeType trajectory) const -> Checkpoint {
    const auto& dynamics = system();
    const auto* equation = dynamics.equation();
    const auto* inclusion = dynamics.inclusion();
    const auto& update = equation ? equation->update_function() : inclusion->update_function();
    const auto& auxiliary = equation ? equation->auxiliary_function() : inclusion->auxiliary_function();
    const auto state = Point<FloatDPApproximation>(
        evaluate(update, combine_arguments(canonical_state(current.point, dynamics.state_space()), current.inputs)));
    const Integer index = current.index + Integer(1);
    const FloatDP time(index, near, dp);
    if (time == current.time)
        throw std::overflow_error("Discrete approximate tick exceeds floating-point time precision");
    const SizeType tick_index = current.sampling_step + 1u;
    auto inputs = sampled_inputs(inclusion, _input_sampling.get(), trajectory, tick_index, time);
    auto point = with_auxiliary(dynamics, auxiliary, state, inputs);
    return {index, tick_index, time, std::move(point), std::move(inputs)};
}

auto DiscreteTimeEvolver<ApproximateTag>::orbit(
    const InitialType& initial, const TerminationType& stop) const -> OrbitType {
    return evolution_history(initial, stop).into_orbit();
}

auto DiscreteTimeEvolver<ApproximateTag>::orbit_flat(
    const InitialType& initial, const TerminationType& stop) const -> OrbitType {
    auto prepared = _prepare_initial(initial, stop);
    InitialType canonical;
    for (const auto& checkpoint: prepared)
        canonical.push_back(checkpoint.point);

    OrbitType result(canonical, this->time_domain_type());
    for (SizeType trajectory = 0u; trajectory != prepared.size(); ++trajectory) {
        auto current = std::move(prepared[trajectory]);
        while (current.index < stop) {
            current = _advance(current, trajectory);
            result.insert(current.time, current.point, trajectory);
        }
    }
    return result;
}

auto DiscreteTimeEvolver<ApproximateTag>::evolution_history(
    const InitialType& initial, const TerminationType& stop) const -> EvolutionRun {
    auto prepared = _prepare_initial(initial, stop);
    EvolutionRun run;
    run.forest.roots.reserve(prepared.size());
    for (SizeType trajectory = 0u; trajectory != prepared.size(); ++trajectory) {
        auto& root_run = run.forest.roots.emplace_back();
        EvolutionTrajectory<Checkpoint, StepResult> seed;
        seed.entries.push_back({std::move(prepared[trajectory]), std::nullopt, std::nullopt});
        EvolutionTrajectoryMetadata metadata;
        metadata.pending_entries = 1u;
        const auto root = root_run.history.create_root(std::move(seed), metadata);
        EvolutionCheckpointId id{root, 0u};
        for (;;) {
            const auto& work = root_run.history.object(id.trajectory).entries.at(id.entry).work;
            StepResult local;
            if (work.index < stop)
                local.successors.push_back(_advance(work, trajectory));
            const auto next = publish_evolution_step(root_run.history, root_run.publication_order, id, std::move(local), false);
            if (next.empty())
                break;
            id = next.front();
        }
    }
    return run;
}

auto DiscreteTimeEvolver<ApproximateTag>::evolution_history(
    const UpperBoxType& initial_box, const TerminationType& stop) const -> EvolutionRun {
    if (initial_box.dimension() != system().dimension())
        throw std::invalid_argument("Discrete approximate initial box dimension differs from the state space");
    return evolution_history(EvolutionDetail::sample_vector_field_initial_points(
                                 initial_box, system().state_space(), _configuration->sampling_counts()),
                             stop);
}

auto DiscreteTimeEvolver<ApproximateTag>::evolution_history(
    const ExactBoxType& initial_box, const TerminationType& stop) const -> EvolutionRun {
    return evolution_history(UpperBoxType(initial_box), stop);
}

auto DiscreteTimeEvolver<ApproximateTag>::EvolutionRun::project_orbit() const -> OrbitType {
    InitialType initial;
    for (const auto& tree: forest.roots) {
        const auto root = tree.history.root().value();
        initial.push_back(tree.history.object(root).entries.front().work.point);
    }
    OrbitType orbit(initial, time_domain_type());
    for (SizeType trajectory = 0u; trajectory != forest.roots.size(); ++trajectory) {
        const auto& tree = forest.roots[trajectory];
        for (const auto& id: tree.publication_order) {
            const auto& entry = tree.history.object(id.trajectory).entries.at(id.entry);
            if (!entry.result)
                throw std::logic_error("Cannot project an incomplete approximate trajectory");
            if (entry.work.index != Integer(0))
                orbit.insert(entry.work.time, entry.work.point, trajectory);
        }
    }
    return orbit;
}

OutputStream& DiscreteTimeEvolverConfiguration<ApproximateTag>::_write(OutputStream& os) const {
    return os << "DiscreteTimeEvolverConfiguration<ApproximateTag>(sampling_counts="
              << sampling_counts() << ")";
}

} // namespace Ariadne
