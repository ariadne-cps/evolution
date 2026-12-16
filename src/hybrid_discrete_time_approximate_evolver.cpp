/***************************************************************************
 *            src/hybrid_discrete_time_approximate_evolver.cpp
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

/** @file src/hybrid_discrete_time_approximate_evolver.cpp
 *  @brief Branching sampled iteration of native hybrid difference dynamics.
 */

#include "evolution/hybrid_discrete_time_approximate_evolver.hpp"

#include <algorithm>
#include <cmath>
#include <stdexcept>
#include <utility>

#include "evolution/hybrid_discrete_time_step_planner.hpp"
#include "evolution/initial_point_sampling.hpp"
#include "function/function.hpp"
#include "function/functional.hpp"
#include "system/system_function.hpp"

namespace Ariadne {
namespace {

using Evolver = HybridDiscreteTimeEvolver<ApproximateTag>;
using ApproximateHybridPath = HybridDiscreteTimeApproximatePath;
using State = Point<FloatDPApproximation>;
using Values = Vector<FloatDPApproximation>;
using Evidence = DiscreteTimePredicateEvidence;

State canonical_state(const HybridApproximatePoint& point, const RealSpace& space) {
    State state(space.dimension(), FloatDPApproximation(0, dp));
    for (SizeType i = 0u; i != space.dimension(); ++i) {
        if (!point.space().contains(space[i]))
            throw std::invalid_argument("Approximate hybrid point is missing a state variable");
        state[i] = point.point()[point.space()[space[i]]];
    }
    return state;
}

Values arguments(const State& state, const Values& inputs) {
    Values result(state.dimension() + inputs.size(), FloatDPApproximation(0, dp));
    for (SizeType i = 0u; i != state.dimension(); ++i)
        result[i] = state[i];
    for (SizeType i = 0u; i != inputs.size(); ++i)
        result[state.dimension() + i] = inputs[i];
    return result;
}

Values sample_inputs(const DiscreteTimeHybridAutomatonInterface& system,
                     const InputSamplingPolicy* policy, DiscreteLocation location,
                     SizeType trajectory, SizeType tick) {
    if (!system.has_inclusion(location))
        return Values(0u, FloatDPApproximation(0, dp));
    if (policy == nullptr)
        throw std::invalid_argument("Approximate hybrid inclusion requires an explicit input policy");
    const auto& inclusion = system.inclusion(location);
    const FloatDP time(Integer(tick), near, dp);
    const InputSamplingContext context{trajectory, tick,
                                       FloatDPApproximation(ExactDouble(time.get_d()), dp), FloatDPApproximation(1, dp)};
    const Values sample = policy->sample(inclusion.inputs(), context);
    if (sample.size() != inclusion.number_of_inputs())
        throw std::invalid_argument("Hybrid approximate input dimension mismatch");
    for (SizeType i = 0u; i != sample.size(); ++i) {
        const double x = sample[i].raw().get_d();
        if (!std::isfinite(x) ||
            x < inclusion.inputs()[i].lower_bound().get_d() ||
            x > inclusion.inputs()[i].upper_bound().get_d())
            throw std::invalid_argument("Hybrid approximate input outside declared box");
    }
    return sample;
}

HybridApproximatePoint labelled_point(
    const DiscreteTimeHybridAutomatonInterface& system,
    DiscreteLocation location, const State& state, const Values& inputs) {
    const RealSpace state_space = system.state_space(location);
    const RealSpace output_space = system.has_equation(location)
                                     ? system.equation(location).state_auxiliary_space()
                                     : system.inclusion(location).state_auxiliary_space();
    const RealSpace auxiliary_space = system.has_equation(location)
                                        ? system.equation(location).auxiliary_space()
                                        : system.inclusion(location).auxiliary_space();
    const Values aux = evaluate(system.auxiliary_function(location), arguments(state, inputs));
    State output(output_space.dimension(), FloatDPApproximation(0, dp));
    for (SizeType i = 0u; i != output_space.dimension(); ++i) {
        const RealVariable variable = output_space[i];
        output[i] = state_space.contains(variable) ? state[state_space[variable]]
                                                   : aux[auxiliary_space[variable]];
    }
    return HybridApproximatePoint(location, output_space, output);
}

// Equations use the state alone; inclusions use the same (state, input)
// argument layout as their update and auxiliary functions.
RealSpace source_argument_space(const DiscreteTimeHybridAutomatonInterface& system,
                                DiscreteLocation location) {
    return system.has_equation(location) ? system.state_space(location)
                                         : system.inclusion(location).argument_space();
}

Evidence classify(const DiscreteTimeHybridAutomatonInterface& system,
                  DiscreteLocation location, const State& state, const Values& inputs,
                  const ContinuousPredicate& predicate) {
    const auto& auxiliaries = system.has_equation(location)
                                ? system.equation(location).auxiliary_assignments()
                                : system.inclusion(location).auxiliary_assignments();
    const auto fn = make_constraint_function(source_argument_space(system, location),
                                             algebraic_sort(auxiliaries),
                                             predicate, Sign::POSITIVE);
    const Values source_arguments = arguments(state, inputs);
    if (fn.argument_size() != source_arguments.size())
        throw std::invalid_argument("Hybrid predicate argument dimension mismatch");
    const double x = evaluate(fn, source_arguments).raw().get_d();
    if (!std::isfinite(x))
        throw std::invalid_argument("Hybrid predicate produced a nonfinite numerical value");
    if (x > 0.0)
        return Evidence::TRUE;
    if (x < 0.0)
        return Evidence::FALSE;
    // Numerical equality is not a proof of strict predicate polarity.
    // Both alternatives remain possible; no arbitrary event priority.
    return Evidence::UNKNOWN;
}

List<PrimedRealAssignment> ordered_reset(
    const List<PrimedRealAssignment>& assignments,
    const RealSpace& destination) {
    List<PrimedRealAssignment> result;
    for (const RealVariable& variable: destination.variables()) {
        Bool found = false;
        for (const PrimedRealAssignment& assignment: assignments) {
            if (assignment.lhs.base() == variable) {
                result.append(assignment);
                found = true;
                break;
            }
        }
        if (!found)
            throw std::invalid_argument("Hybrid approximate reset missing destination state");
    }
    return result;
}

State apply_reset(const DiscreteTimeHybridAutomatonInterface& system,
                  DiscreteLocation location, DiscreteEvent event, const State& state,
                  const Values& inputs) {
    const auto destination = system.target(location, event);
    const auto aux_assignments = system.has_equation(location)
                                   ? system.equation(location).auxiliary_assignments()
                                   : system.inclusion(location).auxiliary_assignments();
    const auto map = make_reset_function(source_argument_space(system, location),
                                         algebraic_sort(aux_assignments),
                                         ordered_reset(system.reset_assignments(location, event), system.state_space(destination)));
    return State(evaluate(map, arguments(state, inputs)));
}

struct Frontier {
    ApproximateHybridPath path;
    Evolver::Checkpoint checkpoint;
};

} // namespace

HybridDiscreteTimeEvolver<ApproximateTag>::HybridDiscreteTimeEvolver(const SystemType& system)
    : _system(system.clone()), _configuration(std::make_shared<ConfigurationType>()),
      _input_sampling(nullptr) {}

HybridDiscreteTimeEvolver<ApproximateTag>::HybridDiscreteTimeEvolver(
    const SystemType& system, const InputSamplingPolicy& policy)
    : _system(system.clone()), _configuration(std::make_shared<ConfigurationType>()),
      _input_sampling(policy.clone()) {}

HybridDiscreteTimeEvolver<ApproximateTag>::HybridDiscreteTimeEvolver(
    const HybridDiscreteTimeEvolver& other)
    : _system(other._system->clone()),
      _configuration(std::make_shared<ConfigurationType>(*other._configuration)),
      _input_sampling(other._input_sampling ? other._input_sampling->clone() : nullptr) {}

auto HybridDiscreteTimeEvolver<ApproximateTag>::orbit(
    const InitialType& initial, const TerminationType& horizon) const -> OrbitType {
    InitialListType points(1u, initial);
    return orbit(points, horizon);
}

auto HybridDiscreteTimeEvolver<ApproximateTag>::orbit(
    const UpperBoxType& box, DiscreteLocation location,
    const TerminationType& horizon) const -> OrbitType {
    if (!system().has_mode(location))
        throw std::invalid_argument("Hybrid approximate initial location does not exist");
    return orbit(EvolutionDetail::sample_hybrid_initial_points(
                     box, location, system().state_space(location), configuration().sampling_counts()),
                 horizon);
}

auto HybridDiscreteTimeEvolver<ApproximateTag>::_prepare_initial(
    const InitialListType& initial, const TerminationType& horizon) const -> std::vector<Checkpoint> {
    if (horizon < Integer(0))
        throw std::invalid_argument("Hybrid approximate horizon must be nonnegative");
    if (initial.size() > configuration().maximum_paths())
        throw std::overflow_error("Hybrid approximate initial trajectories exceed path budget");
    std::vector<Checkpoint> prepared;
    for (SizeType i = 0u; i != initial.size(); ++i) {
        const auto location = initial[i].location();
        if (!system().has_mode(location))
            throw std::invalid_argument("Hybrid approximate initial mode does not exist");
        const State state = canonical_state(initial[i], system().state_space(location));
        const Values inputs = sample_inputs(system(), _input_sampling.get(), location, i, 0u);
        prepared.push_back({Integer(0), i, labelled_point(system(), location, state, inputs), state, inputs, std::nullopt});
    }
    return prepared;
}

HybridDiscreteTimeStepPlan HybridDiscreteTimeEvolver<ApproximateTag>::_plan(const Checkpoint& entry) const {
    const auto location = entry.point.location();
    const auto evaluator = [&](DiscreteLocation, DiscreteEvent,
                               DiscreteTimePredicateRole, const ContinuousPredicate& predicate) {
        return classify(system(), location, entry.state, entry.inputs, predicate);
    };
    return HybridDiscreteTimeStepPlanner::plan(system(), location, entry.index, evaluator);
}

auto HybridDiscreteTimeEvolver<ApproximateTag>::_advance(
    const Checkpoint& entry, const HybridDiscreteTimePlannedBranch& branch,
    SizeType path, SizeType tick) const -> Checkpoint {
    const auto location = entry.point.location();
    const State next_state = branch.kind == HybridDiscreteTimeBranchKind::TRANSITION
                               ? apply_reset(system(), location, *branch.event, entry.state, entry.inputs)
                               : State(evaluate(system().update_function(location), arguments(entry.state, entry.inputs)));
    const Values next_inputs = sample_inputs(system(), _input_sampling.get(), branch.target, path, tick);
    return {entry.index + Integer(1), path,
            labelled_point(system(), branch.target, next_state, next_inputs),
            next_state, next_inputs, branch};
}

auto HybridDiscreteTimeEvolver<ApproximateTag>::orbit(
    const InitialListType& initial, const TerminationType& horizon) const -> OrbitType {
    return evolution_history(initial, horizon).into_orbit();
}

auto HybridDiscreteTimeEvolver<ApproximateTag>::orbit_flat(
    const InitialListType& initial, const TerminationType& horizon) const -> OrbitType {
    auto prepared = _prepare_initial(initial, horizon);
    std::vector<Frontier> pending;
    for (SizeType i = 0u; i != prepared.size(); ++i) {
        pending.push_back({ApproximateHybridPath{i, {prepared[i].point}, {}, false}, std::move(prepared[i])});
    }
    OrbitType result;
    SizeType tick = 0u;
    for (Integer index = 0; index < horizon; ++index) {
        std::vector<Frontier> successors;
        for (const Frontier& entry: pending) {
            const auto plan = _plan(entry.checkpoint);
            if (plan.branches.empty()) {
                ApproximateHybridPath stopped = entry.path;
                stopped.blocked = true;
                result._paths.push_back(std::move(stopped));
                continue;
            }
            for (const auto& branch: plan.branches) {
                if (successors.size() + result._paths.size() >= configuration().maximum_paths())
                    throw std::overflow_error("Hybrid approximate branch budget exceeded");
                auto next = _advance(entry.checkpoint, branch, successors.size(), tick + 1u);
                ApproximateHybridPath path = entry.path;
                path.points.push_back(next.point);
                path.events.push_back(branch.event);
                successors.push_back({std::move(path), std::move(next)});
            }
        }
        pending = std::move(successors);
        ++tick;
    }
    for (auto& survivor: pending)
        result._paths.push_back(std::move(survivor.path));
    return result;
}

auto HybridDiscreteTimeEvolver<ApproximateTag>::evolution_history(
    const InitialType& initial, const TerminationType& horizon) const -> EvolutionRun {
    return evolution_history(InitialListType(1u, initial), horizon);
}

auto HybridDiscreteTimeEvolver<ApproximateTag>::evolution_history(
    const UpperBoxType& box, DiscreteLocation location, const TerminationType& horizon) const -> EvolutionRun {
    if (!system().has_mode(location))
        throw std::invalid_argument("Hybrid approximate initial location does not exist");
    return evolution_history(EvolutionDetail::sample_hybrid_initial_points(
                                 box, location, system().state_space(location), configuration().sampling_counts()), horizon);
}

auto HybridDiscreteTimeEvolver<ApproximateTag>::evolution_history(
    const InitialListType& initial, const TerminationType& horizon) const -> EvolutionRun {
    auto prepared = _prepare_initial(initial, horizon);
    EvolutionRun run;
    run.forest.roots.resize(prepared.size());
    std::vector<PathCheckpoint> pending;
    for (SizeType i = 0u; i != prepared.size(); ++i) {
        auto& tree = run.forest.roots[i];
        EvolutionTrajectory<Checkpoint, StepResult> seed;
        seed.entries.push_back({std::move(prepared[i]), std::nullopt, std::nullopt});
        EvolutionTrajectoryMetadata metadata;
        metadata.pending_entries = 1u;
        const auto root = tree.history.create_root(std::move(seed), metadata);
        pending.push_back({i, {root, 0u}});
    }
    // One global breadth-first frontier, not a separate scheduler per root:
    // the sampling policy's path index is assigned in global frontier order.
    SizeType tick = 0u;
    for (Integer index = 0; index < horizon; ++index) {
        std::vector<PathCheckpoint> successors;
        for (const auto& item: pending) {
            auto& tree = run.forest.roots[item.initial_index];
            const auto& work = tree.history.object(item.id.trajectory).entries.at(item.id.entry).work;
            const auto plan = _plan(work);
            StepResult local{StepKind::ADVANCE, {}};
            if (plan.branches.empty()) {
                local.kind = StepKind::BLOCKED;
                publish_evolution_step(tree.history, tree.publication_order, item.id, std::move(local), false);
                run.terminals.push_back(item);
                continue;
            }
            for (const auto& branch: plan.branches) {
                if (successors.size() + local.successors.size() + run.terminals.size() >= configuration().maximum_paths())
                    throw std::overflow_error("Hybrid approximate branch budget exceeded");
                local.successors.push_back(_advance(work, branch, successors.size() + local.successors.size(), tick + 1u));
            }
            const bool branches = local.successors.size() > 1u ||
                local.successors.front().incoming_branch->kind == HybridDiscreteTimeBranchKind::TRANSITION;
            const auto next = publish_evolution_step(tree.history, tree.publication_order, item.id, std::move(local), branches);
            for (const auto id: next)
                successors.push_back({item.initial_index, id});
        }
        pending = std::move(successors);
        ++tick;
    }
    for (const auto& item: pending) {
        auto& tree = run.forest.roots[item.initial_index];
        publish_evolution_step(tree.history, tree.publication_order, item.id, StepResult{StepKind::HORIZON, {}}, false);
        run.terminals.push_back(item);
    }
    return run;
}

auto HybridDiscreteTimeEvolver<ApproximateTag>::EvolutionRun::project_orbit() const -> OrbitType {
    OrbitType orbit;
    for (const auto& terminal: terminals) {
        const auto& history = forest.roots.at(terminal.initial_index).history;
        const auto& final_entry = history.object(terminal.id.trajectory).entries.at(terminal.id.entry);
        const auto kind = final_entry.result.value().kind;
        if (kind == StepKind::ADVANCE)
            throw std::logic_error("Cannot project a nonterminal approximate hybrid checkpoint as a complete path");
        ApproximateHybridPath path{terminal.initial_index, {}, {}, kind == StepKind::BLOCKED};
        auto id = terminal.id;
        for (;;) {
            const auto& entry = history.object(id.trajectory).entries.at(id.entry);
            path.points.push_back(entry.work.point);
            if (entry.work.incoming_branch)
                path.events.push_back(entry.work.incoming_branch->event);
            if (entry.origin) {
                id.entry = entry.origin->entry;
            } else if (const auto parent = history.parent(id.trajectory)) {
                id = {*parent, history.metadata(id.trajectory).origin.value().entry};
            } else {
                break;
            }
        }
        std::reverse(path.points.begin(), path.points.end());
        std::reverse(path.events.begin(), path.events.end());
        orbit._paths.push_back(std::move(path));
    }
    return orbit;
}

OutputStream& HybridDiscreteTimeEvolverConfiguration<ApproximateTag>::_write(OutputStream& os) const {
    return os << "HybridDiscreteTimeEvolverConfiguration<ApproximateTag>(sampling_counts="
              << sampling_counts() << ", maximum_paths=" << maximum_paths() << ")";
}

} // namespace Ariadne
