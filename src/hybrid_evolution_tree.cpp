/***************************************************************************
 *            hybrid_evolution_tree.cpp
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

/** @file src/hybrid_evolution_tree.cpp
 *  @brief Policy-driven checkpoint scheduling and history-based Orbit projection.
 */

#include "evolution/hybrid_evolution_tree.hpp"

#include <algorithm>
#include <chrono>
#include <cmath>
#include <deque>
#include <iterator>
#include <limits>
#include <map>
#include <mutex>
#include <optional>
#include <stdexcept>
#include <unordered_set>
#include <utility>

#include "evolution/enclosure_recombiner.hpp"
#include "evolution/initial_subdivision.hpp"
#include "function/formula.hpp"
#include "function/formula.tpl.hpp"
#include "logging/logging.hpp"
#include "threading/thread_manager.hpp"
#include "threading/workload.hpp"

namespace Ariadne {

BeforeAdmissionRecombinationTriggerPolicy* BeforeAdmissionRecombinationTriggerPolicy::clone() const {
    return new BeforeAdmissionRecombinationTriggerPolicy(*this);
}

bool BeforeAdmissionRecombinationTriggerPolicy::should_evaluate(
    const HybridEvolutionTree&, NodeId, HybridRecombinationEvaluationPoint point, std::size_t, HybridRecombinationQueue) const {
    return point == HybridRecombinationEvaluationPoint::BEFORE_ADMISSION;
}

AfterEachStepRecombinationTriggerPolicy* AfterEachStepRecombinationTriggerPolicy::clone() const {
    return new AfterEachStepRecombinationTriggerPolicy(*this);
}

bool AfterEachStepRecombinationTriggerPolicy::should_evaluate(
    const HybridEvolutionTree&, NodeId, HybridRecombinationEvaluationPoint point, std::size_t, HybridRecombinationQueue) const {
    return point == HybridRecombinationEvaluationPoint::AFTER_STEP;
}

EveryNStepsRecombinationTriggerPolicy::EveryNStepsRecombinationTriggerPolicy(std::size_t period)
    : _period(period) {
    if (_period == 0u)
        throw std::invalid_argument("Recombination evaluation period must be positive");
}

EveryNStepsRecombinationTriggerPolicy* EveryNStepsRecombinationTriggerPolicy::clone() const {
    return new EveryNStepsRecombinationTriggerPolicy(*this);
}

bool EveryNStepsRecombinationTriggerPolicy::should_evaluate(
    const HybridEvolutionTree&, NodeId, HybridRecombinationEvaluationPoint point,
    std::size_t completed_steps, HybridRecombinationQueue queue) const {
    return (point == HybridRecombinationEvaluationPoint::BEFORE_ADMISSION && queue == HybridRecombinationQueue::WAITING) ||
           (point == HybridRecombinationEvaluationPoint::AFTER_STEP && completed_steps % _period == 0u);
}

namespace {

// Radius diagnostics are evaluated only inside enabled logging macros.
double largest_source_radius(const List<Enclosure>& sources) {
    double radius = 0.0;
    for (const auto& source: sources)
        radius = std::max(radius, source.radius().raw().get_d());
    return radius;
}

double largest_output_radius(const EnclosureRecombinationResult& result) {
    double radius = 0.0;
    for (const auto& output: result.outputs)
        radius = std::max(radius, output.enclosure.radius().raw().get_d());
    return radius;
}

// Follow replacement provenance to retain the original successor meaning.
const HybridEvolutionCommittedSuccessor* seed_successor(const HybridEvolutionTree& tree,
                                               HybridEvolutionCheckpointId checkpoint) {
    while (!tree.metadata(checkpoint.trajectory).recombined_checkpoints.empty())
        checkpoint = tree.metadata(checkpoint.trajectory).recombined_checkpoints.front();
    const auto& metadata = tree.metadata(checkpoint.trajectory);
    const auto parent = tree.parent(checkpoint.trajectory);
    if (checkpoint.entry != 0u || !metadata.origin || !parent)
        return nullptr;
    return &tree.object(*parent).entries.at(metadata.origin->entry).result.value().successors.at(metadata.origin->successor);
}

bool compatible_scope(const HybridEvolutionTree& tree, HybridEvolutionCheckpointId first,
                      HybridEvolutionCheckpointId next, HybridRecombinationScope scope) {
    if (scope == HybridRecombinationScope::ANY)
        return true;
    if (first.entry != 0u || next.entry != 0u ||
        tree.parent(first.trajectory) != tree.parent(next.trajectory))
        return false;
    const auto* a = seed_successor(tree, first);
    const auto* b = seed_successor(tree, next);
    return a && b && a->kind == b->kind && a->event == b->event && a->event_kind == b->event_kind;
}

// Same numerical and discrete meaning is required for future work. A
// validated recombiner combines the clock as part of the continuous set;
// overlapping time bounds are an additional conservative scheduler filter.
bool compatible_checkpoints(const HybridEvolutionTree& tree,
                            HybridEvolutionCheckpointId first,
                            HybridEvolutionCheckpointId next,
                            bool require_time_overlap = true) {
    const auto& a = tree.object(first.trajectory).entries.at(first.entry).work;
    const auto& b = tree.object(next.trajectory).entries.at(next.entry).work;
    const auto ta = a.enclosure.time_range();
    const auto tb = b.enclosure.time_range();
    if (require_time_overlap &&
        (ta.lower_bound().raw().get_d() > tb.upper_bound().raw().get_d() ||
         tb.lower_bound().raw().get_d() > ta.upper_bound().raw().get_d()))
        return false;
    return a.phase == b.phase &&
           a.enclosure.location() == b.enclosure.location() &&
           a.enclosure.state_space() == b.enclosure.state_space() &&
           a.enclosure.auxiliary_space() == b.enclosure.auxiliary_space() &&
           a.enclosure.previous_events() == b.enclosure.previous_events() &&
           a.enclosure.continuous_set().has_constant_parameter_binding() == b.enclosure.continuous_set().has_constant_parameter_binding() &&
           a.enclosure.continuous_set().constant_parameter_space() == b.enclosure.continuous_set().constant_parameter_space() &&
           a.enclosure.continuous_set().auxiliary_arguments() == b.enclosure.continuous_set().auxiliary_arguments() &&
           a.enclosure.continuous_set().auxiliary_parameter_count() == b.enclosure.continuous_set().auxiliary_parameter_count() &&
           identical(make_formula(a.enclosure.continuous_set().auxiliary_mapping()),
                     make_formula(b.enclosure.continuous_set().auxiliary_mapping()));
}

} // namespace

AllCompatibleRecombinationPolicy::AllCompatibleRecombinationPolicy(HybridRecombinationScope scope)
    : _scope(scope) {}

AllCompatibleRecombinationPolicy*
    AllCompatibleRecombinationPolicy::clone() const {
    return new AllCompatibleRecombinationPolicy(*this);
}

std::vector<std::vector<HybridEvolutionCheckpointId>>
    AllCompatibleRecombinationPolicy::select(
        const HybridEvolutionTree& tree, const std::vector<CheckpointId>& pending) const {
    std::vector<std::vector<CheckpointId>> groups;
    for (const auto checkpoint: pending) {
        const auto group = std::find_if(groups.begin(), groups.end(), [&](const auto& candidates) {
            return compatible_scope(tree, candidates.front(), checkpoint, _scope) &&
                   compatible_checkpoints(tree, candidates.front(), checkpoint, false);
        });
        if (group == groups.end())
            groups.push_back({checkpoint});
        else
            group->push_back(checkpoint);
    }
    groups.erase(std::remove_if(groups.begin(), groups.end(), [](const auto& group) {
                     return group.size() < 2u;
                 }),
                 groups.end());
    return groups;
}

ParentCheckpointAdmissionPolicy* ParentCheckpointAdmissionPolicy::clone() const {
    return new ParentCheckpointAdmissionPolicy(*this);
}

bool ParentCheckpointAdmissionPolicy::admit_successor(
    const HybridEvolutionWorkItem&, const HybridEvolutionSuccessor& successor, bool derived) const {
    return !derived || successor.kind != HybridEvolutionSuccessorKind::TRANSITION;
}

std::vector<HybridEvolutionCheckpointId> ParentCheckpointAdmissionPolicy::select_next(
    const HybridEvolutionTree& tree, const std::vector<CheckpointId>& waiting, bool) const {
    std::vector<CheckpointId> selected;
    for (const auto checkpoint: waiting) {
        bool eligible = true;
        std::vector<CheckpointId> sources{checkpoint};
        while (!sources.empty() && eligible) {
            const auto source = sources.back();
            sources.pop_back();
            const auto& provenance = tree.metadata(source.trajectory).recombined_checkpoints;
            if (!provenance.empty()) {
                sources.insert(sources.end(), provenance.begin(), provenance.end());
                continue;
            }
            const auto parent = tree.parent(source.trajectory);
            if (!parent)
                throw std::logic_error("Waiting descendant has no parent");
            eligible = tree.metadata(*parent).complete;
        }
        if (eligible)
            selected.push_back(checkpoint);
    }
    return selected;
}

ImmediateCheckpointAdmissionPolicy* ImmediateCheckpointAdmissionPolicy::clone() const {
    return new ImmediateCheckpointAdmissionPolicy(*this);
}

bool ImmediateCheckpointAdmissionPolicy::admit_successor(
    const HybridEvolutionWorkItem&, const HybridEvolutionSuccessor&, bool) const { return true; }

std::vector<HybridEvolutionCheckpointId> ImmediateCheckpointAdmissionPolicy::select_next(
    const HybridEvolutionTree&, const std::vector<CheckpointId>& waiting, bool) const { return waiting; }

LocationCheckpointAdmissionPolicy* LocationCheckpointAdmissionPolicy::clone() const {
    return new LocationCheckpointAdmissionPolicy(*this);
}

bool LocationCheckpointAdmissionPolicy::admit_successor(
    const HybridEvolutionWorkItem& producer, const HybridEvolutionSuccessor& successor, bool) const {
    return successor.kind != HybridEvolutionSuccessorKind::TRANSITION &&
           successor.work.enclosure.location() == producer.enclosure.location();
}

std::vector<HybridEvolutionCheckpointId> LocationCheckpointAdmissionPolicy::select_next(
    const HybridEvolutionTree& tree, const std::vector<CheckpointId>& waiting, bool batch_complete) const {
    std::vector<CheckpointId> selected;
    if (!batch_complete)
        return selected;
    if (waiting.empty())
        return selected;
    const auto location = tree.object(waiting.front().trajectory).entries.at(waiting.front().entry).work.enclosure.location();
    for (const auto checkpoint: waiting)
        if (tree.object(checkpoint.trajectory).entries.at(checkpoint.entry).work.enclosure.location() == location)
            selected.push_back(checkpoint);
    return selected;
}

NoRecombinationPolicy* NoRecombinationPolicy::clone() const {
    return new NoRecombinationPolicy(*this);
}

std::vector<std::vector<HybridEvolutionCheckpointId>>
    NoRecombinationPolicy::select(
        const HybridEvolutionTree&, const std::vector<CheckpointId>&) const {
    return {};
}

WindowRecombinationPolicy::WindowRecombinationPolicy(
    std::size_t max_group_size, double max_time_spread, HybridRecombinationScope scope)
    : _max_group_size(max_group_size), _max_time_spread(max_time_spread), _scope(scope) {
    if (_max_group_size < 2u || !std::isfinite(_max_time_spread) || _max_time_spread < 0.0)
        throw std::invalid_argument("Window recombination requires group size >= 2 and finite nonnegative time spread");
}

WindowRecombinationPolicy* WindowRecombinationPolicy::clone() const {
    return new WindowRecombinationPolicy(*this);
}

std::vector<std::vector<HybridEvolutionCheckpointId>>
    WindowRecombinationPolicy::select(
        const HybridEvolutionTree& tree, const std::vector<CheckpointId>& pending) const {
    std::vector<std::vector<CheckpointId>> groups;
    std::vector<bool> used(pending.size(), false);
    for (std::size_t first = 0; first != pending.size(); ++first) {
        if (used[first])
            continue;
        const auto& initial = tree.object(pending[first].trajectory).entries.at(pending[first].entry).work.enclosure;
        const auto interval = initial.time_range();
        double lower = interval.lower_bound().raw().get_d();
        double upper = interval.upper_bound().raw().get_d();
        if (!std::isfinite(lower) || !std::isfinite(upper) || upper - lower > _max_time_spread)
            continue;
        std::vector<CheckpointId> group{pending[first]};
        for (std::size_t next = first + 1; next != pending.size() && group.size() < _max_group_size; ++next) {
            if (used[next])
                continue;
            if (_scope == HybridRecombinationScope::SIBLINGS &&
                tree.parent(pending[first].trajectory) != tree.parent(pending[next].trajectory))
                continue;
            if (!compatible_scope(tree, pending[first], pending[next], _scope) ||
                !compatible_checkpoints(tree, pending[first], pending[next], requires_time_overlap())) {
                if (_scope == HybridRecombinationScope::SIBLINGS)
                    break;
                continue;
            }
            const auto time = tree.object(pending[next].trajectory).entries.at(pending[next].entry).work.enclosure.time_range();
            const double candidate_lower = time.lower_bound().raw().get_d();
            const double candidate_upper = time.upper_bound().raw().get_d();
            if (!std::isfinite(candidate_lower) || !std::isfinite(candidate_upper) ||
                std::max(upper, candidate_upper) - std::min(lower, candidate_lower) > _max_time_spread) {
                if (_scope == HybridRecombinationScope::SIBLINGS)
                    break;
                continue;
            }
            lower = std::min(lower, candidate_lower);
            upper = std::max(upper, candidate_upper);
            group.push_back(pending[next]);
            used[next] = true;
        }
        if (group.size() >= 2u) {
            used[first] = true;
            groups.push_back(std::move(group));
        }
    }
    return groups;
}

ProximityRecombinationPolicy::ProximityRecombinationPolicy(
    double maximum_center_distance, std::size_t max_group_size,
    std::optional<double> maximum_enclosure_radius, const Scalings& scalings)
    : _maximum_center_distance(maximum_center_distance), _max_group_size(max_group_size),
      _maximum_enclosure_radius(maximum_enclosure_radius), _scalings(scalings) {
    if (!std::isfinite(maximum_center_distance) || maximum_center_distance <= 0.0 ||
        max_group_size < 2u ||
        (maximum_enclosure_radius &&
         (!std::isfinite(*maximum_enclosure_radius) || *maximum_enclosure_radius < 0.0)))
        throw std::invalid_argument("Proximity recombination requires positive finite distance, group size >= 2 and finite nonnegative radius");
}

ProximityRecombinationPolicy* ProximityRecombinationPolicy::clone() const {
    return new ProximityRecombinationPolicy(*this);
}

std::vector<std::vector<HybridEvolutionCheckpointId>>
    ProximityRecombinationPolicy::select(
        const HybridEvolutionTree& tree, const std::vector<CheckpointId>& pending) const {
    struct Geometry {
        CheckpointId checkpoint;
        std::vector<double> center, lower, upper;
    };
    std::vector<Geometry> geometry;
    std::map<std::size_t, std::vector<std::size_t>> indices;
    for (const auto checkpoint: pending) {
        if (checkpoint.entry == 0u && !tree.metadata(checkpoint.trajectory).recombined_checkpoints.empty())
            continue;
        const auto& enclosure = tree.object(checkpoint.trajectory).entries.at(checkpoint.entry).work.enclosure;
        const auto& continuous = enclosure.continuous_set();
        const auto space = enclosure.state_space();
        const auto bounds = apply(enclosure.state_function(), continuous.reduced_domain());
        Geometry item{checkpoint, {}, {}, {}};
        bool valid = bounds.dimension() != 0u;
        for (SizeType axis = 0; axis != bounds.dimension(); ++axis) {
            const double scale = _scalings.scaling(space[axis]).get_d();
            if (!std::isfinite(scale) || scale <= 0.0)
                throw std::invalid_argument("Proximity recombination requires positive finite coordinate scales");
            const double lower = bounds[axis].lower_bound().raw().get_d();
            const double upper = bounds[axis].upper_bound().raw().get_d();
            const double center = (lower / 2.0 + upper / 2.0) / scale;
            valid = valid && std::isfinite(lower) && std::isfinite(upper) &&
                    std::isfinite(center) && lower <= upper &&
                    (!_maximum_enclosure_radius || upper / 2.0 - lower / 2.0 <= *_maximum_enclosure_radius);
            item.center.push_back(center);
            item.lower.push_back(lower);
            item.upper.push_back(upper);
        }
        if (valid) {
            indices[item.center.size()].push_back(geometry.size());
            geometry.push_back(std::move(item));
        }
    }

    std::vector<std::vector<CheckpointId>> groups;
    std::vector<bool> used(geometry.size(), false);
    for (auto& [dimension, index]: indices) {
        std::vector<std::size_t> available(index.size());
        // The median layout is a balanced k-d tree. Range queries avoid scanning
        // an entire dispersed frontier for every small recombination group.
        const auto build = [&](auto&& self, std::size_t first, std::size_t last, std::size_t depth) -> void {
            if (first == last)
                return;
            const auto middle = first + (last - first) / 2u;
            available[middle] = last - first;
            const auto axis = depth % dimension;
            std::nth_element(std::next(index.begin(), static_cast<std::ptrdiff_t>(first)),
                             std::next(index.begin(), static_cast<std::ptrdiff_t>(middle)),
                             std::next(index.begin(), static_cast<std::ptrdiff_t>(last)),
                             [&](auto a, auto b) {
                                 if (geometry[a].center[axis] != geometry[b].center[axis])
                                     return geometry[a].center[axis] < geometry[b].center[axis];
                                 return a < b;
                             });
            self(self, first, middle, depth + 1u);
            self(self, middle + 1u, last, depth + 1u);
        };
        build(build, 0u, index.size(), 0u);
        // Remove selected points from subtree counts, so dense frontiers do not
        // repeatedly search already consumed groups from the root of the index.
        const auto consume = [&](auto&& self, std::size_t point, std::size_t first,
                                 std::size_t last, std::size_t depth) -> void {
            const auto middle = first + (last - first) / 2u;
            --available[middle];
            if (index[middle] == point)
                return;
            const auto axis = depth % dimension;
            const auto a = geometry[point].center[axis];
            const auto b = geometry[index[middle]].center[axis];
            if (a < b || (a == b && point < index[middle]))
                self(self, point, first, middle, depth + 1u);
            else
                self(self, point, middle + 1u, last, depth + 1u);
        };
        // Seed order follows the supplied pending order, independent of index layout.
        auto seeds = index;
        std::sort(seeds.begin(), seeds.end());
        for (const auto seed_index: seeds) {
            if (used[seed_index])
                continue;
            const auto& seed_geometry = geometry[seed_index];
            std::vector<CheckpointId> group{seed_geometry.checkpoint};
            auto center_lower = seed_geometry.center;
            auto center_upper = seed_geometry.center;
            auto lower = seed_geometry.lower;
            auto upper = seed_geometry.upper;
            used[seed_index] = true;
            consume(consume, seed_index, 0u, index.size(), 0u);
            const auto visit = [&](auto&& self, std::size_t first, std::size_t last, std::size_t depth) -> void {
                if (first == last || group.size() == _max_group_size)
                    return;
                const auto middle = first + (last - first) / 2u;
                if (available[middle] == 0u)
                    return;
                const auto candidate_index = index[middle];
                const auto& candidate = geometry[candidate_index];
                bool nearby = !used[candidate_index];
                for (std::size_t axis = 0; nearby && axis != dimension; ++axis) {
                    nearby = std::max(center_upper[axis], candidate.center[axis]) -
                                     std::min(center_lower[axis], candidate.center[axis]) <=
                                 _maximum_center_distance &&
                             (!_maximum_enclosure_radius ||
                              std::max(upper[axis], candidate.upper[axis]) / 2.0 -
                                      std::min(lower[axis], candidate.lower[axis]) / 2.0 <=
                                  *_maximum_enclosure_radius);
                }
                if (nearby && compatible_checkpoints(tree, group.front(), candidate.checkpoint, false)) {
                    group.push_back(candidate.checkpoint);
                    used[candidate_index] = true;
                    consume(consume, candidate_index, 0u, index.size(), 0u);
                    for (std::size_t axis = 0; axis != dimension; ++axis) {
                        center_lower[axis] = std::min(center_lower[axis], candidate.center[axis]);
                        center_upper[axis] = std::max(center_upper[axis], candidate.center[axis]);
                        lower[axis] = std::min(lower[axis], candidate.lower[axis]);
                        upper[axis] = std::max(upper[axis], candidate.upper[axis]);
                    }
                }
                const auto axis = depth % dimension;
                if (candidate.center[axis] >= center_upper[axis] - _maximum_center_distance)
                    self(self, first, middle, depth + 1u);
                if (candidate.center[axis] <= center_lower[axis] + _maximum_center_distance)
                    self(self, middle + 1u, last, depth + 1u);
            };
            visit(visit, 0u, index.size(), 0u);
            if (group.size() >= 2u)
                groups.push_back(std::move(group));
        }
    }
    return groups;
}

ImmediateCheckpointDispatchPolicy* ImmediateCheckpointDispatchPolicy::clone() const {
    return new ImmediateCheckpointDispatchPolicy(*this);
}

bool ImmediateCheckpointDispatchPolicy::should_defer(
    const HybridEvolutionTree&, CheckpointId, const std::vector<CheckpointId>&,
    std::size_t) const {
    return false;
}

BoundedTimeLagCheckpointDispatchPolicy::BoundedTimeLagCheckpointDispatchPolicy(
    std::size_t max_deferrals, double max_time_lag)
    : _max_deferrals(max_deferrals), _max_time_lag(max_time_lag) {
    if (!std::isfinite(_max_time_lag) || _max_time_lag < 0.0)
        throw std::invalid_argument("Checkpoint dispatch requires a finite nonnegative time lag");
}

BoundedTimeLagCheckpointDispatchPolicy* BoundedTimeLagCheckpointDispatchPolicy::clone() const {
    return new BoundedTimeLagCheckpointDispatchPolicy(*this);
}

bool BoundedTimeLagCheckpointDispatchPolicy::should_defer(
    const HybridEvolutionTree& tree, CheckpointId candidate,
    const std::vector<CheckpointId>& others, std::size_t previous_deferrals) const {
    if (previous_deferrals >= _max_deferrals)
        return false;
    const auto candidate_time = tree.object(candidate.trajectory).entries.at(candidate.entry).work.enclosure.time_range();
    const double candidate_lower = candidate_time.lower_bound().raw().get_d();
    if (!std::isfinite(candidate_lower))
        return false;
    for (const auto other: others) {
        if (other.trajectory == candidate.trajectory)
            continue;
        const auto other_time = tree.object(other.trajectory).entries.at(other.entry).work.enclosure.time_range();
        const double other_lower = other_time.lower_bound().raw().get_d();
        if (std::isfinite(other_lower) && other_lower < candidate_lower &&
            candidate_lower - other_lower <= _max_time_lag)
            return true;
    }
    return false;
}

AcceptAllRecombinationsPolicy* AcceptAllRecombinationsPolicy::clone() const {
    return new AcceptAllRecombinationsPolicy(*this);
}

bool AcceptAllRecombinationsPolicy::accept(
    const HybridEvolutionTree&, const std::vector<CheckpointId>&,
    const EnclosureRecombinationResult&) const {
    return true;
}

RadiusTrendRecombinationAcceptancePolicy::RadiusTrendRecombinationAcceptancePolicy(
    double max_output_amplification, double max_continuation_growth)
    : _max_output_amplification(max_output_amplification),
      _max_continuation_growth(max_continuation_growth) {
    if (!std::isfinite(_max_output_amplification) || _max_output_amplification <= 0.0 ||
        !std::isfinite(_max_continuation_growth) || _max_continuation_growth <= 0.0)
        throw std::invalid_argument("Radius-trend merge limits must be finite and strictly positive");
}

RadiusTrendRecombinationAcceptancePolicy* RadiusTrendRecombinationAcceptancePolicy::clone() const {
    return new RadiusTrendRecombinationAcceptancePolicy(*this);
}

bool RadiusTrendRecombinationAcceptancePolicy::accept(
    const HybridEvolutionTree& tree, const std::vector<CheckpointId>& sources,
    const EnclosureRecombinationResult& result) const {
    if (sources.empty() || result.outputs.empty())
        return false;
    double maximum_input_radius = 0.0;
    for (const auto source: sources) {
        const auto& entries = tree.object(source.trajectory).entries;
        const auto& checkpoint = entries.at(source.entry);
        if (!checkpoint.origin || checkpoint.work.phase != HybridEvolutionPhase::EVOLVE_CONTINUOUSLY)
            return false;
        const auto& predecessor = entries.at(checkpoint.origin->entry);
        if (!predecessor.result ||
            predecessor.result->successors.at(checkpoint.origin->successor).kind !=
                HybridEvolutionSuccessorKind::CONTINUATION)
            return false;
        const auto previous_time = predecessor.work.enclosure.time_range();
        const auto current_time = checkpoint.work.enclosure.time_range();
        if (!(current_time.lower_bound().raw().get_d() >
              previous_time.lower_bound().raw().get_d()))
            return false;
        const double previous_radius = predecessor.work.enclosure.continuous_set().radius().raw().get_d();
        const double current_radius = checkpoint.work.enclosure.continuous_set().radius().raw().get_d();
        if (!std::isfinite(previous_radius) || !std::isfinite(current_radius) ||
            current_radius > _max_continuation_growth * previous_radius)
            return false;
        maximum_input_radius = std::max(maximum_input_radius, current_radius);
    }
    for (const auto& output: result.outputs) {
        const double radius = output.enclosure.radius().raw().get_d();
        if (!std::isfinite(radius) ||
            radius > _max_output_amplification * maximum_input_radius)
            return false;
    }
    return true;
}

/** @brief Run state, kept out of the installed backend class's representation. */
class TreeHybridEvolutionBackend::Impl {
  public:
    std::shared_ptr<HybridEvolutionTree> history_owner = std::make_shared<HybridEvolutionTree>();
    HybridEvolutionTree& history = *history_owner;
    HybridEvolutionStatistics statistics;
    HybridEvolutionProgressTracker progress_tracker;
    mutable std::mutex schedule_mutex;
    std::unique_ptr<const HybridRecombinationGroupingPolicy> grouping_policy;
    std::unique_ptr<const HybridCheckpointDispatchPolicy> dispatch_policy;
    std::unique_ptr<const HybridRecombinationAcceptancePolicy> acceptance_policy;
    std::unique_ptr<const HybridCheckpointAdmissionPolicy> admission;
    std::unique_ptr<const HybridRecombinationTriggerPolicy> trigger;
    std::size_t global_steps = 0u;
    SizeType initial_subdivision_depth = 0u;
    std::unique_ptr<const EnclosureRecombinerInterface> recombiner;
    EnclosureRecombinationContext context;
    Semantics semantics = Semantics::LOWER;
    Semantics orbit_semantics = Semantics::NONE;
    Bool started = false;
    Bool complete = false;
    Bool released = false;

    /** @brief Initialize checkpoint history and independent scheduling policies. */
    explicit Impl(const HybridEnclosure& initial,
                  const HybridCheckpointAdmissionPolicy& admission_policy,
                  const HybridRecombinationGroupingPolicy& grouping,
                  const HybridRecombinationTriggerPolicy& timing,
                  const EnclosureRecombinerInterface& method,
                  const EnclosureRecombinationContext& limits,
                  const HybridCheckpointDispatchPolicy& dispatch,
                  const HybridRecombinationAcceptancePolicy& acceptance)
        : grouping_policy(grouping.clone()), dispatch_policy(dispatch.clone()),
          acceptance_policy(acceptance.clone()),
          admission(admission_policy.clone()), trigger(timing.clone()),
          recombiner(method.clone()), context(limits) {
        if (grouping.enables_recombination() && !acceptance.supports_queue(admission->recombination_queue()))
            throw std::invalid_argument("Merge acceptance policy does not support the admission policy pending queue");
        HybridEvolutionTrajectory trajectory;
        trajectory.entries.push_back({
            {initial, HybridEvolutionPhase::PROCESS_STARTING_EVENTS},
            std::nullopt,
            std::nullopt
        });
        HybridEvolutionTrajectoryMetadata metadata;
        metadata.pending_entries = 1u;
        history.create_root(std::move(trajectory), std::move(metadata));
        progress_tracker.add_pending(initial);
    }

    /** @brief Partition initial admission before starting any scheduler workers.
     *  @details No numerical callback or event decision occurs here. The original
     *  root is retained, and only the admitted leaves are pending numerical work.
     *  Admission creates only canonical destination checkpoints and ordered
     *  successor edges, without reach/intermediate/final output.
     */
    std::deque<HybridEvolutionCheckpointId> admit_initial() {
        // progress() may be observed externally even before workers start.
        std::lock_guard<std::mutex> lock(schedule_mutex);
        const auto root = history.root().value();
        if (initial_subdivision_depth != 0u &&
            !history.object(root).entries.front().work.enclosure.previous_events().empty())
            throw std::invalid_argument("Initial subdivision cannot partition an enclosure with prior events");
        std::deque<HybridEvolutionCheckpointId> admitted;
        std::vector<std::pair<HybridEvolutionCheckpointId, SizeType>> pending{{{root, 0u}, initial_subdivision_depth}};
        while (!pending.empty()) {
            const auto [id, remaining] = pending.back();
            pending.pop_back();
            if (remaining != 0u) {
                const auto& source = history.object(id.trajectory).entries.at(id.entry).work.enclosure;
                auto pieces = EvolutionDetail::initial_subdivision_pieces(source,
                    [](const HybridEnclosure& enclosure) -> const Enclosure& { return enclosure.continuous_set(); });
                if (pieces) {
                    HybridEvolutionCommittedResult local;
                    local.successors.reserve(pieces->size());
                    if (pieces->empty())
                        local.stop_reason = HybridEvolutionStopReason::EMPTY;
                    progress_tracker.remove_pending(source);
                    std::vector<HybridEvolutionCheckpointId> next;
                    for (auto& piece: *pieces) {
                        HybridEvolutionWorkItem work{std::move(piece), HybridEvolutionPhase::PROCESS_STARTING_EVENTS};
                        HybridEvolutionTrajectory child;
                        child.entries.push_back({std::move(work), std::nullopt, std::nullopt});
                        HybridEvolutionTrajectoryMetadata metadata;
                        metadata.origin = HybridEvolutionEntryOrigin{id.entry, next.size()};
                        metadata.pending_entries = 1u;
                        const auto node = history.add_child(id.trajectory, std::move(child), std::move(metadata));
                        next.push_back({node, 0u});
                        local.successors.push_back({next.back(), HybridEvolutionSuccessorKind::INITIAL_SUBDIVISION,
                                                    std::nullopt, std::nullopt, std::nullopt});
                        progress_tracker.add_pending(history.object(node).entries.front().work.enclosure);
                    }
                    history.object(id.trajectory).entries.at(id.entry).result.emplace(std::move(local));
                    auto& metadata = history.metadata(id.trajectory);
                    metadata.pending_entries = 0u;
                    metadata.complete = true;
                    metadata.whole_trajectory = false;
                    for (auto it = next.rbegin(); it != next.rend(); ++it)
                        pending.emplace_back(*it, remaining - 1u);
                    continue;
                }
            }
            admitted.push_back(id);
        }
        return admitted;
    }

    /** @brief Classify successors using explicit provenance and whole-source evidence. */
    static Bool derives_trajectory(const HybridEvolutionSuccessor& successor, std::size_t successor_count, Bool whole_trajectory) {
        switch (successor.kind) {
            case HybridEvolutionSuccessorKind::TRANSITION:
                return !(whole_trajectory && successor_count == 1 &&
                         successor.resolution == HybridEvolutionTransitionResolution::FULL_SOURCE &&
                         (successor.event_kind == EventKind::URGENT || successor.event_kind == EventKind::IMPACT));
            case HybridEvolutionSuccessorKind::CONTINUATION:
            case HybridEvolutionSuccessorKind::RECONDITIONING:
                return false;
            default:
                throw std::invalid_argument("Unknown hybrid evolution successor kind");
        }
    }

    /** @brief Count valid contributions without maintaining a second authoritative Orbit. */
    Void count(const HybridEvolutionStepResult& result) {
        for (const auto& contribution: result.contributions) {
            switch (contribution.kind) {
                case HybridEvolutionSetKind::REACH:
                    ++statistics.reach;
                    break;
                case HybridEvolutionSetKind::INTERMEDIATE:
                    ++statistics.intermediate;
                    break;
                case HybridEvolutionSetKind::FINAL:
                    ++statistics.final;
                    break;
                default:
                    throw std::invalid_argument("Unknown hybrid evolution contribution kind");
            }
        }
    }

    /** @brief Find the closest existing common ancestor for a multi-branch replacement. */
    HybridEvolutionTree::NodeId common_ancestor(
        const std::vector<HybridEvolutionCheckpointId>& sources) const {
        const auto first = sources.front().trajectory;
        std::vector<HybridEvolutionTree::NodeId> candidates{first};
        const auto ancestors = history.ancestors(first);
        candidates.insert(candidates.end(), ancestors.begin(), ancestors.end());
        for (const auto candidate: candidates) {
            bool shared = true;
            for (const auto source: sources) {
                if (source.trajectory == candidate)
                    continue;
                const auto parents = history.ancestors(source.trajectory);
                if (std::find(parents.begin(), parents.end(), candidate) == parents.end()) {
                    shared = false;
                    break;
                }
            }
            if (shared)
                return candidate;
        }
        throw std::logic_error("Checkpoints have no common genealogy root");
    }

    /** @brief Recombine compatible pending checkpoints from any part of the tree.
     *  A processed entry is never replaced; all selected source IDs remain in
     *  append-only history with their original result-less checkpoint records.
     */
    Void schedule_recombination(std::deque<HybridEvolutionCheckpointId>& ready) {
        LOGGING_SCOPE_CREATE;
        if (!grouping_policy->enables_recombination())
            return;
        std::vector<HybridEvolutionCheckpointId> pending;
        for (const auto checkpoint: ready) {
            const auto& trajectory = history.object(checkpoint.trajectory);
            if (trajectory.entries.at(checkpoint.entry).result)
                continue;
            if (std::find(trajectory.retired_entries.begin(), trajectory.retired_entries.end(),
                          checkpoint.entry) == trajectory.retired_entries.end())
                pending.push_back(checkpoint);
        }
        if (pending.size() < 2u)
            return;
        LOGGING_PRINTLN("RECOMBINE inspect"
                        << " progress=" << 100.0 * progress_tracker.snapshot().completion_rate()
                        << " pending=" << pending.size()
                        << " queue=" << (admission->recombination_queue() == HybridRecombinationQueue::READY ? "ready" : "waiting"));
        const auto groups = grouping_policy->select(history, pending);
        if (groups.empty()) {
            LOGGING_PRINTLN("RECOMBINE skipped: no compatible groups");
            return;
        }
        std::unordered_set<const HybridEvolutionEntry*> pending_entries;
        pending_entries.reserve(pending.size());
        for (const auto checkpoint: pending)
            pending_entries.insert(&history.object(checkpoint.trajectory).entries.at(checkpoint.entry));
        std::unordered_set<const HybridEvolutionEntry*> selected;
        for (const auto& group: groups) {
            if (group.size() < 2u)
                throw std::logic_error("Grouping policy selected fewer than two checkpoints");
            for (const auto checkpoint: group) {
                if (!history.contains(checkpoint.trajectory) ||
                    checkpoint.entry >= history.object(checkpoint.trajectory).entries.size())
                    throw std::logic_error("Grouping policy selected unknown checkpoint");
                const auto* entry = &history.object(checkpoint.trajectory).entries.at(checkpoint.entry);
                if (!pending_entries.contains(entry) || !selected.insert(entry).second)
                    throw std::logic_error("Grouping policy selected unknown or overlapping checkpoint");
                if (checkpoint != group.front() &&
                    !compatible_checkpoints(history, group.front(), checkpoint,
                                            grouping_policy->requires_time_overlap()))
                    throw std::logic_error("Grouping policy selected incompatible checkpoints");
            }
        }
        for (const auto& group: groups) {
            // A merged enclosure may produce physical event alternatives at
            // the same time. Do not immediately recombine those ready sources:
            // require strictly positive progress since their previous merge.
            // Held replacements cannot execute before admission; they may
            // absorb later arrivals without advancing physical time.
            bool progressed = true;
            double merge_time = -std::numeric_limits<double>::infinity();
            double earliest_time = std::numeric_limits<double>::infinity();
            SizeType max_parameters = 0u;
            for (const auto checkpoint: group) {
                const auto& source_metadata = history.metadata(checkpoint.trajectory);
                const auto time = history.object(checkpoint.trajectory).entries.at(checkpoint.entry).work.enclosure.time_range();
                const double lower = time.lower_bound().raw().get_d();
                const double upper = time.upper_bound().raw().get_d();
                if (!std::isfinite(lower) || !std::isfinite(upper) ||
                    (admission->recombination_queue() == HybridRecombinationQueue::READY &&
                     source_metadata.recombination_time_barrier &&
                     !(lower > *source_metadata.recombination_time_barrier)))
                    progressed = false;
                merge_time = std::max(merge_time, upper);
                earliest_time = std::min(earliest_time, lower);
                max_parameters = std::max(max_parameters,
                                          history.object(checkpoint.trajectory).entries.at(checkpoint.entry).work.enclosure.number_of_parameters());
            }
            if (!progressed) {
                LOGGING_PRINTLN("RECOMBINE skipped: no time progress"
                                << " sources=" << group.size());
                continue;
            }
            List<Enclosure> sources;
            for (const auto checkpoint: group)
                sources.append(history.object(checkpoint.trajectory).entries.at(checkpoint.entry).work.enclosure.continuous_set());
            const auto location = history.object(group.front().trajectory).entries.at(group.front().entry).work.enclosure.location();
            const auto source_time = history.object(group.front().trajectory).entries.at(group.front().entry).work.enclosure.time_range();
            LOGGING_PRINTLN("RECOMBINE begin"
                            << " progress=" << 100.0 * progress_tracker.snapshot().completion_rate()
                            << " location=" << location
                            << " sources=" << group.size()
                            << " time=[" << earliest_time << "," << merge_time << "]"
                            << " max_parameters=" << max_parameters);
            const auto merge_start = std::chrono::steady_clock::now();
            EnclosureRecombinationResult result;
            try {
                result = recombiner->recombine(sources, context);
            } catch (...) {
                LOGGING_PRINTLN("RECOMBINE failed"
                                << " location=" << location
                                << " sources=" << group.size()
                                << " elapsed_seconds=" << std::chrono::duration<double>(std::chrono::steady_clock::now() - merge_start).count());
                throw;
            }
            const double elapsed_seconds = std::chrono::duration<double>(std::chrono::steady_clock::now() - merge_start).count();
            if (result.outputs.empty() || result.outputs.size() >= group.size() ||
                !result.discarded_sources.empty() || !result.radius_limit_satisfied) {
                LOGGING_PRINTLN("RECOMBINE rejected"
                                << " sources=" << group.size()
                                << " outputs=" << result.outputs.size()
                                << " discarded=" << result.discarded_sources.size()
                                << " radius_ok=" << result.radius_limit_satisfied
                                << " elapsed_seconds=" << elapsed_seconds);
                continue;
            }
            std::vector<bool> represented(group.size(), false);
            bool full_coverage = true;
            for (const auto& output: result.outputs) {
                if (output.source_indices.empty())
                    full_coverage = false;
                for (const auto index: output.source_indices) {
                    if (index >= group.size()) {
                        full_coverage = false;
                    } else {
                        represented[index] = true;
                    }
                }
            }
            if (!full_coverage ||
                !std::all_of(represented.begin(), represented.end(), [](bool covered) { return covered; })) {
                LOGGING_PRINTLN("RECOMBINE rejected: incomplete provenance"
                                << " sources=" << group.size() << " outputs=" << result.outputs.size()
                                << " elapsed_seconds=" << elapsed_seconds);
                continue;
            }
            if (!acceptance_policy->accept(history, group, result)) {
                LOGGING_PRINTLN("RECOMBINE rejected: quality gate"
                                << " sources=" << group.size() << " outputs=" << result.outputs.size()
                                << " elapsed_seconds=" << elapsed_seconds);
                continue;
            }
            const auto parent = common_ancestor(group);
            for (const auto& output: result.outputs) {
                const auto representative = group[output.source_indices.front()];
                auto work = history.object(representative.trajectory)
                                .entries.at(representative.entry)
                                .work;
                work.enclosure.replace_continuous_set(output.enclosure);
                // The merged chart has a new numerical domain. No one
                // representative's adaptive history describes it.
                work.step_history.reset();
                work.previous_carried_step.reset();
                work.controller.reset();
                HybridEvolutionTrajectory trajectory;
                trajectory.entries.push_back({work, std::nullopt, std::nullopt});
                HybridEvolutionTrajectoryMetadata metadata;
                metadata.pending_entries = 1u;
                metadata.recombination_time_barrier = merge_time;
                for (const auto index: output.source_indices)
                    metadata.recombined_checkpoints.push_back(group[index]);
                const auto created = history.add_child(parent, std::move(trajectory), std::move(metadata));
                ready.push_back({created, 0u});
                progress_tracker.add_pending(history.object(created).entries.front().work.enclosure);
            }
            for (const auto checkpoint: group) {
                progress_tracker.remove_pending(history.object(checkpoint.trajectory).entries.at(checkpoint.entry).work.enclosure);
                history.object(checkpoint.trajectory).retired_entries.push_back(checkpoint.entry);
                auto& metadata = history.metadata(checkpoint.trajectory);
                if (metadata.pending_entries == 0u)
                    throw std::logic_error("Invalid checkpoint pending count");
                --metadata.pending_entries;
                if (metadata.pending_entries == 0u)
                    metadata.complete = true;
            }
            LOGGING_PRINTLN("RECOMBINE accepted"
                            << " progress=" << 100.0 * progress_tracker.snapshot().completion_rate()
                            << " location=" << location
                            << " t=" << source_time
                            << " sources=" << group.size() << " outputs=" << result.outputs.size()
                            << " max_source_radius=" << largest_source_radius(sources)
                            << " max_output_radius=" << largest_output_radius(result)
                            << " output_time=" << result.outputs.front().enclosure.time_function().range()
                            << " elapsed_seconds=" << elapsed_seconds);
        }
    }

    /** @brief Execute admissible checkpoints with serialized result publication.
     *  @details The same scheduler handles zero or several worker threads.
     *  Every ready checkpoint has one DynamicWorkload token; the token
     *  takes a checkpoint from the protected queue before beginning numerical
     *  work. All admission policies share ready, waiting and in-flight state.
     *  Only unprocessed pending checkpoints can be grouped or retired; a
     *  numerical callback never holds the publication lock.
     */
    Void run_scheduled(const StepFunction& advance) {
        struct Token {};
        using Workload = DynamicWorkload<Token>;
        auto ready = admit_initial();
        if (ready.empty())
            return;
        const auto initial_ready_count = ready.size();
        std::deque<HybridEvolutionCheckpointId> waiting;
        std::size_t in_flight = 0u;
        std::vector<std::pair<HybridEvolutionCheckpointId, std::size_t>> deferrals;
        Workload workload(
            [this](const Token&, SharedPointer<ProgressIndicator> indicator) {
                std::lock_guard<std::mutex> lock(schedule_mutex);
                const auto state = progress_tracker.snapshot();
                indicator->update_current(state.complete ? 1.0 : std::min(0.99, state.completion_rate()));
                indicator->update_final(1.0);
            },
            [&](Workload::Access& producer, const Token&) {
                HybridEvolutionCheckpointId checkpoint;
                std::optional<HybridEvolutionWorkItem> work;
                HybridEvolutionStatistics snapshot;
                {
                    std::lock_guard<std::mutex> lock(schedule_mutex);
                    // Tokens are allowed to outlive ready checkpoints retired
                    // by a concurrent recombination: such tokens do no work.
                    while (!ready.empty()) {
                        const auto candidate = ready.front();
                        ready.pop_front();
                        const auto& trajectory = history.object(candidate.trajectory);
                        if (std::find(trajectory.retired_entries.begin(),
                                      trajectory.retired_entries.end(), candidate.entry) !=
                            trajectory.retired_entries.end())
                            continue;
                        if (trajectory.entries.at(candidate.entry).result)
                            throw std::logic_error("Checkpoint cannot be executed twice");

                        if (dispatch_policy->enables_deferral()) {
                            const auto deferred = std::find_if(deferrals.begin(), deferrals.end(),
                                                               [&](const auto& entry) { return entry.first == candidate; });
                            const auto previous = deferred == deferrals.end() ? 0u : deferred->second;
                            std::vector<HybridEvolutionCheckpointId> alternatives;
                            for (const auto other: ready) {
                                const auto& other_trajectory = history.object(other.trajectory);
                                if (!other_trajectory.entries.at(other.entry).result &&
                                    std::find(other_trajectory.retired_entries.begin(),
                                              other_trajectory.retired_entries.end(), other.entry) ==
                                        other_trajectory.retired_entries.end())
                                    alternatives.push_back(other);
                            }
                            if (!alternatives.empty() &&
                                dispatch_policy->should_defer(history, candidate, alternatives, previous)) {
                                if (deferred == deferrals.end())
                                    deferrals.push_back({candidate, 1u});
                                else
                                    ++deferred->second;
                                ready.push_back(candidate);
                                continue;
                            }
                            if (deferred != deferrals.end())
                                deferrals.erase(deferred);
                        }
                        checkpoint = candidate;
                        work.emplace(trajectory.entries.at(candidate.entry).work);
                        snapshot = statistics;
                        ++in_flight;
                        break;
                    }
                }
                if (!work)
                    return;

                // Numerical evolution never holds the scheduler lock.
                // DynamicWorkload runs this call directly at concurrency zero
                // or distributes it among available workers otherwise.
                HybridEvolutionStepResult result = advance(*work, snapshot);
                for (const auto& successor: result.successors)
                    if (successor.kind == HybridEvolutionSuccessorKind::INITIAL_SUBDIVISION)
                        throw std::logic_error("Initial subdivision is not allowed in a propagation callback");

                std::lock_guard<std::mutex> lock(schedule_mutex);
                const auto enqueue = [&](HybridEvolutionCheckpointId next) {
                    ready.push_back(next);
                    producer.append(Token{});
                };
                const auto is_retired = [&](HybridEvolutionCheckpointId id) {
                    const auto& trajectory = history.object(id.trajectory);
                    return std::find(trajectory.retired_entries.begin(), trajectory.retired_entries.end(),
                                     id.entry) != trajectory.retired_entries.end();
                };
                const auto evaluate_recombination = [&] {
                    const bool ready_queue = admission->recombination_queue() == HybridRecombinationQueue::READY;
                    auto& candidates = ready_queue ? ready : waiting;
                    const auto previous_size = candidates.size();
                    schedule_recombination(candidates);
                    // Recombined replacements append new ready checkpoints;
                    // existing retired tokens may still be in the workload.
                    if (ready_queue) {
                        for (std::size_t i = previous_size; i != candidates.size(); ++i)
                            producer.append(Token{});
                        ready.erase(std::remove_if(ready.begin(), ready.end(), is_retired), ready.end());
                    }
                };

                count(result);
                progress_tracker.publish(*work, result);
                --in_flight;
                {
                    HybridEvolutionCommittedResult committed{
                        std::move(result.contributions), {}, result.stop_reason, result.continuous_evolution_time};
                    committed.successors.reserve(result.successors.size());
                    std::vector<std::pair<HybridEvolutionCheckpointId, bool>> published;
                    published.reserve(result.successors.size());
                    for (std::size_t ordinal = 0; ordinal != result.successors.size(); ++ordinal) {
                        auto& successor = result.successors[ordinal];
                        const HybridEvolutionEntryOrigin origin{checkpoint.entry, ordinal};
                        const bool derived = derives_trajectory(
                            successor, result.successors.size(), history.metadata(checkpoint.trajectory).whole_trajectory);
                        // Admission and progress accounting inspect intact transient
                        // work. Transfer that work only after the decision.
                        const bool immediately_ready = admission->admit_successor(*work, successor, derived);
                        const auto next = [&]() -> HybridEvolutionCheckpointId {
                            if (derived) {
                                HybridEvolutionTrajectory child;
                                child.entries.push_back({std::move(successor.work), std::nullopt, std::nullopt});
                                HybridEvolutionTrajectoryMetadata metadata;
                                metadata.origin = origin;
                                metadata.pending_entries = 1u;
                                metadata.recombination_time_barrier =
                                    history.metadata(checkpoint.trajectory).recombination_time_barrier;
                                const auto created = history.add_child(checkpoint.trajectory,
                                                                       std::move(child), std::move(metadata));
                                if (successor.kind == HybridEvolutionSuccessorKind::TRANSITION &&
                                    successor.event_kind != EventKind::PERMISSIVE)
                                    history.metadata(checkpoint.trajectory).whole_trajectory = false;
                                return {created, 0u};
                            }
                            auto& entries = history.object(checkpoint.trajectory).entries;
                            const auto index = entries.size();
                            entries.push_back({std::move(successor.work), origin, std::nullopt});
                            ++history.metadata(checkpoint.trajectory).pending_entries;
                            return {checkpoint.trajectory, index};
                        }();
                        committed.successors.push_back({
                            next, successor.kind, std::move(successor.event), std::move(successor.event_kind),
                            std::move(successor.crossing), successor.resolution});
                        published.emplace_back(next, immediately_ready);
                    }
                    history.object(checkpoint.trajectory).entries.at(checkpoint.entry).result.emplace(std::move(committed));
                    auto& metadata = history.metadata(checkpoint.trajectory);
                    if (metadata.pending_entries == 0u)
                        throw std::logic_error("Invalid checkpoint completion count");
                    --metadata.pending_entries;
                    if (metadata.pending_entries == 0u)
                        metadata.complete = true;
                    // Expose new work only after every destination and the
                    // producer's committed result are installed under the lock.
                    for (const auto& [next, immediately_ready]: published) {
                        if (immediately_ready)
                            enqueue(next);
                        else
                            waiting.push_back(next);
                    }
                    ++global_steps;
                    bool evaluated = false;
                    if (grouping_policy->enables_recombination() &&
                        trigger->should_evaluate(history, checkpoint.trajectory,
                                                 HybridRecombinationEvaluationPoint::AFTER_STEP, global_steps, admission->recombination_queue())) {
                        evaluate_recombination();
                        evaluated = true;
                    }
                    const bool batch_complete = ready.empty() && in_flight == 0u;
                    const auto select_admitted = [&] {
                        std::vector<HybridEvolutionCheckpointId> pending;
                        for (const auto id: waiting)
                            if (!is_retired(id))
                                pending.push_back(id);
                        return admission->select_next(history, pending, batch_complete);
                    };
                    // Parent admission may release one completed trajectory while
                    // other trajectories are still ready or running. Location
                    // admission returns no eligible work until the batch drains.
                    auto admitted = select_admitted();
                    if (grouping_policy->enables_recombination() && !evaluated &&
                        (admission->recombination_queue() == HybridRecombinationQueue::READY || !admitted.empty()) &&
                        trigger->should_evaluate(history, checkpoint.trajectory,
                                                 HybridRecombinationEvaluationPoint::BEFORE_ADMISSION, global_steps, admission->recombination_queue())) {
                        evaluate_recombination();
                        admitted = select_admitted();
                    }
                    {
                        waiting.erase(std::remove_if(waiting.begin(), waiting.end(), is_retired),
                                      waiting.end());
                        const std::vector<HybridEvolutionCheckpointId> pending(waiting.begin(), waiting.end());
                        std::vector<HybridEvolutionCheckpointId> unique;
                        for (const auto next: admitted) {
                            if (std::find(pending.begin(), pending.end(), next) == pending.end() ||
                                std::find(unique.begin(), unique.end(), next) != unique.end())
                                throw std::logic_error("Admission policy selected unknown or duplicate waiting work");
                            unique.push_back(next);
                        }
                        if (batch_complete && !pending.empty() && admitted.empty())
                            throw std::logic_error("Admission policy left waiting work without a runnable batch");
                        if (!admitted.empty()) {
                            LOGGING_RUN_AT(1, const auto state = progress_tracker.snapshot());
                            LOGGING_PRINTLN_AT(1, "ADMIT"
                                                      << " progress=" << 100.0 * state.completion_rate()
                                                      << " location=" << history.object(admitted.front().trajectory).entries.at(admitted.front().entry).work.enclosure.location()
                                                      << " time=" << history.object(admitted.front().trajectory).entries.at(admitted.front().entry).work.enclosure.time_range()
                                                      << " checkpoints=" << admitted.size()
                                                      << " ready=" << ready.size() + admitted.size()
                                                      << " waiting=" << pending.size() - admitted.size()
                                                      << " active=" << in_flight
                                                      << " credited_time=" << state.credited_time
                                                      << " time_estimate_available=" << state.remaining_time.has_value()
                                                      << " remaining_time=" << (state.remaining_time ? *state.remaining_time : 0.0));
                        }
                        for (const auto next: admitted) {
                            waiting.erase(std::find(waiting.begin(), waiting.end(), next));
                            enqueue(next);
                        }
                    }
                }
            });
        for (std::size_t i = 0u; i != initial_ready_count; ++i)
            workload.append(Token{});
        workload.process();
    }

    // The completed tree is projected by HybridContinuousEvolutionRun.
};

TreeHybridEvolutionBackend::TreeHybridEvolutionBackend(
    const HybridEnclosure& initial, const HybridCheckpointAdmissionPolicy& admission,
    const HybridRecombinationGroupingPolicy& grouping,
    const HybridRecombinationTriggerPolicy& timing, const EnclosureRecombinerInterface& method,
    const EnclosureRecombinationContext& limits, const HybridCheckpointDispatchPolicy& dispatch,
    const HybridRecombinationAcceptancePolicy& acceptance)
    : _impl(std::make_unique<Impl>(initial, admission, grouping, timing, method, limits, dispatch, acceptance)) {}

TreeHybridEvolutionBackend::~TreeHybridEvolutionBackend() = default;

Void TreeHybridEvolutionBackend::set_semantics(Semantics semantics) {
    if (_impl->started)
        throw std::logic_error("Cannot change recombination semantics after the run starts");
    _impl->semantics = semantics;
    _impl->orbit_semantics = semantics;
}

Void TreeHybridEvolutionBackend::set_initial_subdivision_depth(SizeType depth) {
    if (_impl->started)
        throw std::logic_error("Cannot change initial admission after the run starts");
    _impl->initial_subdivision_depth = depth;
}

Void TreeHybridEvolutionBackend::set_time_horizon(const Real& final_time) {
    if (_impl->started)
        throw std::logic_error("Cannot change the progress horizon after the run starts");
    _impl->progress_tracker = HybridEvolutionProgressTracker(final_time.get_d());
    _impl->progress_tracker.add_pending(_impl->history.object(_impl->history.root().value()).entries.front().work.enclosure);
}

HybridEvolutionProgress TreeHybridEvolutionBackend::progress() const {
    std::lock_guard<std::mutex> lock(_impl->schedule_mutex);
    return _impl->progress_tracker.snapshot();
}

Void TreeHybridEvolutionBackend::run(const StepFunction& advance) {
    if (_impl->started) {
        throw std::logic_error("A hybrid evolution backend can only run once");
    }
    if (_impl->grouping_policy->enables_recombination() &&
        _impl->semantics != Semantics::UPPER)
        throw std::invalid_argument("Recombination is only sound for upper semantics");
    _impl->started = true;
    // The scheduler is identical for sequential and concurrent execution:
    // DynamicWorkload controls how many ready checkpoints run at once.
    _impl->run_scheduled(advance);
    std::lock_guard<std::mutex> lock(_impl->schedule_mutex);
    _impl->progress_tracker.finish();
    _impl->complete = true;
}

Orbit<HybridEnclosure> TreeHybridEvolutionBackend::release_orbit() {
    if (!_impl->complete || _impl->released) {
        throw std::logic_error("No completed hybrid Orbit is available");
    }
    auto run = std::make_shared<const HybridContinuousEvolutionRun>(
        HybridContinuousEvolutionRun{_impl->orbit_semantics, _impl->history_owner});
    auto result = Orbit<HybridEnclosure>::from_history(std::move(run));
    _impl->released = true;
    return result;
}

Orbit<HybridEnclosure> HybridContinuousEvolutionRun::project_orbit() const {
    const auto root = history->root().value();
    Orbit<HybridEnclosure> result(initial(), time_domain_type(), semantics);
    project_evolution_trajectory(result, history->object(root));
    for (const auto node: history->descendants(root))
        project_evolution_trajectory(result, history->object(node));
    return result;
}

const HybridEvolutionTree& TreeHybridEvolutionBackend::tree() const noexcept {
    return _impl->history;
}

TreeHybridEvolutionBackendFactory::TreeHybridEvolutionBackendFactory(
    const HybridCheckpointAdmissionPolicy& admission, const HybridRecombinationGroupingPolicy& grouping,
    const HybridRecombinationTriggerPolicy& timing, const EnclosureRecombinerInterface& method,
    const EnclosureRecombinationContext& limits, const HybridCheckpointDispatchPolicy& dispatch,
    const HybridRecombinationAcceptancePolicy& acceptance)
    : _admission(admission.clone()), _grouping(grouping.clone()), _dispatch(dispatch.clone()),
      _acceptance(acceptance.clone()), _trigger(timing.clone()), _recombiner(method.clone()), _context(limits) {
    if (grouping.enables_recombination() && !acceptance.supports_queue(admission.recombination_queue()))
        throw std::invalid_argument("Merge acceptance policy does not support the admission policy pending queue");
}

TreeHybridEvolutionBackendFactory* TreeHybridEvolutionBackendFactory::clone() const {
    return new TreeHybridEvolutionBackendFactory(*this);
}

std::unique_ptr<HybridEvolutionBackendInterface> TreeHybridEvolutionBackendFactory::create(const HybridEnclosure& initial, const Real& final_time) const {
    auto backend = std::make_unique<TreeHybridEvolutionBackend>(
        initial, *_admission, *_grouping, *_trigger, *_recombiner, _context, *_dispatch, *_acceptance);
    backend->set_time_horizon(final_time);
    return backend;
}

} // namespace Ariadne
