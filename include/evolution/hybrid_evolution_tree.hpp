/***************************************************************************
 *            evolution/hybrid_evolution_tree.hpp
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

/** @file evolution/hybrid_evolution_tree.hpp
 *  @brief Trajectory histories and policy-driven concurrent hybrid evolution.
 */

#ifndef ARIADNE_HYBRID_EVOLUTION_TREE_HPP
#define ARIADNE_HYBRID_EVOLUTION_TREE_HPP

#include "evolution/enclosure_recombiner.hpp"
#include "evolution/evolution_history.hpp"
#include "evolution/genealogy_observation.hpp"
#include "evolution/hybrid_evolution_backend.hpp"
#include "evolution/scalings.hpp"

namespace Ariadne {

/** @brief Hybrid specialization of the shared entry origin. */
using HybridEvolutionEntryOrigin = EvolutionEntryOrigin;
/** @brief Hybrid specialization of the shared stable checkpoint identity. */
using HybridEvolutionCheckpointId = EvolutionCheckpointId;
/** @brief A committed successor edge, with evidence but no copied numerical work.
 *  @details The destination checkpoint owns the enclosure and numerical history.
 *  Its identity remains valid if that checkpoint is retired by recombination.
 */
struct HybridEvolutionCommittedSuccessor {
    HybridEvolutionCheckpointId checkpoint;
    HybridEvolutionSuccessorKind kind;
    std::optional<DiscreteEvent> event;
    std::optional<EventKind> event_kind;
    std::optional<CrossingSummary> crossing;
    HybridEvolutionTransitionResolution resolution = HybridEvolutionTransitionResolution::UNRESOLVED;
};

/** @brief Persisted local outputs and ordered references to installed successors. */
struct HybridEvolutionCommittedResult {
    std::vector<HybridEvolutionContribution> contributions;
    std::vector<HybridEvolutionCommittedSuccessor> successors;
    HybridEvolutionStopReason stop_reason = HybridEvolutionStopReason::NONE;
    double continuous_evolution_time = 0.0;
    std::vector<HybridHorizonFinal> horizon_finals = {}; //!< Time selections retained from the producer.

    /** @brief Report the recorded stopping decision, without certifying coverage. */
    GenealogyStopReason genealogy_stop_reason() const {
        switch (stop_reason) {
            case HybridEvolutionStopReason::NONE:
                return GenealogyStopReason::NONE;
            case HybridEvolutionStopReason::NO_CONTINUATION:
                return GenealogyStopReason::NO_CONTINUATION;
            case HybridEvolutionStopReason::EMPTY:
                return GenealogyStopReason::EMPTY;
            case HybridEvolutionStopReason::PAST_HORIZON:
                return GenealogyStopReason::PAST_HORIZON;
            case HybridEvolutionStopReason::TIME_LIMIT:
                return GenealogyStopReason::TIME_LIMIT;
            case HybridEvolutionStopReason::DISCRETE_LIMIT:
                return GenealogyStopReason::JUMP_LIMIT;
            case HybridEvolutionStopReason::TERMINATING_EVENT:
                return GenealogyStopReason::TERMINATING_EVENT;
            case HybridEvolutionStopReason::LOWER_SIZE_LIMIT:
                return GenealogyStopReason::LOWER_SIZE_LIMIT;
            default:
                return GenealogyStopReason::UNKNOWN;
        }
    }

    /** @brief Numerical meaning of an outgoing edge. */
    GenealogyOperation genealogy_operation(std::size_t ordinal) const {
        return hybrid_successor_operation(successors.at(ordinal).kind);
    }
};

/** @brief Checkpoint and committed result for the hybrid numerical kernel. */
using HybridEvolutionEntry = EvolutionEntry<HybridEvolutionWorkItem, HybridEvolutionCommittedResult>;
/** @brief Hybrid trajectory history with entry-level retirement information. */
using HybridEvolutionTrajectory = EvolutionTrajectory<HybridEvolutionWorkItem, HybridEvolutionCommittedResult>;

/** @brief Hybrid-specific scheduling metadata, extending the common provenance. */
struct HybridEvolutionTrajectoryMetadata : EvolutionTrajectoryMetadata {
    bool whole_trajectory = true;                     //!< Whole-source urgent continuation eligibility.
    std::optional<double> recombination_time_barrier; //!< Upper time bound of the last merge; ready-queue re-merging requires strict time progress.
};

/** @brief Shared genealogy instantiated with hybrid numerical and scheduling types. */
using HybridEvolutionTree = EvolutionHistory<HybridEvolutionWorkItem, HybridEvolutionCommittedResult, HybridEvolutionTrajectoryMetadata>;

/** @brief Completed native continuous hybrid history, sharing the backend's tree. */
struct HybridContinuousEvolutionRun {
    Semantics semantics;
    std::shared_ptr<const HybridEvolutionTree> history;
    std::optional<HybridTerminationCriterion> requested_termination = std::nullopt; //!< Original absolute time, jump limit and terminating events.

    const HybridEnclosure& initial() const { return history->object(history->root().value()).entries.front().work.enclosure; }
    TimeDomainType time_domain_type() const { return TimeDomainType::CONTINUOUS; }
    /** @brief Detached projection preserving the existing trajectory creation order. */
    Orbit<HybridEnclosure> project_orbit() const;
};

/** @brief Pending collection on which a phased admission policy evaluates merges. */
enum class HybridRecombinationQueue : std::uint8_t { READY,
                                                     WAITING };

/** @brief Boundaries at which pending recombination can be reconsidered. */
enum class HybridRecombinationEvaluationPoint : std::uint8_t {
    AFTER_STEP,      //!< A numerical result and all its successors have been published.
    BEFORE_ADMISSION //!< Pending work is about to become eligible for execution.
};

/** @brief Immutable evaluation timing, independent of admission and grouping.
 *  @details completed_steps always counts committed steps globally in this run.
 */
class HybridRecombinationTriggerPolicy {
  public:
    using NodeId = HybridEvolutionTree::NodeId;
    /** @brief Destroy a policy through its interface. */
    virtual ~HybridRecombinationTriggerPolicy() = default;
    /** @brief Clone immutable evaluation settings. */
    virtual HybridRecombinationTriggerPolicy* clone() const = 0;
    /** @brief Decide whether to inspect the configured pending collection. */
    virtual bool should_evaluate(const HybridEvolutionTree&, NodeId producer,
                                 HybridRecombinationEvaluationPoint point,
                                 std::size_t completed_steps, HybridRecombinationQueue queue) const = 0;
};

/** @brief Inspect pending work just before admission.
 *  @details Immediate admission evaluates ready work after each publication;
 *  parent admission evaluates waiting work before releasing a completed
 *  continuous family; location admission evaluates waiting work at its barrier.
 */
class BeforeAdmissionRecombinationTriggerPolicy final : public HybridRecombinationTriggerPolicy {
  public:
    /** @brief Clone immutable policy settings. */
    BeforeAdmissionRecombinationTriggerPolicy* clone() const override;
    /** @brief Evaluate the configured publication or admission boundary. */
    bool should_evaluate(const HybridEvolutionTree&, NodeId,
                         HybridRecombinationEvaluationPoint, std::size_t, HybridRecombinationQueue) const override;
};

/** @brief Inspect pending work after every committed numerical step. */
class AfterEachStepRecombinationTriggerPolicy final : public HybridRecombinationTriggerPolicy {
  public:
    /** @brief Clone immutable policy settings. */
    AfterEachStepRecombinationTriggerPolicy* clone() const override;
    /** @brief Evaluate the configured publication or admission boundary. */
    bool should_evaluate(const HybridEvolutionTree&, NodeId,
                         HybridRecombinationEvaluationPoint, std::size_t, HybridRecombinationQueue) const override;
};

/** @brief Inspect every N global steps and flush before admission. */
class EveryNStepsRecombinationTriggerPolicy final : public HybridRecombinationTriggerPolicy {
    std::size_t _period;

  public:
    /** @brief Configure a strictly positive evaluation period. */
    explicit EveryNStepsRecombinationTriggerPolicy(std::size_t period);
    /** @brief Clone immutable policy settings. */
    EveryNStepsRecombinationTriggerPolicy* clone() const override;
    /** @brief Evaluate the configured publication or admission boundary. */
    bool should_evaluate(const HybridEvolutionTree&, NodeId,
                         HybridRecombinationEvaluationPoint, std::size_t, HybridRecombinationQueue) const override;
};

/** @brief Optional genealogy restriction on otherwise compatible checkpoints. */
enum class HybridRecombinationScope : std::uint8_t {
    ANY,     //!< Allow checkpoints from unrelated branches of this run.
    SIBLINGS //!< Require seed checkpoints with the same immediate parent and successor meaning.
};

/** @brief Immutable grouping of pending checkpoint identities.
 *  @details Only the supplied pending IDs can be selected, in disjoint groups.
 *  The backend independently validates compatibility, provenance and coverage.
 */
class HybridRecombinationGroupingPolicy {
  public:
    using CheckpointId = HybridEvolutionCheckpointId;
    /** @brief Destroy a policy through its interface. */
    virtual ~HybridRecombinationGroupingPolicy() = default;
    /** @brief Clone immutable grouping settings. */
    virtual HybridRecombinationGroupingPolicy* clone() const = 0;
    /** @brief Propose disjoint groups of at least two pending checkpoints. */
    virtual std::vector<std::vector<CheckpointId>> select(
        const HybridEvolutionTree&, const std::vector<CheckpointId>& pending) const = 0;
    /** @brief Whether this policy may request numerical recombination. */
    virtual bool enables_recombination() const = 0;
    /** @brief Whether the backend must additionally require time overlap with the group anchor. */
    virtual bool requires_time_overlap() const { return true; }
};

/** @brief Keep every original checkpoint without numerical recombination. */
class NoRecombinationPolicy final : public HybridRecombinationGroupingPolicy {
  public:
    /** @brief Clone immutable policy settings. */
    NoRecombinationPolicy* clone() const override;
    /** @brief Select disjoint compatible groups from the supplied pending IDs. */
    std::vector<std::vector<CheckpointId>> select(
        const HybridEvolutionTree&, const std::vector<CheckpointId>&) const override;
    /** @brief Report whether numerical recombination is enabled. */
    bool enables_recombination() const override { return false; }
};

/** @brief Group all compatible pending checkpoints without time or cardinality limits. */
class AllCompatibleRecombinationPolicy final : public HybridRecombinationGroupingPolicy {
    HybridRecombinationScope _scope;

  public:
    /** @brief Optionally restrict grouping to sibling seeds. */
    explicit AllCompatibleRecombinationPolicy(HybridRecombinationScope scope = HybridRecombinationScope::ANY);
    /** @brief Clone immutable policy settings. */
    AllCompatibleRecombinationPolicy* clone() const override;
    /** @brief Select disjoint compatible groups from the supplied pending IDs. */
    std::vector<std::vector<CheckpointId>> select(
        const HybridEvolutionTree&, const std::vector<CheckpointId>&) const override;
    /** @brief Report whether numerical recombination is enabled. */
    bool enables_recombination() const override { return true; }
    /** @brief Report whether grouping additionally requires time overlap. */
    bool requires_time_overlap() const override { return false; }
};

/** @brief Greedy grouping with a maximum group size and time span.
 *  @details ANY can select nonadjacent checkpoints but requires time overlap
 *  with the anchor. SIBLINGS groups consecutive compatible sibling seeds and
 *  permits disjoint times within the configured span, preserving sibling-window selection.
 */
class WindowRecombinationPolicy final : public HybridRecombinationGroupingPolicy {
    std::size_t _max_group_size;
    double _max_time_spread;
    HybridRecombinationScope _scope;

  public:
    /** @brief Configure group size >= 2, finite nonnegative span and genealogy scope. */
    explicit WindowRecombinationPolicy(std::size_t max_group_size = 8u,
                                       double max_time_spread = 0.125,
                                       HybridRecombinationScope scope = HybridRecombinationScope::ANY);
    /** @brief Clone immutable policy settings. */
    WindowRecombinationPolicy* clone() const override;
    /** @brief Select disjoint compatible groups from the supplied pending IDs. */
    std::vector<std::vector<CheckpointId>> select(
        const HybridEvolutionTree&, const std::vector<CheckpointId>&) const override;
    /** @brief Report whether numerical recombination is enabled. */
    bool enables_recombination() const override { return true; }
    /** @brief Report whether grouping additionally requires time overlap. */
    bool requires_time_overlap() const override { return _scope == HybridRecombinationScope::ANY; }
};

/** @brief Spatially local grouping with bounded diameter, cardinality and optional state hull radius.
 *  @details Centres and hulls are evaluated over each enclosure's current reduced
 *  parameter domain. Distance is the infinity norm after dividing each state
 *  coordinate by its Scalings value. The bound applies to every pair of centres,
 *  preventing chains of nearby sets from joining distant endpoints. The optional
 *  hull radius uses unscaled state coordinates, like Enclosure::radius().
 *  Selection is greedy, uses a spatial index, permits disjoint clock intervals
 *  and ignores genealogy parents. An unprocessed replacement seed is excluded
 *  until it evolves, avoiding repeated accumulation of residual parameters.
 *  Geometry only selects candidates; certified coverage and the actual output
 *  radius remain the numerical recombiner's responsibility.
 */
class ProximityRecombinationPolicy final : public HybridRecombinationGroupingPolicy {
    double _maximum_center_distance;
    std::size_t _max_group_size;
    std::optional<double> _maximum_enclosure_radius;
    Scalings _scalings;

  public:
    /** @brief Configure a positive finite distance, group size >= 2 and optional finite nonnegative radius.
     *  @param scalings Positive finite coordinate scales; unspecified variables use its default scale.
     */
    explicit ProximityRecombinationPolicy(double maximum_center_distance,
                                          std::size_t max_group_size = 8u,
                                          std::optional<double> maximum_enclosure_radius = std::nullopt,
                                          const Scalings& scalings = Scalings(1.0));
    /** @brief Clone immutable grouping settings. */
    ProximityRecombinationPolicy* clone() const override;
    /** @brief Select disjoint compatible spatial groups without requiring common ancestry. */
    std::vector<std::vector<CheckpointId>> select(
        const HybridEvolutionTree&, const std::vector<CheckpointId>&) const override;
    /** @brief Report that numerical recombination is enabled. */
    bool enables_recombination() const override { return true; }
    /** @brief Permit different clock intervals; clocks remain covered by numerical recombination. */
    bool requires_time_overlap() const override { return false; }
};

/** @brief Immutable policy separating checkpoint admission from genealogy and dispatch.
 *  @details The scheduler closes a batch only when its ready queue and in-flight
 *  count are both empty. select_next() is also called at intermediate
 *  publications, allowing parent admission to release independent completed
 *  families. Empty selections are allowed until the batch completes.
 */
class HybridCheckpointAdmissionPolicy {
  public:
    using CheckpointId = HybridEvolutionCheckpointId;
    /** @brief Destroy an admission strategy through its interface. */
    virtual ~HybridCheckpointAdmissionPolicy() = default;
    /** @brief Copy immutable admission settings without copying scheduler state. */
    virtual HybridCheckpointAdmissionPolicy* clone() const = 0;
    /** @brief Whether this successor joins the ready queue immediately.
     *  @param derived_trajectory True if this successor created a new genealogy node.
     */
    virtual bool admit_successor(const HybridEvolutionWorkItem& producer,
                                 const HybridEvolutionSuccessor& successor, bool derived_trajectory) const = 0;
    /** @brief Select unique eligible waiting IDs; completed batches with waiting work require progress.
     *  @param batch_complete True only when ready and in-flight work are both empty.
     */
    virtual std::vector<CheckpointId> select_next(
        const HybridEvolutionTree&, const std::vector<CheckpointId>& waiting, bool batch_complete) const = 0;
    /** @brief Choose the queue inspected at trigger boundaries. */
    virtual HybridRecombinationQueue recombination_queue() const = 0;
};

/** @brief Finish a trajectory before admitting its derived discrete descendants.
 *  @details Independent parents release their children without a global barrier.
 *  A replacement waits for the parents of all its original sources.
 */
class ParentCheckpointAdmissionPolicy final : public HybridCheckpointAdmissionPolicy {
  public:
    /** @brief Clone immutable policy settings. */
    ParentCheckpointAdmissionPolicy* clone() const override;
    /** @brief Decide whether the successor becomes immediately ready. */
    bool admit_successor(const HybridEvolutionWorkItem&, const HybridEvolutionSuccessor&, bool) const override;
    /** @brief Select eligible waiting checkpoints according to this admission policy. */
    std::vector<CheckpointId> select_next(
        const HybridEvolutionTree&, const std::vector<CheckpointId>&, bool) const override;
    /** @brief Return the pending collection used for grouping. */
    HybridRecombinationQueue recombination_queue() const override { return HybridRecombinationQueue::WAITING; }
};

/** @brief Preserve immediate global frontier admission. */
class ImmediateCheckpointAdmissionPolicy final : public HybridCheckpointAdmissionPolicy {
  public:
    /** @brief Clone immutable policy settings. */
    ImmediateCheckpointAdmissionPolicy* clone() const override;
    /** @brief Decide whether the successor becomes immediately ready. */
    bool admit_successor(const HybridEvolutionWorkItem&, const HybridEvolutionSuccessor&, bool) const override;
    /** @brief Select eligible waiting checkpoints according to this admission policy. */
    std::vector<CheckpointId> select_next(
        const HybridEvolutionTree&, const std::vector<CheckpointId>&, bool) const override;
    /** @brief Return the pending collection used for grouping. */
    HybridRecombinationQueue recombination_queue() const override { return HybridRecombinationQueue::READY; }
};

/** @brief Run one location at a time, retaining all discrete successors until batch completion.
 *  @details Continuous continuations and reconditioning remain
 *  ready in the current location. Discrete successors, including self-loops,
 *  wait for a later batch. The first waiting location is selected next, with
 *  all its checkpoints admitted together, independently of their parents.
 */
class LocationCheckpointAdmissionPolicy final : public HybridCheckpointAdmissionPolicy {
  public:
    /** @brief Clone immutable policy settings. */
    LocationCheckpointAdmissionPolicy* clone() const override;
    /** @brief Decide whether the successor becomes immediately ready. */
    bool admit_successor(const HybridEvolutionWorkItem&, const HybridEvolutionSuccessor&, bool) const override;
    /** @brief Select eligible waiting checkpoints according to this admission policy. */
    std::vector<CheckpointId> select_next(
        const HybridEvolutionTree&, const std::vector<CheckpointId>&, bool) const override;
    /** @brief Return the pending collection used for grouping. */
    HybridRecombinationQueue recombination_queue() const override { return HybridRecombinationQueue::WAITING; }
};

/** @brief Choose whether to delay execution of the first ready checkpoint.
 *  @details Called only when another runnable checkpoint is available. Deferral
 *  preserves work and does not change the physical time of any enclosure.
 *  Decisions are allowed to depend on bounded previous deferral counts.
 */
class HybridCheckpointDispatchPolicy {
  public:
    using CheckpointId = HybridEvolutionCheckpointId;
    /** @brief Destroy a policy through its interface. */
    virtual ~HybridCheckpointDispatchPolicy() = default;
    /** @brief Clone immutable policy settings. */
    virtual HybridCheckpointDispatchPolicy* clone() const = 0;
    /** @brief Whether dispatch needs snapshots of alternative ready checkpoints. */
    virtual bool enables_deferral() const { return true; }
    /** @brief Request that a pending checkpoint be moved to the queue tail. */
    virtual bool should_defer(const HybridEvolutionTree& history, CheckpointId candidate,
                              const std::vector<CheckpointId>& other_ready,
                              std::size_t previous_deferrals) const = 0;
};

/** @brief Preserve original FIFO work dispatch without waiting. */
class ImmediateCheckpointDispatchPolicy final : public HybridCheckpointDispatchPolicy {
  public:
    /** @brief Clone immutable policy settings. */
    ImmediateCheckpointDispatchPolicy* clone() const override;
    /** @brief FIFO never needs alternative-ready snapshots. */
    bool enables_deferral() const override { return false; }
    /** @brief Decide whether to postpone this ready checkpoint. */
    bool should_defer(const HybridEvolutionTree&, CheckpointId,
                      const std::vector<CheckpointId>&, std::size_t) const override;
};

/** @brief Give earlier-time work a bounded chance to produce merge partners.
 *  @details A ready checkpoint is delayed only while a different trajectory
 *  has pending work at an earlier physical time within max_time_lag. Every
 *  checkpoint is deferred at most max_deferrals times; progress is guaranteed
 *  even when no compatible partner ever arrives.
 */
class BoundedTimeLagCheckpointDispatchPolicy final : public HybridCheckpointDispatchPolicy {
    std::size_t _max_deferrals;
    double _max_time_lag;

  public:
    explicit BoundedTimeLagCheckpointDispatchPolicy(std::size_t max_deferrals = 8u,
                                                    double max_time_lag = 1.0);
    /** @brief Clone immutable policy settings. */
    BoundedTimeLagCheckpointDispatchPolicy* clone() const override;
    /** @brief Decide whether to postpone this ready checkpoint. */
    bool should_defer(const HybridEvolutionTree& history, CheckpointId candidate,
                      const std::vector<CheckpointId>& other_ready,
                      std::size_t previous_deferrals) const override;
};

/** @brief Optional quality/cost gate after a sound numerical recombination.
 *  @details Rejection keeps all original pending sources intact. This decision
 *  does not replace the recombiner's sound covering contract.
 */
class HybridRecombinationAcceptancePolicy {
  public:
    using CheckpointId = HybridEvolutionCheckpointId;
    /** @brief Destroy a policy through its interface. */
    virtual ~HybridRecombinationAcceptancePolicy() = default;
    /** @brief Clone immutable policy settings. */
    virtual HybridRecombinationAcceptancePolicy* clone() const = 0;
    /** @brief Whether this gate can assess sources from the selected pending collection. */
    virtual bool supports_queue(HybridRecombinationQueue) const { return true; }
    /** @brief Assess the quality of a numerically valid recombination. */
    virtual bool accept(const HybridEvolutionTree& history,
                        const std::vector<CheckpointId>& sources,
                        const EnclosureRecombinationResult& result) const = 0;
};

/** @brief Accept every numerically valid reduction, preserving existing behavior. */
class AcceptAllRecombinationsPolicy final : public HybridRecombinationAcceptancePolicy {
  public:
    /** @brief Clone immutable policy settings. */
    AcceptAllRecombinationsPolicy* clone() const override;
    /** @brief Assess the quality of a numerically valid recombination. */
    bool accept(const HybridEvolutionTree&, const std::vector<CheckpointId>&,
                const EnclosureRecombinationResult&) const override;
};

/** @brief Require controlled output-radius amplification and nonexpansive history.
 *  @details Uses observed consecutive continuous checkpoint radii as a local
 *  heuristic, not a formal contraction certificate for the vector field.
 *  Rejects sources without a previously executed continuous continuation
 *  step, to avoid treating a discrete reset as contraction.
 */
class RadiusTrendRecombinationAcceptancePolicy final : public HybridRecombinationAcceptancePolicy {
    double _max_output_amplification;
    double _max_continuation_growth;

  public:
    /** @brief Both ratios must be finite and strictly positive. */
    explicit RadiusTrendRecombinationAcceptancePolicy(double max_output_amplification = 2.0,
                                                      double max_continuation_growth = 1.0);
    /** @brief Clone immutable policy settings. */
    RadiusTrendRecombinationAcceptancePolicy* clone() const override;
    /** @brief Report whether this quality gate supports the pending collection. */
    bool supports_queue(HybridRecombinationQueue queue) const override { return queue == HybridRecombinationQueue::READY; }
    /** @brief Assess the quality of a numerically valid recombination. */
    bool accept(const HybridEvolutionTree& history,
                const std::vector<CheckpointId>& sources,
                const EnclosureRecombinationResult& result) const override;
};

/** @brief Trajectory-tree backend with one checkpoint scheduler for every admission policy.
 *  @details Only unprocessed pending checkpoints can be recombined. Numerical
 *  evolution runs outside the publication lock; admission, history and merges
 *  are committed together. Recombination requires upper semantics.
 */
class TreeHybridEvolutionBackend final : public HybridEvolutionBackendInterface {
    class Impl;
    std::unique_ptr<Impl> _impl;

  public:
    /** @brief Configure admission, grouping, evaluation, numerical construction and optional gates.
     *  @details Defaults preserve parent admission without recombination.
     *  A merge gate unsupported by the selected queue is rejected when recombination is enabled.
     */
    explicit TreeHybridEvolutionBackend(
        const HybridEnclosure& initial,
        const HybridCheckpointAdmissionPolicy& admission = ParentCheckpointAdmissionPolicy{},
        const HybridRecombinationGroupingPolicy& grouping = NoRecombinationPolicy{},
        const HybridRecombinationTriggerPolicy& trigger = BeforeAdmissionRecombinationTriggerPolicy{},
        const EnclosureRecombinerInterface& recombiner = ReferenceEnclosureRecombiner{},
        const EnclosureRecombinationContext& context = {},
        const HybridCheckpointDispatchPolicy& dispatch = ImmediateCheckpointDispatchPolicy{},
        const HybridRecombinationAcceptancePolicy& acceptance = AcceptAllRecombinationsPolicy{});
    /** @brief Release the owned trajectory history. */
    ~TreeHybridEvolutionBackend() override;
    /** @brief Disallow copying the owner and its trajectory identities. */
    TreeHybridEvolutionBackend(const TreeHybridEvolutionBackend&) = delete;
    /** @brief Disallow copying the owner and its trajectory identities. */
    TreeHybridEvolutionBackend& operator=(const TreeHybridEvolutionBackend&) = delete;
    /** @brief Supply the approximation semantics before running. */
    Void set_semantics(Semantics semantics) override;
    /** @brief Configure the bounded initial admission before run(). */
    Void set_initial_subdivision_depth(SizeType depth) override;
    /** @brief Retain the native stopping criterion independently of progress accounting. */
    Void set_termination_criterion(const HybridTerminationCriterion&) override;
    /** @brief Supply a finite-time progress horizon before running; omission leaves the estimate unavailable. */
    Void set_time_horizon(const Real& final_time);
    /** @brief Read set-time progress consistently with checkpoint publication and recombination. */
    HybridEvolutionProgress progress() const override;
    /** @brief Run once with the selected admission and recombination policies.
     *  @note Callback failures leave an inspectable incomplete history and prohibit Orbit release.
     */
    Void run(const StepFunction& advance) override;
    /** @brief Materialize the conventional Orbit once, retaining history for const inspection. */
    Orbit<HybridEnclosure> release_orbit() override;
    /** @brief Read genealogy, checkpoints, step results and local completion.
     *  @note Access is sequential. A failed run can contain processed and unprocessed entries.
     *  The reference is valid until this backend is destroyed; growth can invalidate entry references.
     */
    const HybridEvolutionTree& tree() const noexcept;
};

/** @brief Factory selecting policy-driven trajectory-tree execution for ordinary orbit() calls.
 *  @details The independent grouping, timing, numerical recombiner and radius
 *  context settings are cloned or copied for each run.
 */
class TreeHybridEvolutionBackendFactory : public HybridEvolutionBackendFactoryInterface {
    std::shared_ptr<const HybridCheckpointAdmissionPolicy> _admission;
    std::shared_ptr<const HybridRecombinationGroupingPolicy> _grouping;
    std::shared_ptr<const HybridCheckpointDispatchPolicy> _dispatch;
    std::shared_ptr<const HybridRecombinationAcceptancePolicy> _acceptance;
    std::shared_ptr<const HybridRecombinationTriggerPolicy> _trigger;
    std::shared_ptr<const EnclosureRecombinerInterface> _recombiner;
    EnclosureRecombinationContext _context;

  public:
    /** @brief Clone independent admission, grouping and numerical settings for each run. */
    explicit TreeHybridEvolutionBackendFactory(
        const HybridCheckpointAdmissionPolicy& admission = ParentCheckpointAdmissionPolicy{},
        const HybridRecombinationGroupingPolicy& grouping = NoRecombinationPolicy{},
        const HybridRecombinationTriggerPolicy& trigger = BeforeAdmissionRecombinationTriggerPolicy{},
        const EnclosureRecombinerInterface& recombiner = ReferenceEnclosureRecombiner{},
        const EnclosureRecombinationContext& context = {},
        const HybridCheckpointDispatchPolicy& dispatch = ImmediateCheckpointDispatchPolicy{},
        const HybridRecombinationAcceptancePolicy& acceptance = AcceptAllRecombinationsPolicy{});
    /** @brief Clone the immutable factory settings without copying any run history. */
    TreeHybridEvolutionBackendFactory* clone() const override;
    /** @brief Create independent trajectory history; the numerical callback enforces the horizon. */
    std::unique_ptr<HybridEvolutionBackendInterface> create(const HybridEnclosure& initial, const Real& final_time) const override;
};

} // namespace Ariadne

#endif // ARIADNE_HYBRID_EVOLUTION_TREE_HPP
