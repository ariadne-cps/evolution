/***************************************************************************
 *            evolution/hybrid_evolution_backend.hpp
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

/** @file evolution/hybrid_evolution_backend.hpp
 *  @brief Step results, progress accounting and execution interfaces for hybrid evolution.
 */

#ifndef ARIADNE_HYBRID_EVOLUTION_BACKEND_HPP
#define ARIADNE_HYBRID_EVOLUTION_BACKEND_HPP

#include <cstdint>
#include <functional>
#include <memory>
#include <optional>
#include <stdexcept>
#include <vector>

#include "evolution/evolution_contribution.hpp"
#include "evolution/evolver_interface.hpp"
#include "evolution/genealogy_observation.hpp"
#include "evolution/genealogy_operation.hpp"
#include "evolution/hybrid_crossing.hpp"
#include "evolution/hybrid_orbit.hpp"
#include "evolution/hybrid_time.hpp"
#include "integration/adaptive_step_proposal.hpp"
#include "system/continuous_time_hybrid_automaton_interface.hpp"
#include "system/discrete_event.hpp"

namespace Ariadne {

class ValidatedIntegrationStep;
class CoordinatedIntegrationController;

/** @brief Processing required by an enclosure, independent of its provenance. */
enum class HybridEvolutionPhase : std::uint8_t {
    PROCESS_STARTING_EVENTS, //!< Check termination and initially active events, including at the root.
    EVOLVE_CONTINUOUSLY      //!< Starting events have already been processed.
};

/** @brief One computational checkpoint; it is not an intermediate Orbit contribution. */
struct HybridEvolutionWorkItem {
    HybridEnclosure enclosure;                                                  //!< Enclosure to process, retaining its numerical enclosure configuration.
    HybridEvolutionPhase phase;                                                 //!< Entry-processing phase.
    std::optional<AdaptiveStepProposal> step_history = std::nullopt;            //!< Value-owned numerical proposal history, absent on fresh/reset work.
    std::shared_ptr<const ValidatedIntegrationStep> previous_carried_step = {}; //!< Native accepted endpoint on an unchanged full-step continuation.
    std::shared_ptr<const CoordinatedIntegrationController> controller = {};    //!< Immutable accepted history, forked before an attempt.

    /** @brief Read-only native state and clock, without conversion. */
    GenealogyObservation genealogy_observation(const std::shared_ptr<const void>& owner) const {
        return GenealogyObservation::make(owner, GenealogyStateKind::HYBRID_ENCLOSURE, enclosure,
                                          GenealogyClockKind::PARAMETRIC_TIME, enclosure.time_function());
    }
};

/** @brief Meaning of a successor, independent of the backend's storage topology. */
enum class HybridEvolutionSuccessorKind : std::uint8_t {
    INITIAL_SUBDIVISION, //!< Initial admission only; never returned by a numerical step callback.
    CONTINUATION,        //!< Continue local processing without deriving a trajectory.
    TRANSITION,          //!< A reset image; resolution and provenance require event information.
    RECONDITIONING       //!< A new numerical representation without time progress.
};

/** @brief Classify a successor independently of its transient or committed payload. */
inline GenealogyOperation hybrid_successor_operation(HybridEvolutionSuccessorKind kind) {
    switch (kind) {
        case HybridEvolutionSuccessorKind::INITIAL_SUBDIVISION:
            return GenealogyOperation::INITIAL_SUBDIVISION;
        case HybridEvolutionSuccessorKind::CONTINUATION:
            return GenealogyOperation::PROGRESSION;
        case HybridEvolutionSuccessorKind::TRANSITION:
            return GenealogyOperation::TRANSITION;
        case HybridEvolutionSuccessorKind::RECONDITIONING:
            return GenealogyOperation::RECONDITIONING;
        default:
            return GenealogyOperation::UNKNOWN;
    }
}

/** @brief Numerical evidence about the source covered by an urgent transition.
 *  @note A transverse crossing or a sole successor is not by itself a coverage proof.
 */
enum class HybridEvolutionTransitionResolution : std::uint8_t {
    UNRESOLVED, //!< Coverage of the whole source is not established, or the transition is permissive.
    FULL_SOURCE //!< The urgent transition is certified to apply to the whole invariant-valid source.
};

/** @brief A successor and the information needed to preserve its origin. */
struct HybridEvolutionSuccessor {
    HybridEvolutionWorkItem work;                                                                     //!< Checkpoint to schedule.
    HybridEvolutionSuccessorKind kind;                                                                //!< Reason for producing the checkpoint.
    std::optional<DiscreteEvent> event;                                                               //!< Transition event, when applicable.
    std::optional<EventKind> event_kind;                                                              //!< Urgency/permissiveness, when applicable.
    std::optional<CrossingSummary> crossing;                                                          //!< Geometry and evidence kind; absent for starting events.
    HybridEvolutionTransitionResolution resolution = HybridEvolutionTransitionResolution::UNRESOLVED; //!< Source coverage evidence.
};

/** @brief Common output classification used by the hybrid numerical kernel. */
using HybridEvolutionSetKind = EvolutionSetKind;
/** @brief Explicit hybrid enclosure contribution. */
using HybridEvolutionContribution = EvolutionContribution<HybridEnclosure>;

/** @brief A FINAL selected at the producer's physical-time target.
 *  @details The original Real target is retained independently of its
 *  numerical enclosure. A slice of an outer tube is not a LOWER witness.
 */
struct HybridHorizonFinal {
    std::size_t contribution_ordinal;
    Real horizon;
    bool lower_continuation; //!< Selection supported by the native LOWER continuation contract.
};

/** @brief Reason why this work item has no ordinary continuation; not an Orbit role. */
enum class HybridEvolutionStopReason : std::uint8_t {
    NONE,
    NO_CONTINUATION,
    EMPTY,
    PAST_HORIZON,
    TIME_LIMIT,
    DISCRETE_LIMIT,
    TERMINATING_EVENT,
    LOWER_SIZE_LIMIT
};

/** @brief Transient local result, consumed by a backend after numerical processing succeeds.
 *  @details Final contributions and successors may coexist. Exhausting work does
 *  not implicitly add a final set or complete all work of a trajectory.
 */
struct HybridEvolutionStepResult {
    std::vector<HybridEvolutionContribution> contributions;                  //!< Output contributions in production order.
    std::vector<HybridEvolutionSuccessor> successors;                        //!< Future work in production order.
    HybridEvolutionStopReason stop_reason = HybridEvolutionStopReason::NONE; //!< Local stopping information.

    double continuous_evolution_time = 0.0;              //!< Estimated continuous time processed once by this computation; structural steps contribute zero.
    std::vector<HybridHorizonFinal> horizon_finals = {}; //!< Explicit time selections, indexed by contribution ordinal.

    /** @brief Numerical meaning of this particular successor, including mixed alternatives. */
    GenealogyOperation genealogy_operation(std::size_t ordinal) const {
        return hybrid_successor_operation(successors.at(ordinal).kind);
    }

    /** @brief Record a swept reachable set. */
    Void record_reach(const HybridEnclosure& set);
    /** @brief Record an intermediate output without scheduling it implicitly. */
    Void record_intermediate(const HybridEnclosure& set);
    /** @brief Record a terminal output without assuming there are no successors. */
    Void record_final(const HybridEnclosure& set);
    /** @brief Record a final selected at the physical horizon. */
    Void record_horizon_final(const HybridEnclosure& set, const Real& horizon, bool lower_continuation);
    /** @brief Record a continuation or reconditioned checkpoint. */
    Void continue_with(const HybridEnclosure& set, HybridEvolutionSuccessorKind kind = HybridEvolutionSuccessorKind::CONTINUATION);
    /** @brief Record a post-reset checkpoint with explicit event provenance. */
    Void transition_to(const HybridEnclosure& set, DiscreteEvent event, EventKind event_kind,
                       std::optional<CrossingSummary> crossing = std::nullopt,
                       HybridEvolutionTransitionResolution resolution = HybridEvolutionTransitionResolution::UNRESOLVED);
};

/** @brief One consistent estimate of completed and outstanding continuous evolution.
 *  @details credited_time drives temporal progress; processed_time separately
 *  measures cumulative continuous computation. Neither is a CPU-time estimate
 *  or a certified completion bound.
 *  Remaining time includes queued, withheld and executing checkpoints. An absent
 *  remaining estimate denotes an unbounded horizon or an invalid time bound.
 */
struct HybridEvolutionProgress {
    double processed_time = 0.0;          //!< Sum of published continuous-step durations; shared prefixes counted once.
    std::optional<double> remaining_time; //!< Sum of max(0, horizon - checkpoint lower time bound), when finite.
    SizeType pending = 0u;                //!< All registered checkpoints not yet processed or replaced.
    Bool complete = false;                //!< Successful workload exhaustion, independent of Orbit::final().
    double credited_time = 0.0;           //!< Elapsed prefixes of represented pending branches plus completed-horizon credit for terminal branches.
    /** @brief Return credited/(credited+remaining), zero when unavailable, or one after successful completion. */
    double completion_rate() const;
};

/** @brief Incremental set-time accounting shared by hybrid execution backends.
 *  @details The caller serializes access. Claiming or moving a checkpoint does
 *  not change its outstanding time; register at publication and remove only on
 *  successful processing or committed replacement. No history traversal is needed.
 */
class HybridEvolutionProgressTracker {
    std::optional<double> _horizon;
    long double _processed = 0.0L;
    long double _remaining = 0.0L;
    long double _pending_credit = 0.0L;
    long double _terminal_credit = 0.0L;
    std::optional<double> _initial_time;
    Bool _origin_recorded = false;
    SizeType _pending = 0u;
    SizeType _unknown_pending = 0u;
    Bool _complete = false;
    Bool _valid_processed = true;
    /** @brief Estimate this checkpoint's remaining continuous time when finite. */
    std::optional<long double> remaining(const HybridEnclosure&) const;
    /** @brief Estimate an elapsed prefix relative to the run's initial absolute time. */
    std::optional<long double> elapsed(const HybridEnclosure&) const;
    /** @brief Return the finite continuous horizon length relative to the initial absolute time. */
    std::optional<long double> duration() const;

  public:
    /** @brief Start without pending work; a missing or nonfinite horizon has no finite estimate. */
    explicit HybridEvolutionProgressTracker(std::optional<double> horizon = std::nullopt);
    /** @brief Register future work and its elapsed prefix; the first registration fixes the run's initial time. */
    Void add_pending(const HybridEnclosure&);
    /** @brief Retire a registered checkpoint without crediting continuous evolution. */
    Void remove_pending(const HybridEnclosure&);
    /** @brief Replace one processed item by its successors, inheriting their elapsed prefixes and recording actual work once.
     *  @details A terminal item contributes a full horizon of completion credit;
     *  it does not fabricate additional processed_time.
     */
    Void publish(const HybridEvolutionWorkItem&, const HybridEvolutionStepResult&);
    /** @brief Mark a successfully exhausted workload; outstanding checkpoints are an error. */
    Void finish();
    /** @brief Copy the current accounting without exposing mutable state. */
    HybridEvolutionProgress snapshot() const;
};

/** @brief Consistent result counters for logging; not a numerical stopping criterion. */
struct HybridEvolutionStatistics {
    SizeType reach = 0;        //!< Published reach contributions.
    SizeType intermediate = 0; //!< Published intermediate contributions.
    SizeType final = 0;        //!< Published final contributions.
};

/** @brief One run's execution/history owner, independent of the numerical step implementation.
 *  @details A backend schedules checkpoints and consumes complete step results.
 *  Implementations own synchronization and join workers before run() returns.
 */
class HybridEvolutionBackendInterface {
  public:
    using StepFunction = std::function<HybridEvolutionStepResult(const HybridEvolutionWorkItem&, const HybridEvolutionStatistics&)>;
    /** @brief Destroy the backend after all its worker callbacks have joined. */
    virtual ~HybridEvolutionBackendInterface() = default;
    /** @brief Supply the requested approximation semantics before running.
     *  @details Defaults to a no-op for backends that do not need semantic gating.
     */
    virtual Void set_semantics(Semantics) {}
    /** @brief Retain the original stopping criterion when supported by the history backend. */
    virtual Void set_termination_criterion(const HybridTerminationCriterion&) {}
    /** @brief Configure optional partition of the actual initial source before any numerical callback.
     *  @details Backends without an admission implementation must explicitly reject nonzero depth.
     */
    virtual Void set_initial_subdivision_depth(SizeType depth) {
        if (depth != 0u)
            throw std::invalid_argument("Hybrid backend does not support initial subdivision");
    }
    /** @brief Read a consistent progress snapshot; custom backends can leave the estimate unavailable. */
    virtual HybridEvolutionProgress progress() const { return {}; }
    /** @brief Execute the run once, propagating errors after outstanding workers join. */
    virtual Void run(const StepFunction& advance) = 0;
    /** @brief Transfer the conventional Orbit after successful run completion, once. */
    virtual Orbit<HybridEnclosure> release_orbit() = 0;
};

/** @brief Immutable selection policy creating independent state for each orbit() call. */
class HybridEvolutionBackendFactoryInterface {
  public:
    /** @brief Destroy the factory. */
    virtual ~HybridEvolutionBackendFactoryInterface() = default;
    /** @brief Copy factory settings without copying an active run. */
    virtual HybridEvolutionBackendFactoryInterface* clone() const = 0;
    /** @brief Create one run, preserving the original input as Orbit::initial(). */
    virtual std::unique_ptr<HybridEvolutionBackendInterface> create(const HybridEnclosure& initial, const Real& final_time) const = 0;
};

} // namespace Ariadne

#endif // ARIADNE_HYBRID_EVOLUTION_BACKEND_HPP
