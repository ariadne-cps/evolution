/***************************************************************************
 *            hybrid_continuous_time_approximate_evolver.hpp
 *
 *  Copyright  2009-20  Luca Geretti, Mirko Albanese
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

/** @file evolution/hybrid_continuous_time_approximate_evolver.hpp
 *  @brief Simulation algorithms for hybrid dynamical systems.
 */

#ifndef ARIADNE_HYBRID_CONTINUOUS_TIME_APPROXIMATE_EVOLVER_HPP
#define ARIADNE_HYBRID_CONTINUOUS_TIME_APPROXIMATE_EVOLVER_HPP

#include <optional>
#include <stdexcept>
#include <utility>
#include <vector>

#include "evolution/configuration_interface.hpp"
#include "evolution/evolution_history.hpp"
#include "evolution/evolver.decl.hpp"
#include "evolution/genealogy_observation.hpp"
#include "evolution/genealogy_operation.hpp"
#include "evolution/hybrid_continuous_time_evolver_interface.hpp"
#include "evolution/hybrid_orbit.hpp"
#include "evolution/hybrid_set.hpp"
#include "evolution/hybrid_time.hpp"
#include "evolution/input_sampling.hpp"
#include "evolution/sampling_counts.hpp"
#include "logging/logging.hpp"
#include "numeric/numeric.hpp"
#include "symbolic/valuation.hpp"

namespace Ariadne {

/** @brief HybridTerminationCriterion represents simulation algorithms for hybrid dynamical systems. */
class HybridTerminationCriterion;
/** @brief ContinuousTimeHybridAutomatonInterface represents simulation algorithms for hybrid dynamical systems. */
class ContinuousTimeHybridAutomatonInterface;
/** @brief DiscreteEvent represents simulation algorithms for hybrid dynamical systems. */
class DiscreteEvent;
/** @brief DiscreteLocation represents simulation algorithms for hybrid dynamical systems. */
class DiscreteLocation;

/** @brief HybridContinuousTimeEvolverConfiguration<ApproximateTag> represents simulation algorithms for hybrid dynamical systems. */
template<>
class HybridContinuousTimeEvolverConfiguration<ApproximateTag>;

template<class T>
class Orbit;

/*! \brief A class for computing the evolution of a hybrid system.
 */
template<>
class HybridContinuousTimeEvolver<ApproximateTag> : public HybridContinuousTimeEvolverInterface<ApproximateTag> {
  public:
    using Paradigm = ApproximateTag;
    using Interface = HybridContinuousTimeEvolverInterface<ApproximateTag>;
    typedef HybridPoint<FloatDPApproximation> HybridApproximatePointType;
    typedef Vector<HybridApproximatePointType> HybridApproximateListPointType;
    typedef Point<FloatDPApproximation> ApproximatePointType;
    typedef Vector<ApproximatePointType> ApproximatePointListType;
    typedef HybridContinuousTimeEvolverConfiguration<ApproximateTag> ConfigurationType;
    typedef ContinuousTimeHybridAutomatonInterface SystemType;
    typedef Orbit<HybridApproximatePointType> OrbitType;
    typedef HybridTerminationCriterion TerminationType;
    typedef Orbit<HybridApproximateListPointType> OrbitListType;

    /** @brief Accepted point, physical time, jump index and input-policy step index. */
    struct Checkpoint {
        HybridTime time;
        SizeType continuous_step;
        HybridApproximatePointType point;

        /** @brief Read-only native state and clock, without conversion. */
        GenealogyObservation genealogy_observation(const std::shared_ptr<const void>& owner) const {
            return GenealogyObservation::make(owner, GenealogyStateKind::HYBRID_SAMPLE, point,
                                              GenealogyClockKind::HYBRID_TIME, time);
        }
    };

    /** @brief Actual sampled operation or reason for stopping. */
    enum class StepKind : std::uint8_t {
        FLOW,
        RESET,
        TIME_HORIZON,
        JUMP_LIMIT,
        TIME_AND_JUMP_LIMIT,
        TERMINATING_EVENT,
        INVARIANT_OR_PROGRESS,
        LIMIT_UNRESOLVED
    };

    /** @brief Outgoing numerical operation, without validated evidence.
     *  @details The transient result owns the successor sample; the committed
     *  result names its canonical entry. Duration, event and held inputs
     *  describe the outgoing computation and remain with its producer.
     */
    template<class Successor>
    struct LocalResult {
        StepKind kind;
        std::optional<Real> duration;
        std::optional<FloatDPApproximation> numerical_duration;
        std::optional<DiscreteEvent> event;
        Vector<FloatDPApproximation> inputs;
        std::vector<Successor> successors;

        /** @brief Report the recorded stopping decision, without certifying coverage. */
        GenealogyStopReason genealogy_stop_reason() const {
            switch (kind) {
                case StepKind::FLOW:
                    return GenealogyStopReason::NONE;
                case StepKind::RESET:
                    return GenealogyStopReason::NONE;
                case StepKind::TIME_HORIZON:
                    return GenealogyStopReason::TIME_LIMIT;
                case StepKind::JUMP_LIMIT:
                    return GenealogyStopReason::JUMP_LIMIT;
                case StepKind::TIME_AND_JUMP_LIMIT:
                    return GenealogyStopReason::TIME_AND_JUMP_LIMIT;
                case StepKind::TERMINATING_EVENT:
                    return GenealogyStopReason::TERMINATING_EVENT;
                case StepKind::INVARIANT_OR_PROGRESS:
                    return GenealogyStopReason::INVARIANT_OR_PROGRESS;
                case StepKind::LIMIT_UNRESOLVED:
                    return GenealogyStopReason::LIMIT_UNRESOLVED;
                default:
                    return GenealogyStopReason::UNKNOWN;
            }
        }

        /** @brief Distinguish sampled flows from instantaneous resets. */
        GenealogyOperation genealogy_operation(std::size_t ordinal) const {
            (void)successors.at(ordinal);
            switch (kind) {
                case StepKind::FLOW:
                    return GenealogyOperation::PROGRESSION;
                case StepKind::RESET:
                    return GenealogyOperation::TRANSITION;
                default:
                    return GenealogyOperation::UNKNOWN;
            }
        }
        /** @brief Commit the outgoing operation and installed successor identities. */
        auto commit(const std::vector<EvolutionCheckpointId>& ids) && {
            if (ids.size() != successors.size())
                throw std::logic_error("Successor publication count mismatch");
            return LocalResult<EvolutionCheckpointId>{
                kind, std::move(duration), std::move(numerical_duration), std::move(event),
                std::move(inputs), ids};
        }
    };

    /** @brief Transient numerical result before publication. */
    using StepResult = LocalResult<Checkpoint>;
    /** @brief Retained outgoing operation with canonical successor identities. */
    using CommittedResult = LocalResult<EvolutionCheckpointId>;

    using Forest = EvolutionForest<Checkpoint, CommittedResult>;
    struct EvolutionRun {
        Forest forest;
        Semantics semantics() const { return Semantics::NONE; }
        TimeDomainType time_domain_type() const { return TimeDomainType::CONTINUOUS; }
        /** @brief Project independent paths, including both sides of each reset. */
        OrbitListType project_orbit() const;
        /** @brief Project one physical root into the original single-point Orbit. */
        OrbitType project_orbit(SizeType initial_index) const;
        /** @brief Transfer all independent roots into the list Orbit. */
        OrbitListType into_orbit() && {
            return OrbitListType::from_history(std::move(*this));
        }
        /** @brief Transfer a single-root history, rejecting any other cardinality. */
        OrbitType into_single_orbit() && {
            return OrbitType::from_history(std::move(*this));
        }
    };

  private:
    SharedPointer<SystemType> _sys_ptr;
    SharedPointer<ConfigurationType> _configuration;
    RealValuation _constant_parameters;
    SharedPointer<const InputSamplingPolicy> _input_sampling;

  public:
    //! \brief Default constructor.
    HybridContinuousTimeEvolver(const SystemType& system);
    //! \brief Select named parameter values retained through all mode changes.
    HybridContinuousTimeEvolver(const SystemType& system, const RealValuation& constant_parameters);
    //! \brief Select an explicit input policy for structured inclusion modes.
    HybridContinuousTimeEvolver(const SystemType&, const InputSamplingPolicy&,
                                const RealValuation& constant_parameters = RealValuation{});
    const RealValuation& constant_parameters() const { return _constant_parameters; }
    HybridContinuousTimeEvolver* clone() const override { return new HybridContinuousTimeEvolver(*this); }
    const SystemType& system() const override { return *_sys_ptr; }

    //!@{
    //! \name Configuration for the class.
    //! \brief A reference to the configuration controlling the evolution.
    ConfigurationType& configuration() { return *this->_configuration; }
    const ConfigurationType& configuration() const { return *this->_configuration; }

    //!@{
    //! \name Evolution using abstract sets.
    //! \brief Compute an approximation to the orbit set using upper semantics.
    Orbit<HybridApproximatePointType> orbit(const HybridApproximatePointType& initial_point, const TerminationType& termination) const override;
    /** @brief Compute or update evolution information. */
    Orbit<HybridApproximatePointType> orbit(const HybridRealPoint& initial_point, const TerminationType& termination) const;
    //! \brief Currently simulates from the midpoint of the set in the first location only.
    // Orbit<HybridApproximatePointType> orbit(const HybridBoundedConstraintSet& initial_set, const TerminationType& termination) const;

    OrbitListType orbit(const HybridApproximateListPointType& initial_list, const TerminationType& termination) const; // TO DO
    OrbitListType orbit(const HybridBoundedConstraintSet& initial_set, const TerminationType& termination) const;      // TO DO
    /** @brief Compute or update evolution information. */
    OrbitListType orbit(const HybridUpperBox& initial_box, DiscreteLocation loc, HybridSpace spc, const TerminationType& termination) const;

    /** @brief Retain the actual sampled history, using the existing event-selection policy. */
    EvolutionRun evolution_history(const HybridApproximatePointType&, const TerminationType&) const;
    EvolutionRun evolution_history(const HybridRealPoint&, const TerminationType&) const;
    EvolutionRun evolution_history(const HybridApproximateListPointType&, const TerminationType&) const;
    EvolutionRun evolution_history(const HybridBoundedConstraintSet&, const TerminationType&) const;
    EvolutionRun evolution_history(const HybridUpperBox&, DiscreteLocation, HybridSpace, const TerminationType&) const;

  private:
    /** @brief Record one sampled hybrid path. */
    void _simulate_single(const HybridApproximatePointType&, const TerminationType&, EvolutionRun&) const;
    /** @brief Record sampled hybrid paths in the original root order. */
    void _simulate_list(const HybridApproximateListPointType&, const TerminationType&, EvolutionRun&) const;
    /** @brief Perform the specified evolution operation. */
    Map<DiscreteEvent, EffectiveScalarMultivariateFunction> _guard_functions(const DiscreteLocation& location) const;
    /** @brief Perform the specified evolution operation. */
    Bool _satisfies_invariants(const DiscreteLocation& location, const Point<FloatDPApproximation>& point, const FloatDPApproximation& time) const;
};

/** @brief HybridContinuousTimeEvolverConfiguration<ApproximateTag> represents simulation algorithms for hybrid dynamical systems. */
template<>
class HybridContinuousTimeEvolverConfiguration<ApproximateTag> : public ConfigurationInterface {
  public:
    using Paradigm = ApproximateTag;
    //! \brief Default constructor gives reasonable values.
    HybridContinuousTimeEvolverConfiguration();

    virtual ~HybridContinuousTimeEvolverConfiguration() = default;

  private:
    FloatDPApproximation _step_size;
    SamplingCounts _sampling_counts;

  public:
    const FloatDPApproximation& step_size() const { return _step_size; }
    Void set_step_size(ApproximateDouble value) {
        ARIADNE_PRECONDITION(decide(value > 0));
        _step_size = FloatDPApproximation(value, double_precision);
    }
    Void set_sampling_counts(SamplingCounts counts) {
        for (const auto& entry: counts)
            ARIADNE_PRECONDITION(entry.second > 0u);
        _sampling_counts = std::move(counts);
    }
    Void set_sampling_count(RealVariable variable, Nat count) {
        ARIADNE_PRECONDITION(count > 0u);
        ARIADNE_PRECONDITION(!_sampling_counts.has_key(variable));
        _sampling_counts.insert(variable, count);
    }
    Void clear_sampling_counts() { _sampling_counts.remove_keys(_sampling_counts.keys()); }
    const SamplingCounts& sampling_counts() const { return _sampling_counts; }

    /** @brief Perform the specified evolution operation. */
    virtual OutputStream& _write(OutputStream& os) const;
};

} // namespace Ariadne

#endif // ARIADNE_HYBRID_CONTINUOUS_TIME_APPROXIMATE_EVOLVER_HPP
