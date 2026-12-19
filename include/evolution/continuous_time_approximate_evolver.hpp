/***************************************************************************
 *            continuous_time_approximate_evolver.hpp
 *
 *  Copyright  2009-21  Luca Geretti, Mirko Albanese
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

/** @file evolution/continuous_time_approximate_evolver.hpp
 *  @brief Approximate evolution of continuous equations and structured inclusions.
 */

#ifndef ARIADNE_CONTINUOUS_TIME_APPROXIMATE_EVOLVER_HPP
#define ARIADNE_CONTINUOUS_TIME_APPROXIMATE_EVOLVER_HPP

#include <functional>
#include <stdexcept>
#include <utility>
#include <vector>

#include "evolution/configuration_interface.hpp"
#include "evolution/continuous_dynamics.hpp"
#include "evolution/evolution_history.hpp"
#include "evolution/evolver.decl.hpp"
#include "evolution/evolver_interface.hpp"
#include "evolution/genealogy_observation.hpp"
#include "evolution/genealogy_operation.hpp"
#include "evolution/input_sampling.hpp"
#include "evolution/orbit.hpp"
#include "evolution/sampling_counts.hpp"
#include "geometry/point.hpp"
#include "logging/logging.hpp"
#include "numeric/float.decl.hpp"
#include "numeric/floatdp.hpp"
#include "symbolic/valuation.hpp"
#include "system/odae.hpp"
#include "threading/using.hpp"
#include "threading/workload.hpp"

namespace Ariadne {

/** @brief OrdinaryDifferentialAlgebraicEquation: numerical simulation of continuous vector-field systems. */
class OrdinaryDifferentialAlgebraicEquation;
/** @brief ContinuousTimeEvolverConfiguration<ApproximateTag>: numerical simulation of continuous vector-field systems. */
template<>
class ContinuousTimeEvolverConfiguration<ApproximateTag>;

/** @brief RealExpressionBoundedConstraintSet: numerical simulation of continuous vector-field systems. */
class RealExpressionBoundedConstraintSet;

template<class T>
class Orbit;

/*! \brief A class for computing the simulated evolution of a continuous system.
 */
template<>
class ContinuousTimeEvolver<ApproximateTag>
    : public EvolverInterface<ApproximateTag, ContinuousDynamics, List<LabelledPoint<FloatDPApproximation>>, Real> {
  public:
    using Paradigm = ApproximateTag;
    using Interface = EvolverInterface<ApproximateTag, ContinuousDynamics, List<LabelledPoint<FloatDPApproximation>>, Real>;
    typedef FloatDPApproximation ApproximateTimeType;
    typedef LabelledPoint<FloatDPApproximation> ApproximatePointType;
    typedef List<ApproximatePointType> ApproximateListPointType;
    typedef LabelledPoint<Real> RealPointType;
    typedef List<RealPointType> RealListPointType;
    typedef RealVariablesBox RealBoxType;
    typedef Real TerminationType;
    typedef ContinuousDynamics SystemType;
    typedef ContinuousTimeEvolverConfiguration<ApproximateTag> ConfigurationType;
    typedef Orbit<ApproximateListPointType> OrbitType;

    /** @brief Accepted numerical sample, with the original integration clock. */
    struct Checkpoint {
        SizeType index;
        FloatDP time;
        ApproximatePointType point;

        /** @brief Read-only native state and clock, without conversion. */
        GenealogyObservation genealogy_observation(const std::shared_ptr<const void>& owner) const {
            return GenealogyObservation::make(owner, GenealogyStateKind::ORDINARY_SAMPLE, point,
                                              GenealogyClockKind::SAMPLED_TIME, time);
        }
    };

    /** @brief Actual integration duration and held input of an outgoing step.
     *  @details The transient result owns the accepted successor sample; the
     *  committed result retains its identity. The duration and held inputs
     *  belong to the outgoing computation, not the destination sample.
     *  The terminal result has no successors and no duration.
     */
    template<class Successor>
    struct LocalResult {
        std::optional<ApproximateTimeType> duration;
        Vector<FloatDPApproximation> inputs;
        std::vector<Successor> successors;

        /** @brief Report sampled horizon termination, not a validated certificate. */
        GenealogyStopReason genealogy_stop_reason() const {
            return successors.empty() ? GenealogyStopReason::HORIZON : GenealogyStopReason::NONE;
        }

        /** @brief A recorded ordinary sampled progression. */
        GenealogyOperation genealogy_operation(std::size_t ordinal) const {
            (void)successors.at(ordinal);
            return GenealogyOperation::PROGRESSION;
        }

        /** @brief Commit outgoing step data and the installed successor identities. */
        auto commit(const std::vector<EvolutionCheckpointId>& ids) && {
            if (ids.size() != successors.size())
                throw std::logic_error("Successor publication count mismatch");
            return LocalResult<EvolutionCheckpointId>{std::move(duration), std::move(inputs), ids};
        }
    };

    /** @brief Transient numerical result before publication. */
    using StepResult = LocalResult<Checkpoint>;
    /** @brief Retained local result with no duplicated successor samples. */
    using CommittedResult = LocalResult<EvolutionCheckpointId>;

    /** @brief Independent initial samples share the common tree representation. */
    using Forest = EvolutionForest<Checkpoint, CommittedResult>;
    struct EvolutionRun {
        Forest forest;
        Semantics semantics() const { return Semantics::NONE; }
        TimeDomainType time_domain_type() const { return TimeDomainType::CONTINUOUS; }
        /** @brief Project recorded samples without integration or input sampling. */
        OrbitType project_orbit() const;
        /** @brief Consume the run and retain it in a lazily projected Orbit. */
        OrbitType into_orbit() && {
            return OrbitType::from_history(std::move(*this));
        }
    };

  public:
    //! \brief Construct with an empty constant-parameter selection.
    ContinuousTimeEvolver(const OrdinaryDifferentialAlgebraicEquation& system);
    //! \brief Select named parameter values fixed across all trajectories and calls.
    ContinuousTimeEvolver(const OrdinaryDifferentialAlgebraicEquation& system, const RealValuation& constant_parameters);
    //! \brief Simulate a structured inclusion with an explicit per-step input policy.
    ContinuousTimeEvolver(const OrdinaryDifferentialAlgebraicInclusion&, const InputSamplingPolicy&,
                          const RealValuation& constant_parameters = RealValuation{});
    const RealValuation& constant_parameters() const { return _constant_parameters; }
    ContinuousTimeEvolver* clone() const override { return new ContinuousTimeEvolver(*this); }
    const SystemType& system() const override { return *_system; }

    //!@{
    //! \name Configuration for the class.
    //! \brief A reference to the configuration controlling the evolution.
    ConfigurationType& configuration() { return *this->_configuration; }
    const ConfigurationType& configuration() const { return *this->_configuration; }

    //!@{
    //! \name Simulation using points.
    //! \brief Compute an approximation to the orbit set.
    OrbitType orbit(const RealBoxType& initial_box, const TerminationType& termination) const;
    /** @brief Perform the specified evolution operation. */
    OrbitType orbit(const RealExpressionBoundedConstraintSet& initial_set, const TerminationType& termination) const;
    /** @brief Perform the specified evolution operation. */
    OrbitType orbit(const ApproximateListPointType& initial_list, const TerminationType& termination) const override;
    /** @brief Perform the specified evolution operation. */
    OrbitType orbit(UpperBoxType& initial_box, const TerminationType& termination) const;

    /** @brief Retain the actual sampled integration history. */
    EvolutionRun evolution_history(const ApproximateListPointType&, const TerminationType&) const;
    EvolutionRun evolution_history(const RealBoxType&, const TerminationType&) const;
    EvolutionRun evolution_history(const RealExpressionBoundedConstraintSet&, const TerminationType&) const;
    EvolutionRun evolution_history(const UpperBoxType&, const TerminationType&) const;

  private:
    ApproximateListPointType _canonical_initial(const ApproximateListPointType&) const;
    using SampleObserver = std::function<void(Checkpoint, const ApproximateTimeType&, Vector<FloatDPApproximation>)>;
    /** @brief Integrate one sampled path, recording every accepted step and its held inputs. */
    void _simulate_path(Pair<SizeType, ApproximatePointType>, const TerminationType&, const SampleObserver&) const;

  private:
    SharedPointer<SystemType> _system;
    SharedPointer<ConfigurationType> _configuration;
    RealValuation _constant_parameters;
    SharedPointer<const InputSamplingPolicy> _input_sampling;
    EffectiveVectorMultivariateFunction _dynamic_function;
    EffectiveVectorMultivariateFunction _auxiliary_function;
};

//! \brief Configuration for a ContinuousTimeEvolver<ApproximateTag>, essentially to control accuracy of evolution.
template<>
class ContinuousTimeEvolverConfiguration<ApproximateTag> : public ConfigurationInterface {
  public:
    using Paradigm = ApproximateTag;
    //! \brief Default constructor gives reasonable values.
    ContinuousTimeEvolverConfiguration();

    virtual ~ContinuousTimeEvolverConfiguration() = default;

  private:
    FloatDPApproximation _step_size;
    SamplingCounts _sampling_counts;

  public:
    Void set_step_size(double h) {
        ARIADNE_PRECONDITION(h > 0);
        _step_size = h;
    }
    const FloatDPApproximation& step_size() const { return _step_size; }

    //! \brief Named counts of initial sampling subintervals; default one per axis.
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

#endif // ARIADNE_CONTINUOUS_TIME_APPROXIMATE_EVOLVER_HPP
