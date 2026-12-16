/***************************************************************************
 *            continuous_time_validated_evolver.hpp
 *
 *  Copyright  2007-20  Alberto Casagrande, Pieter Collins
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

/** @file evolution/continuous_time_validated_evolver.hpp
 *  @brief Validated evolution of ordinary differential equations and inclusions.
 */

#ifndef ARIADNE_CONTINUOUS_TIME_VALIDATED_EVOLVER_HPP
#define ARIADNE_CONTINUOUS_TIME_VALIDATED_EVOLVER_HPP

#include <iostream>
#include <list>
#include <optional>
#include <string>
#include <vector>

#include "evolution/configuration_interface.hpp"
#include "evolution/genealogy_operation.hpp"
#include "evolution/genealogy_observation.hpp"
#include "evolution/continuous_dynamics.hpp"
#include "evolution/enclosure.hpp"
#include "evolution/evolution_history.hpp"
#include "evolution/evolver.decl.hpp"
#include "evolution/evolver_interface.hpp"
#include "evolution/orbit.hpp"
#include "function/function_interface.hpp"
#include "integration/adaptive_step_proposal.hpp"
#include "integration/coordinated_accuracy.hpp"
#include "integration/integrator_interface.hpp"
#include "integration/multifunction_integrator.hpp"
#include "integration/selected_inclusion_integrator.hpp"
#include "logging/logging.hpp"
#include "system/odae.hpp"
#include "system/odai.hpp"
#include "threading/workload.hpp"
#include "utility/tuple.hpp"

namespace Ariadne {

/** @brief OrdinaryDifferentialAlgebraicEquation: validated evolvers for vector fields. */
class OrdinaryDifferentialAlgebraicEquation;
template<class ES>
class Orbit;

using Mutex = std::mutex;
template<class T>
using LockGuard = std::lock_guard<T>;

/** @brief ContinuousTimeEvolverConfiguration<ValidatedTag>: validated evolvers for vector fields. */
template<>
class ContinuousTimeEvolverConfiguration<ValidatedTag>;
class ValidatedIntegrationStep;
class CoordinatedIntegrationController;

/** @brief RealExpressionBoundedConstraintSet: validated evolvers for vector fields. */
class RealExpressionBoundedConstraintSet;

//! \brief Compute continuous evolution of ODAE and ODAI declarations.
//!
//! The actual evolution steps are performed by the Integrator class.
template<>
class ContinuousTimeEvolver<ValidatedTag>
    : public EvolverInterface<ValidatedTag, ContinuousDynamics, LabelledEnclosure, Real> {
  public:
    typedef EvolverInterface<ValidatedTag, ContinuousDynamics, LabelledEnclosure, Real> Interface;
    typedef ContinuousTimeEvolverConfiguration<ValidatedTag> ConfigurationType;
    typedef ContinuousDynamics SystemType;
    typedef IntegratorInterface IntegratorType;
    typedef Real TimeType;
    typedef Dyadic TimeStepType;
    typedef TimeType TerminationType;
    typedef LabelledEnclosure EnclosureType;
    typedef ListSet<EnclosureType> EnclosureListType;
    /** @brief TimedEnclosureType: validated evolvers for vector fields. */
    struct TimedEnclosureType {
        TimeStepType first;
        EnclosureType second;
        SharedPointer<const ValidatedIntegrationStep> previous_carried_step;
        std::optional<AdaptiveStepProposal> step_history;
        // Immutable accepted numerical history: fork a private controller
        // before each attempt, and publish it only with the accepted endpoint.
        SharedPointer<const CoordinatedIntegrationController> controller;

        TimedEnclosureType(
            const TimeStepType& time,
            const EnclosureType& enclosure,
            SharedPointer<const ValidatedIntegrationStep> state = {},
            std::optional<AdaptiveStepProposal> history = std::nullopt,
            SharedPointer<const CoordinatedIntegrationController> accepted_controller = {})
            : first(time), second(enclosure),
              previous_carried_step(std::move(state)), step_history(std::move(history)),
              controller(std::move(accepted_controller)) {}

        /** @brief Read-only native state and clock, without conversion. */
        GenealogyObservation genealogy_observation(const std::shared_ptr<const void>& owner) const {
            return GenealogyObservation::make(owner, GenealogyStateKind::ORDINARY_ENCLOSURE, second,
                                              GenealogyClockKind::DYADIC_EVOLUTION_TIME, first);
        }
    };
    typedef Orbit<EnclosureType> OrbitType;
    typedef ValidatedFunctionPatchFactory FunctionFactoryType;

    /** @brief Local continuous computation kind, independent of coverage. */
    enum class StepKind : std::uint8_t {
        ADVANCE, INITIAL_SUBDIVISION, SUBDIVISION, RECONDITIONING, HORIZON, LOWER_SIZE_LIMIT
    };

    /** @brief Actual local contributions and complete successor checkpoints. */
    struct StepResult {
        StepKind kind;
        std::vector<EvolutionContribution<EnclosureType>> contributions;
        std::vector<TimedEnclosureType> successors;

        /** @brief Numerical meaning of a recorded successor. */
        GenealogyOperation genealogy_operation(std::size_t ordinal) const {
            (void)successors.at(ordinal);
            switch (kind) {
                case StepKind::ADVANCE: return GenealogyOperation::PROGRESSION;
                case StepKind::INITIAL_SUBDIVISION: return GenealogyOperation::INITIAL_SUBDIVISION;
                case StepKind::SUBDIVISION: return GenealogyOperation::SUBDIVISION;
                case StepKind::RECONDITIONING: return GenealogyOperation::RECONDITIONING;
                default: return GenealogyOperation::UNKNOWN;
            }
        }
    };

    /** @brief Common genealogy specialized with native continuous checkpoints. */
    using History = EvolutionHistory<TimedEnclosureType, StepResult>;

    /** @brief Completed run, retaining the numerical genealogy and publication order. */
    struct EvolutionRun {
        Semantics semantics;
        History history;
        std::vector<EvolutionCheckpointId> publication_order;

        const EnclosureType& initial() const { return history.object(history.root().value()).entries.front().work.second; }
        TimeDomainType time_domain_type() const { return TimeDomainType::CONTINUOUS; }

        /** @brief Consume the run and retain it in a lazily projected Orbit. */
        OrbitType into_orbit() && {
            return OrbitType::from_history(std::move(*this));
        }

        /** @brief Project the committed contributions in publication order. */
        OrbitType project_orbit() const {
            const auto root = history.root().value();
            OrbitType orbit(history.object(root).entries.front().work.second,
                            ContinuousTimeEvolver::time_domain_type(), semantics);
            for (const auto& id: publication_order) {
                const auto& local = history.object(id.trajectory).entries.at(id.entry).result.value();
                for (const auto& contribution: local.contributions)
                    append_evolution_contribution(orbit, contribution);
            }
            return orbit;
        }
    };

  private:
    //! \brief Synchronised wrapping of orbit to allow concurrent adjoining
    struct SynchronisedOrbit : public OrbitType {
        SynchronisedOrbit(const EnclosureType& initial, Semantics semantics)
            : OrbitType(initial, ContinuousTimeEvolver::time_domain_type(), semantics) {}
        Void adjoin_reach(const EnclosureType& set) override {
            LockGuard<Mutex> lock(_mux);
            OrbitType::adjoin_reach(set);
        }
        Void adjoin_intermediate(const EnclosureType& set) override {
            LockGuard<Mutex> lock(_mux);
            OrbitType::adjoin_intermediate(set);
        }
        Void adjoin_final(const EnclosureType& set) override {
            LockGuard<Mutex> lock(_mux);
            OrbitType::adjoin_final(set);
        }
        SizeType reach_size() {
            LockGuard<Mutex> lock(_mux);
            return OrbitType::reach().size();
        }

      private:
        Mutex _mux;
    };
    typedef DynamicWorkload<TimedEnclosureType, const TimeType&, Semantics, SharedPointer<SynchronisedOrbit>> WorkloadType;

  public:
    //! \brief Construct from an ODAE with optional trajectory-constant parameters.
    //! \details Autonomous and explicit-time ODAEs share the same evolution loop.
    //! Parameters remain enclosure coordinates across steps, subdivision and
    //! reconditioning. Parameterised evolution currently supports UPPER only.
    //! Auxiliary outputs may depend on state, explicit time and fixed parameters.
    //! The solver must provide structured reach and endpoint certificates.
    //! The enclosure factory is obtained from the common solver interface.
    ContinuousTimeEvolver(const OrdinaryDifferentialAlgebraicEquation&, const IntegratorInterface&);

    //! \brief Construct an ODAI evolver with one explicitly selected reach and evolve method.
    //! Supports UPPER and LOWER with the SAME original inclusion field.
    //! It never independently subdivides an initial LOWER enclosure. The
    //! selected input approximations bound a reachable trajectory
    //! family, whose rigorous outer numerical images are returned.
    //! This is NOT an INNER approximation and not an input sampling policy.
    //! The high-order method requires free numerical inputs and rejects
    //! unsupported preconditioning or a reach approximation without tube rigor.
    ContinuousTimeEvolver(const OrdinaryDifferentialAlgebraicInclusion&, const SingleFlowIntegratorBase&,
                          const InputApproximation& reach, const InputApproximation& evolve);
    //! \brief Use an already configured high-order inclusion solver.
    //! \details Preserve its common numerical settings, including symbolic
    //! policy and supported affine configuration, without rebuilding it from
    //! the local single-flow solver. Coordinated accuracy is still opt-in.
    ContinuousTimeEvolver(const OrdinaryDifferentialAlgebraicInclusion&, const SelectedParametricMultifunctionIntegrator&);

    //! \brief Select the first-order Taylor integrator explicitly for an ODAI.
    //! Its structured outer reach and endpoint maps support both semantics.
    //! Under LOWER they retain the continuation of a known nonempty reached
    //! subset; new velocity coordinates enclose all admissible histories.
    ContinuousTimeEvolver(const OrdinaryDifferentialAlgebraicInclusion&, const TaylorMultifunctionIntegrator&);

    //! \brief Make a dynamically-allocated copy.
    ContinuousTimeEvolver<ValidatedTag>* clone() const { return new ContinuousTimeEvolver<ValidatedTag>(*this); }

    //! \brief Get the internal system.
    virtual const SystemType& system() const { return *_system; }

    //! \brief Make an enclosure from a computed box set.
    EnclosureType enclosure(const ExactBoxType&) const;

    //!@{
    //! \name Configuration for the class.
    //! \brief A reference to the configuration controlling the evolution.
    ConfigurationType& configuration() { return *this->_configuration; }
    const ConfigurationType& configuration() const { return *this->_configuration; }

    //! \brief The class which constructs functions for the enclosures.
    const FunctionFactoryType& function_factory() const;

    //!@}

    //!@{
    //! \name Evolution using abstract sets.
    //! \brief Compute an approximation to the orbit set using upper semantics.
    OrbitType orbit(const EnclosureType& initial_set, const TimeType& time, Semantics semantics) const;
    /** @brief Explicit detached reference execution for migration benchmarks and regressions. */
    OrbitType orbit_flat(const EnclosureType&, const TimeType&, Semantics) const;
    /** @brief Perform the specified evolution operation. */
    OrbitType orbit(const RealVariablesBox& initial_set, const TimeType& time, Semantics semantics) const;
    /** @brief Perform the specified evolution operation. */
    OrbitType orbit(const RealExpressionBoundedConstraintSet& initial_set, const TimeType& time, Semantics semantics) const;

    /** @brief Compute and retain genealogy for an ordinary validated equation or inclusion. */
    EvolutionRun evolution_history(const EnclosureType&, const TimeType&, Semantics) const;

    //!@}

  protected:
    Void _process_timed_enclosure(WorkloadType::Access& workload, const TimedEnclosureType& current_timed_set,
                                  const TimeType& maximum_time, Semantics semantics, SharedPointer<SynchronisedOrbit> result) const;

    StepResult _process_timed_enclosure_step(const TimedEnclosureType& current_timed_set,
                                             const TimeType& maximum_time, Semantics semantics) const;

    /** @brief Perform the specified evolution operation. */
    Void _append_initial_set(WorkloadType& workload, const TimeStepType& initial_time, const EnclosureType& current_set) const;

    ValidatedIntegrationStep _inclusion_step(const EnclosureType&, const TimeStepType&,
                                             const StepSizeType& maximum_step) const;

  private:
    EnclosureType _prepare_initial(const EnclosureType&, Semantics) const;
    std::optional<StepResult> _initial_subdivision(const TimedEnclosureType&) const;
    StepResult _local_step(const TimedEnclosureType&, const TimeType&, Semantics, SizeType reach_count) const;
    const IntegratorBase* _native_integrator() const;
    SharedPointer<SystemType> _system;
    SharedPointer<IntegratorType> _integrator;
    SharedPointer<SelectedParametricMultifunctionIntegrator> _inclusion_integrator;
    SharedPointer<TaylorMultifunctionIntegrator> _taylor_inclusion_integrator;
    FunctionFactoryType _function_factory;
    SharedPointer<ConfigurationType> _configuration;
};

//! \brief Configuration for a ContinuousTimeEvolver<ValidatedTag>, essentially for controlling the accuracy of continuous evolution methods.
template<>
class ContinuousTimeEvolverConfiguration<ValidatedTag> : public ConfigurationInterface {
  public:
    using Paradigm = ValidatedTag;
    typedef ExactDouble RealType;
    typedef ApproximateDouble ApproximateRealType;

    //! \brief Default constructor gives reasonable values.
    ContinuousTimeEvolverConfiguration();

    ~ContinuousTimeEvolverConfiguration() override = default;

  private:
    //! \brief The maximum allowable step size for integration.
    //! Decreasing this value increases the accuracy of the computation.
    RealType _maximum_step_size;

    //! \brief Reuse accepted numerical step sizes along each continuous branch.
    Bool _enable_adaptive_step_proposal = true;

    //! \brief Explicit opt-in; absence retains the established evolution path.
    std::optional<CoordinatedAccuracyConfiguration> _coordinated_accuracy;

    //! \brief Optional hard parameter cap for Integration's reconditioning policy.
    std::optional<SizeType> _maximum_reconditioning_parameters;

    //! \brief The maximum allowable radius of a basic set during integration.
    //! Decreasing this value increases the accuracy of the computation of an over-approximation.
    RealType _maximum_enclosure_radius;

    //! \brief The maximum allowable approximation error in the parameter-to-space mapping of an enclosure set.
    //! Decreasing this value increases the accuracy of the computation of an over-approximation.
    RealType _maximum_spacial_error;

    //! \brief Enable reconditioning of basic sets.
    Bool _enable_reconditioning;

    //! \brief Enable subdivisions of basic sets along evolution for upper semantics.
    //! \details Subdivisions are always allowed on the initial set.
    Bool _enable_subdivisions;

  public:
    const RealType& maximum_step_size() const { return _maximum_step_size; }
    Void set_maximum_step_size(const ApproximateRealType value) { _maximum_step_size = cast_exact(value); }

    //! \brief Enable history-based proposals; false always proposes the configured cap.
    Bool enable_adaptive_step_proposal() const { return _enable_adaptive_step_proposal; }
    Void set_enable_adaptive_step_proposal(Bool value) { _enable_adaptive_step_proposal = value; }

    //! \brief Optional numerical controller settings, without trajectory history.
    //! \details Shared by UPPER and LOWER equations and inclusions, with or
    //! without external clock/parameter conditioning or a supported affine
    //! frame. Native interval and symbolic policies are supported; directional certificates are optional.
    //! Inclusions use the prescribed bound-supplied contract and do not support
    //! native local retuning. Integration owns the numerical decisions,
    //! including the optional reconditioning plan.
    //! The controller's duration settings replace the legacy adaptive proposal.
    const std::optional<CoordinatedAccuracyConfiguration>& coordinated_accuracy() const { return _coordinated_accuracy; }
    Void set_coordinated_accuracy(const CoordinatedAccuracyConfiguration& settings) { _coordinated_accuracy = settings; }
    Void clear_coordinated_accuracy() { _coordinated_accuracy.reset(); }

    //! \brief Optional hard cap on the reconditioned parameter domain.
    //! \details Applies to the coordinated policy when reconditioning is
    //! enabled; absence leaves its dimension uncapped. No legacy policy
    //! or default is changed.
    const std::optional<SizeType>& maximum_reconditioning_parameters() const { return _maximum_reconditioning_parameters; }
    Void set_maximum_reconditioning_parameters(std::optional<SizeType> value) { _maximum_reconditioning_parameters = value; }

    const RealType& maximum_enclosure_radius() const { return _maximum_enclosure_radius; }
    Void set_maximum_enclosure_radius(const ApproximateRealType value) { _maximum_enclosure_radius = cast_exact(value); }

    const RealType& maximum_spacial_error() const { return _maximum_spacial_error; }
    Void set_maximum_spacial_error(const ApproximateRealType value) { _maximum_spacial_error = cast_exact(value); }

    const Bool& enable_reconditioning() const { return _enable_reconditioning; }
    Void set_enable_reconditioning(const Bool value) { _enable_reconditioning = value; }

    const Bool& enable_subdivisions() const { return _enable_subdivisions; }
    Void set_enable_subdivisions(const Bool value) { _enable_subdivisions = value; }

  public:
    /** @brief Perform the specified evolution operation. */
    OutputStream& _write(OutputStream& os) const override;
};

} // namespace Ariadne

#endif // ARIADNE_CONTINUOUS_TIME_VALIDATED_EVOLVER_HPP
