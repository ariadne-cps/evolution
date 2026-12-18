/***************************************************************************
 *            discrete_time_evolver.hpp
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

/** @file evolution/discrete_time_evolver.hpp
 *  @brief Evolution by iteration of discrete-time maps.
 */

#ifndef ARIADNE_DISCRETE_TIME_EVOLVER_HPP
#define ARIADNE_DISCRETE_TIME_EVOLVER_HPP

#include <iostream>
#include <list>
#include <string>
#include <vector>

#include "evolution/configuration_interface.hpp"
#include "evolution/enclosure.hpp"
#include "evolution/discrete_evolution_history.hpp"
#include "evolution/evolver.decl.hpp"
#include "evolution/evolver_interface.hpp"
#include "function/function_interface.hpp"
#include "logging/logging.hpp"
#include "system/difference_algebraic_equation.hpp"
#include "utility/tuple.hpp"

namespace Ariadne {

/** @brief Enclosure represents evolution by iteration of discrete-time maps. */
class Enclosure;
/** @brief DifferenceAlgebraicEquation represents evolution by iteration of discrete-time maps. */
class DifferenceAlgebraicEquation;
template<class ES>
class Orbit;

/** @brief DiscreteTimeEvolverConfiguration<ValidatedTag> represents evolution by iteration of discrete-time maps. */
template<>
class DiscreteTimeEvolverConfiguration<ValidatedTag>;

/*! \brief A class for computing the evolution of an difference equation.
 */
template<>
class DiscreteTimeEvolver<ValidatedTag>
    : public EvolverInterface<ValidatedTag, DifferenceAlgebraicEquation, LabelledEnclosure, Integer> {
  public:
    using Paradigm = ValidatedTag;
    typedef EvolverInterface<ValidatedTag, DifferenceAlgebraicEquation, LabelledEnclosure, Integer> Interface;
    typedef DiscreteTimeEvolverConfiguration<ValidatedTag> ConfigurationType;
    typedef DifferenceAlgebraicEquation SystemType;
    typedef Integer TimeType;
    typedef Integer TerminationType;
    typedef LabelledEnclosure EnclosureType;
    typedef Pair<TerminationType, EnclosureType> TimedEnclosureType;
    typedef Orbit<EnclosureType> OrbitType;
    typedef ListSet<EnclosureType> EnclosureListType;
    typedef ValidatedFunctionPatchFactory FunctionFactoryType;

  public:
    //! \brief Default constructor.
    DiscreteTimeEvolver(const SystemType& system);

    /*! \brief Make a dynamically-allocated copy. */
    DiscreteTimeEvolver<ValidatedTag>* clone() const { return new DiscreteTimeEvolver<ValidatedTag>(*this); }

    /* \brief Get the internal system. */
    virtual const SystemType& system() const { return *_system; }

    //! \brief Make an enclosure from a computed box set.
    EnclosureType enclosure(const ExactBoxType&) const;

    //!@{
    //! \name Configuration for the class.

    //! \brief A reference to the configuration.
    ConfigurationType& configuration() { return *this->_configuration; }
    const ConfigurationType& configuration() const { return *this->_configuration; }

    //! \brief The class which constructs functions for the enclosures.
    const FunctionFactoryType function_factory() const;

    //!@}

    //!@{
    //! \name Evolution using abstract sets.
    //! \brief Compute an approximation to the orbit set using upper semantics.
    Orbit<EnclosureType> orbit(const EnclosureType& initial_set, const TerminationType& termination, Semantics semantics) const;
    /** @brief Compute or update evolution information. */
    Orbit<EnclosureType> orbit(const RealExpressionBoundedConstraintSet& initial_set, const TerminationType& termination, Semantics semantics) const;

    /** @brief Compute and retain the actual discrete evolution genealogy. */
    DiscreteEvolutionRun evolution_history(const EnclosureType&, const TerminationType&, Semantics) const;

  protected:
    /** @brief Perform one tick; all emitted outputs and successors belong to the next relative tick.
     *  @details Current-tick horizon and early termination are handled by the local runner.
     */
    virtual Void _evolution_step(List<TimedEnclosureType>& working_sets,
                                 EnclosureListType& final, EnclosureListType& reachable, EnclosureListType& intermediate,
                                 const TimedEnclosureType& current_set, const TerminationType& termination,
                                 Semantics semantics) const;

  private:
    EnclosureType _prepare_initial(const EnclosureType&, Semantics) const;
    DiscreteEvolutionStepResult _local_step(const DiscreteEvolutionCheckpoint&, const TerminationType&, Semantics) const;
    SharedPointer<SystemType> _system;
    SharedPointer<ConfigurationType> _configuration;
};

//! \brief Configuration for a DiscreteTimeEvolver<ValidatedTag>, essentially to control accuracy of evolution.
template<>
class DiscreteTimeEvolverConfiguration<ValidatedTag> : public ConfigurationInterface {
  public:
    using Paradigm = ValidatedTag;
    typedef double RealType;

    //! \brief Default constructor gives reasonable values.
    DiscreteTimeEvolverConfiguration();

    virtual ~DiscreteTimeEvolverConfiguration() = default;

  private:
    //! \brief Radius limit for optional premature termination of LOWER evolution.
    RealType _maximum_enclosure_radius;

    //! \brief Maximum bisection depth during initial admission; zero disables it.
    SizeType _initial_subdivision_depth = 0u;

    SizeType _recombination_group_size = 0u;
    EnclosureRecombinationContext _recombination_context;

    //! \brief Allow premature termination of lower evolution.
    Bool _enable_premature_termination;

  public:
    //! \brief Optional initial partition depth, independent of semantics and LOWER stopping.
    //! \details Nonzero opts into admission of the original admissible initial source.
    //! Do not enable this policy for a restart from an already reached enclosure.
    SizeType initial_subdivision_depth() const { return _initial_subdivision_depth; }
    Void set_initial_subdivision_depth(SizeType value) { _initial_subdivision_depth = value; }

    /** @brief Maximum group size for optional UPPER recombination between native ticks.
     *  @details Zero disables recombination; enabled groups require at least two
     *  checkpoints. LOWER and unsupported current-input charts remain unchanged.
     */
    SizeType recombination_group_size() const { return _recombination_group_size; }
    Void set_recombination_group_size(SizeType value) {
        if (value == 1u)
            throw std::invalid_argument("Recombination group size must be zero or at least two");
        _recombination_group_size = value;
    }
    /** @brief Numerical radius limit for recombination, independent of LOWER stopping. */
    const EnclosureRecombinationContext& recombination_context() const { return _recombination_context; }
    Void set_recombination_context(const EnclosureRecombinationContext& value) { _recombination_context = value; }

    const RealType& maximum_enclosure_radius() const { return _maximum_enclosure_radius; }
    Void set_maximum_enclosure_radius(const RealType value) { _maximum_enclosure_radius = value; }

    const Bool& enable_premature_termination() const { return _enable_premature_termination; }
    Void set_enable_premature_termination(const Bool value) { _enable_premature_termination = value; }

  public:
    /** @brief Perform the specified evolution operation. */
    virtual OutputStream& _write(OutputStream& os) const;
};

} // namespace Ariadne

#endif // ARIADNE_DISCRETE_TIME_EVOLVER_HPP
