/***************************************************************************
 *            evolution/hybrid_discrete_time_evolver.hpp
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

/** @file evolution/hybrid_discrete_time_evolver.hpp
 *  @brief Validated evolution of native equation/inclusion discrete hybrid automata.
 */

#ifndef ARIADNE_HYBRID_DISCRETE_TIME_EVOLVER_HPP
#define ARIADNE_HYBRID_DISCRETE_TIME_EVOLVER_HPP

#include <memory>
#include <optional>
#include <vector>

#include "evolution/configuration_interface.hpp"
#include "evolution/evolver.decl.hpp"
#include "evolution/evolver_interface.hpp"
#include "evolution/hybrid_discrete_time_upper_scheduler.hpp"
#include "system/discrete_time_hybrid_automaton_interface.hpp"

namespace Ariadne {

//! \brief Exact absolute integer indices of an initial enclosure and horizon.
//! \details Avoid inferring an integer index from a validated real-time range.
class HybridDiscreteTimeTerminationCriterion {
  public:
    HybridDiscreteTimeTerminationCriterion(Integer initial_index, Integer termination_index);
    const Integer& initial_index() const { return _initial_index; }
    const Integer& termination_index() const { return _termination_index; }

  private:
    Integer _initial_index;
    Integer _termination_index;
};

//! \brief A LOWER-reachable hybrid discrete node with original branch provenance.
//! \details Index and parent refer to the immutable exploration tree; the
//! inclusion/equation image remains an outer enclosure, not an INNER image.
struct HybridDiscreteTimeLowerNode {
    Integer index;
    HybridEnclosure enclosure;
    std::optional<SizeType> parent;
    std::optional<HybridDiscreteTimePlannedBranch> incoming_branch; //!< Absent on initial admission edges.
};

//! \brief Whether a LOWER branch reached the horizon or lacks a continuation.
//! \details UNCERTIFIED is not a proof of emptiness or impossibility.
enum class HybridDiscreteTimeLowerTerminalKind {
    HORIZON,
    UNCERTIFIED
};

//! \brief Terminal reference in an indexed LOWER branch tree.
struct HybridDiscreteTimeLowerTerminal {
    SizeType node_index;
    HybridDiscreteTimeLowerTerminalKind kind;
};

//! \brief A provenance-preserving LOWER exploration independent of UPPER.
//! \details All nodes use the exact same evolution kernels and branch
//! certificates as orbit(LOWER). An UNCERTIFIED terminal is diagnostic:
//! it must not be presented as a reached final state.
struct HybridDiscreteTimeLowerExploration {
    Integer initial_index;
    Integer termination_index;
    std::vector<HybridDiscreteTimeLowerNode> nodes;
    std::vector<HybridDiscreteTimeLowerTerminal> terminals;
    std::shared_ptr<const HybridDiscreteEvolutionRun> genealogy = {}; //!< Actual run; absent for manually assembled explorations.
};

//! \brief Hard node budget for validated UPPER exploration or LOWER progression.
template<>
class HybridDiscreteTimeEvolverConfiguration<ValidatedTag> : public ConfigurationInterface {
  public:
    using Paradigm = ValidatedTag;
    HybridDiscreteTimeEvolverConfiguration();
    SizeType maximum_nodes() const { return _maximum_nodes; }
    Void set_maximum_nodes(SizeType value);
    //! \brief Optional bisection depth of the actual initial source; zero disables it.
    //! \details Never enable for a restart from an already reached enclosure.
    SizeType initial_subdivision_depth() const { return _initial_subdivision_depth; }
    Void set_initial_subdivision_depth(SizeType value) { _initial_subdivision_depth = value; }
    OutputStream& _write(OutputStream& os) const override;

  private:
    SizeType _maximum_nodes;
    SizeType _initial_subdivision_depth = 0u;
};

//! \brief Validated hybrid discrete-time evolution with UPPER branching
//! and certified whole-source LOWER continuations.
//! \details All possible certified UPPER branches consume one tick; uncertain
//! predicates retain alternatives. No branch priority, time-zero jump,
//! implicit merging is imposed. Bounded-input inclusion progressions and
//! transitions to equation or inclusion modes are supported with or
//! without algebraic auxiliary outputs. Guard, invariant and reset
//! expressions may refer to these outputs via the correlated enclosure.
//! A transition into an auxiliary-bearing inclusion target installs a
//! fresh independent arrival input only after applying the source reset. Full input
//! boxes are attached at the current index; each progression introduces
//! a new independent input box. An already-bound current input belongs
//! to the supplied joint state/input source and may have a restricted
//! domain or constraints. Preserve it without widening or resampling,
//! provided the binding is compatible with the model's declared box.
//! Completeness is relative to the supplied joint source; the caller's
//! nonempty reached-subset premise for LOWER applies to that joint set.
//! Newly allocated input boxes remain full and independent.
//! LOWER is available through orbit() for equation and bounded-input
//! inclusion modes. Both semantics use the same validated set-image map;
//! a full independent input box is preserved at every discrete tick.
//! Both semantics may partition the actual admissible initial source before
//! the first tick. Neither splits already reached outer enclosures into
//! independently published children. Every hybrid branch
//! that is certainly admissible on the WHOLE current LOWER enclosure
//! advances separately, retaining its own location and event history.
//! All such branch images are aggregated, with no event priority and
//! no splitting of an evolving numerical enclosure into arbitrary children.
//! PERMISSIVE reset and uninterrupted progression are independent:
//! each is returned when its own preconditions are certain. UNKNOWN
//! guard or invariant evidence never becomes a certain branch;
//! URGENT events block progression as prescribed by the model.
//! If no certified continuation reaches the requested horizon, LOWER
//! returns normally with the already reached subsets. orbit.final() is
//! empty when no certified branch reaches that horizon; this is not
//! a proof of unreachability or a malformed-model error.
//! All equation and inclusion modes apply the same set-valued map as UPPER,
//! keeping full input boxes and auxiliary correlations. A reset may
//! target equation or inclusion modes, with full fresh arrival inputs.
//! Unresolved branches are not admitted; competing certified branches
//! are retained without independent witness selection.
//! Positive LOWER reachability assumes a nonempty reached subset in
//! the caller's initial enclosure, as in ordinary validated evolution.
//! Symbolic constrained sources may be propagated without an eager
//! feasibility check; an empty symbolic result is not a positive
//! reachability certificate. Zero horizon needs no event decision.
//! orbit_with_blocked() and explore() retain their UPPER-only typed contract.
//! explore_lower() exposes the LOWER tree with event/parent provenance;
//! UNCERTIFIED leaves never contribute to orbit(LOWER).final().
//! A blocked UPPER leaf is not an orbit.final() enclosure: retrieve it
//! through orbit_with_blocked() or explore().
template<>
class HybridDiscreteTimeEvolver<ValidatedTag>
    : public EvolverInterface<ValidatedTag, DiscreteTimeHybridAutomatonInterface,
                              HybridEnclosure, HybridDiscreteTimeTerminationCriterion> {
  public:
    using Paradigm = ValidatedTag;
    using Interface = EvolverInterface<ValidatedTag, DiscreteTimeHybridAutomatonInterface,
                                       HybridEnclosure, HybridDiscreteTimeTerminationCriterion>;
    using SystemType = DiscreteTimeHybridAutomatonInterface;
    using ConfigurationType = HybridDiscreteTimeEvolverConfiguration<ValidatedTag>;
    using TimeType = Integer;
    using TerminationType = HybridDiscreteTimeTerminationCriterion;
    using EnclosureType = HybridEnclosure;
    using InitialType = EnclosureType;
    using OrbitType = Orbit<EnclosureType>;
    using ResultType = OrbitType;

    explicit HybridDiscreteTimeEvolver(const SystemType& system);
    HybridDiscreteTimeEvolver(const HybridDiscreteTimeEvolver& other);
    HybridDiscreteTimeEvolver<ValidatedTag>* clone() const override;
    const SystemType& system() const override { return *_system; }
    ConfigurationType& configuration() { return *_configuration; }
    const ConfigurationType& configuration() const { return *_configuration; }

    OrbitType orbit(const EnclosureType& initial, const TerminationType& termination,
                    Semantics semantics) const override;
    //! \brief Preserve blocked leaves separately from horizon-only orbit.final().
    HybridDiscreteTimeUpperOrbitProjection orbit_with_blocked(
        const EnclosureType& initial, const TerminationType& termination,
        Semantics semantics) const;
    //! \brief Full UPPER branch tree with index, event and parent provenance.
    HybridDiscreteTimeUpperExploration explore(
        const EnclosureType& initial, const TerminationType& termination,
        Semantics semantics) const;
    //! \brief Inspect all certified LOWER successors and uncertified leaves.
    //! \details Does not invent a witness at a discarded source or replace
    //! an uncertain precondition by a chosen input/parameter subbox.
    HybridDiscreteTimeLowerExploration explore_lower(
        const EnclosureType& initial, const TerminationType& termination) const;

  private:
    std::shared_ptr<const SystemType> _system;
    std::shared_ptr<ConfigurationType> _configuration;
};

} // namespace Ariadne

#endif // ARIADNE_HYBRID_DISCRETE_TIME_EVOLVER_HPP
