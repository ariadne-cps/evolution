/***************************************************************************
 *            enclosure.hpp
 *
 *  Copyright  2011-20  Pieter Collins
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

/** @file evolution/enclosure.hpp
 *  @brief Validated enclosures for continuous dynamics.
 */

#ifndef ARIADNE_ENCLOSURE_HPP
#define ARIADNE_ENCLOSURE_HPP

#include <iosfwd>
#include <optional>
#include <vector>

#include "algebra/vector.hpp"
#include "drawing/drawer_interface.hpp"
#include "drawing/labelled_graphics_interface.hpp"
#include "function/constraint.hpp"
#include "function/function_model.hpp"
#include "function/function_patch.hpp"
#include "geometry/box.hpp"
#include "geometry/set_interface.hpp"
#include "numeric/numeric.hpp"
#include "symbolic/identifier.hpp"
#include "utility/container.hpp"

namespace Ariadne {

/** @brief ValidatedConstrainedImageSet: validated enclosures for continuous dynamics. */
class ValidatedConstrainedImageSet;

/** @brief ValidatedAffineConstrainedImageSet: validated enclosures for continuous dynamics. */
class ValidatedAffineConstrainedImageSet;
/** @brief BoundedConstraintSet: validated enclosures for continuous dynamics. */
class BoundedConstraintSet;
class ReconditioningPlan;

template<class BS>
class ListSet;

template<class T>
class Space;
using RealSpace = Space<Real>;

template<class IVL>
class VariablesBox;
using RealVariablesBox = VariablesBox<RealInterval>;

/** @brief Variables2d: validated enclosures for continuous dynamics. */
struct Variables2d;

typedef Constraint<ValidatedScalarMultivariateFunctionPatch, FloatDPBounds> ValidatedConstraintModel;

typedef Dyadic StepSizeType;

/** @brief EnclosureConfiguration: validated enclosures for continuous dynamics. */
class EnclosureConfiguration {
  private:
    ValidatedFunctionPatchFactory _function_factory;
    SizeType _reconditioning_num_blocks;

  public:
    /** @brief Construct the object. */
    explicit EnclosureConfiguration(ValidatedFunctionPatchFactory function_factory, SizeType reconditioning_num_blocks = 3u);
    explicit EnclosureConfiguration(const ValidatedFunctionPatchFactory::Interface& function_factory, SizeType reconditioning_num_blocks = 3u)
        : EnclosureConfiguration(ValidatedFunctionPatchFactory(function_factory.clone()), reconditioning_num_blocks) {}
    const ValidatedFunctionPatchFactory& function_factory() const { return _function_factory; }
    SizeType reconditioning_num_blocks() const { return _reconditioning_num_blocks; }
    EnclosureConfiguration& set_reconditioning_num_blocks(SizeType num_blocks) {
        ARIADNE_PRECONDITION(num_blocks > 0u);
        _reconditioning_num_blocks = num_blocks;
        return *this;
    }
    /** @brief Apply the specified operation. */
    friend OutputStream& operator<<(OutputStream& os, const EnclosureConfiguration& ec);
};

/** @brief EnclosureVariableKind: validated enclosures for continuous dynamics. */
/** @brief Explicit argument layout; global time is never a physical state. */
enum class EnclosureFunctionArguments : std::uint8_t { STATE,
                                                       STATE_TIME,
                                                       STATE_PARAMETERS,
                                                       STATE_TIME_PARAMETERS,
                                                       STATE_INPUTS,
                                                       STATE_AUXILIARY,
                                                       STATE_TIME_AUXILIARY };

constexpr Bool enclosure_has_time_argument(EnclosureFunctionArguments arguments) {
    return arguments == EnclosureFunctionArguments::STATE_TIME || arguments == EnclosureFunctionArguments::STATE_TIME_PARAMETERS;
}
constexpr Bool enclosure_has_parameter_arguments(EnclosureFunctionArguments arguments) {
    return arguments == EnclosureFunctionArguments::STATE_PARAMETERS || arguments == EnclosureFunctionArguments::STATE_TIME_PARAMETERS;
}
// STATE_INPUTS binds the current input sample/set, not fixed parameters
// or all historical INPUT coordinates carried by the enclosure.
constexpr Bool enclosure_has_input_arguments(EnclosureFunctionArguments arguments) {
    return arguments == EnclosureFunctionArguments::STATE_INPUTS;
}

enum class EnclosureVariableKind : std::uint8_t { INITIAL,
                                                  TEMPORAL,
                                                  PARAMETER,
                                                  INPUT,
                                                  NOISE,
                                                  ERROR,
                                                  UNKNOWN };
/** @brief Apply the specified operation. */
OutputStream& operator<<(OutputStream& os, const EnclosureVariableKind& vk);
/** @brief Perform the specified evolution operation. */
List<Identifier> canonical_variable_names(const List<EnclosureVariableKind>& vks);

//! \ingroup DynamicsModule
//! \brief An enclosure for part of the reachable or evolved set of a dynamical system.
//! Defined as \f$x=f(s)\f$ for \f$s\in D\f$ satisfying \f$g(s)\leq0\f$ and \f$h(s)=0\f$.
class Enclosure
    : public Drawable2dInterface {
    // Public entry points validate dimensions before mutation. Factory creation,
    // composition and restriction preserve argument dimensions; parameter
    // extension embeds every map and appends its variable kind together.
    struct StateDirectionSlab {
        Vector<FloatDPBounds> direction;
        UpperIntervalType bounds;
    };
    struct ConstantParameterBinding {
        List<Identifier> names;
        ExactBoxType domain;
        ValidatedVectorMultivariateFunctionPatch function;
    };
    // The complete joint chart is stored as a single value. Keep the singleton
    // inline: do not introduce a heap allocation on the existing hot path.
    struct PatchData {
        ExactBoxType _domain;
        EffectiveVectorMultivariateFunction _auxiliary_mapping;
        EnclosureFunctionArguments _auxiliary_arguments = EnclosureFunctionArguments::STATE;
        SizeType _auxiliary_parameter_count = 0u;
        ValidatedVectorMultivariateFunctionPatch _state_function;
        // Independent outer bounds for exact physical linear observables.
        // These are certificates, not new state or parameter coordinates.
        std::vector<StateDirectionSlab> _state_direction_slabs;
        ValidatedScalarMultivariateFunctionPatch _time_function;
        ValidatedScalarMultivariateFunctionPatch _dwell_time_function;
        std::optional<ConstantParameterBinding> _constant_parameters;
        List<ValidatedConstraintModel> _constraints;
        mutable ExactBoxType _reduced_domain;

        List<EnclosureVariableKind> _variable_kinds;
    };
    PatchData _patch;

    EnclosureConfiguration _configuration;

    List<Bool> _protected_parameter_axes() const;
    Bool _expose_constant_parameter_errors();
    Void _constrain_constant_parameters();

  public:
    typedef EnclosureConfiguration ConfigurationType;

    /** @brief Evidence that a represented patch contains an exact reachable point.
     *  UNKNOWN is absence of proof, not a proof of emptiness.
     */
    enum class ReachabilityEvidence : std::uint8_t { UNKNOWN, EXISTENTIAL, PARAMETRIC };

    /** @brief Borrowed, read-only restriction of a shared representation chart. */
    class RestrictedPatchView;

    /** @brief Inspect the patches of one enclosure, without cloning their models.
     *  @details The current representation supplies a singleton list, even for
     *  an infeasible chart. Patches are not independent evolution successors.
     *  Views and references obtained from them borrow this enclosure's storage;
     *  do not retain them across mutation, move or destruction of the owner.
     */
    std::vector<RestrictedPatchView> patches() const &;
    std::vector<RestrictedPatchView> patches() const && = delete;

    /** @brief Aggregate reachable-witness evidence, independently of Semantics.
     *  @details This initial API does not yet track reachability provenance.
     *  Until evidence transfer is implemented, the result is UNKNOWN.
     */
    ReachabilityEvidence reachability_evidence() const noexcept;

  public:
    //! \brief Construct a set with \f$D=\emptyset\f$ in \f$\mathbb{R}^0\f$.
    explicit Enclosure();
    //! \brief Construct a set with \f$D=\emptyset\f$ in \f$\mathbb{R}^0\f$.
    explicit Enclosure(const EnclosureConfiguration& config);
    //! \brief Construct a representation of the box \a bx.
    explicit Enclosure(const RealBox& bx, const EnclosureConfiguration& config);
    //! \brief Construct a representation of the box \a bx.
    explicit Enclosure(const ExactBoxType& bx, const EnclosureConfiguration& config);
    //! \brief Construct the set with parameter domain \a d and image function \a f.
    explicit Enclosure(const ExactBoxType& d, const ValidatedVectorMultivariateFunction& f, const EnclosureConfiguration& config);
    //! \brief Construct the set with parameter domain \a d, image function \a f and constraints \a c.
    explicit Enclosure(const ExactBoxType& d, const ValidatedVectorMultivariateFunction& f, const List<ValidatedConstraint>& c, const EnclosureConfiguration& config);
    //! \brief Construct the set with parameter domain \a d, image function \a sf, time function \a tf and constraints \a c.
    explicit Enclosure(const ExactBoxType& d, const ValidatedVectorMultivariateFunction& sf, const ValidatedScalarMultivariateFunction& tf, const List<ValidatedConstraint>& c, const EnclosureConfiguration& config);
    //! \brief Construct the set with domain \a d, space function \a sf, time function \a tf, negative constraints \a g and equality constraints \a h.
    //!   (Not currently implemented.)
    explicit Enclosure(const ExactBoxType& d, const ValidatedVectorMultivariateFunction& sf, const ValidatedScalarMultivariateFunction tf, const ValidatedVectorMultivariateFunction& g, const ValidatedVectorMultivariateFunction& h, const EnclosureConfiguration& fac);
    //! \brief Construct from an exact bounded constraint \a set.
    explicit Enclosure(const BoundedConstraintSet& set, const EnclosureConfiguration& fac);

    //! \brief Create a dynamically-allocated copy.
    virtual Enclosure* clone() const override;

    //! \brief The classes used to work with the set.
    const EnclosureConfiguration& configuration() const;

    //! \brief The parameter domain \f$D\f$.
    ExactBoxType domain() const;
    /** @brief Perform the specified evolution operation. */
    ExactBoxType parameter_domain() const;
    //! \brief A subset of the parameter domain containing all feasible points.
    ExactBoxType reduced_domain() const;
    //! \brief An over-approximation to the image of \f$D\f$ under \f$f\f$.
    ExactBoxType codomain() const;
    //! \brief The function giving the state \c x in terms of parameters \c s, \f$x=\xi(s)\f$.
    const ValidatedVectorMultivariateFunctionPatch& state_function() const;
    //! \brief The function giving the time \c t in terms of parameters \c s, \f$t=\tau(s)\f$.
    const ValidatedScalarMultivariateFunctionPatch& time_function() const;
    //! \brief The function giving the auxiliary variables in terms of parameters \c s.
    const ValidatedVectorMultivariateFunctionPatch auxiliary_function() const;
    //! \brief The function giving the state and auxiliary variables in terms of parameters \c s.
    const ValidatedVectorMultivariateFunctionPatch state_auxiliary_function() const;
    //! \brief The function giving the state, time and auxiliary variables in terms of parameters \c s.
    const ValidatedVectorMultivariateFunctionPatch state_time_auxiliary_function() const;
    //! \brief The function giving the time since the last discrete jump in terms of the parameters \c s.
    const ValidatedScalarMultivariateFunctionPatch& dwell_time_function() const;
    //! \brief The function \c g of the constrants \f$g(s)\in C\f$.
    const ValidatedVectorMultivariateFunctionPatch constraint_function() const;
    //! \brief The bounds \c C of the constrants \f$g(s)\in C\f$.
    const ExactBoxType constraint_bounds() const;
    //! \brief The function of parameters \a s giving the \a i<sup>th</sup> state variable.
    const ValidatedScalarMultivariateFunctionPatch get_function(SizeType i) const;

    //! \brief Set the auxiliary function.
    Void set_auxiliary_mapping(const EffectiveVectorMultivariateFunction& aux,
                               EnclosureFunctionArguments arguments = EnclosureFunctionArguments::STATE,
                               SizeType parameter_count = 0u);
    EnclosureFunctionArguments auxiliary_arguments() const;
    //! \brief The declared number of fixed parameter arguments in the auxiliary mapping.
    SizeType auxiliary_parameter_count() const;
    ValidatedVectorMultivariateFunctionPatch argument_function(EnclosureFunctionArguments, SizeType parameter_count = 0u) const;
    //! \brief Select the last count physical parameter values. Unbound generic
    //! enclosures use their PARAMETER coordinates in declared order.
    ValidatedVectorMultivariateFunctionPatch constant_parameter_function(SizeType count) const;
    //! Select the most recent count INPUT coordinates, in their original order.
    //! The earlier INPUT axes remain independent history, not current inputs.
    ValidatedVectorMultivariateFunctionPatch input_parameter_function(SizeType count) const;
    Bool has_constant_parameter_binding() const;
    RealSpace constant_parameter_space() const;
    const ExactBoxType& constant_parameter_domain() const;
    SizeType constant_parameter_count() const;
    SizeType number_of_protected_parameters() const;
    //! \brief Bind a named physical parameter map, intersecting its values with
    //! the declared domain. Uniform map errors become persistent coordinates.
    Void bind_constant_parameters(const RealSpace&, const ExactBoxType&,
                                  const ValidatedVectorMultivariateFunctionPatch&);
    //! \brief Adjoin and bind a model declaration's physical coordinates once.
    Void adjoin_constant_parameters(const RealSpace&, const ExactBoxType&);
    //! \brief Get the auxiliary function.
    const EffectiveVectorMultivariateFunction& auxiliary_mapping() const;

    //! \brief A list detailing the kind of variable each of the domain parameters represents.
    const List<EnclosureVariableKind>& variable_kinds() const;
    //! \brief Append independent coordinates of the declared kind without adding state variables.
    //! Existing maps, constraints and reduced domains retain their dependencies.
    Void adjoin_parameters(const ExactBoxType& parameters, EnclosureVariableKind kind);
    //! \brief Substitutes the expression \f$x_j=v(x_1,\ldots,x_{j-1},x_{j+1}\ldots,x_n)\f$ into the function and constraints.
    //! Requires that \f$v(D_1,\ldots,D_{j-1},D_{j+1}\ldots,D_n) \subset D_j\f$ where \f$D\f$ is the domain.
    Void substitute(SizeType j, ValidatedScalarMultivariateFunctionPatch v);
    //! \brief Substitutes the expression \f$x_j=c\f$ into the function and constraints.
    Void substitute(SizeType j, FloatDP c);

    //! \brief Replace the absolute time map, preserving the dwell time and state.
    Void set_time_function(const ValidatedScalarMultivariateFunctionPatch& time);

    //! \brief Set the time function to zero.
    Void clear_time();

    //! \brief Apply the map \f$r\f$ to the enclosure, obtaining \f$\phi'(s)=r(\phi(s))(x,h)\f$ and \f$\tau'(s)=\tau(s)\f$. \f$f\f$. The state variables are unchanged.
    Void apply_map(ValidatedVectorMultivariateFunction r);
    //! \brief Apply the map \f$r\f$ to the enclosure, obtaining \f$\phi'(s)=r(\phi(s))(x,h)\f$ and \f$\tau'(s)=\tau(s)\f$. \f$f\f$. The auxiliary function is updated to \a aux.
    Void apply_map(ValidatedVectorMultivariateFunction r, EffectiveVectorMultivariateFunction aux,
                   EnclosureFunctionArguments source_arguments = EnclosureFunctionArguments::STATE,
                   EnclosureFunctionArguments auxiliary_arguments = EnclosureFunctionArguments::STATE);
    //! \brief Apply the map \f$r\f$ to the enclosure, obtaining \f$\phi'(s)=r(\phi(s))(x,h)\f$ and \f$\tau'(s)=\tau(s)\f$. \f$f\f$. The state variables are unchanged. Absolute and dwell time are both increased by one.
    Void apply_discrete_time_map_step(ValidatedVectorMultivariateFunction r);
    //! \brief Apply the flow \f$\xi'(s)=\phi(\xi(s),h)\f$ and \f$\tau'(s)=\tau(s)+h\f$.
    Void apply_fixed_evolve_step(ValidatedVectorMultivariateFunction phi, StepSizeType h);
    //! \brief Replace the state map directly by a mapping over the current
    //! parameter domain, then advance time by \a h.
    Void apply_parameterised_fixed_evolve_step(
        ValidatedVectorMultivariateFunctionPatch state, StepSizeType h);
    //! \brief Apply the flow \f$xi'(s)=\phi(\xi(s),\epsilon(\xi(s)))\f$, \f$\tau'(s)=\tau(s)+\epsilon(\xi(s))\f$.
    Void apply_space_evolve_step(ValidatedVectorMultivariateFunction phi, ValidatedScalarMultivariateFunction elps);
    //! \brief Apply the flow \f$xi'(s)=\phi(\xi(s),\epsilon(\xi(s),\tau(s)))\f$, \f$\tau'(s)=\tau(s)+\epsilon(\xi(s),\tau(s))\f$.
    Void apply_spacetime_evolve_step(ValidatedVectorMultivariateFunction phi, ValidatedScalarMultivariateFunction elps);
    //! \brief Set \f$\xi'(s)=\phi(\xi(s),\epsilon(s))\f$ and \f$\tau'(s)=\tau(s)+\epsilon(s)\f$.
    Void apply_parameter_evolve_step(ValidatedVectorMultivariateFunction phi, ValidatedScalarMultivariateFunction elps);
    //! \brief Apply the same elapsed-time evolution with explicit initial numerical arguments.
    //! The arguments are a map over the existing enclosure domain, excluding local duration.
    Void apply_parameter_evolve_step(ValidatedVectorMultivariateFunction phi, ValidatedScalarMultivariateFunction elps,
                                     const ValidatedVectorMultivariateFunctionPatch& arguments);
    //! \brief Set \f$\xi'(s)=\phi(\xi(s),\omega(s)-\tau(s))\f$ and \f$\tau'(s)=\omega(s)\f$.
    Void apply_finishing_parameter_evolve_step(ValidatedVectorMultivariateFunction phi, ValidatedScalarMultivariateFunction omega);
    //! \brief Apply the same finishing-time evolution with explicit initial numerical arguments.
    //! The arguments are a map over the existing enclosure domain, excluding local duration.
    Void apply_finishing_parameter_evolve_step(ValidatedVectorMultivariateFunction phi, ValidatedScalarMultivariateFunction omega,
                                               const ValidatedVectorMultivariateFunctionPatch& arguments);

    //! \brief Set \f$\xi'(s,r)=\phi(\xi(s),r)\f$ and \f$\tau'(s,r)=\tau(s)+r\f$ for \f$0\leq r\leq h\f$.
    Void apply_full_reach_step(ValidatedVectorMultivariateFunctionPatch phi);
    //! \brief Replace the state map directly by a parameterised flowpipe over
    //! the current parameter domain and one appended time coordinate.
    Void apply_parameterised_full_reach_step(
        ValidatedVectorMultivariateFunctionPatch flowpipe);

    //! \brief Reparameterise an outer physical-time section of a reach tube.
    //! \details The last axis is elapsed time, appended to initial_clock.domain().
    //! The caller has imposed the horizon equality and contracted the tube.
    //! Substitute horizon - initial_clock for elapsed time in all maps and
    //! constraints, retaining bounds on that coordinate as constraints.
    //! This preserves the physical clock/state correlation, including when
    //! only part of the original source can reach the horizon in the tube.
    //! It is an outer operation, not a certificate of a LOWER witness.
    Void apply_parameterised_time_section(
        const ValidatedScalarMultivariateFunctionPatch& initial_clock, const Real& horizon);
    //! \brief Apply the flow \f$xi'(s,r)=\phi(\xi(s),r)\f$, \f$\tau'(s,r)=\tau(s)+r\f$, \f$0\leq r\leq\epsilon(\xi(s),\tau(s))\f$
    Void apply_spacetime_reach_step(ValidatedVectorMultivariateFunctionPatch phi, ValidatedScalarMultivariateFunction elps);
    //! \brief Set \f$\xi'(s,r)=\phi(\xi(s),r)\f$ and \f$\tau'(s,r)=\tau(s)+r\f$ for \f$0\leq r\leq\epsilon(s)\f$.
    Void apply_parameter_reach_step(ValidatedVectorMultivariateFunctionPatch phi, ValidatedScalarMultivariateFunction elps);
    //! \brief Apply the same bounded reach step with explicit initial numerical arguments.
    //! The arguments are a map over the existing enclosure domain, excluding local duration.
    Void apply_parameter_reach_step(ValidatedVectorMultivariateFunctionPatch phi, ValidatedScalarMultivariateFunction elps,
                                    const ValidatedVectorMultivariateFunctionPatch& arguments);
    /*
        //! \brief Apply the flow \f$\phi(x,t)\f$ for \f$t\in[0,h]\f$
        Void apply_reach_step(ValidatedVectorMultivariateFunction phi, FloatDP h);
        //! \brief Apply the flow \f$\phi(x,t)\f$ for \f$t\in[0,\max(h,\epsilon(x))]\f$
        Void apply_reach_step(ValidatedVectorMultivariateFunction phi, ValidatedScalarMultivariateFunction elps);
    */

    //! \brief Introduces the constraint \f$c\f$ applied to the state \f$x=f(s)\f$.
    Void new_state_constraint(ValidatedConstraint c);
    //! \brief Introduces the constraint \f$c\f$ applied to the state and time \f$(x,t)\f$.
    Void new_state_time_constraint(ValidatedConstraint c);
    //! \brief Introduces the constraint \f$c\f$ applied to the parameter \f$s\f$.
    Void new_parameter_constraint(ValidatedConstraint c);

    //! \brief Introduces the constraint \f$\tau(s)\leq\gamma(\xi(s))\f$.
    Void new_state_time_bound(ValidatedScalarMultivariateFunction gamma);
    //! \brief Introduces the constraint \f$-g(\xi(s)) \leq 0\f$.
    Void new_positive_state_constraint(ValidatedScalarMultivariateFunction g);
    //! \brief Introduces the constraint \f$g(\xi(s)) \leq 0\f$.
    Void new_negative_state_constraint(ValidatedScalarMultivariateFunction g);
    //! \brief Introduces the constraint \f$h(\xi(s)) = 0\f$.
    Void new_zero_state_constraint(ValidatedScalarMultivariateFunction h);
    //! \brief Introduces the constraint \f$g(s) \leq 0\f$.
    Void new_negative_parameter_constraint(ValidatedScalarMultivariateFunction g);
    //! \brief Introduces the constraint \f$h(s) = 0\f$.
    Void new_zero_parameter_constraint(ValidatedScalarMultivariateFunction h);

    //! \brief The number of negative constraints.
    SizeType number_of_constraints() const;
    //! \brief All equality and inequality constraints.
    const List<ValidatedConstraintModel>& constraint_models() const;
    //! \brief All equality and inequality constraints.
    const List<ValidatedConstraint> constraints() const;
    //! \brief The \a i<sup>th</sup> constraint.
    const ValidatedConstraintModel& constraint(SizeType i) const;

    //! \brief  Returns true if \f$g(x)>0\f$ over the whole set,
    //! false \f$g(x)<0\f$ over the whole set,
    //! and indeterminate otherwise.
    ValidatedKleenean satisfies(ValidatedScalarMultivariateFunction g) const;
    //! \brief Tests if the set satisfies the constraint \a c. Returns \c true if all points in the set satisfy
    //! the constraint, and \c false if no points in the set satisfy the constraint.
    ValidatedKleenean satisfies(ValidatedConstraint c) const;

    //! \brief The dimension of the set.
    virtual DimensionType dimension() const override;
    //! \brief The state dimension of the set.
    DimensionType state_dimension() const;
    //! \brief The number of parameters i.e. the dimension of the parameter domain.
    SizeType number_of_parameters() const;
    //! \brief Retain an independently certified bound for an exact physical linear observable.
    //! \details The caller must certify the bound for every represented trajectory.
    //! It refines range queries but does not replace the state map or add a chart axis.
    //! Non-singleton directions or unbounded evidence are ignored.
    Void add_certified_state_direction(const Vector<FloatDPBounds>& direction, const UpperIntervalType& bounds);
    //! \brief Number of retained physical directional slabs.
    SizeType number_of_certified_state_directions() const { return _patch._state_direction_slabs.size(); }
    //! \brief Evaluate a state/clock/parameter predicate using available directional evidence.
    UpperIntervalType range_of(const EffectiveScalarMultivariateFunction&,
                               EnclosureFunctionArguments arguments = EnclosureFunctionArguments::STATE) const;

    //! \brief A bounding box for the set.
    UpperBoxType bounding_box() const;
    //! \brief A point in the image of the <em>unconstrained</em> parameter domain.
    Point<FloatDP> centre() const;
    //! \brief An over-approximation to the radius of the set.
    FloatDPError radius() const;
    //! \brief Returns \c true if the set is definitely bounded.
    ValidatedLowerKleenean is_bounded() const;
    //! \brief Returns \c true if the set is provably empty.
    //! May return \c false if the set can (easily) be proved to be nonempty.
    ValidatedLowerKleenean is_empty() const;
    //! \brief Returns \c true if the set can be shown to be disjoint from \a bx.
    ValidatedLowerKleenean separated(const ExactBoxType& bx) const;
    //! \brief Returns \c true if the set can be shown to be a subset of \a bx..
    ValidatedLowerKleenean inside(const ExactBoxType& bx) const;
    //! \brief Returns \c true if the set can be shown to be a subset of \a bx..
    ValidatedLowerKleenean subset(const ExactBoxType& bx) const;

    //! \brief Reduces the size of the effective parameter domain
    //! by pruning away infeasible points. Does not affect the set as a mathematical entity.
    Void reduce() const;
    //! \brief Reconditions the set to give an over-approximation with a simpler representation.
    Void recondition();

    //! \brief Protect dependencies of carried non-state maps from independent abstraction.
    //! \details Preserve physical parameters, current inputs needed by auxiliaries,
    //! and every coordinate used by the clock, dwell or constraints.
    std::vector<bool> reconditioning_protected_axes() const;

    //! \brief Apply an Integration-certified parameter-domain change to all maps.
    //! \details This changes the chart, not the physical time. Optional clock and
    //! fixed-parameter maps are the controller's transformed START maps on the
    //! target domain; use them instead of independently abstracting those maps.
    //! The state is the actual prepared physical source map from Integration,
    //! including exposed symbolic directions. It is valid for source predicates
    //! as well as for the subsequent certified reach and endpoint.
    Void apply_reconditioning_plan(
        const ReconditioningPlan& plan,
        const ValidatedVectorMultivariateFunctionPatch& state,
        const std::optional<ValidatedScalarMultivariateFunctionPatch>& clock = std::nullopt,
        const std::optional<ValidatedVectorMultivariateFunctionPatch>& parameters = std::nullopt);
    //! \brief Changes uniform errors in state, absolute time and dwell time into independent variables.
    Void uniform_error_recondition();
    //! \brief Simplifies the representation by choosing most significant independent variables to keep, and merging the rest into a single error for each component.
    Void kuhn_recondition();
    //! \brief Restrict the parameter domain to \a subdomain.
    //! \details May also restrict the domain of the defining function models,
    //! resulting in more accurate computations.
    Void restrict(const ExactBoxType& subdomain);
    //! \brief The set obtained by restricting to the \a subdomain.
    friend Enclosure restriction(const Enclosure&, const ExactBoxType& subdomain);

    //! \brief A collection of parameter subdomains chosen to make the bounding boxes as small as possible.
    List<ExactBoxType> splitting_subdomains_zeroth_order() const;
    //! \brief Split into subsets based on the given subdomains.
    List<Enclosure> split(const List<ExactBoxType>& subdomains);

    //! \brief The direction along which the set should be split to reduce the bounding box.
    SizeType splitting_index_zeroth_order() const;
    //! \brief Split into two by splitting the parameter domain along
    //! the direction which reduces the size of the bounding box.
    Pair<Enclosure, Enclosure> split_zeroth_order() const;
    //! \brief Split into two by splitting the parameter domain along
    //! the direction which reduces the nonlinearity of the set.
    Pair<Enclosure, Enclosure> split_first_order() const;
    //! \brief Split into two by splitting the parameter domain along a suitably-chosed direction.
    //! Currently defaults to split_zeroth_order().
    Pair<Enclosure, Enclosure> split() const;
    //! \brief Split into two by splitting the parameter domain along
    //! the \a k<sup>th</sup> direction.
    Pair<Enclosure, Enclosure> split(SizeType k) const;

    /** @brief Return the requested evolution property. */
    ValidatedConstrainedImageSet state_set() const;
    /** @brief Return the requested evolution property. */
    ValidatedConstrainedImageSet state_auxiliary_set() const;
    /** @brief Return the requested evolution property. */
    ValidatedConstrainedImageSet state_time_auxiliary_set() const;

    //! \brief Draw to a canvas.
    virtual Void draw(CanvasInterface& c, const Projection2d& p) const override;

    //! \brief Write to an output stream.
    OutputStream& _write(OutputStream&) const;

  protected:
    //! \brief Refine the selected drawer's projection using certified observable supports.
    Void _draw_with_directional_support(CanvasInterface&, const Projection2d&, const ValidatedConstrainedImageSet&,
                                        EnclosureFunctionArguments) const;

  private:
    //! \brief Introduces a new independent variable with values in the interval \a ivl.
    //! Equivalent to constructing the set \f$S\times I\f$.
    Void _unchecked_new_variable(ExactIntervalType ivl, EnclosureVariableKind vk);

  private:
    /** @brief Perform the specified evolution operation. */
    friend Enclosure product(const Enclosure&, const ExactIntervalType&);
    /** @brief Perform the specified evolution operation. */
    friend Enclosure product(const Enclosure&, const ExactBoxType&);
    /** @brief Perform the specified evolution operation. */
    friend Enclosure product(const Enclosure&, const Enclosure&);
    friend class ReferenceEnclosureRecombiner;
};

/** @brief Read-only restriction of the compatible maps and evidence of a shared chart.
 *  @details Non-owning; see Enclosure::patches() for lifetime restrictions.
 *  Numerical certificates alone do not establish a separate LOWER witness.
 */
class Enclosure::RestrictedPatchView {
    const Enclosure* _owner;
    const PatchData* _patch;
    std::optional<ExactBoxType> _active_domain;
    std::optional<ExactBoxType> _active_reduced_domain;
    explicit RestrictedPatchView(const Enclosure& owner, const PatchData& patch) noexcept : _owner(&owner), _patch(&patch) {}
    friend class Enclosure;

  public:
    /** @brief The active domain, expressed in the backing chart's coordinates. */
    const ExactBoxType& parameter_domain() const { return _active_domain ? *_active_domain : _patch->_domain; }
    /** @brief The inherited reduced domain intersected with the active domain. */
    const ExactBoxType& reduced_domain() const { return _active_reduced_domain ? *_active_reduced_domain : _patch->_reduced_domain; }
    /** @brief Create a lazy subdomain view without restricting any functional model.
     *  @details The new domain must be nonempty and contained in this view.
     *  Repeated restrictions are flattened in the original chart coordinates.
     *  This does not mutate or subdivide the owning enclosure.
     */
    RestrictedPatchView restricted(const ExactBoxType& domain) const;
    /** @brief Bisect the active domain along a nondegenerate parameter axis. */
    Pair<RestrictedPatchView, RestrictedPatchView> split(SizeType axis) const;
    /** @brief Bound the state model over the nonempty active domain.
     *  @details Uses the shared model directly; ignores constraints and directional
     *  slabs, and does not claim a tighter uniform model remainder.
     */
    UpperBoxType state_range() const;
    /** @brief Explicitly materialize a state model on the active domain. */
    ValidatedVectorMultivariateFunctionPatch materialized_state_function() const;
    /** @brief The backing state model, valid on a superset of the active domain.
     *  @details The time, dwell, constraint and physical-parameter maps below
     *  likewise remain on the backing chart. Evaluate only on the active domain.
     */
    const ValidatedVectorMultivariateFunctionPatch& state_function() const { return _patch->_state_function; }
    const ValidatedScalarMultivariateFunctionPatch& time_function() const { return _patch->_time_function; }
    const ValidatedScalarMultivariateFunctionPatch& dwell_time_function() const { return _patch->_dwell_time_function; }
    const List<ValidatedConstraintModel>& constraint_models() const { return _patch->_constraints; }
    const List<EnclosureVariableKind>& variable_kinds() const { return _patch->_variable_kinds; }
    const EffectiveVectorMultivariateFunction& auxiliary_mapping() const { return _patch->_auxiliary_mapping; }
    EnclosureFunctionArguments auxiliary_arguments() const { return _patch->_auxiliary_arguments; }
    SizeType auxiliary_parameter_count() const { return _patch->_auxiliary_parameter_count; }
    Bool has_constant_parameter_binding() const { return _patch->_constant_parameters.has_value(); }
    SizeType constant_parameter_count() const { return _patch->_constant_parameters ? _patch->_constant_parameters->names.size() : 0u; }
    /** @brief Physical parameter names; empty without a named binding. */
    List<Identifier> constant_parameter_names() const {
        return _patch->_constant_parameters ? _patch->_constant_parameters->names : List<Identifier>{};
    }
    /** @brief Declared physical domain; requires a named binding. */
    const ExactBoxType& constant_parameter_domain() const;
    /** @brief Physical parameter map; requires a named binding. */
    const ValidatedVectorMultivariateFunctionPatch& constant_parameter_function() const;
    SizeType number_of_certified_state_directions() const { return _patch->_state_direction_slabs.size(); }
    const Vector<FloatDPBounds>& certified_state_direction(SizeType i) const { return _patch->_state_direction_slabs.at(i).direction; }
    const UpperIntervalType& certified_state_direction_bounds(SizeType i) const { return _patch->_state_direction_slabs.at(i).bounds; }
    ReachabilityEvidence reachability_evidence() const noexcept {
        // Restriction alone does not localize an existential witness.
        return _active_domain ? ReachabilityEvidence::UNKNOWN : _owner->reachability_evidence();
    }
    /** @brief Project this patch as a constrained image. */
    ValidatedConstrainedImageSet state_set() const;
    ValidatedConstrainedImageSet state_auxiliary_set() const;
    ValidatedConstrainedImageSet state_time_auxiliary_set() const;
};

//! \related Enclosure \brief Stream output operator.
inline OutputStream& operator<<(OutputStream& os, const Enclosure& s) { return s._write(os); }

//! \related Enclosure \brief The Cartesian product of a constrained image set with an interval in one dimension.
Enclosure product(const Enclosure& set, const ExactIntervalType& ivl);
//! \related Enclosure \brief The Cartesian product of a constrained image set with a box.
Enclosure product(const Enclosure& set, const ExactBoxType& bx);
//! \related Enclosure \brief The Cartesian product of two constrained image sets.
//! \pre The time function of each set is constant with the same value.
Enclosure product(const Enclosure& set1, const Enclosure& set2);

/** @related Enclosure
 *  @brief Construct an outer enclosure of the union of a nonempty list of enclosures.
 *  @details Contracts copies of the sources, normalises their parameter domains,
 *  and retains the first nonempty source's nonlinear state and clock maps with
 *  validated residual parameters covering the other sources. Reference parameter
 *  constraints are relaxed to contain all source alternatives and contracted
 *  again. This is an upper approximation, not an exact disjunctive union.
 *  Absolute time and dwell time are recombined jointly with state; auxiliary
 *  variables are derived from the common auxiliary mapping. The first nonempty
 *  source supplies the numerical configuration. Sources are not modified.
 *  This single-output convenience operation delegates to ReferenceEnclosureRecombiner.
 *  @pre The list is nonempty; all sources have initialised function models
 *       and the same state dimension.
 *  @pre Nonempty sources have bounded reduced domains and structurally identical
 *       symbolic auxiliary mappings.
 *  @return An enclosure containing every source, including when the sources are
 *          disjoint. An all-empty list returns an empty source copy; a single
 *          surviving source is returned without reparameterisation.
 */
Enclosure recombine(const List<Enclosure>& enclosures);

//! \related Enclosure \brief The image of the \a set under the \a function.
Enclosure apply(const ValidatedVectorMultivariateFunction& function, const Enclosure& set);
//! \related Enclosure \brief The image of the \a set under the \a function. Does not perform domain-checking.
Enclosure unchecked_apply(const ValidatedVectorMultivariateFunctionPatch& function, const Enclosure& set);
} // namespace Ariadne

#include "symbolic/expression.hpp"
#include "symbolic/space.hpp"

#include "expression-set/expression_set.hpp"

namespace Ariadne {

template<class S>
class LabelledSet;

template<class UB>
using LabelledInterval = VariableInterval<UB>;
using LabelledExactIntervalType = LabelledInterval<typename ExactIntervalType::UpperBoundType>;

template<class IVL>
class LabelledBox;
using LabelledExactBoxType = LabelledBox<ExactIntervalType>;
using LabelledUpperBoxType = LabelledBox<UpperIntervalType>;
using LabelledRealBox = LabelledSet<RealBox>;

/** @brief LabelledEnclosure: validated enclosures for continuous dynamics. */
class LabelledEnclosure
    : public LabelledDrawable2dInterface,
      public Enclosure {
  public:
    typedef LabelledDrawable2dInterface DrawableInterfaceType;
    typedef Box<UpperIntervalType> EuclideanBoundingBoxType;
    typedef LabelledUpperBoxType BoundingBoxType;

  public:
    LabelledEnclosure() : Enclosure() {}
    LabelledEnclosure(const EnclosureConfiguration& config) : Enclosure(config) {}
    /** @brief Construct the object. */
    LabelledEnclosure(const LabelledRealBox& bx, const EnclosureConfiguration& config);
    /** @brief Construct the object. */
    LabelledEnclosure(const LabelledExactBoxType& bx, const EnclosureConfiguration& config);
    /** @brief Construct the object. */
    LabelledEnclosure(const ExactBoxType& bx, const RealSpace& state_space, const EnclosureConfiguration& config);
    /** @brief Construct the object. */
    LabelledEnclosure(const RealVariablesBox& bx, const RealSpace& state_space, const EnclosureConfiguration& config);
    /** @brief Construct the object. */
    LabelledEnclosure(const RealBox& bx, const RealSpace& state_space, const EnclosureConfiguration& config);
    /** @brief Construct the object. */
    LabelledEnclosure(const BoundedConstraintSet& set, const RealSpace& state_space, const EnclosureConfiguration& config);
    /** @brief Construct the object. */
    LabelledEnclosure(const Enclosure& set, const RealSpace& state_space);
    /** @brief Construct the object. */
    LabelledEnclosure(const Enclosure& set, const RealSpace& state_space, const RealSpace& auxiliary_space);

    /** @brief Perform the specified evolution operation. */
    BoundingBoxType bounding_box() const;

    /** @brief Return the requested evolution property. */
    const RealSpace space() const;
    const Enclosure& euclidean_set() const { return *this; }
    using Enclosure::range_of;
    /** @brief Validated range of a named state, time or auxiliary expression. */
    UpperIntervalType range_of(const RealExpression&) const;
    /** @brief Perform the specified evolution operation. */
    Pair<LabelledEnclosure, LabelledEnclosure> split() const;
    /** @brief Perform the specified evolution operation. */
    Void apply_full_reach_step(ValidatedVectorMultivariateFunctionPatch phi);

    /** @brief Perform the specified evolution operation. */
    Void apply_map(const ValidatedVectorMultivariateFunction& f);
    /** @brief Perform the specified evolution operation. */
    Void apply_map(const ValidatedVectorMultivariateFunction& f, const RealSpace& new_state_space);
    Void apply_map(const ValidatedVectorMultivariateFunction& f, const RealSpace& new_state_space,
                   const EffectiveVectorMultivariateFunction& a, const RealSpace& new_auxiliary_space,
                   EnclosureFunctionArguments source_arguments = EnclosureFunctionArguments::STATE,
                   EnclosureFunctionArguments auxiliary_arguments = EnclosureFunctionArguments::STATE);

    /** @brief Perform the specified evolution operation. */
    Void set_state_space(const RealSpace&);
    /** @brief Return the requested evolution property. */
    const RealSpace state_space() const;
    /** @brief Return the requested evolution property. */
    const RealVariable time_variable() const;
    /** @brief Perform the specified evolution operation. */
    const RealSpace auxiliary_space() const;
    /** @brief Return the requested evolution property. */
    const RealSpace state_auxiliary_space() const;
    /** @brief Return the requested evolution property. */
    const RealSpace state_time_auxiliary_space() const;
    /** @brief Return the requested evolution property. */
    const ValidatedVectorMultivariateFunctionPatch state_time_auxiliary_function() const;

    /** @brief Perform the specified evolution operation. */
    Void set_auxiliary(const RealSpace& spc, const EffectiveVectorMultivariateFunction& aux,
                       EnclosureFunctionArguments arguments = EnclosureFunctionArguments::STATE,
                       SizeType parameter_count = 0u);

    /** @brief Perform the specified evolution operation. */
    friend LabelledEnclosure product(const LabelledEnclosure&, const ExactIntervalType&);

    /** @brief Perform the specified evolution operation. */
    friend LabelledEnclosure product(const LabelledEnclosure&, const LabelledExactIntervalType&);
    /** @brief Perform the specified evolution operation. */
    friend LabelledEnclosure product(const LabelledEnclosure&, const LabelledExactBoxType&);
    /** @brief Perform the specified evolution operation. */
    friend LabelledEnclosure product(const LabelledEnclosure&, const LabelledEnclosure&);

    /** @brief Perform the specified evolution operation. */
    virtual LabelledEnclosure* clone() const override;
    virtual LabelledEnclosure* labelled_clone() const override { return clone(); }

    using Enclosure::draw;
    /** @brief Perform the specified evolution operation. */
    virtual Void draw(CanvasInterface&, const Variables2d&) const override;

    /** @brief Perform the specified evolution operation. */
    OutputStream& _write(OutputStream&) const;

  private:
    List<Identifier> _state_variables;
    List<Identifier> _auxiliary_variables;
};

//! \related Enclosure \brief Stream output operator.
inline OutputStream& operator<<(OutputStream& os, const LabelledEnclosure& s) { return s._write(os); }

using LabelledEnclosureListSet = LabelledSet<ListSet<Enclosure>>;

template<>
class ListSet<LabelledEnclosure> : public LabelledDrawable2dInterface {
    using BS = LabelledEnclosure;

  private:
    List<BS> _data;

  public:
    typedef List<BS>::ConstIterator ConstIterator;
    Bool empty() const { return this->_data.empty(); }
    SizeType size() const { return this->_data.size(); }
    BS const& operator[](SizeType i) const { return this->_data[i]; }
    ConstIterator begin() const { return this->_data.begin(); }
    ConstIterator end() const { return this->_data.end(); }

    Void adjoin(const LabelledEnclosure& other) { this->_data.append(other); }
    Void adjoin(const ListSet<LabelledEnclosure>& other) { this->_data.concatenate(other._data); }

    /** @brief Perform the specified evolution operation. */
    LabelledUpperBoxType bounding_box() const;
    /** @brief Perform the specified evolution operation. */
    const ListSet<LabelledSet<UpperBoxType>> bounding_boxes() const;
    /** @brief Hull of validated ranges on the individual enclosures. */
    UpperIntervalType range_of(const EffectiveScalarMultivariateFunction&, EnclosureFunctionArguments = EnclosureFunctionArguments::STATE) const;
    /** @brief Hull of validated ranges, resolving names separately in each enclosure. */
    UpperIntervalType range_of(const RealExpression&) const;

    /** @brief Perform the specified evolution operation. */
    virtual ListSet<LabelledEnclosure>* clone() const;
    virtual ListSet<LabelledEnclosure>* labelled_clone() const override { return clone(); }
    /** @brief Perform the specified evolution operation. */
    virtual Void draw(CanvasInterface&, const Variables2d&) const override;
};

/** @brief Validated observable range on a single Euclidean enclosure. */
inline UpperIntervalType range_of(const Enclosure& enclosure, const EffectiveScalarMultivariateFunction& f,
                                  EnclosureFunctionArguments arguments = EnclosureFunctionArguments::STATE) {
    return enclosure.range_of(f, arguments);
}

/** @brief Validated observable range on a labelled enclosure. */
inline UpperIntervalType range_of(const LabelledEnclosure& enclosure, const RealExpression& expression) {
    return enclosure.range_of(expression);
}

/** @brief Hull of observable ranges on a list of enclosures; an empty list has empty range.
 *  @details The generic ListSet is owned by Set, so this operation is also
 *  provided as a free function rather than changing that dependency.
 */
template<class E>
UpperIntervalType range_of(const ListSet<E>& enclosures, const EffectiveScalarMultivariateFunction& f,
                           EnclosureFunctionArguments arguments = EnclosureFunctionArguments::STATE) {
    UpperIntervalType result(EmptyInterval{});
    for (const auto& enclosure: enclosures) {
        const auto bounds = enclosure.range_of(f, arguments);
        if (!definitely(bounds.is_empty()))
            result = hull(result, bounds);
    }
    return result;
}

/** @brief Hull of named observable ranges on a list of labelled enclosures. */
template<class E>
UpperIntervalType range_of(const ListSet<E>& enclosures, const RealExpression& expression) {
    UpperIntervalType result(EmptyInterval{});
    for (const auto& enclosure: enclosures) {
        const auto bounds = enclosure.range_of(expression);
        if (!definitely(bounds.is_empty()))
            result = hull(result, bounds);
    }
    return result;
}

} // namespace Ariadne

#endif /* ARIADNE_ENCLOSURE_HPP */
