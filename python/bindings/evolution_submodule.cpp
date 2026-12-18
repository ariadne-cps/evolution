/***************************************************************************
 *            evolution_submodule.cpp
 *
 *  Copyright  2008-20  Pieter Collins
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

/** @file python/bindings/evolution_submodule.cpp
 *  @brief Register evolution interfaces with the Python extension.
 */

#include <tuple>
#include <type_traits>
#include <vector>

#include "evolution/continuous_time_approximate_evolver.hpp"
#include "evolution/continuous_time_evolver.hpp"
#include "evolution/discrete_time_approximate_evolver.hpp"
#include "evolution/discrete_time_evolver.hpp"
#include "evolution/discrete_time_inclusion_evolver.hpp"
#include "evolution/enclosure_recombiner.hpp"
#include "evolution/first_order_pde.hpp"
#include "evolution/hybrid_bounded_constraint_set.hpp"
#include "evolution/hybrid_continuous_time_evolver.hpp"
#include "evolution/hybrid_discrete_time_approximate_evolver.hpp"
#include "evolution/hybrid_discrete_time_evolver.hpp"
#include "evolution/hybrid_enclosure.hpp"
#include "evolution/hybrid_time.hpp"
#include "evolution/input_sampling.hpp"
#include "evolution/orbit.hpp"
#include "pybind11.hpp"
#include "system/continuous_time_hybrid_automaton.hpp"
#include "system/continuous_time_hybrid_automaton_interface.hpp"
#include "system/discrete_time_hybrid_automaton.hpp"

#include "function-utilities.hpp"

using namespace Ariadne;

Void export_labelled_drawable_2d_interface(pybind11::module& module) {
    pybind11::class_<LabelledDrawable2dInterface> labelled_drawable_interface_class(module, "LabelledDrawable2dInterface");
}

Void export_semantics(pybind11::module& module) {
    pybind11::enum_<Semantics> semantics_enum(module, "Semantics");
    semantics_enum.value("UPPER", Semantics::UPPER);
    semantics_enum.value("LOWER", Semantics::LOWER);
    semantics_enum.value("NONE", Semantics::NONE);
    pybind11::enum_<TimeDomainType>(module, "TimeDomainType")
        .value("UNSPECIFIED", TimeDomainType::UNSPECIFIED)
        .value("DISCRETE", TimeDomainType::DISCRETE)
        .value("CONTINUOUS", TimeDomainType::CONTINUOUS);
}

Void export_enclosure(pybind11::module& module) {
    pybind11::class_<Enclosure, pybind11::bases<Drawable2dInterface>> enclosure_class(module, "Enclosure");
    pybind11::enum_<EnclosureFunctionArguments>(module, "EnclosureFunctionArguments")
        .value("STATE", EnclosureFunctionArguments::STATE)
        .value("STATE_TIME", EnclosureFunctionArguments::STATE_TIME)
        .value("STATE_PARAMETERS", EnclosureFunctionArguments::STATE_PARAMETERS)
        .value("STATE_TIME_PARAMETERS", EnclosureFunctionArguments::STATE_TIME_PARAMETERS)
        .value("STATE_INPUTS", EnclosureFunctionArguments::STATE_INPUTS)
        .value("STATE_AUXILIARY", EnclosureFunctionArguments::STATE_AUXILIARY)
        .value("STATE_TIME_AUXILIARY", EnclosureFunctionArguments::STATE_TIME_AUXILIARY);
    enclosure_class.def("bounding_box", &Enclosure::bounding_box);
    enclosure_class.def("range_of", &Enclosure::range_of, pybind11::arg("function"), pybind11::arg("arguments") = EnclosureFunctionArguments::STATE);
    enclosure_class.def("state_set", &Enclosure::state_set);
    enclosure_class.def("state_auxiliary_set", &Enclosure::state_auxiliary_set);
    enclosure_class.def("state_time_auxiliary_set", &Enclosure::state_time_auxiliary_set);
    enclosure_class.def("__str__", &__cstr__<Enclosure>);
    module.def("recombine", [](const std::vector<Enclosure>& enclosures) { return recombine(List<Enclosure>(enclosures)); }, pybind11::arg("enclosures"), "Construct an outer enclosure of a nonempty source list.");
    pybind11::class_<LabelledEnclosure, pybind11::bases<LabelledDrawable2dInterface, Enclosure>> labelled_enclosure_class(module, "LabelledEnclosure");
    labelled_enclosure_class.def("bounding_box", &LabelledEnclosure::bounding_box);
    labelled_enclosure_class.def("range_of", [](const LabelledEnclosure& e, const RealExpression& g) { return e.range_of(g); });
    labelled_enclosure_class.def("range_of", [](const LabelledEnclosure& e, const EffectiveScalarMultivariateFunction& g, EnclosureFunctionArguments a) { return e.range_of(g, a); }, pybind11::arg("function"), pybind11::arg("arguments") = EnclosureFunctionArguments::STATE);
    labelled_enclosure_class.def("__str__", &__cstr__<LabelledEnclosure>);
}

Void export_enclosure_recombiners(pybind11::module& module) {
    pybind11::class_<EnclosureRecombinationContext>(module, "EnclosureRecombinationContext")
        .def(pybind11::init<>())
        .def(pybind11::init([](double maximum_enclosure_radius) {
                 return EnclosureRecombinationContext(ExactDouble(maximum_enclosure_radius));
             }),
             pybind11::arg("maximum_enclosure_radius"))
        .def_property_readonly("maximum_enclosure_radius", [](const EnclosureRecombinationContext& context) -> std::optional<double> {
            if (context.maximum_enclosure_radius())
                return context.maximum_enclosure_radius()->get_d();
            return std::nullopt;
        });
    pybind11::class_<EnclosureRecombinationOutput>(module, "EnclosureRecombinationOutput")
        .def_readonly("enclosure", &EnclosureRecombinationOutput::enclosure)
        .def_property_readonly("source_indices", [](const EnclosureRecombinationOutput& output) {
            return std::vector<SizeType>(output.source_indices);
        });
    pybind11::class_<EnclosureRecombinationResult>(module, "EnclosureRecombinationResult")
        .def_property_readonly("outputs", [](const EnclosureRecombinationResult& result) {
            return std::vector<EnclosureRecombinationOutput>(result.outputs);
        })
        .def_property_readonly("discarded_sources", [](const EnclosureRecombinationResult& result) {
            return std::vector<SizeType>(result.discarded_sources);
        })
        .def_readonly("radius_limit_satisfied", &EnclosureRecombinationResult::radius_limit_satisfied);
    pybind11::class_<EnclosureRecombinerInterface>(module, "EnclosureRecombinerInterface")
        .def("clone", &EnclosureRecombinerInterface::clone, pybind11::return_value_policy::take_ownership)
        .def("recombine", [](const EnclosureRecombinerInterface& recombiner, const std::vector<Enclosure>& enclosures, const EnclosureRecombinationContext& context) { return recombiner.recombine(List<Enclosure>(enclosures), context); }, pybind11::arg("enclosures"), pybind11::arg("context") = EnclosureRecombinationContext())
        .def("__str__", &__cstr__<EnclosureRecombinerInterface>);
    pybind11::class_<ReferenceEnclosureRecombiner, EnclosureRecombinerInterface>(module, "ReferenceEnclosureRecombiner")
        .def(pybind11::init<>());
    pybind11::class_<EnclosureRecombiner>(module, "EnclosureRecombiner")
        .def(pybind11::init<const EnclosureRecombinerInterface&>())
        .def(pybind11::init<const EnclosureRecombiner&>())
        .def("recombine", [](const EnclosureRecombiner& recombiner, const std::vector<Enclosure>& enclosures, const EnclosureRecombinationContext& context) { return recombiner.recombine(List<Enclosure>(enclosures), context); }, pybind11::arg("enclosures"), pybind11::arg("context") = EnclosureRecombinationContext())
        .def("__str__", &__cstr__<EnclosureRecombiner>);
}

template<class T>
Void export_list_set(pybind11::module& module, const char* name) {
    pybind11::class_<ListSet<T>> list_set_class(module, name);
    list_set_class.def("size", &ListSet<T>::size);
    list_set_class.def("__len__", &ListSet<T>::size);
    list_set_class.def("__getitem__", &__getitem__<ListSet<T>, SizeType>);
    list_set_class.def("__iter__", [](const ListSet<T>& l) { return pybind11::make_iterator(l); });
    list_set_class.def("__str__", &__cstr__<ListSet<T>>);
    if constexpr (std::is_same_v<T, LabelledEnclosure>) {
        list_set_class.def("range_of", [](const ListSet<T>& e, const RealExpression& g) { return e.range_of(g); });
        list_set_class.def("range_of", [](const ListSet<T>& e, const EffectiveScalarMultivariateFunction& g, EnclosureFunctionArguments a) { return e.range_of(g, a); }, pybind11::arg("function"), pybind11::arg("arguments") = EnclosureFunctionArguments::STATE);
    }
}

template<class ORB>
Void export_orbit(pybind11::module& module, const char* name) {
    pybind11::class_<ORB, pybind11::bases<LabelledDrawable2dInterface>> orbit_class(module, name);
    orbit_class.def("time_domain_type", &ORB::time_domain_type);
    orbit_class.def("semantics", &ORB::semantics);
    orbit_class.def("initial", &ORB::initial);
    orbit_class.def("reach", &ORB::reach);
    orbit_class.def("intermediate", &ORB::intermediate);
    orbit_class.def("evolve", &ORB::final);
    orbit_class.def("final", &ORB::final);
    orbit_class.def("__str__", &__cstr__<ORB>);
}

template<class SIM>
Void export_approximate_evolver(pybind11::module& module, const char* name);

template<>
Void export_approximate_evolver<ContinuousTimeEvolver<ApproximateTag>>(pybind11::module& module, const char* name) {
    typedef ContinuousTimeEvolver<ApproximateTag>::TerminationType TerminationType;
    typedef ContinuousTimeEvolver<ApproximateTag>::ApproximateListPointType ApproximateListPointType;
    typedef ContinuousTimeEvolver<ApproximateTag>::OrbitType OrbitType;
    typedef ContinuousTimeEvolver<ApproximateTag>::RealBoxType RealBoxType;

    const auto& reference_internal = pybind11::return_value_policy::reference_internal;

    pybind11::class_<LabelledInterpolatedCurve, pybind11::bases<LabelledDrawable2dInterface>> labelled_interpolated_curve_class(module, "LabelledInterpolatedCurve");

    pybind11::class_<OrbitType, pybind11::bases<LabelledDrawable2dInterface>> evolver_orbit_class(module, "ApproximatePointOrbit");
    evolver_orbit_class.def("time_domain_type", &OrbitType::time_domain_type);
    evolver_orbit_class.def("semantics", &OrbitType::semantics);
    evolver_orbit_class.def("curves", &OrbitType::curves);
    evolver_orbit_class.def("__len__", [](OrbitType& orbit) { return orbit.curves().size(); });

    pybind11::class_<ContinuousTimeEvolver<ApproximateTag>> evolver_class(module, name);
    evolver_class.def_static("time_domain_type", &ContinuousTimeEvolver<ApproximateTag>::time_domain_type);
    evolver_class.def(pybind11::init<const OrdinaryDifferentialAlgebraicEquation&>());
    evolver_class.def(pybind11::init<const OrdinaryDifferentialAlgebraicEquation&, const RealValuation&>(),
                      pybind11::arg("system"), pybind11::arg("constant_parameters"));
    evolver_class.def(pybind11::init<const OrdinaryDifferentialAlgebraicInclusion&, const InputSamplingPolicy&, const RealValuation&>(),
                      pybind11::arg("system"), pybind11::arg("input_sampling"), pybind11::arg("constant_parameters") = RealValuation{});
    evolver_class.def("constant_parameters", &ContinuousTimeEvolver<ApproximateTag>::constant_parameters,
                      pybind11::return_value_policy::copy);
    evolver_class.def("configuration", pybind11::overload_cast<>(&ContinuousTimeEvolver<ApproximateTag>::configuration), reference_internal);
    evolver_class.def("orbit", pybind11::overload_cast<const RealExpressionBoundedConstraintSet&, const TerminationType&>(&ContinuousTimeEvolver<ApproximateTag>::orbit, pybind11::const_));
    evolver_class.def("orbit", pybind11::overload_cast<const RealBoxType&, const TerminationType&>(&ContinuousTimeEvolver<ApproximateTag>::orbit, pybind11::const_));
    evolver_class.def("orbit", [](const ContinuousTimeEvolver<ApproximateTag>& evolver, UpperBoxType initial, const TerminationType& termination) {
        return evolver.orbit(initial, termination);
    });
    // The List caster probes sequence length. Give the registered set
    // and box overloads precedence over that generic conversion.
    evolver_class.def("orbit", pybind11::overload_cast<const ApproximateListPointType&, const TerminationType&>(&ContinuousTimeEvolver<ApproximateTag>::orbit, pybind11::const_));

    typedef typename ContinuousTimeEvolver<ApproximateTag>::ConfigurationType ConfigurationType;
    pybind11::class_<ConfigurationType> evolver_configuration_class(module, "ContinuousTimeApproximateEvolverConfiguration");
    evolver_configuration_class.def("set_step_size", &ConfigurationType::set_step_size);
    evolver_configuration_class.def("step_size", &ConfigurationType::step_size, pybind11::return_value_policy::copy);
    evolver_configuration_class.def("set_sampling_count", &ConfigurationType::set_sampling_count);
    evolver_configuration_class.def("clear_sampling_counts", &ConfigurationType::clear_sampling_counts);
    evolver_configuration_class.def("__repr__", &__cstr__<ConfigurationType>);
}

Void export_input_sampling(pybind11::module& module) {
    pybind11::class_<InputSamplingContext>(module, "InputSamplingContext")
        .def(pybind11::init([](SizeType trajectory, SizeType step, FloatDPApproximation time, FloatDPApproximation duration) {
            return InputSamplingContext{trajectory, step, time, duration};
        }))
        .def_readonly("trajectory", &InputSamplingContext::trajectory)
        .def_readonly("step", &InputSamplingContext::step)
        .def_readonly("time", &InputSamplingContext::time)
        .def_readonly("duration", &InputSamplingContext::duration);
    pybind11::class_<InputSamplingPolicy>(module, "InputSamplingPolicy")
        .def("clone", &InputSamplingPolicy::clone, pybind11::return_value_policy::take_ownership)
        .def("sample", &InputSamplingPolicy::sample);
    pybind11::class_<MidpointInputSampling, InputSamplingPolicy>(module, "MidpointInputSampling")
        .def(pybind11::init<>());
    pybind11::class_<UniformInputSampling, InputSamplingPolicy>(module, "UniformInputSampling")
        .def(pybind11::init<std::uint64_t>(), pybind11::arg("seed") = 0u)
        .def("seed", &UniformInputSampling::seed);
}

Void export_discrete_time_approximate_evolver(pybind11::module& module) {
    using Evolver = DiscreteTimeEvolver<ApproximateTag>;
    using Configuration = Evolver::ConfigurationType;
    // Continuous and discrete approximate ordinary evolvers share the
    // already registered Orbit<List<LabelledPoint<FloatDPApproximation>>>.
    pybind11::class_<Configuration>(module, "DiscreteTimeApproximateEvolverConfiguration")
        .def("set_sampling_count", &Configuration::set_sampling_count)
        .def("clear_sampling_counts", &Configuration::clear_sampling_counts)
        .def("__repr__", &__cstr__<Configuration>);
    pybind11::class_<Evolver>(module, "DiscreteTimeApproximateEvolver")
        .def_static("time_domain_type", &Evolver::time_domain_type)
        .def(pybind11::init<const DifferenceAlgebraicEquation&>())
        .def(pybind11::init<const DifferenceAlgebraicInclusion&, const InputSamplingPolicy&>())
        .def("configuration", pybind11::overload_cast<>(&Evolver::configuration), pybind11::return_value_policy::reference_internal)
        // Resolve registered box types before probing the generic List caster.
        .def("orbit", pybind11::overload_cast<const ExactBoxType&, const Evolver::TerminationType&>(&Evolver::orbit, pybind11::const_))
        .def("orbit", pybind11::overload_cast<const UpperBoxType&, const Evolver::TerminationType&>(&Evolver::orbit, pybind11::const_))
        .def("orbit", pybind11::overload_cast<const Evolver::InitialType&, const Evolver::TerminationType&>(&Evolver::orbit, pybind11::const_));
}

template<class EV>
Void export_evolver_interface(pybind11::module& module, const char* name) {
    pybind11::class_<EV> evolver_interface_class(module, name);
    evolver_interface_class.def_static("time_domain_type", &EV::time_domain_type);
}

template<class EV, class... Params>
auto export_evolver(pybind11::module& module, const char* name) {
    typedef EV Evolver;
    typedef typename EV::Interface Interface;
    typedef typename EV::EnclosureType EnclosureType;
    typedef typename EV::TerminationType TerminationType;
    typedef typename EV::ConfigurationType ConfigurationType;
    typedef typename EV::OrbitType OrbitType;

    const auto& reference_internal = pybind11::return_value_policy::reference_internal;

    pybind11::class_<Evolver, pybind11::bases<Interface>> evolver_class(module, name);
    evolver_class.def(pybind11::init<Params...>());
    evolver_class.def("orbit", (OrbitType (Evolver::*)(const EnclosureType&, const TerminationType&, Semantics) const) & Evolver::orbit);
    evolver_class.def("orbit", (OrbitType (Evolver::*)(const RealExpressionBoundedConstraintSet&, const TerminationType&, Semantics) const) & Evolver::orbit);
    evolver_class.def("configuration", (ConfigurationType & (Evolver::*)()) & Evolver::configuration, reference_internal);
    evolver_class.def("enclosure", &Evolver::enclosure);
    return evolver_class;
}

Void export_continuous_time_evolver_configuration(pybind11::module& module) {
    typedef typename ContinuousTimeEvolver<ValidatedTag>::ConfigurationType ConfigurationType;

    pybind11::class_<ConfigurationType> continuous_time_evolver_configuration_class(module, "ContinuousTimeValidatedEvolverConfiguration");
    continuous_time_evolver_configuration_class.def("set_maximum_step_size", &ConfigurationType::set_maximum_step_size);
    continuous_time_evolver_configuration_class.def("enable_adaptive_step_proposal", &ConfigurationType::enable_adaptive_step_proposal);
    continuous_time_evolver_configuration_class.def("set_enable_adaptive_step_proposal", &ConfigurationType::set_enable_adaptive_step_proposal);
    continuous_time_evolver_configuration_class.def("initial_subdivision_depth", &ConfigurationType::initial_subdivision_depth);
    continuous_time_evolver_configuration_class.def("set_initial_subdivision_depth", &ConfigurationType::set_initial_subdivision_depth);
    continuous_time_evolver_configuration_class.def("recombination_group_size", &ConfigurationType::recombination_group_size);
    continuous_time_evolver_configuration_class.def("set_recombination_group_size", &ConfigurationType::set_recombination_group_size);
    continuous_time_evolver_configuration_class.def("recombination_context", &ConfigurationType::recombination_context, pybind11::return_value_policy::copy);
    continuous_time_evolver_configuration_class.def("set_recombination_context", &ConfigurationType::set_recombination_context);
    continuous_time_evolver_configuration_class.def("set_maximum_enclosure_radius", &ConfigurationType::set_maximum_enclosure_radius);
    continuous_time_evolver_configuration_class.def("set_maximum_spacial_error", &ConfigurationType::set_maximum_spacial_error);
    continuous_time_evolver_configuration_class.def("set_enable_reconditioning", &ConfigurationType::set_enable_reconditioning);
    continuous_time_evolver_configuration_class.def("__repr__", &__cstr__<ConfigurationType>);
}

Void export_discrete_time_evolver_configuration(pybind11::module& module) {
    typedef DiscreteTimeEvolver<ValidatedTag>::ConfigurationType ConfigurationType;
    pybind11::class_<ConfigurationType> configuration_class(module, "DiscreteTimeValidatedEvolverConfiguration");
    configuration_class.def("initial_subdivision_depth", &ConfigurationType::initial_subdivision_depth);
    configuration_class.def("set_initial_subdivision_depth", &ConfigurationType::set_initial_subdivision_depth);
    configuration_class.def("recombination_group_size", &ConfigurationType::recombination_group_size);
    configuration_class.def("set_recombination_group_size", &ConfigurationType::set_recombination_group_size);
    configuration_class.def("recombination_context", &ConfigurationType::recombination_context, pybind11::return_value_policy::copy);
    configuration_class.def("set_recombination_context", &ConfigurationType::set_recombination_context);
    configuration_class.def("set_maximum_enclosure_radius", &ConfigurationType::set_maximum_enclosure_radius);
    configuration_class.def("set_enable_premature_termination", &ConfigurationType::set_enable_premature_termination);
    configuration_class.def("__repr__", &__cstr__<ConfigurationType>);
}

Void export_hybrid_continuous_evolution(pybind11::module& module) {
    using Approximate = HybridContinuousTimeEvolver<ApproximateTag>;
    using Validated = HybridContinuousTimeEvolver<ValidatedTag>;
    using ApproximateConfiguration = Approximate::ConfigurationType;
    using ValidatedConfiguration = Validated::ConfigurationType;
    using ApproximateOrbit = Approximate::OrbitType;
    using ValidatedOrbit = Validated::OrbitType;
    const auto reference_internal = pybind11::return_value_policy::reference_internal;

    pybind11::class_<HybridTime>(module, "HybridTime")
        .def(pybind11::init<Real, Integer>())
        .def("continuous_time", &HybridTime::continuous_time)
        .def("discrete_time", &HybridTime::discrete_time);
    pybind11::class_<HybridTerminationCriterion>(module, "HybridTerminationCriterion")
        .def(pybind11::init<const HybridTime&>())
        .def(pybind11::init<Real, Integer>())
        .def(pybind11::init([](Real maximum_time, Integer maximum_steps, const std::vector<DiscreteEvent>& events) {
                 Set<DiscreteEvent> terminating_events;
                 for (const auto& event: events)
                     terminating_events.insert(event);
                 return HybridTerminationCriterion(maximum_time, maximum_steps, terminating_events);
             }),
             pybind11::arg("maximum_time"), pybind11::arg("maximum_steps"), pybind11::arg("terminating_events"))
        .def("maximum_time", &HybridTerminationCriterion::maximum_time)
        .def("maximum_steps", &HybridTerminationCriterion::maximum_steps)
        .def("terminating_events", [](const HybridTerminationCriterion& criterion) {
            const auto& events = criterion.terminating_events();
            return std::vector<DiscreteEvent>(events.begin(), events.end());
        });
    pybind11::implicitly_convertible<HybridTime, HybridTerminationCriterion>();

    pybind11::class_<HybridBoundedConstraintSet>(module, "HybridBoundedConstraintSet")
        .def(pybind11::init<const DiscreteLocation&, const RealExpressionBoundedConstraintSet&>())
        .def("adjoin", &HybridBoundedConstraintSet::adjoin, reference_internal)
        .def("location", &HybridBoundedConstraintSet::location)
        .def("__str__", &__cstr__<HybridBoundedConstraintSet>);

    pybind11::class_<HybridExactBox>(module, "HybridExactBox")
        .def(pybind11::init<const DiscreteLocation&, const RealSpace&, const ExactBoxType&>())
        .def("location", [](const HybridExactBox& box) { return box.location(); })
        .def("space", [](const HybridExactBox& box) { return box.space(); })
        .def("euclidean_set", [](const HybridExactBox& box) { return box.euclidean_set(); });
    pybind11::class_<HybridRealPoint>(module, "HybridRealPoint")
        .def(pybind11::init<const DiscreteLocation&, const RealSpace&, const Point<Real>&>())
        .def("location", [](const HybridRealPoint& point) { return point.location(); })
        .def("space", [](const HybridRealPoint& point) { return point.space(); })
        .def("point", [](const HybridRealPoint& point) { return point.point(); });
    pybind11::class_<HybridApproximatePoint>(module, "HybridApproximatePoint")
        .def(pybind11::init<const DiscreteLocation&, const RealSpace&, const Point<FloatDPApproximation>&>())
        .def(pybind11::init([](const HybridRealPoint& point) { return HybridApproximatePoint(point, dp); }))
        .def("location", [](const HybridApproximatePoint& point) { return point.location(); })
        .def("space", [](const HybridApproximatePoint& point) { return point.space(); })
        .def("point", [](const HybridApproximatePoint& point) { return point.point(); });

    pybind11::class_<HybridEnclosure>(module, "HybridEnclosure")
        .def(pybind11::init<const DiscreteLocation&, const LabelledEnclosure&>())
        .def("location", &HybridEnclosure::location, reference_internal)
        .def("state_space", &HybridEnclosure::state_space)
        .def("state_bounding_box", &HybridEnclosure::state_bounding_box)
        .def("range_of", [](const HybridEnclosure& e, const RealExpression& g) { return e.range_of(g); })
        .def("range_of", [](const HybridEnclosure& e, const EffectiveScalarMultivariateFunction& g, EnclosureFunctionArguments a) { return e.range_of(g, a); }, pybind11::arg("function"), pybind11::arg("arguments") = EnclosureFunctionArguments::STATE)
        .def("time_range", &HybridEnclosure::time_range)
        .def("dwell_time_range", &HybridEnclosure::dwell_time_range)
        .def("previous_events", [](const HybridEnclosure& enclosure) {
            const auto& events = enclosure.previous_events();
            return std::vector<DiscreteEvent>(events.begin(), events.end()); })
        .def("continuous_set", &HybridEnclosure::continuous_set, reference_internal)
        .def("__str__", &__cstr__<HybridEnclosure>);
    using HybridEnclosureList = ListSet<HybridEnclosure>;
    pybind11::class_<HybridEnclosureList>(module, "HybridEnclosureListSet")
        .def("size", &HybridEnclosureList::size)
        .def("range_of", [](const HybridEnclosureList& e, const RealExpression& g) { return e.range_of(g); })
        .def("range_of", [](const HybridEnclosureList& e, const EffectiveScalarMultivariateFunction& g, EnclosureFunctionArguments a) { return e.range_of(g, a); }, pybind11::arg("function"), pybind11::arg("arguments") = EnclosureFunctionArguments::STATE)
        .def("__len__", &HybridEnclosureList::size)
        .def("__getitem__", [](const HybridEnclosureList& enclosures, SizeType index) -> const HybridEnclosure& {
            if (index >= enclosures.size())
                throw pybind11::index_error();
            return enclosures[index]; }, reference_internal)
        .def("__iter__", [](const HybridEnclosureList& enclosures) { return pybind11::make_iterator(enclosures.begin(), enclosures.end()); }, pybind11::keep_alive<0, 1>());
    pybind11::class_<ValidatedOrbit>(module, "HybridEnclosureOrbit")
        .def("time_domain_type", &ValidatedOrbit::time_domain_type)
        .def("semantics", &ValidatedOrbit::semantics)
        .def("initial", &ValidatedOrbit::initial, reference_internal)
        .def("reach", &ValidatedOrbit::reach, reference_internal)
        .def("intermediate", &ValidatedOrbit::intermediate, reference_internal)
        .def("final", &ValidatedOrbit::final, reference_internal)
        .def("__str__", &__cstr__<ValidatedOrbit>);

    pybind11::class_<HybridInterpolatedCurve>(module, "HybridInterpolatedCurve")
        .def("location", [](const HybridInterpolatedCurve& curve) { return curve.location(); })
        .def("space", [](const HybridInterpolatedCurve& curve) { return curve.space(); })
        .def("euclidean_set", [](const HybridInterpolatedCurve& curve) -> const InterpolatedCurve& { return curve.euclidean_set(); }, reference_internal);
    pybind11::class_<ApproximateOrbit>(module, "HybridApproximatePointOrbit")
        .def("time_domain_type", &ApproximateOrbit::time_domain_type)
        .def("semantics", &ApproximateOrbit::semantics)
        .def("size", &ApproximateOrbit::size)
        .def("__len__", &ApproximateOrbit::size)
        .def("curve", &ApproximateOrbit::curve, reference_internal)
        .def("curves", [](const ApproximateOrbit& orbit) {
            const auto& curves = orbit.curves();
            return std::vector<HybridInterpolatedCurve>(curves.begin(), curves.end());
        });

    pybind11::class_<ApproximateConfiguration>(module, "HybridContinuousTimeApproximateEvolverConfiguration")
        .def("set_step_size", &ApproximateConfiguration::set_step_size)
        .def("step_size", &ApproximateConfiguration::step_size, pybind11::return_value_policy::copy)
        .def("set_sampling_count", &ApproximateConfiguration::set_sampling_count)
        .def("clear_sampling_counts", &ApproximateConfiguration::clear_sampling_counts)
        .def("__repr__", &__cstr__<ApproximateConfiguration>);
    pybind11::class_<ValidatedConfiguration>(module, "HybridContinuousTimeValidatedEvolverConfiguration")
        .def("set_flow_accuracy", &ValidatedConfiguration::set_flow_accuracy)
        .def("set_maximum_step_size", &ValidatedConfiguration::set_maximum_step_size)
        .def("enable_adaptive_step_proposal", &ValidatedConfiguration::enable_adaptive_step_proposal)
        .def("set_enable_adaptive_step_proposal", &ValidatedConfiguration::set_enable_adaptive_step_proposal)
        .def("initial_subdivision_depth", &ValidatedConfiguration::initial_subdivision_depth)
        .def("set_initial_subdivision_depth", &ValidatedConfiguration::set_initial_subdivision_depth)
        .def("set_maximum_enclosure_radius", &ValidatedConfiguration::set_maximum_enclosure_radius)
        .def("set_maximum_spacial_error", &ValidatedConfiguration::set_maximum_spacial_error)
        .def("set_enable_reconditioning", &ValidatedConfiguration::set_enable_reconditioning)
        .def("__repr__", &__cstr__<ValidatedConfiguration>);

    // System's concrete automaton has no registered Python interface base.
    // Accept the concrete model explicitly, retaining the native constructors.
    pybind11::class_<Approximate>(module, "HybridContinuousTimeApproximateEvolver")
        .def_static("time_domain_type", &Approximate::time_domain_type)
        .def(pybind11::init<const Approximate::SystemType&>())
        .def(pybind11::init<const ContinuousTimeHybridAutomaton&>())
        .def(pybind11::init<const ContinuousTimeHybridAutomaton&, const RealValuation&>(),
             pybind11::arg("system"), pybind11::arg("constant_parameters"))
        .def(pybind11::init<const ContinuousTimeHybridAutomaton&, const InputSamplingPolicy&, const RealValuation&>(),
             pybind11::arg("system"), pybind11::arg("input_sampling"), pybind11::arg("constant_parameters") = RealValuation{})
        .def("configuration", pybind11::overload_cast<>(&Approximate::configuration), reference_internal)
        .def("constant_parameters", &Approximate::constant_parameters, pybind11::return_value_policy::copy)
        .def("orbit", pybind11::overload_cast<const HybridRealPoint&, const HybridTerminationCriterion&>(&Approximate::orbit, pybind11::const_))
        .def("orbit", pybind11::overload_cast<const HybridApproximatePoint&, const HybridTerminationCriterion&>(&Approximate::orbit, pybind11::const_));

    pybind11::class_<Validated>(module, "HybridContinuousTimeValidatedEvolver")
        .def_static("time_domain_type", &Validated::time_domain_type)
        .def(pybind11::init<const ContinuousTimeHybridAutomaton&>())
        .def("configuration", [](Validated& evolver) -> ValidatedConfiguration& { return evolver.configuration(); }, reference_internal)
        .def("set_integrator", [](Validated& evolver, const IntegratorInterface& integrator) { evolver.set_integrator(integrator); })
        .def("set_integrator", [](Validated& evolver, const SingleFlowIntegratorBase& integrator, const InputApproximation& reach, const InputApproximation& endpoint) { evolver.set_integrator(integrator, reach, endpoint); })
        .def("set_integrator", [](Validated& evolver, const TaylorMultifunctionIntegrator& integrator) { evolver.set_integrator(integrator); })
        .def("enclosure", [](const Validated& evolver, const HybridExactBox& initial) { return evolver.enclosure(initial); })
        .def("enclosure", [](const Validated& evolver, const HybridBoundedConstraintSet& initial) { return evolver.enclosure(initial); })
        .def("orbit", [](const Validated& evolver, const HybridBoundedConstraintSet& initial, const HybridTerminationCriterion& termination, Semantics semantics) { return evolver.orbit(initial, termination, semantics); })
        .def("orbit", [](const Validated& evolver, const HybridExactBox& initial, const HybridTerminationCriterion& termination, Semantics semantics) { return evolver.orbit(initial, termination, semantics); })
        .def("orbit", [](const Validated& evolver, const HybridEnclosure& initial, const HybridTerminationCriterion& termination, Semantics semantics) { return evolver.orbit(initial, termination, semantics); });
}

Void export_hybrid_discrete_evolution(pybind11::module& module) {
    using Approximate = HybridDiscreteTimeEvolver<ApproximateTag>;
    using Validated = HybridDiscreteTimeEvolver<ValidatedTag>;
    using ApproximateConfiguration = Approximate::ConfigurationType;
    using ValidatedConfiguration = Validated::ConfigurationType;
    const auto reference_internal = pybind11::return_value_policy::reference_internal;

    pybind11::class_<HybridDiscreteTimeTerminationCriterion>(module, "HybridDiscreteTimeTerminationCriterion")
        .def(pybind11::init<Integer, Integer>(), pybind11::arg("initial_index"), pybind11::arg("termination_index"))
        .def("initial_index", &HybridDiscreteTimeTerminationCriterion::initial_index)
        .def("termination_index", &HybridDiscreteTimeTerminationCriterion::termination_index);

    pybind11::class_<HybridDiscreteTimeApproximatePath>(module, "HybridDiscreteTimeApproximatePath")
        .def_readonly("initial_index", &HybridDiscreteTimeApproximatePath::initial_index)
        .def_readonly("points", &HybridDiscreteTimeApproximatePath::points)
        .def_readonly("events", &HybridDiscreteTimeApproximatePath::events)
        .def_readonly("blocked", &HybridDiscreteTimeApproximatePath::blocked);
    pybind11::class_<HybridDiscreteTimeApproximateOrbit>(module, "HybridDiscreteTimeApproximateOrbit")
        .def("time_domain_type", &HybridDiscreteTimeApproximateOrbit::time_domain_type)
        .def("semantics", &HybridDiscreteTimeApproximateOrbit::semantics)
        .def("number_of_trajectories", &HybridDiscreteTimeApproximateOrbit::number_of_trajectories)
        .def("__len__", &HybridDiscreteTimeApproximateOrbit::number_of_trajectories)
        .def("trajectories", &HybridDiscreteTimeApproximateOrbit::trajectories, reference_internal)
        .def("trajectory", &HybridDiscreteTimeApproximateOrbit::trajectory, reference_internal);

    pybind11::class_<ApproximateConfiguration>(module, "HybridDiscreteTimeApproximateEvolverConfiguration")
        .def("set_sampling_count", &ApproximateConfiguration::set_sampling_count)
        .def("clear_sampling_counts", &ApproximateConfiguration::clear_sampling_counts)
        .def("maximum_paths", &ApproximateConfiguration::maximum_paths)
        .def("set_maximum_paths", &ApproximateConfiguration::set_maximum_paths)
        .def("__repr__", &__cstr__<ApproximateConfiguration>);
    pybind11::class_<ValidatedConfiguration>(module, "HybridDiscreteTimeValidatedEvolverConfiguration")
        .def("maximum_nodes", &ValidatedConfiguration::maximum_nodes)
        .def("set_maximum_nodes", &ValidatedConfiguration::set_maximum_nodes)
        .def("initial_subdivision_depth", &ValidatedConfiguration::initial_subdivision_depth)
        .def("set_initial_subdivision_depth", &ValidatedConfiguration::set_initial_subdivision_depth)
        .def("__repr__", &__cstr__<ValidatedConfiguration>);

    pybind11::class_<Approximate>(module, "HybridDiscreteTimeApproximateEvolver")
        .def_static("time_domain_type", &Approximate::time_domain_type)
        .def(pybind11::init<const DiscreteTimeHybridAutomaton&>())
        .def(pybind11::init<const DiscreteTimeHybridAutomaton&, const InputSamplingPolicy&>())
        .def("configuration", pybind11::overload_cast<>(&Approximate::configuration), reference_internal)
        .def("orbit", pybind11::overload_cast<const HybridApproximatePoint&, const Integer&>(&Approximate::orbit, pybind11::const_))
        .def("orbit", pybind11::overload_cast<const UpperBoxType&, DiscreteLocation, const Integer&>(&Approximate::orbit, pybind11::const_))
        .def("orbit", pybind11::overload_cast<const Approximate::InitialListType&, const Integer&>(&Approximate::orbit, pybind11::const_));

    pybind11::class_<Validated>(module, "HybridDiscreteTimeValidatedEvolver")
        .def_static("time_domain_type", &Validated::time_domain_type)
        .def(pybind11::init<const DiscreteTimeHybridAutomaton&>())
        .def("configuration", pybind11::overload_cast<>(&Validated::configuration), reference_internal)
        .def("orbit", &Validated::orbit);
}

template<class PR>
Void export_first_order_pde_solution(pybind11::module& module, const char* solution_name, const char* grid_name) {
    using Solution = FirstOrderPDESolution<PR>;
    using Grid = Tensor<3, Vector<FloatBounds<PR>>>;
    pybind11::class_<Grid>(module, grid_name)
        .def("size", [](const Grid& grid, SizeType axis) {
            if (axis >= 3u)
                throw pybind11::index_error("PDE grid axis out of range");
            return grid.size(axis);
        })
        .def_property_readonly("shape", [](const Grid& grid) {
            return pybind11::make_tuple(grid.size(0), grid.size(1), grid.size(2));
        })
        .def("__getitem__", [](const Grid& grid, const std::tuple<SizeType, SizeType, SizeType>& index) {
            const auto [i, j, k] = index;
            if (i >= grid.size(0) || j >= grid.size(1) || k >= grid.size(2))
                throw pybind11::index_error("PDE grid index out of range");
            return Vector<FloatBounds<PR>>(grid[Array<SizeType>{i, j, k}]);
        });
    pybind11::class_<Solution>(module, solution_name)
        .def_readonly("h", &Solution::h)
        .def_readonly("tau", &Solution::tau)
        .def_readonly("error", &Solution::error)
        .def_property_readonly("uts", [](const Solution& solution) -> const Grid& { return solution.uts; }, pybind11::return_value_policy::reference_internal);
    module.def("first_order_pde", &first_order_pde<PR>,
               pybind11::arg("pde"), pybind11::arg("initial_profile"), pybind11::arg("precision"));
}

Void evolution_submodule(pybind11::module& module) {
    export_first_order_pde_solution<DoublePrecision>(module, "FirstOrderPDESolutionDP", "FirstOrderPDEGridDP");
    export_first_order_pde_solution<MultiplePrecision>(module, "FirstOrderPDESolutionMP", "FirstOrderPDEGridMP");
    export_labelled_drawable_2d_interface(module);
    pybind11::class_<ApproximateTag>(module, "ApproximateTag");
    pybind11::class_<ValidatedTag>(module, "ValidatedTag");

    export_semantics(module);
    export_input_sampling(module);

    export_enclosure(module);
    export_enclosure_recombiners(module);

    export_list_set<LabelledEnclosure>(module, "LabelledEnclosureListSet");

    export_approximate_evolver<ContinuousTimeEvolver<ApproximateTag>>(module, "ContinuousTimeApproximateEvolver");
    export_discrete_time_approximate_evolver(module);

    export_evolver_interface<DiscreteTimeEvolver<ValidatedTag>::Interface>(module, "DiscreteTimeEvolverInterface");
    export_evolver_interface<DiscreteTimeInclusionEvolver::Interface>(module, "DiscreteTimeInclusionEvolverInterface");
    export_evolver_interface<ContinuousTimeEvolver<ValidatedTag>::Interface>(module, "ContinuousTimeEvolverInterface");

    export_orbit<ContinuousTimeEvolver<ValidatedTag>::OrbitType>(module, "LabelledEnclosureOrbit");

    export_evolver<DiscreteTimeEvolver<ValidatedTag>, DifferenceAlgebraicEquation>(module, "DiscreteTimeValidatedEvolver");
    export_evolver<DiscreteTimeInclusionEvolver, DifferenceAlgebraicInclusion>(module, "DiscreteTimeInclusionEvolver");
    auto continuous = export_evolver<ContinuousTimeEvolver<ValidatedTag>, OrdinaryDifferentialAlgebraicEquation, const IntegratorInterface&>(module, "ContinuousTimeValidatedEvolver");
    continuous.def(pybind11::init<const OrdinaryDifferentialAlgebraicInclusion&, const SingleFlowIntegratorBase&,
                                  const InputApproximation&, const InputApproximation&>());
    continuous.def(pybind11::init<const OrdinaryDifferentialAlgebraicInclusion&, const TaylorMultifunctionIntegrator&>());

    export_continuous_time_evolver_configuration(module);
    export_discrete_time_evolver_configuration(module);

    export_hybrid_continuous_evolution(module);
    export_hybrid_discrete_evolution(module);

    template_<ContinuousTimeEvolver> continuousTime_template(module, "ContinuousTimeEvolver");
    continuousTime_template.instantiate("ApproximateTag", "ContinuousTimeApproximateEvolver");
    continuousTime_template.instantiate("ValidatedTag", "ContinuousTimeValidatedEvolver");
    template_<HybridContinuousTimeEvolver> hybridContinuousTime_template(module, "HybridContinuousTimeEvolver");
    hybridContinuousTime_template.instantiate("ApproximateTag", "HybridContinuousTimeApproximateEvolver");
    hybridContinuousTime_template.instantiate("ValidatedTag", "HybridContinuousTimeValidatedEvolver");
    template_<DiscreteTimeEvolver> discreteTime_template(module, "DiscreteTimeEvolver");
    discreteTime_template.instantiate("ApproximateTag", "DiscreteTimeApproximateEvolver");
    discreteTime_template.instantiate("ValidatedTag", "DiscreteTimeValidatedEvolver");
    template_<HybridDiscreteTimeEvolver> hybridDiscreteTime_template(module, "HybridDiscreteTimeEvolver");
    hybridDiscreteTime_template.instantiate("ApproximateTag", "HybridDiscreteTimeApproximateEvolver");
    hybridDiscreteTime_template.instantiate("ValidatedTag", "HybridDiscreteTimeValidatedEvolver");
}
