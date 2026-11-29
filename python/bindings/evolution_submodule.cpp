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

#include <vector>
#include <memory>

#include "evolution/enclosure_recombiner.hpp"
#include "evolution/hybrid_enclosure.hpp"
#include "evolution/hybrid_simulator.hpp"
#include "evolution/hybrid_time.hpp"
#include "evolution/iterated_map_evolver.hpp"
#include "evolution/orbit.hpp"
#include "evolution/vector_field_evolver.hpp"
#include "evolution/vector_field_simulator.hpp"
#include "pybind11.hpp"
#include "system/hybrid_automaton.hpp"
#include "system/hybrid_automaton_interface.hpp"
#include "evolution/hybrid_set.hpp"
#include "evolution/hybrid_bounded_constraint_set.hpp"
#include "evolution/hybrid_evolver.hpp"
#include "integration/integrator.hpp"

#include "function-utilities.hpp"

using namespace Ariadne;

Void export_labelled_drawable_2d_interface(pybind11::module& module) {
    pybind11::class_<LabelledDrawable2dInterface> labelled_drawable_interface_class(module, "LabelledDrawable2dInterface");
}

Void export_semantics(pybind11::module& module) {
    pybind11::enum_<Semantics> semantics_enum(module, "Semantics");
    semantics_enum.value("UPPER", Semantics::UPPER);
    semantics_enum.value("LOWER", Semantics::LOWER);
    //    semantics_enum.def("__repr__" , &__cstr__<Semantics>);
}

Void export_enclosure(pybind11::module& module) {
    pybind11::class_<Enclosure, pybind11::bases<Drawable2dInterface>> enclosure_class(module, "Enclosure");
    enclosure_class.def("bounding_box", &Enclosure::bounding_box);
    enclosure_class.def("state_set", &Enclosure::state_set);
    enclosure_class.def("state_auxiliary_set", &Enclosure::state_auxiliary_set);
    enclosure_class.def("state_time_auxiliary_set", &Enclosure::state_time_auxiliary_set);
    enclosure_class.def("__str__", &__cstr__<Enclosure>);
    module.def("recombine", [](const std::vector<Enclosure>& enclosures) { return recombine(List<Enclosure>(enclosures)); }, pybind11::arg("enclosures"), "Construct an outer enclosure of a nonempty source list.");
    pybind11::class_<LabelledEnclosure, pybind11::bases<LabelledDrawable2dInterface, Enclosure>> labelled_enclosure_class(module, "LabelledEnclosure");
    labelled_enclosure_class.def("bounding_box", &LabelledEnclosure::bounding_box);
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
}

template<class ORB>
Void export_orbit(pybind11::module& module, const char* name) {
    pybind11::class_<ORB, pybind11::bases<LabelledDrawable2dInterface>> orbit_class(module, name);
    orbit_class.def("reach", &ORB::reach);
    orbit_class.def("evolve", &ORB::final);
    orbit_class.def("final", &ORB::final);
    orbit_class.def("__str__", &__cstr__<ORB>);
}

template<class SIM>
Void export_simulator(pybind11::module& module, const char* name);

template<>
Void export_simulator<VectorFieldSimulator>(pybind11::module& module, const char* name) {
    typedef VectorFieldSimulator::TerminationType TerminationType;
    typedef VectorFieldSimulator::ApproximateListPointType ApproximateListPointType;
    typedef VectorFieldSimulator::OrbitType OrbitType;
    typedef VectorFieldSimulator::RealBoxType RealBoxType;

    const auto& reference_internal = pybind11::return_value_policy::reference_internal;

    pybind11::class_<LabelledInterpolatedCurve, pybind11::bases<LabelledDrawable2dInterface>> labelled_interpolated_curve_class(module, "LabelledInterpolatedCurve");

    pybind11::class_<OrbitType, pybind11::bases<LabelledDrawable2dInterface>> simulator_orbit_class(module, "ApproximatePointOrbit");
    simulator_orbit_class.def("curves", &OrbitType::curves);

    pybind11::class_<VectorFieldSimulator> simulator_class(module, name);
    simulator_class.def(pybind11::init<const VectorFieldSimulator::SystemType&>());
    simulator_class.def("configuration", pybind11::overload_cast<>(&VectorFieldSimulator::configuration), reference_internal);
    simulator_class.def("orbit", (OrbitType (VectorFieldSimulator::*)(const ApproximateListPointType&, const TerminationType&) const) & VectorFieldSimulator::orbit);
    simulator_class.def("orbit", pybind11::overload_cast<const ApproximateListPointType&, const TerminationType&>(&VectorFieldSimulator::orbit, pybind11::const_));
    simulator_class.def("orbit", pybind11::overload_cast<const RealExpressionBoundedConstraintSet&, const TerminationType&>(&VectorFieldSimulator::orbit, pybind11::const_));
    simulator_class.def("orbit", pybind11::overload_cast<const RealBoxType&, const TerminationType&>(&VectorFieldSimulator::orbit, pybind11::const_));

    typedef typename VectorFieldSimulator::ConfigurationType ConfigurationType;
    pybind11::class_<ConfigurationType> simulator_configuration_class(module, "VectorFieldSimulatorConfiguration");
    simulator_configuration_class.def("set_step_size", &ConfigurationType::set_step_size);
    simulator_configuration_class.def("set_sampling_count", &ConfigurationType::set_sampling_count);
    simulator_configuration_class.def("clear_sampling_counts", &ConfigurationType::clear_sampling_counts);
    simulator_configuration_class.def("__repr__", &__cstr__<ConfigurationType>);
}

template<class EV>
Void export_evolver_interface(pybind11::module& module, const char* name) {
    pybind11::class_<EV> evolver_interface_class(module, name);
}

template<class EV, class... Params>
Void export_evolver(pybind11::module& module, const char* name) {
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
}

Void export_vector_field_evolver_configuration(pybind11::module& module) {
    typedef typename VectorFieldEvolver::ConfigurationType ConfigurationType;

    pybind11::class_<ConfigurationType> vector_field_evolver_configuration_class(module, "VectorFieldEvolverConfiguration");
    vector_field_evolver_configuration_class.def("set_maximum_step_size", &ConfigurationType::set_maximum_step_size);
    vector_field_evolver_configuration_class.def("set_maximum_enclosure_radius", &ConfigurationType::set_maximum_enclosure_radius);
    vector_field_evolver_configuration_class.def("set_maximum_spacial_error", &ConfigurationType::set_maximum_spacial_error);
    vector_field_evolver_configuration_class.def("set_enable_reconditioning", &ConfigurationType::set_enable_reconditioning);
    vector_field_evolver_configuration_class.def("set_enable_subdivisions", &ConfigurationType::set_enable_subdivisions);
    vector_field_evolver_configuration_class.def("__repr__", &__cstr__<ConfigurationType>);
}

Void export_iterated_map_evolver_configuration(pybind11::module& module) {
    typedef IteratedMapEvolver::ConfigurationType ConfigurationType;
    pybind11::class_<ConfigurationType> configuration_class(module, "IteratedMapEvolverConfiguration");
    configuration_class.def("set_maximum_enclosure_radius", &ConfigurationType::set_maximum_enclosure_radius);
    configuration_class.def("set_enable_subdivisions", &ConfigurationType::set_enable_subdivisions);
    configuration_class.def("set_enable_premature_termination", &ConfigurationType::set_enable_premature_termination);
    configuration_class.def("__repr__", &__cstr__<ConfigurationType>);
}

Void export_hybrid_evolution_types(pybind11::module& module) {
    using EvolverConfiguration = HybridEvolverBaseConfiguration;
    const auto reference_internal = pybind11::return_value_policy::reference_internal;

    // The concrete hybrid sets implement both the compact initial-set and
    // open safe-set interfaces required by the analyser's C++ API.
    pybind11::class_<HybridBoundedConstraintSet> hybrid_set_class(module, "HybridBoundedConstraintSet");
    hybrid_set_class.def(pybind11::init<const DiscreteLocation&, const RealExpressionBoundedConstraintSet&>());
    hybrid_set_class.def("adjoin", &HybridBoundedConstraintSet::adjoin, reference_internal);
    hybrid_set_class.def("location", &HybridBoundedConstraintSet::location);
    hybrid_set_class.def("__str__", &__cstr__<HybridBoundedConstraintSet>);

    // Hybrid evolution was not previously constructible from the composed
    // Python module.  Register an actual evolver, not a type-only placeholder.
    pybind11::class_<GeneralHybridEvolver> evolver_class(module, "GeneralHybridEvolver");
    evolver_class.def(pybind11::init([](const HybridAutomaton& system) {
        return std::make_unique<GeneralHybridEvolver>(static_cast<const HybridAutomatonInterface&>(system));
    }));
    evolver_class.def("configuration", [](GeneralHybridEvolver& evolver) -> EvolverConfiguration& { return evolver.configuration(); }, reference_internal);
    evolver_class.def("set_integrator", [](GeneralHybridEvolver& evolver, const IntegratorInterface& integrator) {
        evolver.set_integrator(integrator);
    });
    evolver_class.def("__str__", &__cstr__<GeneralHybridEvolver>);

    pybind11::class_<EvolverConfiguration> evolver_configuration_class(module, "HybridEvolverConfiguration");
    evolver_configuration_class.def("set_flow_accuracy", &EvolverConfiguration::set_flow_accuracy);
    evolver_configuration_class.def("set_maximum_step_size", &EvolverConfiguration::set_maximum_step_size);
    evolver_configuration_class.def("set_maximum_enclosure_radius", &EvolverConfiguration::set_maximum_enclosure_radius);
    evolver_configuration_class.def("set_maximum_spacial_error", &EvolverConfiguration::set_maximum_spacial_error);
    evolver_configuration_class.def("set_enable_reconditioning", &EvolverConfiguration::set_enable_reconditioning);
    evolver_configuration_class.def("set_enable_subdivisions", &EvolverConfiguration::set_enable_subdivisions);
    evolver_configuration_class.def("__repr__", &__cstr__<EvolverConfiguration>);

}

Void evolution_submodule(pybind11::module& module) {
    export_labelled_drawable_2d_interface(module);

    export_semantics(module);

    export_enclosure(module);
    export_enclosure_recombiners(module);

    export_list_set<LabelledEnclosure>(module, "LabelledEnclosureListSet");

    export_simulator<VectorFieldSimulator>(module, "VectorFieldSimulator");

    export_evolver_interface<IteratedMapEvolver::Interface>(module, "IteratedMapEvolverInterface");
    export_evolver_interface<VectorFieldEvolver::Interface>(module, "VectorFieldEvolverInterface");

    export_orbit<VectorFieldEvolver::OrbitType>(module, "LabelledEnclosureOrbit");

    export_evolver<IteratedMapEvolver, IteratedMap>(module, "IteratedMapEvolver");
    export_evolver<VectorFieldEvolver, VectorField, const IntegratorInterface&>(module, "VectorFieldEvolver");

    export_vector_field_evolver_configuration(module);
    export_iterated_map_evolver_configuration(module);

    // Concrete hybrid representations are owned by Evolution.
    pybind11::class_<HybridDrawableInterface> drawable_class(module, "HybridDrawableInterface");

    pybind11::class_<HybridRealBox, pybind11::bases<HybridDrawableInterface>>
        box_class(module, "HybridRealBox");
    box_class.def(pybind11::init<const DiscreteLocation &, const RealSpace &, const RealBox &>());
    box_class.def("location", &HybridRealBox::location);
    box_class.def("space", &HybridRealBox::space);
    box_class.def("dimension", &HybridRealBox::dimension);
    box_class.def("euclidean_set", [](const HybridRealBox &b) { return b.euclidean_set(); });
    box_class.def("__str__", &__cstr__<HybridRealBox>);
    box_class.def("__repr__", &__cstr__<HybridRealBox>);

    // Hybrid evolution belongs here, not to a separate hybrid binding layer.
    pybind11::class_<HybridTime>(module, "HybridTime")
        .def(pybind11::init<Real, Integer>())
        .def("continuous_time", &HybridTime::continuous_time)
        .def("discrete_time", &HybridTime::discrete_time);
    pybind11::class_<HybridEnclosure>(module, "HybridEnclosure")
        .def("location", &HybridEnclosure::location)
        .def("state_space", &HybridEnclosure::state_space);
    pybind11::class_<HybridSimulator>(module, "HybridSimulator")
        .def(pybind11::init<const HybridSimulator::SystemType&>())
        // HybridAutomaton is exported by System without a Python base-class
        // declaration; provide the concrete model overload explicitly.
        .def(pybind11::init([](const HybridAutomaton& automaton) {
            return std::make_unique<HybridSimulator>(
                static_cast<const HybridAutomatonInterface&>(automaton));
        }));
    // Register all Evolution-owned concrete types in the Evolution module.
    export_hybrid_evolution_types(module);
}
