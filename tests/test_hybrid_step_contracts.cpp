/***************************************************************************
 *            test_hybrid_step_contracts.cpp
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

/** @file tests/test_hybrid_step_contracts.cpp
 *  @brief Test hybrid step contracts behavior and numerical invariants.
 */

#include "../src/hybrid_crossing_analysis.hpp"
#include "../src/hybrid_guard_predicate.hpp"
#include "../src/hybrid_outer_flow.hpp"
#include "../src/hybrid_step_results.hpp"
#include "../src/hybrid_timing.hpp"
#include "../src/hybrid_transition_handlers.hpp"
#include "evolution/hybrid_continuous_time_evolver.hpp"
#include "function/taylor_model.hpp"
#include "integration/coordinated_integration_controller.hpp"
#include "integration/integrator.hpp"
#include "integration/multifunction_integrator.hpp"
#include "integration/selected_inclusion_integrator.hpp"
#include "integration/validated_integration_request.hpp"
#include "integration/validated_integration_step.hpp"
#include "log_verbosity_scope.hpp"
#include "logging/test_runner.hpp"
#include "system/hybrid_automata.hpp"
#include "system/odai.hpp"

#include "ariadne-testing.hpp"
#include "equation-solving/interval_newton_method.hpp"

using namespace Ariadne;
using namespace Ariadne::EvolutionDetail;

class StepProbe : public HybridContinuousTimeEvolver<ValidatedTag> {
  public:
    using HybridContinuousTimeEvolver<ValidatedTag>::_estimate_timing;
    using HybridContinuousTimeEvolver<ValidatedTag>::HybridContinuousTimeEvolver;
    using HybridContinuousTimeEvolverBase<ValidatedTag>::_apply_evolve_step;
    using HybridContinuousTimeEvolverBase<ValidatedTag>::_compute_integration_step;
    using HybridContinuousTimeEvolverBase<ValidatedTag>::_extract_transitions;
    using HybridContinuousTimeEvolverBase<ValidatedTag>::_process_working_set;
};

// An exact analytic flow x(t)=x0+t, y(t)=y0 isolates guard mathematics
// from adaptive integration and makes elapsed-time witnesses explicit.
struct LinearGuardScenario {
    const RealVariable x{"x"}, y{"y"};
    const RealSpace space{x, y};
    TaylorPicardIntegrator integrator{StepMaximumError(1e-6)};
    ValidatedFunctionPatchFactory factory{integrator.function_factory()};
    HybridEnclosure initial;
    FlowFunctionModel flow;
    EffectiveVectorMultivariateFunction dynamic;
    TimingData timing;

    static FlowFunctionModel make_flow(const ValidatedFunctionPatchFactory& patch_factory,
                                       const ExactBoxType& box, const Dyadic& h) {
        const auto domain = product(box, ExactIntervalType(0u, h));
        auto model = patch_factory.create_zeros(2u, domain);
        model[0u] = patch_factory.create_coordinate(domain, 0u) + patch_factory.create_coordinate(domain, 2u);
        model[1u] = patch_factory.create_coordinate(domain, 1u);
        return model;
    }

    LinearGuardScenario(const ExactBoxType& box, const Dyadic& h)
        : initial(DiscreteLocation(1), space, Enclosure(box, EnclosureConfiguration(factory))),
          flow(make_flow(factory, box, h)), dynamic(make_function(space, Vector<RealExpression>{1, 0})) {
        initial.set_time_function(factory.create_constant(initial.parameter_domain(), Real(2)));
        timing.step_size = h;
        timing.step_kind = StepKind::CONSTANT_EVOLUTION_TIME;
        timing.finishing_kind = FinishingKind::BEFORE_FINAL_TIME;
        timing.final_time = Real(4);
        timing.evolution_time_domain = ExactIntervalType(0u, h);
        timing.evolution_time_coordinate = factory.create_coordinate({timing.evolution_time_domain}, 0u);
        timing.parameter_dependent_evolution_time = factory.create_constant(initial.parameter_domain(), Real(h));
    }

    TransitionData transition(EventKind kind, const RealExpression& guard) const {
        TransitionData result;
        result.event = DiscreteEvent("guard");
        result.event_kind = kind;
        result.guard_function = make_function(space, guard);
        return result;
    }

    HybridGuardContext context(const TransitionData& transition, const CrossingData& crossing, Semantics semantics) const {
        return {initial, flow, transition, crossing, semantics, factory};
    }
};

// Both certificates enclose x'=1, but the tube deliberately carries a wider
// uniform error. Its endpoint slice must not replace the independent endpoint.
class CertificateProbe : public HybridContinuousTimeEvolver<ValidatedTag> {
  public:
    enum class Shape { STRUCTURED,
                       MULTIPATCH,
                       MULTIPATCH_EXACT,
                       HETEROGENEOUS,
                       BOX_ENDPOINT,
                       INPUT_COORDINATE,
                       UNCOVERED_SOURCE };
    Shape shape = Shape::STRUCTURED;
    mutable std::optional<ExactBoxType> certified_domain;
    mutable SizeType integrations = 0u;
    using HybridContinuousTimeEvolver<ValidatedTag>::HybridContinuousTimeEvolver;
    using HybridContinuousTimeEvolverBase<ValidatedTag>::_evolution_step;

  protected:
    ValidatedIntegrationStep _compute_integration_step(EffectiveVectorMultivariateFunction,
                                                       const ExactBoxType& initial,
                                                       const StepSizeType& maximum_step) const override {
        certified_domain = initial;
        ++integrations;
        const auto h = min(maximum_step, StepSizeType(0.25_x));
        const auto local_initial = shape == Shape::UNCOVERED_SOURCE
                                     ? ExactBoxType({
                                           {1, 1}
        })
                                     : initial;
        auto domain = product(local_initial, ExactIntervalType(0u, h));
        if (shape == Shape::INPUT_COORDINATE) {
            domain = product(domain, ExactIntervalType(-1, 1));
        }
        const auto factory = function_factory();
        const auto tube = ValidatedVectorMultivariateFunctionPatch(1u,
                                                                   factory.create_coordinate(domain, 0u) + factory.create_coordinate(domain, 1u) +
                                                                       FloatDPBounds(-0.0625_x, 0.0625_x, dp));
        auto endpoint = ValidatedVectorMultivariateFunctionPatch(1u,
                                                                 factory.create_coordinate(local_initial, 0u) + Real(h));
        List<ValidatedVectorMultivariateFunctionPatch> reach{tube};
        UpperBoxType bounds(tube.range());
        if (shape == Shape::MULTIPATCH || shape == Shape::MULTIPATCH_EXACT) {
            reach.clear();
            const auto slab = [&](const ExactIntervalType& time) {
                const auto chart = product(initial, time);
                const auto error = shape == Shape::MULTIPATCH_EXACT
                                     ? FloatDPBounds(0u, dp)
                                     : FloatDPBounds(-0.0625_x, 0.0625_x, dp);
                return ValidatedVectorMultivariateFunctionPatch(1u,
                                                                factory.create_coordinate(chart, 0u) + factory.create_coordinate(chart, 1u) + error);
            };
            // Deliberately overlapping closed slabs. The next interval
            // must begin at the covered end, not at the second slab start.
            const auto half = h / 2u;
            const auto quarter = half / 2u;
            reach.append(slab(ExactIntervalType(0u, half)));
            reach.append(slab(ExactIntervalType(quarter, h)));
            bounds = hull(UpperBoxType(reach[0u].range()), UpperBoxType(reach[1u].range()));
        }
        if (shape == Shape::HETEROGENEOUS) {
            // Different full-source domains, time origins and independent
            // suffixes. The exact x'=1 trajectory is present for every
            // source point (the extra numerical errors can all be zero).
            const auto wider = hull(initial, ExactBoxType({
                                                 {-1, 1}
            }));
            const StepSizeType origin(3u);
            const auto half = h / 2u;
            const auto quarter = half / 2u;
            const auto first_domain = product(product(initial, ExactIntervalType(origin, origin + half)),
                                              ExactIntervalType(-1, 1));
            const auto second_domain = product(product(wider, ExactIntervalType(origin + quarter, origin + h)),
                                               ExactBoxType({
                                                   {-0.5_x, 0.5_x},
                                                   {    -1,     1}
            }));
            const auto first = ValidatedVectorMultivariateFunctionPatch(1u,
                                                                        factory.create_coordinate(first_domain, 0u) + factory.create_coordinate(first_domain, 1u) - Real(origin) +
                                                                            0.015625_x * factory.create_coordinate(first_domain, 2u));
            const auto second = ValidatedVectorMultivariateFunctionPatch(1u,
                                                                         factory.create_coordinate(second_domain, 0u) + factory.create_coordinate(second_domain, 1u) - Real(origin) +
                                                                             0.03125_x * factory.create_coordinate(second_domain, 2u) +
                                                                             0.015625_x * factory.create_coordinate(second_domain, 3u));
            const auto point = restriction(first, product(product(initial, ExactIntervalType(origin, origin)),
                                                          ExactIntervalType(-1, 1)));
            const auto repeated = restriction(first, product(product(initial, ExactIntervalType(origin, origin + quarter)),
                                                             ExactIntervalType(-1, 1)));
            // Equal starts, a redundant point and a nested overlap must
            // not introduce extra positive-duration processing windows.
            reach = List<ValidatedVectorMultivariateFunctionPatch>{point, first, repeated, second};
            bounds = hull(UpperBoxType(first.range()), UpperBoxType(second.range()));
            const auto endpoint_domain = product(initial, ExactIntervalType(-0.00390625_x, 0.00390625_x));
            endpoint = ValidatedVectorMultivariateFunctionPatch(1u,
                                                                factory.create_coordinate(endpoint_domain, 0u) + Real(h) +
                                                                    factory.create_coordinate(endpoint_domain, 1u));
            return ValidatedIntegrationStep(h, bounds, endpoint.range(), {}, reach, endpoint,
                                            origin + StepSizeType(2u), 1u, false, ExactBoxType(0u), StepSizeType(2u));
        }
        return ValidatedIntegrationStep(h, bounds, endpoint.range(), {}, reach,
                                        shape == Shape::BOX_ENDPOINT ? std::nullopt : std::optional(endpoint), StepSizeType(0u), 1u);
    }
};

class TestHybridStepContracts : public Testing::ContextFixture {
  public:
    using ContextFixture::ContextFixture;

    void test_transverse_and_permissive_handlers_keep_distinct_time_maps() {
        LinearGuardScenario scenario(ExactBoxType({
                                         {-1, -0.5_x},
                                         { 0,      0}
        }),
                                     Dyadic(1));
        CrossingData crossing(CrossingGeometry::INCREASING,
                              CrossingTimeCertificate(-scenario.factory.create_coordinate(scenario.initial.parameter_domain(), 0u)));
        const auto first_entry_flow = flow_guard_capability(crossing, Semantics::UPPER);
        ARIADNE_TESTING_EXPECT_EQUAL(first_entry_flow.method, HybridFlowGuardMethod::FIRST_ENTRY_BOUND);
        ARIADNE_TESTING_EXPECT_EQUAL(first_entry_flow.evidence, CrossingEvidenceKind::CROSSING_TIME);
        ARIADNE_TESTING_PROVE(first_entry_flow.uses_timed_flow);
        const auto first_entry_jump = jump_guard_capability(EventKind::URGENT, crossing, Semantics::LOWER);
        ARIADNE_TESTING_EXPECT_EQUAL(first_entry_jump.method, HybridJumpGuardMethod::FIRST_ENTRY);
        ARIADNE_TESTING_EXPECT_EQUAL(first_entry_jump.evidence, CrossingEvidenceKind::CROSSING_TIME);
        ARIADNE_TESTING_PROVE(!first_entry_jump.requires_lie_derivative);
        for (auto semantics: {Semantics::UPPER, Semantics::LOWER}) {
            for (auto kind: {EventKind::URGENT, EventKind::IMPACT}) {
                const auto event = scenario.transition(kind, scenario.x);
                const auto candidate = make_jump_candidate(scenario.context(event, crossing, semantics),
                                                           scenario.dynamic, scenario.timing);
                ARIADNE_TESTING_EXPECT_EQUAL(candidate.elapsed_time.domain(), candidate.enclosure.parameter_domain());
                ARIADNE_TESTING_EXPECT_EQUAL(candidate.enclosure.number_of_parameters(), 2u);
                ARIADNE_TESTING_PROVE(subset(cast_exact_box(candidate.enclosure.state_bounding_box()),
                                             ExactBoxType({
                                                 {-0x1p-40_x, 0x1p-40_x},
                                                 {         0,         0}
                })));
                ARIADNE_TESTING_PROVE(subset(ExactIntervalType(2.5_x, 3.0_x),
                                             cast_exact_interval(candidate.enclosure.time_range())));
                const auto clock_identity = candidate.enclosure.time_function() - candidate.elapsed_time - Real(2);
                ARIADNE_TESTING_PROVE(subset(cast_exact_interval(clock_identity.range()),
                                             ExactIntervalType(-0x1p-40_x, 0x1p-40_x)));
            }
            const auto event = scenario.transition(EventKind::PERMISSIVE, scenario.x);
            const auto candidate = make_jump_candidate(scenario.context(event, crossing, semantics),
                                                       scenario.dynamic, scenario.timing);
            ARIADNE_TESTING_EXPECT_EQUAL(candidate.enclosure.number_of_parameters(), 3u);
            const auto optional = jump_guard_capability(EventKind::PERMISSIVE, crossing, semantics);
            ARIADNE_TESTING_EXPECT_EQUAL(optional.method, HybridJumpGuardMethod::TUBE_ACTIVATION);
            ARIADNE_TESTING_EXPECT_EQUAL(optional.evidence, CrossingEvidenceKind::NONE);
            ARIADNE_TESTING_PROVE(optional.uses_timed_flow);
            ARIADNE_TESTING_PROVE(!optional.requires_lie_derivative);
            ARIADNE_TESTING_EXPECT_EQUAL(candidate.elapsed_time.domain(), candidate.enclosure.parameter_domain());
            // Optional activation includes the interior after entry, not just x=0.
            const auto box = cast_exact_box(candidate.enclosure.state_bounding_box());
            ARIADNE_TESTING_PROVE(subset(ExactBoxType({
                                             {0, 0.5_x},
                                             {0,     0}
            }),
                                         box));
            ARIADNE_TESTING_PROVE(box[0u].upper_bound() <= FloatDP(0.50000095367431640625_x, dp));
            const Vector<FloatDPBounds> admitted{FloatDPBounds(-0.75_x, dp), FloatDPBounds(0, dp), FloatDPBounds(1, dp)};
            const Vector<FloatDPBounds> inactive{FloatDPBounds(-1, dp), FloatDPBounds(0, dp), FloatDPBounds(0.5_x, dp)};
            bool rejects_inactive = false;
            for (const auto& constraint: candidate.enclosure.constraints()) {
                const FloatDPBounds lower(constraint.lower_bound(), dp);
                const FloatDPBounds upper(constraint.upper_bound(), dp);
                const auto value = constraint.function()(admitted);
                ARIADNE_TESTING_PROVE(value.lower_raw() >= lower.upper_raw());
                ARIADNE_TESTING_PROVE(value.upper_raw() <= upper.lower_raw());
                const auto rejected = constraint.function()(inactive);
                if (rejected.upper_raw() < lower.lower_raw() || rejected.lower_raw() > upper.upper_raw())
                    rejects_inactive = true;
            }
            ARIADNE_TESTING_PROVE(rejects_inactive);
            const auto state = candidate.enclosure.state_function()(admitted);
            ARIADNE_TESTING_PROVE(refines(FloatDPBounds(0.25_x, dp), state[0u]));
        }
    }

    void test_impact_direction_and_source_candidate_elapsed_time() {
        LinearGuardScenario scenario(ExactBoxType({
                                         {-1, -0.5_x},
                                         { 0,      0}
        }),
                                     Dyadic(1));
        const CrossingData active(CrossingGeometry::POSITIVE);
        auto event = scenario.transition(EventKind::URGENT, -scenario.x);
        const auto candidate = make_jump_candidate(scenario.context(event, active, Semantics::UPPER),
                                                   scenario.dynamic, scenario.timing);
        ARIADNE_TESTING_PROVE(!definitely(candidate.enclosure.is_empty()));
        ARIADNE_TESTING_EXPECT_EQUAL(candidate.elapsed_time.domain(), candidate.enclosure.parameter_domain());
        ARIADNE_TESTING_PROVE(subset(cast_exact_interval(candidate.elapsed_time.range()), ExactIntervalType(0, 0)));
        ARIADNE_TESTING_PROVE(subset(cast_exact_interval(candidate.enclosure.time_range()), ExactIntervalType(2, 2)));
        // The same active source cannot impact against a strictly negative direction.
        event.event_kind = EventKind::IMPACT;
        const auto source_entry = jump_guard_capability(EventKind::URGENT, active, Semantics::UPPER);
        ARIADNE_TESTING_EXPECT_EQUAL(source_entry.method, HybridJumpGuardMethod::SOURCE_ACTIVATION);
        ARIADNE_TESTING_PROVE(!source_entry.requires_lie_derivative);
        const auto impact_entry = jump_guard_capability(EventKind::IMPACT, active, Semantics::UPPER);
        ARIADNE_TESTING_EXPECT_EQUAL(impact_entry.method, HybridJumpGuardMethod::SOURCE_ACTIVATION);
        ARIADNE_TESTING_PROVE(impact_entry.requires_lie_derivative);
        const auto impact = make_jump_candidate(scenario.context(event, active, Semantics::UPPER),
                                                scenario.dynamic, scenario.timing);
        ARIADNE_TESTING_PROVE(definitely(impact.enclosure.is_empty()));
        // A competing blocking guard uses the returned zero-time map directly.
        const auto other = scenario.transition(EventKind::INVARIANT, scenario.x - 2);
        const CrossingData later(CrossingGeometry::INCREASING,
                                 CrossingTimeCertificate(scenario.factory.create_constant(scenario.initial.parameter_domain(), 0.25_x)));
        List<HybridEnclosure> guarded{candidate.enclosure};
        apply_flow_guard(guarded, scenario.context(other, later, Semantics::UPPER), candidate.elapsed_time);
        ARIADNE_TESTING_EXPECT_EQUAL(guarded.size(), 1u);
        ARIADNE_TESTING_PROVE(!definitely(guarded.front().is_empty()));
    }

    void test_native_event_description_reuses_shared_extraction() {
        // Compare original autonomous numerical evidence with the common
        // event description. No equality/zero decision on expressions.
        const DiscreteLocation source(1), target(2);
        const RealVariable x("x");
        const DiscreteEvent bound("bound"), urgent("urgent"),
            optional("optional"), impact("impact");
        ContinuousTimeHybridAutomaton system;
        system.new_mode(source, {dot(x) = 1});
        system.new_mode(target, {dot(x) = 0});
        system.new_invariant(source, x <= 2, bound);
        system.new_transition(source, urgent, target,
                              {next(x) = x + 1}, x >= 1, EventKind::URGENT);
        system.new_transition(source, optional, target,
                              {next(x) = x + 2}, x >= 1, EventKind::PERMISSIVE);
        system.new_transition(source, impact, target,
                              {next(x) = x + 3}, x >= 1, EventKind::IMPACT);

        StepProbe evolver(system);
        const auto native = evolver._extract_transitions(source);
        const auto shared = outer_flow_transitions(system, source);
        ARIADNE_TESTING_EXPECT_EQUAL(native.size(), 4u);
        ARIADNE_TESTING_EXPECT_EQUAL(native.size(), shared.size());
        const auto initial = evolver.enclosure(HybridExactBox(
            source, RealSpace({
                        x
        }),
            ExactBoxType({{0, 0}})));
        for (const auto& item: shared) {
            const auto& base = item.second;
            const auto& extracted = native[item.first];
            ARIADNE_TESTING_EXPECT_EQUAL(extracted.event, base.event);
            ARIADNE_TESTING_EXPECT_EQUAL(extracted.event_kind, base.event_kind);
            ARIADNE_TESTING_EXPECT_EQUAL(extracted.source_arguments,
                                         base.source_arguments);
            ARIADNE_TESTING_EXPECT_EQUAL(
                initial.range_of(extracted.guard_function, extracted.source_arguments),
                initial.range_of(base.guard_function, base.source_arguments));
            if (transition_policy(base.event_kind).activates_reset) {
                ARIADNE_TESTING_EXPECT_EQUAL(extracted.target, base.target);
                ARIADNE_TESTING_EXPECT_EQUAL(extracted.target_space, base.target_space);
                ARIADNE_TESTING_EXPECT_EQUAL(extracted.target_parameter_space,
                                             base.target_parameter_space);
                ARIADNE_TESTING_EXPECT_EQUAL(extracted.target_parameter_domain,
                                             base.target_parameter_domain);
            }
        }
        // The native path still owns analytic crossing evidence; the shared
        // description is not itself a first-contact or LOWER witness.
        ARIADNE_TESTING_PROVE(
            definitely(initial.range_of(native[urgent].guard_flow_derivative_function)
                           .lower_bound() > 0));
    }

    void test_native_progress_invariant_adapter_preserves_main() {
        // The original autonomous hybrid tests expose a declared
        // INVARIANT as a PROGRESS event through a system adapter. Such
        // an event has invariant_function but no guard_function: the
        // shared extractor must never query the latter.
        class ProgressAutomaton : public ContinuousTimeHybridAutomaton {
          public:
            ProgressAutomaton* clone() const override {
                return new ProgressAutomaton(*this);
            }
            EventKind event_kind(DiscreteLocation location, DiscreteEvent event) const override {
                const auto kind =
                    ContinuousTimeHybridAutomaton::event_kind(location, event);
                return kind == EventKind::INVARIANT ? EventKind::PROGRESS : kind;
            }
        };
        const DiscreteLocation source(1);
        const DiscreteEvent blocker("progress_from_invariant");
        const RealVariable x("x");
        ProgressAutomaton system;
        system.new_mode(source, {dot(x) = 1});
        system.new_invariant(source, x <= 1, blocker);
        StepProbe evolver(system);
        const auto native = evolver._extract_transitions(source);
        const auto shared = outer_flow_transitions(
            system, source, HybridProgressIndicatorSource::INVARIANT);
        ARIADNE_TESTING_EXPECT_EQUAL(native.size(), 1u);
        ARIADNE_TESTING_EXPECT_EQUAL(shared.size(), 1u);
        ARIADNE_TESTING_EXPECT_EQUAL(native[blocker].event_kind, EventKind::PROGRESS);
        ARIADNE_TESTING_EXPECT_EQUAL(shared[blocker].event_kind, EventKind::PROGRESS);
        const auto initial = evolver.enclosure(HybridExactBox(
            source, RealSpace({
                        x
        }),
            ExactBoxType({{0, 0}})));
        ARIADNE_TESTING_PROVE(definitely(
            initial.range_of(native[blocker].guard_function).upper_bound() < 0));
        ARIADNE_TESTING_PROVE(definitely(
            initial.range_of(shared[blocker].guard_function).upper_bound() < 0));
        ARIADNE_TESTING_PROVE(definitely(
            initial.range_of(native[blocker].guard_flow_derivative_function)
                .lower_bound() > 0));
    }

    void test_initial_guard_activation_classifies_the_complete_source() {
        // On x in [-1/4,1/4], the three guards respectively exclude
        // every source point, enable a strict subset, or enable all points.
        // This is a single-source contract, not collective tree certification.
        LinearGuardScenario scenario(ExactBoxType({
                                         {-0.25_x, 0.25_x},
                                         {      0,      0}
        }),
                                     Dyadic(0.25_x));
        const auto excluded_guard = scenario.transition(EventKind::URGENT, scenario.x - 1);
        const auto partial_guard = scenario.transition(EventKind::URGENT, scenario.x);
        const auto full_guard = scenario.transition(EventKind::URGENT, scenario.x + 1);
        const auto excluded = classify_initial_guard(scenario.initial, excluded_guard);
        const auto partial = classify_initial_guard(scenario.initial, partial_guard);
        const auto full = classify_initial_guard(scenario.initial, full_guard);

        ARIADNE_TESTING_EXPECT_EQUAL(excluded, HybridInitialGuardActivation::EXCLUDED);
        ARIADNE_TESTING_EXPECT_EQUAL(partial, HybridInitialGuardActivation::UNRESOLVED);
        ARIADNE_TESTING_EXPECT_EQUAL(full, HybridInitialGuardActivation::FULL_SOURCE);
        ARIADNE_TESTING_PROVE(!permits_initial_reset(excluded, Semantics::UPPER));
        ARIADNE_TESTING_PROVE(!permits_initial_reset(excluded, Semantics::LOWER));
        ARIADNE_TESTING_PROVE(permits_initial_reset(partial, Semantics::UPPER));
        ARIADNE_TESTING_PROVE(!permits_initial_reset(partial, Semantics::LOWER));
        ARIADNE_TESTING_PROVE(permits_initial_reset(full, Semantics::UPPER));
        ARIADNE_TESTING_PROVE(permits_initial_reset(full, Semantics::LOWER));
        ARIADNE_TESTING_EXPECT_EXCEPTION(
            permits_initial_reset(full, static_cast<Semantics>(255u)));
    }

    void test_shared_source_guard_matches_continuous_activation() {
        LinearGuardScenario scenario(ExactBoxType({
                                         {-0.25_x, 0.25_x},
                                         {      0,      0}
        }),
                                     Dyadic(0.25_x));
        const auto partial = scenario.transition(EventKind::URGENT, scenario.x);
        HybridEnclosure common = scenario.initial;
        HybridEnclosure original = scenario.initial;
        restrict_source_guard(common, partial.event, partial.guard_function,
                              partial.source_arguments);
        original.new_activation(partial.event, partial.guard_function,
                                partial.source_arguments);
        ARIADNE_TESTING_EXPECT_EQUAL(common.number_of_constraints(), 1u);
        ARIADNE_TESTING_EXPECT_EQUAL(common.number_of_constraints(), original.number_of_constraints());
        ARIADNE_TESTING_EXPECT_EQUAL(scenario.initial.number_of_constraints(), 0u);
        ARIADNE_TESTING_PROVE(!definitely(common.is_empty()));
        ARIADNE_TESTING_EXPECT_EQUAL(classify_source_guard(
                                         scenario.initial, partial.guard_function, partial.source_arguments),
                                     HybridSourceGuardStatus::UNRESOLVED);
        const auto excluded = scenario.transition(EventKind::URGENT, scenario.x - 1);
        const auto full = scenario.transition(EventKind::URGENT, scenario.x + 1);
        ARIADNE_TESTING_EXPECT_EQUAL(classify_source_guard(
                                         scenario.initial, excluded.guard_function, excluded.source_arguments),
                                     HybridSourceGuardStatus::EXCLUDED);
        ARIADNE_TESTING_EXPECT_EQUAL(classify_source_guard(
                                         scenario.initial, full.guard_function, full.source_arguments),
                                     HybridSourceGuardStatus::FULL_SOURCE);
        // The continuous hybrid LOWER policy still requires whole-source evidence.
        ARIADNE_TESTING_PROVE(!permits_initial_reset(
            classify_initial_guard(scenario.initial, partial), Semantics::LOWER));
        ARIADNE_TESTING_PROVE(permits_initial_reset(
            classify_initial_guard(scenario.initial, partial), Semantics::UPPER));
    }

    void test_shared_lower_invariant_and_blocker_certificates() {
        LinearGuardScenario scenario(ExactBoxType({
                                         {-0.25_x, 0.25_x},
                                         {      0,      0}
        }),
                                     Dyadic(0.25_x));
        const auto safe = scenario.transition(EventKind::INVARIANT, scenario.x - 1);
        const auto partial = scenario.transition(EventKind::INVARIANT, scenario.x);
        const auto violated = scenario.transition(EventKind::INVARIANT, scenario.x + 1);
        const auto boundary = scenario.transition(EventKind::INVARIANT, RealExpression(0));
        const auto optional = scenario.transition(EventKind::PERMISSIVE, scenario.x + 1);
        const auto inactive = scenario.transition(EventKind::URGENT, scenario.x - 1);
        const auto urgent_boundary = scenario.transition(EventKind::URGENT, RealExpression(0));

        // Closed source/target invariants admit a proven zero bound.
        // Mandatory flow blockers keep their existing strict test.
        ARIADNE_TESTING_PROVE(lower_flow_predicate_certified(scenario.initial, safe));
        ARIADNE_TESTING_PROVE(lower_flow_predicate_certified(scenario.initial, boundary));
        ARIADNE_TESTING_PROVE(lower_flow_predicate_certified(scenario.initial, optional));
        ARIADNE_TESTING_PROVE(lower_flow_predicate_certified(scenario.initial, inactive));
        ARIADNE_TESTING_PROVE(!lower_flow_predicate_certified(scenario.initial, urgent_boundary));
        ARIADNE_TESTING_PROVE(!lower_flow_predicate_certified(scenario.initial, partial));
        ARIADNE_TESTING_PROVE(!lower_flow_predicate_certified(scenario.initial, violated));

        Map<DiscreteEvent, TransitionData> constraints;
        ARIADNE_TESTING_PROVE(lower_location_invariants_certified(scenario.initial, constraints));
        constraints.insert(DiscreteEvent("safe"), safe);
        constraints.insert(DiscreteEvent("boundary"), boundary);
        constraints.insert(DiscreteEvent("optional"), optional);
        constraints.insert(DiscreteEvent("urgent"), urgent_boundary);
        ARIADNE_TESTING_PROVE(lower_location_invariants_certified(scenario.initial, constraints));
        auto invalid = constraints;
        invalid.insert(DiscreteEvent("violated"), violated);
        ARIADNE_TESTING_PROVE(!lower_location_invariants_certified(scenario.initial, invalid));
        constraints.insert(DiscreteEvent("partial"), partial);
        ARIADNE_TESTING_PROVE(!lower_location_invariants_certified(scenario.initial, constraints));
        // No constraint or favorable subbox is introduced by certification.
        ARIADNE_TESTING_EXPECT_EQUAL(scenario.initial.number_of_constraints(), 0u);
    }

    void test_unresolved_geometry_preserves_upper_lower_rules() {
        LinearGuardScenario scenario(ExactBoxType({
                                         {-1, -0.5_x},
                                         { 0,      0}
        }),
                                     Dyadic(1));
        const auto event = scenario.transition(EventKind::URGENT, scenario.x);
        const CrossingData unresolved(CrossingGeometry::UNRESOLVED);
        const auto unresolved_outer = flow_guard_capability(unresolved, Semantics::UPPER);
        const auto unresolved_inner = flow_guard_capability(unresolved, Semantics::LOWER);
        ARIADNE_TESTING_EXPECT_EQUAL(unresolved_outer.method, HybridFlowGuardMethod::TWO_SAMPLES);
        ARIADNE_TESTING_EXPECT_EQUAL(unresolved_inner.method, HybridFlowGuardMethod::DISCARD);
        ARIADNE_TESTING_EXPECT_EQUAL(unresolved_outer.evidence, CrossingEvidenceKind::NONE);
        const auto unresolved_jump = jump_guard_capability(EventKind::URGENT, unresolved, Semantics::UPPER);
        const auto unresolved_discard = jump_guard_capability(EventKind::URGENT, unresolved, Semantics::LOWER);
        ARIADNE_TESTING_EXPECT_EQUAL(unresolved_jump.method, HybridJumpGuardMethod::DIRECTED_BOUNDARY);
        ARIADNE_TESTING_PROVE(unresolved_jump.requires_lie_derivative);
        ARIADNE_TESTING_EXPECT_EQUAL(unresolved_discard.method, HybridJumpGuardMethod::DISCARD);
        const auto upper = make_jump_candidate(scenario.context(event, unresolved, Semantics::UPPER),
                                               scenario.dynamic, scenario.timing);
        const auto lower = make_jump_candidate(scenario.context(event, unresolved, Semantics::LOWER),
                                               scenario.dynamic, scenario.timing);
        ARIADNE_TESTING_PROVE(!definitely(upper.enclosure.is_empty()));
        ARIADNE_TESTING_PROVE(definitely(lower.enclosure.is_empty()));
        auto endpoint = scenario.initial;
        endpoint.apply_parameter_evolve_step(scenario.flow, scenario.timing.parameter_dependent_evolution_time);
        for (auto kind: {CrossingGeometry::UNRESOLVED, CrossingGeometry::CONCAVE}) {
            const CrossingData uncertain(kind);
            List<HybridEnclosure> outer{endpoint}, inner{endpoint};
            apply_flow_guard(outer, scenario.context(event, uncertain, Semantics::UPPER),
                             scenario.timing.parameter_dependent_evolution_time);
            apply_flow_guard(inner, scenario.context(event, uncertain, Semantics::LOWER),
                             scenario.timing.parameter_dependent_evolution_time);
            ARIADNE_TESTING_PROVE(!definitely(outer.front().is_empty()));
            ARIADNE_TESTING_PROVE(definitely(inner.front().is_empty()));
            ARIADNE_TESTING_PROVE(definitely(outer.front().inside(HybridExactBox(
                scenario.initial.location(), scenario.space,
                ExactBoxType({
                    {-0x1p-20_x, 0x1p-20_x},
                    {-0x1p-40_x, 0x1p-40_x}
            })))));
        }
    }

    void test_grazing_split_keeps_primary_and_additional_branch_order() {
        LinearGuardScenario scenario(ExactBoxType({
                                         {      -1,       1},
                                         {-0.125_x, 0.125_x}
        }),
                                     Dyadic(0.5_x));
        const auto event = scenario.transition(EventKind::INVARIANT, scenario.y - sqr(scenario.x));
        scenario.initial.new_invariant(event.event, event.guard_function);
        const auto critical = -scenario.factory.create_coordinate(scenario.initial.parameter_domain(), 0u);
        auto critical_bounds = scenario.initial.state_bounding_box();
        critical_bounds[0u] = UpperIntervalType(0, 0);
        const CrossingData crossing(GuardMaximumCertificate(critical,
                                                            scenario.factory.create_coordinate(scenario.initial.parameter_domain(), 1u).range(), critical_bounds,
                                                            scenario.flow.result_size()));
        const auto maximum_flow = flow_guard_capability(crossing, Semantics::UPPER);
        ARIADNE_TESTING_EXPECT_EQUAL(maximum_flow.method, HybridFlowGuardMethod::MAXIMUM_SPLIT);
        ARIADNE_TESTING_EXPECT_EQUAL(maximum_flow.evidence, CrossingEvidenceKind::GUARD_MAXIMUM);
        ARIADNE_TESTING_PROVE(maximum_flow.uses_timed_flow);
        const auto maximum_jump = jump_guard_capability(EventKind::URGENT, crossing, Semantics::UPPER);
        ARIADNE_TESTING_EXPECT_EQUAL(maximum_jump.method, HybridJumpGuardMethod::DIRECTED_BOUNDARY);
        ARIADNE_TESTING_EXPECT_EQUAL(maximum_jump.evidence, CrossingEvidenceKind::GUARD_MAXIMUM);
        ARIADNE_TESTING_PROVE(maximum_jump.requires_lie_derivative);
        auto endpoint = scenario.initial;
        endpoint.apply_parameter_evolve_step(scenario.flow, scenario.timing.parameter_dependent_evolution_time);
        List<HybridEnclosure> branches{endpoint, endpoint};
        apply_flow_guard(branches, scenario.context(event, crossing, Semantics::UPPER),
                         scenario.timing.parameter_dependent_evolution_time);
        ARIADNE_TESTING_EXPECT_EQUAL(branches.size(), 6u);
        for (SizeType i = 0u; i != branches.size(); ++i) {
            ARIADNE_TESTING_PROVE(!definitely(branches[i].is_empty()));
            ExactBoxType bound(2u);
            Vector<FloatDPBounds> witness(2u, dp);
            if (i < 2u) {
                bound = ExactBoxType({
                    {-0.50000095367431640625_x, 1.50000095367431640625_x},
                    {-0.12500095367431640625_x,                0x1p-20_x}
                });
                witness = Vector<FloatDPBounds>{FloatDPBounds(-0.75_x, dp), FloatDPBounds(-0.03125_x, dp)};
            } else if (i % 2u == 0u) {
                bound = ExactBoxType({
                    {-0.50000095367431640625_x,                0x1p-20_x},
                    {               -0x1p-20_x, 0.12500095367431640625_x}
                });
                witness = Vector<FloatDPBounds>{FloatDPBounds(-0.75_x, dp), FloatDPBounds(0.03125_x, dp)};
            } else {
                bound = ExactBoxType({
                    {0.49999904632568359375_x, 1.50000095367431640625_x},
                    {              -0x1p-20_x, 0.12500095367431640625_x}
                });
                witness = Vector<FloatDPBounds>{FloatDPBounds(0.75_x, dp), FloatDPBounds(0.03125_x, dp)};
            }
            ARIADNE_TESTING_PROVE(definitely(branches[i].inside(HybridExactBox(
                scenario.initial.location(), scenario.space, bound))));
            // Each ordered branch has a concrete feasible analytic trajectory.
            for (const auto& constraint: branches[i].constraints()) {
                const auto value = constraint.function()(witness);
                const FloatDPBounds lower(constraint.lower_bound(), dp);
                const FloatDPBounds upper(constraint.upper_bound(), dp);
                ARIADNE_TESTING_PROVE(value.lower_raw() >= lower.upper_raw());
                ARIADNE_TESTING_PROVE(value.upper_raw() <= upper.lower_raw());
            }
            const auto state = branches[i].state_function()(witness);
            ARIADNE_TESTING_PROVE(refines(witness[0u] + FloatDPBounds(0.5_x, dp), state[0u]));
            ARIADNE_TESTING_PROVE(refines(witness[1u], state[1u]));
        }
    }

    void test_full_steps_use_independent_endpoint_and_keep_hybrid_metadata() {
        const DiscreteLocation q(1);
        const RealVariable x("x"), output("output");
        const RealSpace space({x});
        ContinuousTimeHybridAutomaton system;
        system.new_mode(q, {dot(x) = 1}, {let(output) = 2 * x});
        CertificateProbe probe(system);
        probe.configuration().set_maximum_step_size(0.25);
        auto initial = probe.enclosure(HybridExactBox(q, space, ExactBoxType({
                                                                    {0, 0}
        })));
        initial.set_time_function(probe.function_factory().create_constant(initial.parameter_domain(), Real(2)));
        const DiscreteEvent prior("prior");
        initial.apply_reset(prior, q, space, make_function(space, Vector<RealExpression>{x}),
                            RealSpace({output}), system.auxiliary_function(q));
        const auto orbit = probe.orbit(initial, HybridTime(2.5_x, 3), Semantics::UPPER);
        ARIADNE_TESTING_EXPECT_EQUAL(orbit.final().size(), 1u);
        ARIADNE_TESTING_EXPECT_EQUAL(orbit.intermediate().size(), 1u);
        ARIADNE_TESTING_EXPECT_EQUAL(orbit.reach().size(), 2u);
        for (const auto& final: orbit.final()) {
            const auto box = cast_exact_box(final.state_bounding_box());
            ARIADNE_TESTING_PROVE(subset(ExactBoxType({
                                             {0.5_x, 0.5_x}
            }),
                                         box));
            ARIADNE_TESTING_PROVE(subset(box, ExactBoxType({
                                                  {0.4990234375_x, 0.5009765625_x}
            })));
            ARIADNE_TESTING_EXPECT_EQUAL(final.location(), q);
            ARIADNE_TESTING_EXPECT_EQUAL(final.previous_events().size(), 1u);
            ARIADNE_TESTING_EXPECT_EQUAL(final.previous_events().front(), prior);
            ARIADNE_TESTING_EXPECT_EQUAL(final.state_auxiliary_set().euclidean_set().dimension(), 2u);
            ARIADNE_TESTING_PROVE(subset(cast_exact_interval(final.time_range()), ExactIntervalType(2.5_x, 2.5_x)));
            ARIADNE_TESTING_PROVE(subset(cast_exact_interval(final.dwell_time_range()), ExactIntervalType(0.5_x, 0.5_x)));
        }
    }

    void test_coordinated_equation_full_and_shortened_steps() {
        const DiscreteLocation q(1);
        const RealVariable x("x"), output("output");
        const RealSpace space({x});
        ContinuousTimeHybridAutomaton system;
        system.new_mode(q, {dot(x) = 1}, {let(output) = 2 * x});
        const Sweeper<FloatDP> graded = GradedPolicySweeper<FloatDP>(
            dp, 6u, GradedSweepMode::Threshold, FloatDP(0x1p-30_x, dp));
        const ValidatedFunctionPatchFactory factory(make_taylor_function_patch_factory(graded));
        TaylorPicardIntegrator solver(StepMaximumError(1e-8));
        solver.set_function_factory(factory);
        solver.set_remainder_policy(SymbolicRemainderPolicy(32u));
        HybridContinuousTimeEvolver<ValidatedTag> evolver(system, factory);
        evolver.set_integrator(solver);
        evolver.configuration().set_maximum_step_size(0.25);
        evolver.configuration().set_enable_reconditioning(false);
        const std::vector<FloatDP> targets{FloatDP(0x1p-19_x, dp)};
        evolver.configuration().set_coordinated_accuracy(
            CoordinatedAccuracyConfiguration{
                CoordinatedAccuracyTargets{targets, targets},
                2u, false, std::nullopt
        });
        for (auto semantics: {Semantics::UPPER, Semantics::LOWER}) {
            for (auto horizon: {0.5_x, 0.625_x}) {
                const auto initial = evolver.enclosure(HybridExactBox(q, space, ExactBoxType({
                                                                                    {-0.125_x, 0.125_x}
                })));
                const auto orbit = evolver.orbit(initial, HybridTime(horizon, 1), semantics);
                ARIADNE_TESTING_REQUIRE(orbit.final().size() == 1u);
                ARIADNE_TESTING_PROVE(orbit.intermediate().size() >= 1u);
                for (const auto& final: orbit.final()) {
                    ARIADNE_TESTING_EXPECT_EQUAL(final.location(), q);
                    ARIADNE_TESTING_EXPECT_EQUAL(final.parameter_domain(), initial.parameter_domain());
                    ARIADNE_TESTING_EXPECT_EQUAL(final.state_auxiliary_set().euclidean_set().dimension(), 2u);
                    ARIADNE_TESTING_PROVE(subset(cast_exact_interval(final.time_range()), ExactIntervalType(horizon, horizon)));
                    ARIADNE_TESTING_PROVE(subset(cast_exact_interval(final.dwell_time_range()), ExactIntervalType(horizon, horizon)));
                    for (auto s: {-0.125_x, 0.125_x}) {
                        const Vector<FloatDPBounds> point{FloatDPBounds(s, dp)};
                        const auto value = final.state_function()(point)[0u];
                        ARIADNE_TESTING_PROVE(refines(FloatDPBounds(s, dp) + FloatDPBounds(horizon, dp), value));
                        const auto residual = value - (FloatDPBounds(s, dp) + FloatDPBounds(horizon, dp));
                        ARIADNE_TESTING_PROVE(refines(residual, FloatDPBounds(-0x1p-16_x, 0x1p-16_x, dp)));
                    }
                }
            }
        }
    }

    void test_coordinated_inclusion_full_steps() {
        check_inclusion_native_history(true, true);
    }

    void test_interval_coordinated_inclusion_full_steps() {
        check_inclusion_native_history(false, true);
    }

    void test_standalone_directional_inclusion_native_history() {
        check_inclusion_native_history(true, false);
        check_inclusion_native_history(false, false);
    }

    void check_inclusion_native_history(bool symbolic, bool coordinated) {
        const DiscreteLocation q(1);
        const RealVariable x("x"), u("u");
        ContinuousTimeHybridAutomaton system;
        system.new_mode(q, OrdinaryDifferentialAlgebraicInclusion(
                               {dot(x) = u}, RealVariablesBox({Real(-0.125_x) <= u <= Real(0.125_x)})));
        const Sweeper<FloatDP> graded = GradedPolicySweeper<FloatDP>(
            dp, 6u, GradedSweepMode::Threshold, FloatDP(0x1p-30_x, dp));
        const ValidatedFunctionPatchFactory factory(make_taylor_function_patch_factory(graded));
        TaylorMultifunctionIntegrator first_order;
        TaylorSeriesIntegrator base(step_maximum_error = 1e-8, order = 8);
        SelectedParametricMultifunctionIntegrator high_order(base, ZeroApproximation(), ConstantApproximation());
        const std::vector<FloatDP> targets{FloatDP(0x1p-16_x, dp)};
        const HybridTerminationCriterion termination(HybridTime(0.09375_x, 1));
        for (auto* solver: {static_cast<IntegratorBase*>(&first_order), static_cast<IntegratorBase*>(&high_order)}) {
            solver->set_function_factory(factory);
            if (symbolic)
                solver->set_remainder_policy(SymbolicRemainderPolicy(32u));
            else
                solver->set_remainder_policy(IntervalRemainderPolicy{});
            if (!coordinated || !symbolic)
                solver->set_directional_directions(Matrix<FloatDPBounds>(1u, 1u, FloatDPBounds(1u, dp)));
            StepProbe evolver(system, factory);
            if (solver == &first_order)
                evolver.set_integrator(first_order);
            else
                evolver.set_integrator(high_order);
            evolver.configuration().set_maximum_step_size(0.03125);
            evolver.configuration().set_enable_reconditioning(false);
            if (coordinated)
                evolver.configuration().set_coordinated_accuracy(
                    CoordinatedAccuracyConfiguration{
                        CoordinatedAccuracyTargets{targets, targets},
                        2u, false, std::nullopt
                });
            for (auto semantics: {Semantics::UPPER, Semantics::LOWER}) {
                const auto initial = evolver.enclosure(HybridExactBox(q, RealSpace({
                                                                             x
                }),
                                                                      ExactBoxType({{-0.125_x, 0.125_x}})));
                const HybridEvolutionWorkItem root{initial, HybridEvolutionPhase::EVOLVE_CONTINUOUSLY};
                const auto first = evolver._process_working_set(root, termination, semantics, {});
                ARIADNE_TESTING_REQUIRE(first.successors.size() == 1u);
                const auto& checkpoint = first.successors.front().work;
                ARIADNE_TESTING_REQUIRE(checkpoint.previous_carried_step != nullptr);
                ARIADNE_TESTING_EXPECT_EQUAL(static_cast<bool>(checkpoint.controller), coordinated);
                ARIADNE_TESTING_EXPECT_EQUAL(checkpoint.enclosure.parameter_domain(), checkpoint.previous_carried_step->evolve_model().domain());
                ARIADNE_TESTING_EXPECT_EQUAL(checkpoint.enclosure.number_of_parameters(), symbolic && solver == &first_order ? 1u : 2u);
                ARIADNE_TESTING_EXPECT_EQUAL(checkpoint.previous_carried_step->symbolic_continuation() != nullptr, symbolic);
                if (coordinated) {
                    const auto first_report = checkpoint.controller->last_attempt_summary();
                    ARIADNE_TESTING_PROVE(first_report.accepted);
                }
                if (!coordinated || !symbolic)
                    ARIADNE_TESTING_EXPECT_EQUAL(checkpoint.previous_carried_step->directional_continuations().size(), 1u);
                const auto second = evolver._process_working_set(checkpoint, termination, semantics, {});
                ARIADNE_TESTING_REQUIRE(second.successors.size() == 1u);
                const auto& next = second.successors.front().work;
                ARIADNE_TESTING_REQUIRE(next.previous_carried_step != nullptr);
                ARIADNE_TESTING_EXPECT_EQUAL(static_cast<bool>(next.controller), coordinated);
                if (coordinated)
                    ARIADNE_TESTING_PROVE(next.controller != checkpoint.controller);
                ARIADNE_TESTING_EXPECT_EQUAL(next.enclosure.parameter_domain(), next.previous_carried_step->evolve_model().domain());
                ARIADNE_TESTING_EXPECT_EQUAL(next.enclosure.number_of_parameters(), symbolic && solver == &first_order ? 1u : 3u);
                ARIADNE_TESTING_PROVE(subset(cast_exact_interval(next.enclosure.time_range()), ExactIntervalType(0.0625_x, 0.0625_x)));
                if (coordinated) {
                    const auto unchanged = checkpoint.controller->last_attempt_summary();
                    ARIADNE_TESTING_PROVE(unchanged.accepted);
                }
                if (!coordinated || !symbolic) {
                    const auto& rows = next.previous_carried_step->directional_continuations();
                    ARIADNE_TESTING_REQUIRE(rows.size() == 1u);
                    ARIADNE_TESTING_EXPECT_EQUAL(rows.front().evolve_model.domain(), next.enclosure.parameter_domain());
                }
                const auto last = evolver._process_working_set(next, termination, semantics, {});
                ARIADNE_TESTING_PROVE(last.successors.empty());
                SizeType finals = 0u;
                for (const auto& contribution: last.contributions) {
                    if (contribution.kind != HybridEvolutionSetKind::FINAL)
                        continue;
                    ++finals;
                    const auto& final = contribution.enclosure;
                    ARIADNE_TESTING_PROVE(subset(ExactBoxType({
                                                     {-0.13671875_x, 0.13671875_x}
                    }),
                                                 cast_exact_box(final.state_bounding_box())));
                    ARIADNE_TESTING_PROVE(subset(cast_exact_interval(final.time_range()), ExactIntervalType(0.09375_x, 0.09375_x)));
                    ARIADNE_TESTING_PROVE(subset(cast_exact_interval(final.dwell_time_range()), ExactIntervalType(0.09375_x, 0.09375_x)));
                }
                ARIADNE_TESTING_EXPECT_EQUAL(finals, 1u);
            }
        }
    }

    void test_directional_equation_native_history() {
        const DiscreteLocation q(1);
        const RealVariable x("x");
        ContinuousTimeHybridAutomaton system;
        system.new_mode(q, {dot(x) = 1});
        TaylorSeriesIntegrator solver(step_maximum_error = 1e-8, order = 8);
        solver.set_directional_directions(Matrix<FloatDPBounds>(1u, 1u, FloatDPBounds(1u, dp)));
        StepProbe evolver(system, solver.function_factory());
        evolver.set_integrator(solver);
        evolver.configuration().set_maximum_step_size(0.125);
        evolver.configuration().set_enable_reconditioning(false);
        const HybridTerminationCriterion termination(HybridTime(0.3125_x, 1));
        for (auto semantics: {Semantics::UPPER, Semantics::LOWER}) {
            const auto initial = evolver.enclosure(HybridExactBox(q, RealSpace({
                                                                         x
            }),
                                                                  ExactBoxType({{0, 0.125_x}})));
            const HybridEvolutionWorkItem root{initial, HybridEvolutionPhase::EVOLVE_CONTINUOUSLY};
            const auto first = evolver._process_working_set(root, termination, semantics, {});
            ARIADNE_TESTING_REQUIRE(first.successors.size() == 1u);
            const auto& checkpoint = first.successors.front().work;
            ARIADNE_TESTING_REQUIRE(checkpoint.previous_carried_step != nullptr);
            ARIADNE_TESTING_PROVE(!checkpoint.controller);
            const auto& rows = checkpoint.previous_carried_step->directional_continuations();
            ARIADNE_TESTING_REQUIRE(rows.size() == 1u);
            ARIADNE_TESTING_EXPECT_EQUAL(rows.front().evolve_model.domain(), checkpoint.enclosure.parameter_domain());
            const auto second = evolver._process_working_set(checkpoint, termination, semantics, {});
            ARIADNE_TESTING_REQUIRE(second.successors.size() == 1u);
            const auto& next = second.successors.front().work;
            ARIADNE_TESTING_REQUIRE(next.previous_carried_step != nullptr);
            ARIADNE_TESTING_PROVE(!next.controller);
            ARIADNE_TESTING_EXPECT_EQUAL(next.previous_carried_step->initial_time(), checkpoint.previous_carried_step->final_time());
            const auto& next_rows = next.previous_carried_step->directional_continuations();
            ARIADNE_TESTING_REQUIRE(next_rows.size() == 1u);
            const Vector<FloatDPBounds> sample{FloatDPBounds(0.125_x, dp)};
            const auto observable = next_rows.front().evolve_model(sample);
            ARIADNE_TESTING_PROVE(refines(FloatDPBounds(0.375_x, dp), observable));
            const auto last = evolver._process_working_set(next, termination, semantics, {});
            ARIADNE_TESTING_PROVE(last.successors.empty());
            SizeType finals = 0u;
            for (const auto& contribution: last.contributions) {
                if (contribution.kind != HybridEvolutionSetKind::FINAL)
                    continue;
                ++finals;
                ARIADNE_TESTING_PROVE(subset(ExactBoxType({
                                                 {0.3125_x, 0.4375_x}
                }),
                                             cast_exact_box(contribution.enclosure.state_bounding_box())));
                ARIADNE_TESTING_PROVE(subset(cast_exact_interval(contribution.enclosure.time_range()), ExactIntervalType(0.3125_x, 0.3125_x)));
            }
            ARIADNE_TESTING_EXPECT_EQUAL(finals, 1u);
        }
    }

    void test_dynamic_directional_clocked_equation_without_parameters() {
        const DiscreteLocation q(1), target(2);
        const RealVariable x("x");
        const TimeVariable t;
        ContinuousTimeHybridAutomaton system;
        system.new_mode(q, {dot(x) = 1});
        system.new_mode(target, {dot(x) = 0});
        // Only the events use global time; the physical equation is autonomous.
        system.new_transition(q, DiscreteEvent("timeout"), target,
                              {next(x) = x}, t >= 1, EventKind::PERMISSIVE);
        system.new_invariant(q, t <= 2, DiscreteEvent("deadline"));
        ARIADNE_TESTING_PROVE(system.time_variable(q).has_value());

        GradedTaylorSeriesIntegrator solver(StepMaximumError(8e-5));
        solver.set_dynamic_directional_continuation(true);
        HybridContinuousTimeEvolver<ValidatedTag> evolver(system, solver.function_factory());
        evolver.set_integrator(solver);
        evolver.configuration().set_maximum_step_size(0.125);
        const auto initial = evolver.enclosure(HybridExactBox(q, RealSpace({
                                                                     x
        }),
                                                              ExactBoxType({{0, 0.125_x}})));
        for (auto semantics: {Semantics::UPPER, Semantics::LOWER}) {
            const auto orbit = evolver.orbit(initial, HybridTime(0.3125_x, 1), semantics);
            ARIADNE_TESTING_REQUIRE(orbit.final().size() == 1u);
            const auto& final = orbit.final()[0u];
            ARIADNE_TESTING_EXPECT_EQUAL(final.location(), q);
            ARIADNE_TESTING_EXPECT_EQUAL(final.previous_events().size(), 0u);
            ARIADNE_TESTING_PROVE(subset(cast_exact_interval(final.time_range()),
                                         ExactIntervalType(0.3125_x, 0.3125_x)));
            ARIADNE_TESTING_PROVE(subset(ExactIntervalType(0.3125_x, 0.4375_x),
                                         cast_exact_interval(final.state_function()[0u].range())));
            ARIADNE_TESTING_PROVE(subset(cast_exact_interval(final.state_function()[0u].range()),
                                         ExactIntervalType(0.31201171875_x, 0.43798828125_x)));
        }
    }

    void test_coordinated_mixed_mode_restarts() {
        check_coordinated_mixed_mode_restarts(false);
    }

    void test_directional_coordinated_mixed_mode_restarts() {
        check_coordinated_mixed_mode_restarts(true);
    }

    void check_coordinated_mixed_mode_restarts(bool directional) {
        const DiscreteLocation equation(1), inclusion(2), target(3);
        const RealVariable x("x"), u("u");
        const RealSpace space({x});
        const DiscreteEvent enter("enter"), leave("leave");
        ContinuousTimeHybridAutomaton system;
        system.new_mode(equation, {dot(x) = 1});
        system.new_mode(inclusion, OrdinaryDifferentialAlgebraicInclusion(
                                       {dot(x) = 1 + u}, RealVariablesBox({Real(-0.125_x) <= u <= Real(0.125_x)})));
        system.new_mode(target, {dot(x) = 0});
        system.new_transition(equation, enter, inclusion, {next(x) = 0}, x >= Real(0.046875_x), EventKind::URGENT);
        system.new_transition(inclusion, leave, target, {next(x) = 2}, x >= Real(0.046875_x), EventKind::URGENT);
        const Sweeper<FloatDP> graded = GradedPolicySweeper<FloatDP>(
            dp, 6u, GradedSweepMode::Threshold, FloatDP(0x1p-30_x, dp));
        const ValidatedFunctionPatchFactory factory(make_taylor_function_patch_factory(graded));
        TaylorSeriesIntegrator base(step_maximum_error = 1e-8, order = 8);
        TaylorMultifunctionIntegrator first_order;
        SelectedParametricMultifunctionIntegrator high_order(base, ZeroApproximation(), ConstantApproximation());
        for (auto* solver: {static_cast<IntegratorBase*>(&base), static_cast<IntegratorBase*>(&first_order), static_cast<IntegratorBase*>(&high_order)}) {
            solver->set_function_factory(factory);
            solver->set_remainder_policy(SymbolicRemainderPolicy(32u));
            if (directional)
                solver->set_directional_directions(Matrix<FloatDPBounds>(1u, 1u, FloatDPBounds(1u, dp)));
        }
        const std::vector<FloatDP> targets{FloatDP(0x1p-16_x, dp)};
        const HybridTerminationCriterion termination(HybridTime(0.5_x, 3));
        for (bool boxes: {false, true}) {
            StepProbe evolver(system, factory);
            evolver.set_integrator(base);
            if (boxes)
                evolver.set_integrator(first_order);
            else
                evolver.set_integrator(high_order);
            evolver.configuration().set_maximum_step_size(0.03125);
            evolver.configuration().set_enable_reconditioning(false);
            evolver.configuration().set_coordinated_accuracy(
                CoordinatedAccuracyConfiguration{
                    CoordinatedAccuracyTargets{targets, targets},
                    2u, false, std::nullopt
            });
            for (auto semantics: {Semantics::UPPER, Semantics::LOWER}) {
                const auto initial = evolver.enclosure(HybridExactBox(equation, space, ExactBoxType({
                                                                                           {0, 0.00390625_x}
                })));
                const HybridEvolutionWorkItem root{initial, HybridEvolutionPhase::EVOLVE_CONTINUOUSLY};
                const auto before_enter = evolver._process_working_set(root, termination, semantics, {});
                ARIADNE_TESTING_REQUIRE(before_enter.successors.size() == 1u);
                const auto& carried_equation = before_enter.successors.front().work;
                ARIADNE_TESTING_REQUIRE(carried_equation.previous_carried_step && carried_equation.controller);
                const auto entering = evolver._process_working_set(carried_equation, termination, semantics, {});
                std::optional<HybridEvolutionWorkItem> entered;
                for (const auto& successor: entering.successors) {
                    if (successor.kind != HybridEvolutionSuccessorKind::TRANSITION)
                        continue;
                    ARIADNE_TESTING_PROVE(!successor.work.previous_carried_step && !successor.work.controller);
                    ARIADNE_TESTING_EXPECT_EQUAL(successor.work.enclosure.location(), inclusion);
                    ARIADNE_TESTING_EXPECT_EQUAL(successor.work.enclosure.previous_events().back(), enter);
                    entered = successor.work;
                }
                ARIADNE_TESTING_REQUIRE(entered.has_value());
                const auto start_inclusion = evolver._process_working_set(*entered, termination, semantics, {});
                ARIADNE_TESTING_REQUIRE(start_inclusion.successors.size() == 1u);
                const auto before_leave = evolver._process_working_set(start_inclusion.successors.front().work, termination, semantics, {});
                ARIADNE_TESTING_REQUIRE(before_leave.successors.size() == 1u);
                const auto& carried_inclusion = before_leave.successors.front().work;
                ARIADNE_TESTING_REQUIRE(carried_inclusion.previous_carried_step && carried_inclusion.controller);
                ARIADNE_TESTING_PROVE(carried_inclusion.controller != carried_equation.controller);
                ARIADNE_TESTING_EXPECT_EQUAL(carried_inclusion.enclosure.parameter_domain(), carried_inclusion.previous_carried_step->evolve_model().domain());
                ARIADNE_TESTING_PROVE(subset(ExactBoxType({
                                                 {0.02734375_x, 0.03515625_x}
                }),
                                             cast_exact_box(carried_inclusion.enclosure.state_bounding_box())));
                const auto leaving = evolver._process_working_set(carried_inclusion, termination, semantics, {});
                std::optional<HybridEvolutionWorkItem> left;
                for (const auto& successor: leaving.successors) {
                    ARIADNE_TESTING_PROVE(!successor.work.previous_carried_step && !successor.work.controller);
                    if (successor.kind != HybridEvolutionSuccessorKind::TRANSITION)
                        continue;
                    ARIADNE_TESTING_EXPECT_EQUAL(successor.work.enclosure.location(), target);
                    ARIADNE_TESTING_EXPECT_EQUAL(successor.work.enclosure.previous_events().back(), leave);
                    ARIADNE_TESTING_EXPECT_EQUAL(successor.work.enclosure.previous_events().size(), 2u);
                    left = successor.work;
                }
                ARIADNE_TESTING_REQUIRE(left.has_value());
                const auto start_target = evolver._process_working_set(*left, termination, semantics, {});
                ARIADNE_TESTING_REQUIRE(start_target.successors.size() == 1u);
                const auto in_target = evolver._process_working_set(start_target.successors.front().work, termination, semantics, {});
                ARIADNE_TESTING_REQUIRE(in_target.successors.size() == 1u);
                const auto& carried_target = in_target.successors.front().work;
                ARIADNE_TESTING_REQUIRE(carried_target.previous_carried_step && carried_target.controller);
                ARIADNE_TESTING_PROVE(carried_target.controller != carried_inclusion.controller);
                ARIADNE_TESTING_PROVE(subset(cast_exact_box(carried_target.enclosure.state_bounding_box()), ExactBoxType({
                                                                                                                {2, 2}
                })));
                ARIADNE_TESTING_PROVE(subset(cast_exact_interval(carried_target.enclosure.dwell_time_range()), ExactIntervalType(0.03125_x, 0.03125_x)));
                const auto equation_report = carried_equation.controller->last_attempt_summary();
                const auto inclusion_report = carried_inclusion.controller->last_attempt_summary();
                const auto target_report = carried_target.controller->last_attempt_summary();
                ARIADNE_TESTING_PROVE(equation_report.accepted);
                ARIADNE_TESTING_PROVE(inclusion_report.accepted);
                ARIADNE_TESTING_PROVE(target_report.accepted);
                if (directional) {
                    for (const auto* work: {&carried_equation, &carried_inclusion, &carried_target}) {
                        const auto& step = *work->previous_carried_step;
                        const auto& rows = step.directional_continuations();
                        ARIADNE_TESTING_REQUIRE(rows.size() == 1u);
                        ARIADNE_TESTING_EXPECT_EQUAL(rows.front().evolve_model.domain(), work->enclosure.parameter_domain());
                        ARIADNE_TESTING_EXPECT_EQUAL(rows.front().reach_models.size(), step.reach_models().size());
                        for (SizeType i = 0u; i != rows.front().reach_models.size(); ++i)
                            ARIADNE_TESTING_EXPECT_EQUAL(rows.front().reach_models[i].domain(), step.reach_models()[i].domain());
                    }
                    const auto& observable = carried_target.previous_carried_step->directional_continuations().front().evolve_model;
                    ARIADNE_TESTING_PROVE(refines(FloatDPBounds(2u, dp), cast_singleton(observable.range())));
                }
            }
        }
    }

    void test_coordinated_event_successors_restart_history() {
        const DiscreteLocation q(1), target(2);
        const RealVariable x("x");
        const RealSpace space({x});
        const DiscreteEvent event("crossing");
        const Sweeper<FloatDP> graded = GradedPolicySweeper<FloatDP>(
            dp, 6u, GradedSweepMode::Threshold, FloatDP(0x1p-30_x, dp));
        const ValidatedFunctionPatchFactory factory(make_taylor_function_patch_factory(graded));
        TaylorPicardIntegrator solver(StepMaximumError(1e-8));
        solver.set_function_factory(factory);
        solver.set_remainder_policy(SymbolicRemainderPolicy(32u));
        const std::vector<FloatDP> targets{FloatDP(0x1p-19_x, dp)};
        const HybridTerminationCriterion termination(HybridTime(1.0_x, 3));
        for (auto kind: {EventKind::URGENT, EventKind::IMPACT, EventKind::PERMISSIVE}) {
            ContinuousTimeHybridAutomaton system;
            system.new_mode(q, {dot(x) = 1});
            system.new_mode(target, {dot(x) = 0});
            system.new_transition(q, event, target, {next(x) = x + 1}, x >= Real(0.375_x), kind);
            StepProbe evolver(system, factory);
            evolver.set_integrator(solver);
            evolver.configuration().set_maximum_step_size(0.25);
            evolver.configuration().set_enable_reconditioning(false);
            evolver.configuration().set_coordinated_accuracy(
                CoordinatedAccuracyConfiguration{
                    CoordinatedAccuracyTargets{targets, targets},
                    2u, false, std::nullopt
            });
            for (auto semantics: {Semantics::UPPER, Semantics::LOWER}) {
                const auto initial = evolver.enclosure(HybridExactBox(q, space, ExactBoxType({
                                                                                    {-0.03125_x, 0.03125_x}
                })));
                const HybridEvolutionWorkItem root{initial, HybridEvolutionPhase::PROCESS_STARTING_EVENTS};
                const auto start = evolver._process_working_set(root, termination, semantics, {});
                ARIADNE_TESTING_REQUIRE(start.successors.size() == 1u);
                const auto& fresh = start.successors.front().work;
                ARIADNE_TESTING_PROVE(!fresh.previous_carried_step && !fresh.controller);
                const auto first = evolver._process_working_set(fresh, termination, semantics, {});
                ARIADNE_TESTING_REQUIRE(first.successors.size() == 1u);
                const auto& carried = first.successors.front().work;
                ARIADNE_TESTING_REQUIRE(carried.previous_carried_step != nullptr);
                ARIADNE_TESTING_REQUIRE(carried.controller != nullptr);
                ARIADNE_TESTING_EXPECT_EQUAL(carried.previous_carried_step->time_step(), StepSizeType(0.25_x));
                ARIADNE_TESTING_PROVE(subset(cast_exact_interval(carried.enclosure.time_range()), ExactIntervalType(0.25_x, 0.25_x)));

                // The first step ends strictly before contact. The second
                // crosses for every initial point, at elapsed time 3/8-x0.
                // Neither the reset nor any surviving ordinary continuation
                // may consume the previous numerical certificate.
                const auto second = evolver._process_working_set(carried, termination, semantics, {});
                SizeType jumps = 0u, continuations = 0u;
                for (const auto& successor: second.successors) {
                    ARIADNE_TESTING_PROVE(!successor.work.previous_carried_step && !successor.work.controller);
                    ARIADNE_TESTING_PROVE(!successor.work.step_history.has_value());
                    if (successor.kind == HybridEvolutionSuccessorKind::TRANSITION) {
                        ++jumps;
                        ARIADNE_TESTING_EXPECT_EQUAL(successor.work.enclosure.location(), target);
                        ARIADNE_TESTING_EXPECT_EQUAL(successor.work.enclosure.previous_events().back(), event);
                        ARIADNE_TESTING_EXPECT_EQUAL(successor.work.phase, HybridEvolutionPhase::PROCESS_STARTING_EVENTS);
                        if (kind != EventKind::PERMISSIVE) {
                            const auto& reset = successor.work.enclosure;
                            ARIADNE_TESTING_PROVE(subset(ExactIntervalType(1.375_x, 1.375_x),
                                                         cast_exact_interval(reset.state_function()[0u].range())));
                            ARIADNE_TESTING_PROVE(subset(ExactIntervalType(0.34375_x, 0.40625_x),
                                                         cast_exact_interval(reset.time_range())));
                            const auto residual = reset.time_function() + reset.configuration().function_factory().create_coordinate(reset.parameter_domain(), 0u) - Real(0.375_x);
                            ARIADNE_TESTING_PROVE(subset(cast_exact_interval(residual.range()),
                                                         ExactIntervalType(-0x1p-16_x, 0x1p-16_x)));
                        }
                    } else if (successor.kind == HybridEvolutionSuccessorKind::CONTINUATION) {
                        ++continuations;
                        ARIADNE_TESTING_EXPECT_EQUAL(successor.work.enclosure.location(), q);
                    }
                }
                // A permissive event must leave the uninterrupted branch.
                // Its UPPER jump covers interior activation as well as entry.
                if (kind == EventKind::PERMISSIVE) {
                    ARIADNE_TESTING_PROVE(continuations > 0u);
                    if (semantics == Semantics::UPPER)
                        ARIADNE_TESTING_PROVE(jumps > 0u);
                } else {
                    ARIADNE_TESTING_PROVE(jumps > 0u);
                }
                // Processing the input is transactional: it has not lost
                // its accepted snapshot, even when its successors restart.
                ARIADNE_TESTING_PROVE(carried.previous_carried_step != nullptr && carried.controller != nullptr);
                ARIADNE_TESTING_PROVE(subset(cast_exact_interval(carried.enclosure.time_range()), ExactIntervalType(0.25_x, 0.25_x)));
            }
        }
    }

    void test_shortened_steps_use_the_tube_at_the_stopping_time() {
        const DiscreteLocation q(1);
        const RealVariable x("x");
        ContinuousTimeHybridAutomaton system;
        system.new_mode(q, {dot(x) = 1});
        CertificateProbe probe(system);
        probe.configuration().set_maximum_step_size(0.25);
        const auto orbit = probe.orbit(HybridExactBox(q, RealSpace({
                                                             x
        }),
                                                      ExactBoxType({{0, 0}})),
                                       HybridTime(0.125_x, 1), Semantics::UPPER);
        ARIADNE_TESTING_EXPECT_EQUAL(orbit.final().size(), 1u);
        for (const auto& final: orbit.final()) {
            const auto box = cast_exact_box(final.state_bounding_box());
            ARIADNE_TESTING_PROVE(subset(ExactBoxType({
                                             {0.125_x, 0.125_x}
            }),
                                         box));
            ARIADNE_TESTING_PROVE(subset(box, ExactBoxType({
                                                  {0.0625_x, 0.1875_x}
            })));
            ARIADNE_TESTING_PROVE(subset(cast_exact_interval(final.time_range()), ExactIntervalType(0.125_x, 0.125_x)));
        }
    }

    void test_constrained_source_stays_inside_the_certified_composition_domain() {
        const DiscreteLocation q(1);
        const RealVariable x("x");
        const RealSpace space({x});
        ContinuousTimeHybridAutomaton system;
        system.new_mode(q, {dot(x) = 1});
        CertificateProbe probe(system);
        probe.configuration().set_maximum_step_size(0.25);
        auto initial = probe.enclosure(HybridExactBox(q, space, ExactBoxType({
                                                                    {-0.125_x, 0.125_x}
        })));
        initial.new_state_constraint(DiscreteEvent("nonnegative"), ValidatedConstraint(0, make_function(space, x), 1));
        const auto orbit = probe.orbit(initial, HybridTime(0.25_x, 1), Semantics::UPPER);
        ARIADNE_TESTING_EXPECT_EQUAL(orbit.final().size(), 1u);
        ARIADNE_TESTING_REQUIRE(probe.certified_domain.has_value());
        // Even infeasible parameter values remain in the composition domain.
        ARIADNE_TESTING_PROVE(subset(ExactBoxType({
                                         {-0.125_x, 0.125_x}
        }),
                                     *probe.certified_domain));
        for (const auto& final: orbit.final()) {
            // The original state constraint and the final-time equality remain.
            ARIADNE_TESTING_EXPECT_EQUAL(final.number_of_constraints(), initial.number_of_constraints() + 1u);
            ARIADNE_TESTING_PROVE(subset(ExactBoxType({
                                             {0.25_x, 0.375_x}
            }),
                                         cast_exact_box(final.state_bounding_box())));
        }
    }

    void test_native_coordinated_multipatch_checkpoint_lifecycle() {
        // Split the genuine numerical certificate, not the physical
        // integration or its independent endpoint. The controller must
        // compose and certify both actual Taylor patches.
        class PartitionedPicard : public TaylorPicardIntegrator {
          public:
            using TaylorPicardIntegrator::TaylorPicardIntegrator;
            std::shared_ptr<SizeType> integrations = std::make_shared<SizeType>(0u);
            PartitionedPicard* clone() const override { return new PartitionedPicard(*this); }

          protected:
            ValidatedIntegrationStep _unconditioned_step(const ValidatedIntegrationRequest& request) const override {
                ++*integrations;
                const auto local = TaylorPicardIntegrator::_unconditioned_step(request);
                const auto& tube = local.reach_models()[0u];
                const auto index = local.reach_time_index().value();
                const auto original = tube.domain();
                const StepSizeType lower(original[index].lower_bound());
                const StepSizeType upper(original[index].upper_bound());
                const auto half = local.time_step() / 2u;
                const auto quarter = half / 2u;
                auto first = original;
                auto second = original;
                first[index] = ExactIntervalType(lower, lower + half);
                second[index] = ExactIntervalType(lower + quarter, upper);
                List<ValidatedVectorMultivariateFunctionPatch> reaches{
                    restriction(tube, first), restriction(tube, second)};
                const auto bounds = hull(UpperBoxType(reaches[0u].range()), UpperBoxType(reaches[1u].range()));
                return ValidatedIntegrationStep(local.time_step(), hull(local.reach(), bounds), local.evolve(),
                                                {}, reaches, local.evolve_model(), local.initial_time(), local.reach_time_index(),
                                                local.has_explicit_time(), local.constant_parameter_domain(), local.reach_time_offset());
            }
        };
        const DiscreteLocation q(1);
        const RealVariable x("x"), output("output");
        const RealSpace space({x});
        ContinuousTimeHybridAutomaton system;
        system.new_mode(q, {dot(x) = 1}, {let(output) = 2 * x});
        const Sweeper<FloatDP> graded = GradedPolicySweeper<FloatDP>(
            dp, 6u, GradedSweepMode::Threshold, FloatDP(0x1p-30_x, dp));
        const ValidatedFunctionPatchFactory factory(make_taylor_function_patch_factory(graded));
        PartitionedPicard solver(StepMaximumError(1e-8));
        solver.set_function_factory(factory);
        solver.set_remainder_policy(SymbolicRemainderPolicy(32u));
        StepProbe evolver(system, factory);
        evolver.set_integrator(solver);
        evolver.configuration().set_maximum_step_size(0.125);
        const std::vector<FloatDP> targets{FloatDP(0x1p-19_x, dp)};
        evolver.configuration().set_coordinated_accuracy(
            CoordinatedAccuracyConfiguration{
                CoordinatedAccuracyTargets{targets, targets},
                2u, false, std::nullopt
        });
        const HybridTerminationCriterion termination(HybridTime(4, 1));
        for (auto semantics: {Semantics::UPPER, Semantics::LOWER}) {
            evolver.configuration().set_enable_reconditioning(false);
            evolver.configuration().set_maximum_reconditioning_parameters(std::nullopt);
            evolver.configuration().set_maximum_enclosure_radius(1.0);
            *solver.integrations = 0u;
            auto initial = evolver.enclosure(HybridExactBox(q, space, ExactBoxType({
                                                                          {-0.125_x, 0.125_x}
            })));
            const auto original_domain = initial.parameter_domain();
            auto continuous = initial.continuous_set();
            continuous.set_time_function(factory.create_coordinate(original_domain, 0u) + Real(2));
            continuous.new_positive_state_constraint(EffectiveScalarMultivariateFunction::coordinate(1u, 0u) + 1);
            // The first axis is protected by the clock and constraint;
            // the extra coordinate can be abstracted without changing x.
            continuous.adjoin_parameters(ExactBoxType(1u, ExactIntervalType(-1, 1)), EnclosureVariableKind::ERROR);
            initial.replace_continuous_set(continuous);
            const auto expanded_domain = initial.parameter_domain();
            const HybridEvolutionWorkItem root{initial, HybridEvolutionPhase::EVOLVE_CONTINUOUSLY};
            const auto first = evolver._process_working_set(root, termination, semantics, {});
            ARIADNE_TESTING_EXPECT_EQUAL(*solver.integrations, 1u);
            ARIADNE_TESTING_REQUIRE(first.successors.size() == 1u);
            const auto& checkpoint = first.successors.front().work;
            ARIADNE_TESTING_REQUIRE(checkpoint.previous_carried_step != nullptr && checkpoint.controller != nullptr);
            ARIADNE_TESTING_EXPECT_EQUAL(checkpoint.previous_carried_step->reach_models().size(), 2u);
            ARIADNE_TESTING_EXPECT_EQUAL(checkpoint.previous_carried_step->time_step(), StepSizeType(0.125_x));
            ARIADNE_TESTING_EXPECT_EQUAL(checkpoint.enclosure.parameter_domain(), expanded_domain);
            const auto accepted = checkpoint.controller->last_attempt_summary();
            ARIADNE_TESTING_PROVE(accepted.accepted);
            ARIADNE_TESTING_EXPECT_EQUAL(accepted.reaches.size(), 2u);
            ARIADNE_TESTING_REQUIRE(accepted.endpoint.has_value());
            ARIADNE_TESTING_PROVE(accepted.endpoint->complete);
            for (const auto& certificate: accepted.reaches)
                ARIADNE_TESTING_PROVE(certificate.complete);
            SizeType swept = 0u, intermediate = 0u;
            for (const auto& contribution: first.contributions) {
                if (contribution.kind == HybridEvolutionSetKind::REACH)
                    ++swept;
                if (contribution.kind == HybridEvolutionSetKind::INTERMEDIATE)
                    ++intermediate;
            }
            ARIADNE_TESTING_EXPECT_EQUAL(swept, 2u);
            ARIADNE_TESTING_EXPECT_EQUAL(intermediate, 1u);

            // The radius limit only stops LOWER; it must not consume
            // another integration attempt or select an independent child.
            if (semantics == Semantics::LOWER) {
                evolver.configuration().set_maximum_enclosure_radius(0.03125);
                const auto stopped = evolver._process_working_set(checkpoint, termination, semantics, {});
                ARIADNE_TESTING_EXPECT_EQUAL(*solver.integrations, 1u);
                ARIADNE_TESTING_PROVE(stopped.successors.empty());
                ARIADNE_TESTING_EXPECT_EQUAL(stopped.stop_reason, HybridEvolutionStopReason::LOWER_SIZE_LIMIT);
            }
            evolver.configuration().set_maximum_enclosure_radius(1.0);

            // Cap zero cannot retain the protected coordinate. Failure
            // must occur before a new numerical trial, and must not mutate
            // the accepted controller or the original checkpoint.
            evolver.configuration().set_enable_reconditioning(true);
            evolver.configuration().set_maximum_reconditioning_parameters(0u);
            ARIADNE_TESTING_EXPECT_THROWS(std::runtime_error,
                                          evolver._process_working_set(checkpoint, termination, semantics, {}));
            ARIADNE_TESTING_EXPECT_EQUAL(*solver.integrations, 1u);
            ARIADNE_TESTING_EXPECT_EQUAL(checkpoint.enclosure.parameter_domain(), expanded_domain);
            const auto after_blocked = checkpoint.controller->last_attempt_summary();
            ARIADNE_TESTING_PROVE(after_blocked.accepted);
            ARIADNE_TESTING_EXPECT_EQUAL(after_blocked.reaches.size(), 2u);

            // The same accepted checkpoint now undergoes a genuine Ready
            // chart change. Reuse it twice to check that each child forks
            // the history and retains the independent native endpoint.
            evolver.configuration().set_maximum_reconditioning_parameters(1u);
            const auto second = evolver._process_working_set(checkpoint, termination, semantics, {});
            const auto fork = evolver._process_working_set(checkpoint, termination, semantics, {});
            ARIADNE_TESTING_EXPECT_EQUAL(*solver.integrations, 3u);
            ARIADNE_TESTING_REQUIRE(second.successors.size() == 1u && fork.successors.size() == 1u);
            const auto& next = second.successors.front().work;
            const auto& sibling = fork.successors.front().work;
            ARIADNE_TESTING_REQUIRE(next.controller && next.previous_carried_step && sibling.controller && sibling.previous_carried_step);
            ARIADNE_TESTING_PROVE(next.controller != checkpoint.controller && sibling.controller != checkpoint.controller &&
                                  next.controller != sibling.controller);
            ARIADNE_TESTING_EXPECT_EQUAL(checkpoint.enclosure.parameter_domain(), expanded_domain);
            const auto after_forks = checkpoint.controller->last_attempt_summary();
            ARIADNE_TESTING_PROVE(after_forks.accepted);
            for (const auto* work: {&next, &sibling}) {
                const auto& final = work->enclosure;
                ARIADNE_TESTING_EXPECT_EQUAL(final.parameter_domain(), original_domain);
                ARIADNE_TESTING_EXPECT_EQUAL(final.number_of_constraints(), initial.number_of_constraints());
                ARIADNE_TESTING_EXPECT_EQUAL(final.variable_kinds()[0u], initial.variable_kinds()[0u]);
                ARIADNE_TESTING_EXPECT_EQUAL(work->previous_carried_step->reach_models().size(), 2u);
                ARIADNE_TESTING_EXPECT_EQUAL(work->previous_carried_step->evolve_model().domain(), original_domain);
                const auto child_summary = work->controller->last_attempt_summary();
                ARIADNE_TESTING_PROVE(child_summary.accepted);
                const Vector<FloatDPBounds> point{FloatDPBounds(0.0625_x, dp)};
                const auto tolerance = FloatDPBounds(-0x1p-16_x, 0x1p-16_x, dp);
                const auto state = final.state_function()(point)[0u];
                ARIADNE_TESTING_PROVE(refines(FloatDPBounds(0.3125_x, dp), state));
                ARIADNE_TESTING_PROVE(refines(state, FloatDPBounds(0.3125_x, dp) + tolerance));
                ARIADNE_TESTING_PROVE(refines(final.time_function()(point), FloatDPBounds(2.3125_x, dp)));
                ARIADNE_TESTING_PROVE(refines(FloatDPBounds(2.3125_x, dp), final.time_function()(point)));
                ARIADNE_TESTING_PROVE(refines(final.dwell_time_function()(point), FloatDPBounds(0.25_x, dp)));
                ARIADNE_TESTING_PROVE(refines(FloatDPBounds(0.25_x, dp), final.dwell_time_function()(point)));
                const auto aux = final.auxiliary_function()(point)[0u];
                ARIADNE_TESTING_PROVE(refines(FloatDPBounds(0.625_x, dp), aux));
                ARIADNE_TESTING_PROVE(refines(aux, FloatDPBounds(0.625_x, dp) + tolerance));
                const auto constraint = final.continuous_set().constraint_function()(point)[0u];
                ARIADNE_TESTING_PROVE(refines(constraint, FloatDPBounds(1.0625_x, dp)));
                ARIADNE_TESTING_PROVE(refines(FloatDPBounds(1.0625_x, dp), constraint));
            }
        }
    }

    void test_multipatch_equation_windows_preserve_native_endpoint() {
        const DiscreteLocation q(1);
        const RealVariable x("x");
        const RealSpace space({x});
        ContinuousTimeHybridAutomaton system;
        system.new_mode(q, {dot(x) = 1});
        CertificateProbe probe(system);
        probe.shape = CertificateProbe::Shape::MULTIPATCH;
        probe.configuration().set_maximum_step_size(0.25);
        probe.configuration().set_enable_reconditioning(false);
        for (auto semantics: {Semantics::UPPER, Semantics::LOWER}) {
            probe.integrations = 0u;
            const auto initial = probe.enclosure(HybridExactBox(q, space, ExactBoxType({
                                                                              {0, 0}
            })));
            const auto orbit = probe.orbit(initial, HybridTime(0.5_x, 1), semantics);
            ARIADNE_TESTING_EXPECT_EQUAL(probe.integrations, 2u);
            ARIADNE_TESTING_EXPECT_EQUAL(orbit.reach().size(), 4u);
            ARIADNE_TESTING_EXPECT_EQUAL(orbit.intermediate().size(), 1u);
            ARIADNE_TESTING_REQUIRE(orbit.final().size() == 1u);
            const auto& final = orbit.final()[0u];
            ARIADNE_TESTING_PROVE(subset(ExactIntervalType(0.5_x, 0.5_x),
                                         cast_exact_interval(final.state_function()[0u].range())));
            ARIADNE_TESTING_PROVE(subset(cast_exact_interval(final.state_function()[0u].range()),
                                         ExactIntervalType(0.4990234375_x, 0.5009765625_x)));
            ARIADNE_TESTING_PROVE(subset(cast_exact_interval(final.time_range()), ExactIntervalType(0.5_x, 0.5_x)));
            ARIADNE_TESTING_PROVE(subset(cast_exact_interval(final.dwell_time_range()), ExactIntervalType(0.5_x, 0.5_x)));
            ARIADNE_TESTING_EXPECT_EQUAL(final.parameter_domain(), initial.parameter_domain());

            probe.integrations = 0u;
            const auto shortened = probe.orbit(initial, HybridTime(0.1875_x, 1), semantics);
            ARIADNE_TESTING_EXPECT_EQUAL(probe.integrations, 1u);
            ARIADNE_TESTING_EXPECT_EQUAL(shortened.reach().size(), 2u);
            ARIADNE_TESTING_REQUIRE(shortened.final().size() == 1u);
            const auto& at_horizon = shortened.final()[0u];
            ARIADNE_TESTING_PROVE(subset(ExactIntervalType(0.1875_x, 0.1875_x),
                                         cast_exact_interval(at_horizon.state_function()[0u].range())));
            ARIADNE_TESTING_PROVE(subset(cast_exact_interval(at_horizon.time_range()), ExactIntervalType(0.1875_x, 0.1875_x)));
        }
    }

    void test_multipatch_equation_events_respect_prefix() {
        const DiscreteLocation q(1), target(2);
        const RealVariable x("x");
        const RealSpace space({x});
        const DiscreteEvent early("early"), late("late");
        for (auto contact_time: {0.125_x, 0.1875_x}) {
            for (bool competing: {false, true}) {
                ContinuousTimeHybridAutomaton system;
                system.new_mode(q, {dot(x) = 1});
                system.new_mode(target, {dot(x) = 0});
                system.new_transition(q, late, target, {next(x) = x + 2}, x >= Real(contact_time), EventKind::URGENT);
                if (competing)
                    system.new_transition(q, early, target, {next(x) = x + 1}, x >= Real(0.0625_x), EventKind::URGENT);
                CertificateProbe probe(system);
                probe.shape = CertificateProbe::Shape::MULTIPATCH_EXACT;
                probe.configuration().set_maximum_step_size(0.25);
                probe.configuration().set_enable_reconditioning(false);
                for (auto semantics: {Semantics::UPPER, Semantics::LOWER}) {
                    probe.integrations = 0u;
                    const auto initial = probe.enclosure(HybridExactBox(q, space, ExactBoxType({
                                                                                      {0, 0}
                    })));
                    const auto orbit = probe.orbit(initial, HybridTime(0.25_x, 1), semantics);
                    ARIADNE_TESTING_EXPECT_EQUAL(probe.integrations, 1u);
                    ARIADNE_TESTING_REQUIRE(orbit.final().size() > 0u);
                    for (const auto& final: orbit.final()) {
                        ARIADNE_TESTING_EXPECT_EQUAL(final.location(), target);
                        ARIADNE_TESTING_REQUIRE(final.previous_events().size() == 1u);
                        ARIADNE_TESTING_EXPECT_EQUAL(final.previous_events().front(), competing ? early : late);
                        const auto contact = competing ? 0.0625_x : contact_time;
                        const auto reset = competing ? 1.0625_x : (contact_time == 0.125_x ? 2.125_x : 2.1875_x);
                        ARIADNE_TESTING_PROVE(subset(ExactIntervalType(contact, contact), cast_exact_interval(final.time_range())));
                        ARIADNE_TESTING_PROVE(subset(ExactIntervalType(reset, reset), cast_exact_interval(final.state_function()[0u].range())));
                    }
                }
            }
        }
    }

    void test_heterogeneous_equation_windows_enclose_all_numerical_uncertainty() {
        const DiscreteLocation q(1);
        const RealVariable x("x"), output("output");
        ContinuousTimeHybridAutomaton system;
        system.new_mode(q, {dot(x) = 1}, {let(output) = 2 * x});
        CertificateProbe probe(system);
        probe.configuration().set_maximum_step_size(0.25);
        probe.configuration().set_enable_reconditioning(false);
        for (auto shape: {CertificateProbe::Shape::INPUT_COORDINATE, CertificateProbe::Shape::HETEROGENEOUS}) {
            probe.shape = shape;
            for (auto semantics: {Semantics::UPPER, Semantics::LOWER}) {
                probe.integrations = 0u;
                auto initial = probe.enclosure(HybridExactBox(q, RealSpace({
                                                                     x
                }),
                                                              ExactBoxType({{-0.125_x, 0.125_x}})));
                const auto original = initial.parameter_domain();
                const auto source_x = probe.function_factory().create_coordinate(original, 0u);
                initial.set_time_function(Real(2) + source_x);
                auto continuous = initial.continuous_set();
                continuous.new_positive_state_constraint(EffectiveScalarMultivariateFunction::coordinate(1u, 0u) + 1);
                initial.replace_continuous_set(continuous);
                HybridEvolutionStepResult result;
                probe._evolution_step(initial, Real(4), semantics, result);
                ARIADNE_TESTING_EXPECT_EQUAL(probe.integrations, 1u);
                ARIADNE_TESTING_REQUIRE(result.successors.size() == 1u);
                const auto& final = result.successors.front().work.enclosure;
                ARIADNE_TESTING_EXPECT_EQUAL(final.parameter_domain(), original);
                ARIADNE_TESTING_EXPECT_EQUAL(final.number_of_constraints(), initial.number_of_constraints());
                ARIADNE_TESTING_EXPECT_EQUAL(final.variable_kinds()[0u], initial.variable_kinds()[0u]);
                const Vector<FloatDPBounds> source_point{FloatDPBounds(0.0625_x, dp)};
                const auto value = final.state_function()(source_point)[0u];
                ARIADNE_TESTING_PROVE(refines(FloatDPBounds(0.3125_x, dp), value));
                ARIADNE_TESTING_PROVE(refines(value, FloatDPBounds(0.30859375_x, 0.31640625_x, dp)));
                if (shape == CertificateProbe::Shape::HETEROGENEOUS)
                    ARIADNE_TESTING_PROVE(refines(FloatDPBounds(0.30859375_x, 0.31640625_x, dp), value));
                ARIADNE_TESTING_PROVE(refines(final.time_function()(source_point), FloatDPBounds(2.3125_x, dp)));
                ARIADNE_TESTING_PROVE(refines(final.dwell_time_function()(source_point), FloatDPBounds(0.25_x, dp)));
                ARIADNE_TESTING_PROVE(refines(FloatDPBounds(0.625_x, dp), final.auxiliary_function()(source_point)[0u]));
                SizeType swept = 0u;
                for (const auto& contribution: result.contributions) {
                    if (contribution.kind != HybridEvolutionSetKind::REACH)
                        continue;
                    const auto& tube = contribution.enclosure;
                    const bool second = swept == 1u;
                    ++swept;
                    ARIADNE_TESTING_EXPECT_EQUAL(tube.number_of_parameters(), 2u);
                    const Vector<FloatDPBounds> point{FloatDPBounds(0.0625_x, dp), FloatDPBounds(0.0625_x, dp)};
                    const auto expected = second ? 0.25_x : 0.125_x;
                    const auto tube_value = tube.state_function()(point)[0u];
                    const auto uncertainty = shape == CertificateProbe::Shape::INPUT_COORDINATE
                                               ? 0.0625_x
                                               : (second ? 0.03125_x : 0.015625_x);
                    // Both endpoints of the independent numerical error
                    // range must be enclosed, not just its midpoint.
                    ARIADNE_TESTING_PROVE(refines(FloatDPBounds(expected, dp) - FloatDPBounds(uncertainty, dp), tube_value));
                    ARIADNE_TESTING_PROVE(refines(FloatDPBounds(expected, dp) + FloatDPBounds(uncertainty, dp), tube_value));
                    ARIADNE_TESTING_PROVE(refines(tube.time_function()(point),
                                                  FloatDPBounds(second ? 2.25_x : 2.125_x, dp)));
                    ARIADNE_TESTING_PROVE(refines(tube.dwell_time_function()(point),
                                                  FloatDPBounds(second ? 0.1875_x : 0.0625_x, dp)));
                }
                ARIADNE_TESTING_EXPECT_EQUAL(swept, shape == CertificateProbe::Shape::HETEROGENEOUS ? 2u : 1u);
                ARIADNE_TESTING_EXPECT_EQUAL(initial.parameter_domain(), original);
                ARIADNE_TESTING_PROVE(refines(initial.time_function()(source_point), FloatDPBounds(2.0625_x, dp)));
            }
        }
    }

    void test_multipatch_clock_creep_restarts_at_actual_checkpoint() {
        const DiscreteLocation q(1);
        const RealVariable x("x");
        ContinuousTimeHybridAutomaton system;
        system.new_mode(q, {dot(x) = 1});
        CertificateProbe probe(system);
        probe.shape = CertificateProbe::Shape::MULTIPATCH_EXACT;
        probe.configuration().set_maximum_step_size(0.25);
        probe.configuration().set_enable_reconditioning(false);
        auto initial = probe.enclosure(HybridExactBox(q, RealSpace({
                                                             x
        }),
                                                      ExactBoxType({{0, 0.125_x}})));
        initial.set_time_function(2 + probe.function_factory().create_coordinate(initial.parameter_domain(), 0u));
        for (auto semantics: {Semantics::UPPER, Semantics::LOWER}) {
            probe.integrations = 0u;
            HybridEvolutionStepResult result;
            probe._evolution_step(initial, Real(2.1875_x), semantics, result);
            ARIADNE_TESTING_EXPECT_EQUAL(probe.integrations, 1u);
            ARIADNE_TESTING_REQUIRE(result.successors.size() == 1u);
            const auto& checkpoint = result.successors.front().work.enclosure;
            ARIADNE_TESTING_EXPECT_EQUAL(checkpoint.parameter_domain(), initial.parameter_domain());
            const Vector<FloatDPBounds> witness{FloatDPBounds(0.0625_x, dp)};
            // Half the remaining time is 1/16 at this witness; the next
            // native window starts at 1/8 and must not be consumed yet.
            ARIADNE_TESTING_PROVE(refines(checkpoint.state_function()(witness)[0u], FloatDPBounds(0.125_x, dp)));
            ARIADNE_TESTING_PROVE(refines(checkpoint.time_function()(witness), FloatDPBounds(2.125_x, dp)));
            ARIADNE_TESTING_PROVE(refines(checkpoint.dwell_time_function()(witness), FloatDPBounds(0.0625_x, dp)));
            SizeType swept = 0u, intermediate = 0u;
            for (const auto& contribution: result.contributions) {
                if (contribution.kind == HybridEvolutionSetKind::REACH)
                    ++swept;
                if (contribution.kind == HybridEvolutionSetKind::INTERMEDIATE)
                    ++intermediate;
                ARIADNE_TESTING_PROVE(contribution.kind != HybridEvolutionSetKind::FINAL);
            }
            ARIADNE_TESTING_EXPECT_EQUAL(swept, 1u);
            ARIADNE_TESTING_EXPECT_EQUAL(intermediate, 1u);
            const auto orbit = probe.orbit(initial, HybridTime(2.1875_x, 1), semantics);
            ARIADNE_TESTING_REQUIRE(orbit.final().size() > 0u);
            for (const auto& final: orbit.final()) {
                ARIADNE_TESTING_PROVE(subset(cast_exact_interval(final.time_range()), ExactIntervalType(2.1875_x, 2.1875_x)));
                ARIADNE_TESTING_PROVE(subset(cast_exact_interval(final.state_function()[0u].range()),
                                             ExactIntervalType(0x1.7ff8p-3_x, 0x1.8008p-3_x)));
            }
        }
    }

    void test_unsupported_step_shapes_are_rejected_before_publication() {
        const DiscreteLocation q(1);
        const RealVariable x("x");
        ContinuousTimeHybridAutomaton system;
        system.new_mode(q, {dot(x) = 1});
        CertificateProbe probe(system);
        const auto initial = probe.enclosure(HybridExactBox(q, RealSpace({
                                                                   x
        }),
                                                            ExactBoxType({{0, 0}})));
        for (auto shape: {CertificateProbe::Shape::BOX_ENDPOINT,
                          CertificateProbe::Shape::UNCOVERED_SOURCE}) {
            probe.shape = shape;
            HybridEvolutionStepResult result;
            ARIADNE_TESTING_EXPECT_THROWS(std::invalid_argument,
                                          probe._evolution_step(initial, Real(1), Semantics::UPPER, result));
            ARIADNE_TESTING_PROVE(result.contributions.empty());
            ARIADNE_TESTING_PROVE(result.successors.empty());
            ARIADNE_TESTING_PROVE(subset(cast_exact_box(initial.state_bounding_box()), ExactBoxType({
                                                                                           {0, 0}
            })));
        }
    }

    void test_constant_and_decreasing_guard_steps() {
        DiscreteLocation q(1);
        DiscreteEvent event("guard");
        RealVariable x("x"), y("y");
        RealSpace space({x, y});
        ContinuousTimeHybridAutomaton system;
        system.new_mode(q, {dot(x) = 1, dot(y) = 0});
        StepProbe probe(system);
        auto initial = probe.enclosure(HybridExactBox(q, space, ExactBoxType({
                                                                    {-1, 1},
                                                                    {-1, 1}
        })));
        auto dynamic = system.dynamic_function(q);
        FlowFunctionModel flow = probe._compute_integration_step(dynamic, cast_exact_box(initial.state_bounding_box()), Dyadic(0.5_x)).reach_models()[0];
        Map<DiscreteEvent, CrossingData> crossings;
        Map<DiscreteEvent, TransitionData> transitions;
        Set<DiscreteEvent> active;
        auto timing = probe._estimate_timing(active, Real(2), flow, crossings, transitions, initial);
        for (auto kind: {CrossingGeometry::NEGATIVE, CrossingGeometry::POSITIVE, CrossingGeometry::DECREASING}) {
            TransitionData transition;
            transition.event = event;
            transition.event_kind = EventKind::URGENT;
            RealExpression guard = kind == CrossingGeometry::DECREASING ? -RealExpression(x)
                                                                        : RealExpression(kind == CrossingGeometry::POSITIVE ? 1 : -1);
            transition.guard_function = make_function(space, guard);
            const auto candidate = make_jump_candidate(
                {initial, flow, transition, CrossingData(kind), Semantics::UPPER, probe.function_factory()}, dynamic, timing);
            const auto& jump = candidate.enclosure;
            ARIADNE_TESTING_EXPECT_EQUAL(jump.number_of_parameters(), initial.number_of_parameters());
            ARIADNE_TESTING_EXPECT_EQUAL(definitely(jump.is_empty()), kind == CrossingGeometry::NEGATIVE);
        }
    }

    void test_invariant_rejects_initial_jump_and_empty_source() {
        DiscreteLocation q(1), target(2);
        DiscreteEvent guard("jump"), invariant("invariant");
        RealVariable x("x"), y("y");
        RealSpace space({x, y});
        ContinuousTimeHybridAutomaton system;
        system.new_mode(q, {dot(x) = 1, dot(y) = 0});
        system.new_mode(target, {dot(x) = 0, dot(y) = 0});
        system.new_invariant(q, x <= -0.5_dec, invariant);
        system.new_transition(q, guard, target, {next(x) = x, next(y) = y}, x >= 0, EventKind::URGENT);
        StepProbe probe(system);
        probe.configuration().set_maximum_enclosure_radius(0.25_x);
        auto orbit = probe.orbit(HybridExactBox(q, space, ExactBoxType({
                                                              {-1, 1},
                                                              { 0, 0}
        })),
                                 HybridTime(0.03125_x, 1), Semantics::UPPER);
        ARIADNE_TESTING_PROVE(orbit.final().size() > 0u);
        for (const auto& set: orbit.reach())
            ARIADNE_TESTING_PROVE(set.location() == q);
        for (const auto& set: orbit.intermediate())
            ARIADNE_TESTING_PROVE(set.location() == q);
        auto excluded = probe.orbit(HybridExactBox(q, space, ExactBoxType({
                                                                 {1, 2},
                                                                 {0, 0}
        })),
                                    HybridTime(0.03125_x, 1), Semantics::UPPER);
        ARIADNE_TESTING_EXPECT_EQUAL(excluded.final().size(), 0u);
        ARIADNE_TESTING_EXPECT_EQUAL(excluded.intermediate().size(), 0u);
    }

    void test_timing_straddles_final_time_without_unwinding() {
        DiscreteLocation q(1);
        RealVariable x("x"), y("y");
        RealSpace space({x, y});
        ContinuousTimeHybridAutomaton system;
        system.new_mode(q, {dot(x) = 1, dot(y) = 0});
        StepProbe probe(system);
        probe.ALLOW_UNWIND = true;
        auto initial = probe.enclosure(HybridExactBox(q, space, ExactBoxType({
                                                                    {-1, 1},
                                                                    {-1, 1}
        })));
        auto factory = probe.function_factory();
        initial.set_time_function(factory.create_coordinate(initial.parameter_domain(), 0u));
        auto dynamic = system.dynamic_function(q);
        FlowFunctionModel flow = probe._compute_integration_step(dynamic, cast_exact_box(initial.state_bounding_box()), Dyadic(0.5_x)).reach_models()[0];
        Set<DiscreteEvent> active;
        Map<DiscreteEvent, CrossingData> crossings;
        Map<DiscreteEvent, TransitionData> transitions;
        auto timing = probe._estimate_timing(active, Real(1 / 8_q), flow, crossings, transitions, initial);
        ARIADNE_TESTING_EXPECT_EQUAL(timing.step_kind, StepKind::CONSTANT_EVOLUTION_TIME);
        ARIADNE_TESTING_EXPECT_EQUAL(timing.finishing_kind, FinishingKind::STRADDLE_FINAL_TIME);
        ARIADNE_TESTING_PROVE(definitely(timing.parameter_dependent_evolution_time.range().lower_bound() > 0));

        // A guard can be active even though the complete set finishes in
        // this step. Creep must preserve the exact final-time termination.
        initial.set_time_function(factory.create_constant(initial.parameter_domain(), Real(0)));
        DiscreteEvent event("crossing");
        const CrossingData crossing(CrossingGeometry::INCREASING, CrossingTimeCertificate(
                                                                      0.125_x - factory.create_coordinate(flow.space_domain(), 0u)));
        crossings.insert(event, crossing);
        TransitionData transition;
        transition.event = event;
        transition.event_kind = EventKind::URGENT;
        transition.guard_function = make_function(space, x - 0.125_dec);
        transitions.insert(event, transition);
        active.insert(event);
        auto finishing = probe._estimate_timing(active, Real(1 / 4_q), flow, crossings, transitions, initial);
        ARIADNE_TESTING_EXPECT_EQUAL(finishing.finishing_kind, FinishingKind::AT_FINAL_TIME);
        ARIADNE_TESTING_EXPECT_EQUAL(finishing.step_kind, StepKind::CONSTANT_FINISHING_TIME);
        initial.set_time_function(factory.create_coordinate(initial.parameter_domain(), 0u));
        auto straddling_crossing = probe._estimate_timing(active, Real(1 / 8_q), flow, crossings, transitions, initial);
        ARIADNE_TESTING_EXPECT_EQUAL(straddling_crossing.finishing_kind, FinishingKind::STRADDLE_FINAL_TIME);

        // Conservative active-event detection may retain a future crossing.
        // It must not shorten a step toward a guard that is not yet reached.
        initial.set_time_function(factory.create_constant(initial.parameter_domain(), Real(0)));
        crossings[event] = CrossingData(CrossingGeometry::INCREASING, CrossingTimeCertificate(
                                                                          3 - factory.create_coordinate(flow.space_domain(), 0u)));
        transitions[event].guard_function = make_function(space, x - 3);
        auto future = probe._estimate_timing(active, Real(2), flow, crossings, transitions, initial);
        ARIADNE_TESTING_EXPECT_EQUAL(future.step_kind, StepKind::CONSTANT_EVOLUTION_TIME);
        ARIADNE_TESTING_EXPECT_EQUAL(future.finishing_kind, FinishingKind::BEFORE_FINAL_TIME);
    }

    void test_rejected_step_and_guard_inputs() {
        LogVerbosityScope logging(100u);
        DiscreteLocation q(1);
        DiscreteEvent event("guard");
        RealVariable x("x"), y("y");
        RealSpace space({x, y});
        ContinuousTimeHybridAutomaton system;
        system.new_mode(q, {dot(x) = 1, dot(y) = 0});
        StepProbe probe(system);
        auto initial = probe.enclosure(HybridExactBox(q, space, ExactBoxType({
                                                                    {-1, 1},
                                                                    {-1, 1}
        })));
        auto dynamic = system.dynamic_function(q);
        FlowFunctionModel flow = probe._compute_integration_step(dynamic, cast_exact_box(initial.state_bounding_box()), Dyadic(0.5_x)).reach_models()[0];
        Set<DiscreteEvent> active;
        Map<DiscreteEvent, CrossingData> crossings;
        Map<DiscreteEvent, TransitionData> transitions;
        auto timing = probe._estimate_timing(active, Real(2), flow, crossings, transitions, initial);
        auto invalid_timing = timing;
        invalid_timing.step_kind = static_cast<StepKind>(255u);
        auto target = initial;
        ARIADNE_TESTING_EXPECT_EXCEPTION(probe._apply_evolve_step(target, flow, invalid_timing));
        ARIADNE_TESTING_EXPECT_EQUAL(target.number_of_parameters(), initial.number_of_parameters());

        TransitionData transition;
        transition.event = event;
        transition.event_kind = static_cast<EventKind>(255u);
        transition.guard_function = make_function(space, x);
        CrossingData crossing(CrossingGeometry::UNRESOLVED);
        ARIADNE_TESTING_EXPECT_EXCEPTION(make_jump_candidate(
            {target, flow, transition, crossing, Semantics::UPPER, probe.function_factory()}, dynamic, timing));
        transition.event_kind = EventKind::URGENT;
        ARIADNE_TESTING_EXPECT_THROWS(std::invalid_argument,
                                      CrossingData(static_cast<CrossingGeometry>(255u)));
        ARIADNE_TESTING_EXPECT_EXCEPTION(jump_guard_capability(EventKind::INVARIANT, crossing, Semantics::UPPER));
        ARIADNE_TESTING_EXPECT_EXCEPTION(jump_guard_capability(EventKind::PROGRESS, crossing, Semantics::UPPER));
        ARIADNE_TESTING_EXPECT_EXCEPTION(flow_guard_capability(crossing, static_cast<Semantics>(255u)));
        ARIADNE_TESTING_EXPECT_EXCEPTION(jump_guard_capability(EventKind::URGENT, crossing, static_cast<Semantics>(255u)));

        ARIADNE_TESTING_EXPECT_THROWS(std::invalid_argument,
                                      (void)CrossingTimeCertificate(ValidatedScalarMultivariateFunctionPatch{}));

        auto elapsed = probe.function_factory().create_constant(initial.parameter_domain(), 0.5_x);
        List<HybridEnclosure> sets{initial};
        crossing = CrossingData(CrossingGeometry::UNRESOLVED);
        ARIADNE_TESTING_EXPECT_EXCEPTION(apply_flow_guard(sets,
                                                          {initial, flow, transition, crossing, static_cast<Semantics>(255u), probe.function_factory()}, elapsed));
        for (auto kind: {CrossingGeometry::NEGATIVE, CrossingGeometry::POSITIVE, CrossingGeometry::DECREASING}) {
            crossing = CrossingData(kind);
            auto untouched = sets;
            apply_flow_guard(untouched,
                             {initial, flow, transition, crossing, Semantics::UPPER, probe.function_factory()}, elapsed);
            ARIADNE_TESTING_EXPECT_EQUAL(untouched[0].number_of_constraints(), initial.number_of_constraints());
        }
        auto wrong_elapsed = probe.function_factory().create_constant(ExactBoxType({
                                                                          {-1, 1}
        }),
                                                                      0.5_x);
        ARIADNE_TESTING_EXPECT_EXCEPTION(apply_flow_guard(sets,
                                                          {initial, flow, transition, crossing, Semantics::UPPER, probe.function_factory()}, wrong_elapsed));
    }

    void test_clocked_equation_crossing_chart_reuses_original_geometry() {
        LinearGuardScenario scenario(ExactBoxType({
                                         {-1, -0.5_x},
                                         { 0,      0}
        }),
                                     Dyadic(1));
        const auto& factory = scenario.factory;
        const RealVariable p("p");
        auto continuous = scenario.initial.continuous_set();
        continuous.adjoin_constant_parameters(RealSpace({
                                                  p
        }),
                                              ExactBoxType({{0.25_x, 0.5_x}}));
        auto initial = scenario.initial;
        initial.replace_continuous_set(continuous);
        const auto arguments = join(join(initial.state_function(), initial.time_function()),
                                    continuous.constant_parameter_function(1u));

        // x'=t+p, y'=0 with absolute t0=2. The numerical chart is
        // [x,y,t,p]. The local flow has a final independent duration r.
        const auto coords = EffectiveScalarMultivariateFunction::coordinates(4u);
        const auto zero = coords[0u] * 0;
        const EffectiveVectorMultivariateFunction physical_field(
            List<EffectiveScalarMultivariateFunction>{coords[2u] + coords[3u], zero});
        const auto dynamic = clocked_crossing_field(physical_field, 2u, true, 1u);
        const auto spatial = cast_exact_box(UpperBoxType(arguments.range()));
        const auto domain = product(spatial, ExactIntervalType(0u, 1u));
        auto phi = factory.create_zeros(2u, domain);
        const auto x0 = factory.create_coordinate(domain, 0u);
        const auto y0 = factory.create_coordinate(domain, 1u);
        const auto t0 = factory.create_coordinate(domain, 2u);
        const auto parameter = factory.create_coordinate(domain, 3u);
        const auto r = factory.create_coordinate(domain, 4u);
        phi[0u] = x0 + (t0 + parameter) * r + r * r * 0.5_x;
        phi[1u] = y0;
        const auto flow = clocked_crossing_flow(phi, factory, 1u);
        ARIADNE_TESTING_EXPECT_EQUAL(flow.result_size(), 4u);
        ARIADNE_TESTING_EXPECT_EQUAL(flow.domain(), domain);
        const Vector<FloatDPBounds> sample{
            FloatDPBounds(-0.75_x, dp), FloatDPBounds(0, dp),
            FloatDPBounds(2, dp), FloatDPBounds(0.5_x, dp), FloatDPBounds(0.25_x, dp)};
        const auto at_sample = flow(sample);
        ARIADNE_TESTING_PROVE(refines(FloatDPBounds(-0.09375_x, dp), at_sample[0u]));
        ARIADNE_TESTING_PROVE(refines(FloatDPBounds(2.25_x, dp), at_sample[2u]));
        ARIADNE_TESTING_PROVE(refines(FloatDPBounds(0.5_x, dp), at_sample[3u]));

        // The same Lie derivative operation now includes dg/dt and
        // dp/dt=0, including in its second derivative.
        const auto guard = clocked_crossing_guard(coords[0u] + coords[2u] - coords[3u], 2u, true, 1u);
        const auto derivative = lie_derivative(guard, dynamic);
        const auto second = lie_derivative(derivative, dynamic);
        const auto first_range = compose(derivative, flow).range();
        ARIADNE_TESTING_PROVE(first_range.lower_bound() > 0);
        const auto second_range = compose(second, flow).range();
        ARIADNE_TESTING_PROVE(subset(cast_exact_interval(second_range),
                                     ExactIntervalType(0.99999904632568359375_x, 1.00000095367431640625_x)));

        // A purely parameterized guard uses exactly the same chart
        // without acquiring a physical dependence on absolute time.
        const auto unclocked = EffectiveScalarMultivariateFunction::coordinates(3u);
        const auto lifted = clocked_crossing_guard(unclocked[0u] - unclocked[2u], 2u, false, 1u);
        const auto lifted_range = compose(lifted, flow).range();
        const auto direct_range = (flow[0u] - flow[3u]).range();
        ARIADNE_TESTING_PROVE(subset(cast_exact_interval(direct_range), cast_exact_interval(lifted_range)));

        // Transverse crossing at r=p for g=t-2-p. The original implicit
        // solver receives the entire initial chart, not only x,y.
        const DiscreteEvent entry("entry"), absent("absent");
        Set<DiscreteEvent> active;
        active.insert(entry);
        active.insert(absent);
        Map<DiscreteEvent, EffectiveScalarMultivariateFunction> guards;
        guards.insert(entry, coords[2u] - coords[3u] - 2);
        // This concave guard reaches a strictly negative maximum at the
        // same r=p. The native maximum analysis must exclude the event.
        const auto centered = coords[2u] - coords[3u] - 2;
        guards.insert(absent, -centered * centered - 1);
        IntervalNewtonSolver solver(1e-8, 12);
        const auto check = [&](const ValidatedVectorMultivariateFunctionPatch& chart_flow,
                               const ValidatedVectorMultivariateFunctionPatch& chart_physical,
                               const ValidatedVectorMultivariateFunctionPatch& chart_arguments) {
            const auto crossings = analyze_crossings(active, dynamic, guards, chart_flow, initial, chart_arguments, solver);
            ARIADNE_TESTING_REQUIRE(crossings.size() == 1u);
            ARIADNE_TESTING_EXPECT_EQUAL(crossings[entry].geometry(), CrossingGeometry::INCREASING);
            ARIADNE_TESTING_REQUIRE(crossings[entry].crossing_time() != nullptr);
            const auto elapsed = compose(crossings[entry].crossing_time()->time(), chart_arguments);
            const auto difference = elapsed - continuous.constant_parameter_function(1u).get(0u);
            ARIADNE_TESTING_PROVE(subset(cast_exact_interval(difference.range()),
                                         ExactIntervalType(-0.00000095367431640625_x, 0.00000095367431640625_x)));
            ARIADNE_TESTING_EXPECT_EQUAL(initial.state_dimension(), 2u);
            ARIADNE_TESTING_EXPECT_EQUAL(initial.parameter_domain(), continuous.parameter_domain());

            // Reuse the same computed certificate in the original handlers.
            // The numerical chart is larger than the physical state, and
            // the initial argument map preserves the carried parameter.
            HybridEquationGuardChart chart{chart_physical, chart_arguments};
            auto transition = scenario.transition(EventKind::URGENT, scenario.x);
            transition.event = entry;
            transition.source_arguments = EnclosureFunctionArguments::STATE_TIME_PARAMETERS;
            transition.guard_function = guards[entry];
            auto timing = scenario.timing;
            timing.parameter_dependent_evolution_time = factory.create_constant(initial.parameter_domain(), Real(1));
            const auto& crossing = crossings[entry];
            const Vector<FloatDPBounds> source_point{
                FloatDPBounds(-0.75_x, dp), FloatDPBounds(0, dp), FloatDPBounds(0.5_x, dp)};
            const Vector<FloatDPBounds> early_point{
                FloatDPBounds(-0.75_x, dp), FloatDPBounds(0, dp), FloatDPBounds(0.5_x, dp),
                FloatDPBounds(0.25_x, dp)};
            const Vector<FloatDPBounds> late_point{
                FloatDPBounds(-0.75_x, dp), FloatDPBounds(0, dp), FloatDPBounds(0.5_x, dp),
                FloatDPBounds(0.75_x, dp)};
            const auto accepts = [](const HybridEnclosure& set, const Vector<FloatDPBounds>& point) {
                for (const auto& constraint: set.constraints()) {
                    const auto value = constraint.function()(point);
                    if (value.lower_raw() < FloatDPBounds(constraint.lower_bound(), dp).upper_raw() ||
                        value.upper_raw() > FloatDPBounds(constraint.upper_bound(), dp).lower_raw())
                        return false;
                }
                return true;
            };
            const auto rejects = [](const HybridEnclosure& set, const Vector<FloatDPBounds>& point) {
                for (const auto& constraint: set.constraints()) {
                    const auto value = constraint.function()(point);
                    if (value.lower_raw() > FloatDPBounds(constraint.upper_bound(), dp).upper_raw() ||
                        value.upper_raw() < FloatDPBounds(constraint.lower_bound(), dp).lower_raw())
                        return true;
                }
                return false;
            };

            for (auto semantics: {Semantics::UPPER, Semantics::LOWER}) {
                transition.event_kind = EventKind::URGENT;
                const HybridGuardContext context{initial, chart_flow, transition, crossing, semantics, factory, &chart};
                const auto urgent = make_jump_candidate(context, dynamic, timing);
                ARIADNE_TESTING_EXPECT_EQUAL(urgent.enclosure.state_dimension(), 2u);
                ARIADNE_TESTING_EXPECT_EQUAL(urgent.enclosure.parameter_domain(), initial.parameter_domain());
                ARIADNE_TESTING_PROVE(refines(FloatDPBounds(0.5_x, dp), urgent.elapsed_time(source_point)));
                ARIADNE_TESTING_PROVE(refines(FloatDPBounds(2.5_x, dp), urgent.enclosure.time_function()(source_point)));
                ARIADNE_TESTING_PROVE(refines(FloatDPBounds(0.625_x, dp), urgent.enclosure.state_function()(source_point)[0u]));

                // The identical first-entry bound admits a pre-contact tube
                // witness and rejects a point after the certified crossing.
                auto reach = initial;
                auto reach_continuous = initial.continuous_set();
                reach_continuous.apply_parameter_reach_step(chart_physical, timing.parameter_dependent_evolution_time, chart_arguments);
                reach.replace_continuous_set(reach_continuous);
                List<HybridEnclosure> sets{reach};
                apply_flow_guard(sets, context, embed(initial.parameter_domain(), timing.evolution_time_coordinate));
                ARIADNE_TESTING_REQUIRE(sets.size() == 1u);
                ARIADNE_TESTING_PROVE(accepts(sets[0], early_point));
                ARIADNE_TESTING_PROVE(rejects(sets[0], late_point));

                // PERMISSIVE keeps the original tube activation, not only
                // the first-contact slice. It has the opposite guard side.
                transition.event_kind = EventKind::PERMISSIVE;
                const auto optional = make_jump_candidate(context, dynamic, timing);
                ARIADNE_TESTING_EXPECT_EQUAL(optional.enclosure.state_dimension(), 2u);
                ARIADNE_TESTING_EXPECT_EQUAL(optional.enclosure.number_of_parameters(), initial.number_of_parameters() + 1u);
                ARIADNE_TESTING_PROVE(accepts(optional.enclosure, late_point));
                ARIADNE_TESTING_PROVE(rejects(optional.enclosure, early_point));
                ARIADNE_TESTING_PROVE(refines(FloatDPBounds(1.40625_x, dp), optional.enclosure.state_function()(late_point)[0u]));

                // The derivative of the explicitly timed guard is +1.
                // IMPACT must use the total derivative, not only grad_x g.
                transition.event_kind = EventKind::IMPACT;
                const auto impact = make_jump_candidate(context, dynamic, timing);
                ARIADNE_TESTING_PROVE(!definitely(impact.enclosure.is_empty()));
                ARIADNE_TESTING_PROVE(refines(FloatDPBounds(0.5_x, dp), impact.elapsed_time(source_point)));
            }
            // A decreasing boundary has the opposite direction. Keep the
            // original UPPER directed-boundary restriction, which rejects
            // this candidate even though its guard has a zero in the tube.
            transition.guard_function = -guards[entry];
            const CrossingData unresolved(CrossingGeometry::UNRESOLVED);
            const HybridGuardContext wrong_direction{initial, chart_flow, transition, unresolved, Semantics::UPPER, factory, &chart};
            const auto rejected_impact = make_jump_candidate(wrong_direction, dynamic, timing);
            ARIADNE_TESTING_PROVE(definitely(rejected_impact.enclosure.is_empty()));
        };
        check(flow, phi, arguments);
        // The carried map retains the three original enclosure coordinates,
        // rather than four independent physical chart coordinates. All
        // guard capabilities and their elapsed-time witnesses are identical.
        const auto carried_domain = product(initial.parameter_domain(), ExactIntervalType(0u, 1u));
        const auto carried_elapsed = factory.create_coordinate(carried_domain, initial.number_of_parameters());
        const auto carried_physical = compose(phi, join(embed(arguments, ExactIntervalType(0u, 1u)), carried_elapsed));
        const auto carried_flow = clocked_crossing_flow(
            carried_physical, embed(initial.time_function(), ExactIntervalType(0u, 1u)) + carried_elapsed,
            embed(continuous.constant_parameter_function(1u), ExactIntervalType(0u, 1u)));
        ARIADNE_TESTING_EXPECT_EQUAL(carried_flow.argument_size(), 4u);
        ARIADNE_TESTING_EXPECT_EQUAL(carried_flow.result_size(), 4u);
        check(carried_flow, carried_physical, factory.create_identity(initial.parameter_domain()));
    }

    void test_clocked_timing_preserves_original_horizon_creep_and_unwind() {
        LinearGuardScenario scenario(ExactBoxType({
                                         {0, 0.125_x},
                                         {0,       0}
        }),
                                     Dyadic(1));
        const auto& factory = scenario.factory;
        const RealVariable p("p");
        auto continuous = scenario.initial.continuous_set();
        continuous.adjoin_constant_parameters(RealSpace({
                                                  p
        }),
                                              ExactBoxType({{0.25_x, 0.5_x}}));
        const auto source_x = factory.create_coordinate(continuous.parameter_domain(), 0u);
        continuous.set_time_function(2 + source_x);
        auto initial = scenario.initial;
        initial.replace_continuous_set(continuous);
        const auto arguments = join(join(initial.state_function(), initial.time_function()),
                                    continuous.constant_parameter_function(1u));
        const auto coords = EffectiveScalarMultivariateFunction::coordinates(4u);
        const auto zero = coords[0u] * 0;
        const EffectiveVectorMultivariateFunction physical_field(
            List<EffectiveScalarMultivariateFunction>{coords[2u] + coords[3u], zero});
        const auto dynamic = clocked_crossing_field(physical_field, 2u, true, 1u);
        const auto spatial = cast_exact_box(UpperBoxType(arguments.range()));
        const auto domain = product(spatial, ExactIntervalType(0u, 1u));
        auto physical = factory.create_zeros(2u, domain);
        const auto x0 = factory.create_coordinate(domain, 0u);
        const auto y0 = factory.create_coordinate(domain, 1u);
        const auto t0 = factory.create_coordinate(domain, 2u);
        const auto parameter = factory.create_coordinate(domain, 3u);
        const auto r = factory.create_coordinate(domain, 4u);
        physical[0u] = x0 + (t0 + parameter) * r + r * r * 0.5_x;
        physical[1u] = y0;
        const FlowFunctionModel flow(clocked_crossing_flow(physical, factory, 1u));
        const auto check = [&](const FlowFunctionModel& chart_flow,
                               const ValidatedVectorMultivariateFunctionPatch& chart_physical,
                               const ValidatedVectorMultivariateFunctionPatch& chart_arguments,
                               const ValidatedVectorMultivariateFunctionPatch& source_chart) {
            IntervalNewtonSolver solver(1e-8, 12);
            Map<DiscreteEvent, CrossingData> crossings;
            Map<DiscreteEvent, TransitionData> transitions;
            Map<DiscreteEvent, EffectiveScalarMultivariateFunction> guards;
            const auto estimate = [&](Real horizon, Bool creep, Bool unwind) {
                return estimate_hybrid_timing(horizon, chart_flow, crossings, transitions, initial,
                                              chart_physical, chart_arguments, source_chart, dynamic, guards, factory, solver, creep, unwind);
            };
            const auto expect_zero = [&](const ValidatedScalarMultivariateFunctionPatch& residual) {
                ARIADNE_TESTING_PROVE(subset(cast_exact_interval(residual.range()),
                                             ExactIntervalType(-0x1p-30_x, 0x1p-30_x)));
            };

            // Absolute horizon 5/2: elapsed time is 1/2-x0, not 5/2
            // nor a duration computed from the midpoint of the source clock.
            const auto finishing = estimate(Real(2.5_x), true, true);
            ARIADNE_TESTING_EXPECT_EQUAL(finishing.step_kind, StepKind::CONSTANT_FINISHING_TIME);
            ARIADNE_TESTING_EXPECT_EQUAL(finishing.finishing_kind, FinishingKind::AT_FINAL_TIME);
            expect_zero(finishing.parameter_dependent_evolution_time + source_x - 0.5_x);
            expect_zero(finishing.parameter_dependent_finishing_time - 2.5_x);

            // No crossings and a clock spread < h/2: original unwinding
            // finishes all points at min(t0)+h=3.
            const auto unwound = estimate(Real(5), true, true);
            ARIADNE_TESTING_EXPECT_EQUAL(unwound.step_kind, StepKind::PARAMETER_DEPENDENT_FINISHING_TIME);
            ARIADNE_TESTING_EXPECT_EQUAL(unwound.finishing_kind, FinishingKind::BEFORE_FINAL_TIME);
            expect_zero(unwound.parameter_dependent_finishing_time - 3);
            expect_zero(unwound.parameter_dependent_evolution_time + source_x - 1);

            // A genuine partial guard crossing: g=t-p-2.625, first entry
            // r=2.625+p-t0 lies in [0.75,1.125]. Its partial activation at
            // the full step invokes the original creep rule, on the lifted
            // guard and field, while the endpoint restriction uses [x,t,p].
            const DiscreteEvent event("partial");
            TransitionData transition;
            transition.event = event;
            transition.event_kind = EventKind::URGENT;
            transition.source_arguments = EnclosureFunctionArguments::STATE_TIME_PARAMETERS;
            transition.guard_function = coords[2u] - coords[3u] - 2.625_x;
            transitions.insert(event, transition);
            guards.insert(event, transition.guard_function);
            const auto gamma = 2.625_x + source_chart[3u] - source_chart[2u];
            crossings.insert(event, CrossingData(CrossingGeometry::INCREASING, CrossingTimeCertificate(gamma)));
            const auto crept = estimate(Real(5), true, false);
            ARIADNE_TESTING_EXPECT_EQUAL(crept.step_kind, StepKind::SPACETIME_DEPENDENT_EVOLUTION_TIME);
            ARIADNE_TESTING_EXPECT_EQUAL(crept.finishing_kind, FinishingKind::BEFORE_FINAL_TIME);
            ARIADNE_TESTING_PROVE(crept.parameter_dependent_evolution_time.range().lower_bound() > 0);
            ARIADNE_TESTING_PROVE(crept.parameter_dependent_evolution_time.range().upper_bound() < 1);
            expect_zero(crept.parameter_dependent_finishing_time -
                        initial.time_function() - crept.parameter_dependent_evolution_time);
            ARIADNE_TESTING_EXPECT_EQUAL(initial.state_dimension(), 2u);
            ARIADNE_TESTING_EXPECT_EQUAL(initial.parameter_domain(), continuous.parameter_domain());
        };
        // The local chart has four physical components. The same correlated
        // flow can be expressed on only three source enclosure parameters.
        // Both must use the same horizon, unwind and guard creep algorithm.
        check(flow, physical, arguments, factory.create_identity(spatial));
        const auto carried_domain = product(initial.parameter_domain(), flow.time_domain());
        const auto lift = join(embed(arguments, flow.time_domain()),
                               factory.create_coordinate(carried_domain, initial.number_of_parameters()));
        const auto carried_physical = compose(physical, lift);
        const FlowFunctionModel carried_flow(compose(flow, lift));
        ARIADNE_TESTING_EXPECT_EQUAL(carried_flow.argument_size(), 4u);
        ARIADNE_TESTING_EXPECT_EQUAL(carried_flow.result_size(), 4u);
        check(carried_flow, carried_physical, factory.create_identity(initial.parameter_domain()), arguments);
    }

    void test_bounded_reach_preserves_dwell_and_explicit_argument_chart() {
        LinearGuardScenario scenario(ExactBoxType({
                                         {-1, -0.5_x},
                                         { 0,      0}
        }),
                                     Dyadic(1));
        const auto& factory = scenario.factory;
        auto initial = scenario.initial.continuous_set();
        // Advance the original autonomous flow by half a unit. The next
        // tube must start with absolute clock 5/2 and dwell clock 1/2.
        initial.apply_fixed_evolve_step(scenario.flow, Dyadic(0.5_x));
        const auto half = factory.create_constant(initial.parameter_domain(), Real(0.5_x));
        auto native = initial;
        native.apply_parameter_reach_step(scenario.flow, half);
        const Vector<FloatDPBounds> native_point{
            FloatDPBounds(-0.75_x, dp), FloatDPBounds(0, dp), FloatDPBounds(0.25_x, dp)};
        ARIADNE_TESTING_PROVE(refines(FloatDPBounds(0, dp), native.state_function()(native_point)[0u]));
        ARIADNE_TESTING_PROVE(refines(FloatDPBounds(2.75_x, dp), native.time_function()(native_point)));
        ARIADNE_TESTING_PROVE(refines(FloatDPBounds(0.75_x, dp), native.dwell_time_function()(native_point)));

        // Use the same initial physical state, with a carried constant
        // parameter. The explicit local chart is [x,y,t0,p,r], not a
        // new physical state space. Its exact flow solves x'=t+p.
        const RealVariable p("p");
        initial.adjoin_constant_parameters(RealSpace({
                                               p
        }),
                                           ExactBoxType({{0.25_x, 0.5_x}}));
        const auto arguments = join(join(initial.state_function(), initial.time_function()),
                                    initial.constant_parameter_function(1u));
        const auto spatial = cast_exact_box(UpperBoxType(arguments.range()));
        const auto domain = product(spatial, ExactIntervalType(0u, 1u));
        auto phi = factory.create_zeros(2u, domain);
        const auto x0 = factory.create_coordinate(domain, 0u);
        const auto y0 = factory.create_coordinate(domain, 1u);
        const auto t0 = factory.create_coordinate(domain, 2u);
        const auto parameter = factory.create_coordinate(domain, 3u);
        const auto r = factory.create_coordinate(domain, 4u);
        phi[0u] = x0 + (t0 + parameter) * r + r * r * 0.5_x;
        phi[1u] = y0;

        const auto duration = factory.create_constant(initial.parameter_domain(), Real(0.5_x));
        auto reach = initial;
        reach.apply_parameter_reach_step(phi, duration, arguments);
        ARIADNE_TESTING_EXPECT_EQUAL(reach.number_of_parameters(), initial.number_of_parameters() + 1u);
        ARIADNE_TESTING_EXPECT_EQUAL(reach.variable_kinds().back(), EnclosureVariableKind::TEMPORAL);
        ARIADNE_TESTING_EXPECT_EQUAL(reach.constant_parameter_space(), RealSpace({p}));
        ARIADNE_TESTING_EXPECT_EQUAL(reach.number_of_constraints(), initial.number_of_constraints() + 1u);
        const Vector<FloatDPBounds> point{FloatDPBounds(-0.75_x, dp), FloatDPBounds(0, dp),
                                          FloatDPBounds(0.5_x, dp), FloatDPBounds(0.25_x, dp)};
        ARIADNE_TESTING_PROVE(refines(FloatDPBounds(0.53125_x, dp), reach.state_function()(point)[0u]));
        ARIADNE_TESTING_PROVE(refines(FloatDPBounds(2.75_x, dp), reach.time_function()(point)));
        ARIADNE_TESTING_PROVE(refines(FloatDPBounds(0.75_x, dp), reach.dwell_time_function()(point)));
        const Vector<FloatDPBounds> beyond{FloatDPBounds(-0.75_x, dp), FloatDPBounds(0, dp),
                                           FloatDPBounds(0.5_x, dp), FloatDPBounds(0.75_x, dp)};
        bool rejected = false;
        for (const auto& constraint: reach.constraints()) {
            const auto value = constraint.function()(beyond);
            if (value.lower_raw() > FloatDPBounds(constraint.upper_bound(), dp).upper_raw())
                rejected = true;
        }
        ARIADNE_TESTING_PROVE(rejected);

        // A variable-duration endpoint and an absolute finishing time
        // must agree with the same original flow, preserving both clocks.
        const auto quarter = factory.create_constant(initial.parameter_domain(), Real(0.25_x));
        const auto finish = factory.create_constant(initial.parameter_domain(), Real(2.75_x));
        auto evolved = initial;
        evolved.apply_parameter_evolve_step(phi, quarter, arguments);
        auto finished = initial;
        finished.apply_finishing_parameter_evolve_step(phi, finish, arguments);
        const Vector<FloatDPBounds> endpoint{FloatDPBounds(-0.75_x, dp), FloatDPBounds(0, dp),
                                             FloatDPBounds(0.5_x, dp)};
        for (const auto& result: {evolved, finished}) {
            ARIADNE_TESTING_EXPECT_EQUAL(result.parameter_domain(), initial.parameter_domain());
            ARIADNE_TESTING_PROVE(refines(FloatDPBounds(0.53125_x, dp), result.state_function()(endpoint)[0u]));
            ARIADNE_TESTING_PROVE(refines(FloatDPBounds(2.75_x, dp), result.time_function()(endpoint)));
            ARIADNE_TESTING_PROVE(refines(FloatDPBounds(0.75_x, dp), result.dwell_time_function()(endpoint)));
        }
        ARIADNE_TESTING_PROVE(refines(FloatDPBounds(0.5_x, dp), initial.dwell_time_function()(endpoint)));
    }

    void test_reported_endpoint_keeps_its_own_unbounded_continuation() {
        // For x'=1, x0 in [-1,-1/2], the first entry of x>=0
        // occurs at t=-x0 in [1/2,1]. At elapsed time one,
        // the reported endpoint must satisfy this first-entry constraint,
        // but the checkpoint for the next step remains unrestricted.
        LinearGuardScenario scenario(ExactBoxType({
                                         {-1, -0.5_x},
                                         { 0,      0}
        }),
                                     Dyadic(1));
        auto evolved = scenario.initial;
        evolved.apply_parameter_evolve_step(scenario.flow, scenario.timing.parameter_dependent_evolution_time);
        List<HybridEnclosure> endpoints{evolved};
        auto branches = pair_endpoint_branches(endpoints);
        ARIADNE_TESTING_EXPECT_EQUAL(branches.size(), 1u);
        const auto crossing_time = -scenario.factory.create_coordinate(scenario.flow.space_domain(), 0u);
        const CrossingData crossing(CrossingGeometry::INCREASING, CrossingTimeCertificate(crossing_time));
        const auto transition = scenario.transition(EventKind::URGENT, scenario.x);
        restrict_reported_endpoints(branches, scenario.context(transition, crossing, Semantics::UPPER),
                                    scenario.timing.parameter_dependent_evolution_time);
        ARIADNE_TESTING_EXPECT_EQUAL(branches.size(), 1u);
        ARIADNE_TESTING_PROVE(branches[0].reported.number_of_constraints() >
                              branches[0].continuation.number_of_constraints());
        ARIADNE_TESTING_EXPECT_EQUAL(branches[0].continuation.number_of_constraints(), evolved.number_of_constraints());

        List<HybridEnclosure> reach{scenario.initial};
        reach.front().apply_parameter_reach_step(scenario.flow, scenario.timing.parameter_dependent_evolution_time);
        HybridEvolutionStepResult result;
        auto published = publish_step_contributions(reach, branches, scenario.timing, result);
        ARIADNE_TESTING_PROVE(published.progress);
        ARIADNE_TESTING_PROVE(!published.finishing);
        ARIADNE_TESTING_EXPECT_EQUAL(result.successors.size(), 1u);
        ARIADNE_TESTING_EXPECT_EQUAL(result.contributions.size(), 2u);
        ARIADNE_TESTING_EXPECT_EQUAL(result.contributions[0].kind, HybridEvolutionSetKind::INTERMEDIATE);
        ARIADNE_TESTING_EXPECT_EQUAL(result.contributions[1].kind, HybridEvolutionSetKind::REACH);
        ARIADNE_TESTING_EXPECT_EQUAL(result.successors[0].work.enclosure.number_of_constraints(), evolved.number_of_constraints());
        ARIADNE_TESTING_PROVE(result.contributions[0].enclosure.number_of_constraints() >
                              result.successors[0].work.enclosure.number_of_constraints());
    }

    void test_horizon_publication_keeps_closed_reach_endpoint() {
        LinearGuardScenario scenario(ExactBoxType({
                                         {-1, -0.5_x},
                                         { 0,      0}
        }),
                                     Dyadic(1));
        auto evolved = scenario.initial;
        evolved.apply_parameter_evolve_step(scenario.flow, scenario.timing.parameter_dependent_evolution_time);
        List<HybridEnclosure> endpoints{evolved};
        auto branches = pair_endpoint_branches(endpoints);
        List<HybridEnclosure> reach{scenario.initial};
        reach.front().apply_parameter_reach_step(scenario.flow, scenario.timing.parameter_dependent_evolution_time);

        // At t=5/2 the full-step endpoint is past the horizon, yet the
        // closed reach tube contains the terminal slice at exactly t=5/2.
        auto straddling = scenario.timing;
        straddling.final_time = Real(2.5_x);
        straddling.finishing_kind = FinishingKind::STRADDLE_FINAL_TIME;
        HybridEvolutionStepResult result;
        auto published = publish_step_contributions(reach, branches, straddling, result);
        ARIADNE_TESTING_PROVE(!published.progress);
        ARIADNE_TESTING_PROVE(published.finishing);
        ARIADNE_TESTING_EXPECT_EQUAL(result.successors.size(), 0u);
        ARIADNE_TESTING_EXPECT_EQUAL(result.contributions.size(), 2u);
        ARIADNE_TESTING_EXPECT_EQUAL(result.contributions[0].kind, HybridEvolutionSetKind::FINAL);
        ARIADNE_TESTING_EXPECT_EQUAL(result.contributions[1].kind, HybridEvolutionSetKind::REACH);
        ARIADNE_TESTING_PROVE(subset(cast_exact_interval(result.contributions[0].enclosure.time_range()),
                                     ExactIntervalType(2.5_x, 2.5_x)));
        ARIADNE_TESTING_REQUIRE(result.horizon_finals.size() == 1u);
        ARIADNE_TESTING_EXPECT_EQUAL(result.horizon_finals.front().contribution_ordinal, 0u);
        ARIADNE_TESTING_PROVE(!result.horizon_finals.front().lower_continuation);
        ARIADNE_TESTING_PROVE(result.horizon_finals.front().horizon.managed_pointer() == straddling.final_time.managed_pointer());
    }

    void test_horizon_publication_records_nondyadic_target() {
        LinearGuardScenario scenario(ExactBoxType({
                                         {-1, -0.5_x},
                                         { 0,      0}
        }),
                                     Dyadic(1));
        auto evolved = scenario.initial;
        evolved.apply_parameter_evolve_step(scenario.flow, scenario.timing.parameter_dependent_evolution_time);
        auto branches = pair_endpoint_branches(List<HybridEnclosure>{evolved});
        List<HybridEnclosure> reach{scenario.initial};
        reach.front().apply_parameter_reach_step(scenario.flow, scenario.timing.parameter_dependent_evolution_time);
        auto timing = scenario.timing;
        timing.final_time = Real(Rational(8, 3));
        timing.finishing_kind = FinishingKind::STRADDLE_FINAL_TIME;

        HybridEvolutionStepResult result;
        result.record_final(scenario.initial);
        const auto publication = publish_step_contributions(reach, branches, timing, result);
        ARIADNE_TESTING_PROVE(publication.finishing);
        ARIADNE_TESTING_REQUIRE(result.horizon_finals.size() == 1u);
        const auto& selection = result.horizon_finals.front();
        ARIADNE_TESTING_PROVE(selection.contribution_ordinal != 0u);
        const auto& final = result.contributions.at(selection.contribution_ordinal);
        ARIADNE_TESTING_PROVE(final.kind == HybridEvolutionSetKind::FINAL);
        ARIADNE_TESTING_PROVE(selection.horizon.managed_pointer() == timing.final_time.managed_pointer());
        const auto clock = final.enclosure.time_function().range();
        ARIADNE_TESTING_PROVE(clock.lower_bound().raw() < clock.upper_bound().raw());
        const auto target = timing.final_time.get(dp);
        ARIADNE_TESTING_PROVE(clock.lower_bound().raw() <= target.lower_raw());
        ARIADNE_TESTING_PROVE(clock.upper_bound().raw() >= target.upper_raw());
    }

    void test_horizon_publication_keeps_correlated_arrival_constraints() {
        LinearGuardScenario scenario(ExactBoxType({
                                         {-1, -0.5_x},
                                         { 0,      0}
        }),
                                     Dyadic(1));
        // Arrival time is 3+x0, so at global time 11/4 the actual state
        // is x0 + (11/4 - (3+x0)) = -1/4 for every initial x0.
        scenario.initial.set_time_function(3 + scenario.factory.create_coordinate(
                                                   scenario.initial.parameter_domain(), 0u));
        auto evolved = scenario.initial;
        evolved.apply_parameter_evolve_step(scenario.flow, scenario.timing.parameter_dependent_evolution_time);
        auto branches = pair_endpoint_branches(List<HybridEnclosure>{evolved});
        List<HybridEnclosure> reach{scenario.initial};
        reach.front().apply_parameter_reach_step(scenario.flow, scenario.timing.parameter_dependent_evolution_time);
        const auto constraints_before = reach.front().number_of_constraints();
        auto timing = scenario.timing;
        timing.final_time = Real(2.75_x);
        timing.finishing_kind = FinishingKind::STRADDLE_FINAL_TIME;
        HybridEvolutionStepResult result;
        const auto publication = publish_step_contributions(reach, branches, timing, result);
        ARIADNE_TESTING_PROVE(publication.finishing);
        ARIADNE_TESTING_PROVE(!publication.progress);
        ARIADNE_TESTING_REQUIRE(result.contributions.size() == 2u);
        ARIADNE_TESTING_EXPECT_EQUAL(result.contributions[0].kind, HybridEvolutionSetKind::FINAL);
        const auto& final = result.contributions[0].enclosure;
        ARIADNE_TESTING_PROVE(subset(cast_exact_interval(final.time_range()), ExactIntervalType(2.75_x, 2.75_x)));
        ARIADNE_TESTING_EXPECT_EQUAL(final.number_of_constraints(), constraints_before + 1u);
        const Vector<FloatDPBounds> witness({FloatDPBounds(-0.75_x, dp), FloatDPBounds(0, dp), FloatDPBounds(0.5_x, dp)});
        const Vector<FloatDPBounds> off_slice({FloatDPBounds(-0.75_x, dp), FloatDPBounds(0, dp), FloatDPBounds(0.25_x, dp)});
        ARIADNE_TESTING_PROVE(refines(FloatDPBounds(-0.25_x, dp), final.state_function()(witness)[0u]));
        ARIADNE_TESTING_PROVE(refines(FloatDPBounds(0.5_x, dp), final.dwell_time_function()(witness)));
        ARIADNE_TESTING_PROVE(refines(FloatDPBounds(2.75_x, dp), final.time_function()(witness)));
        const auto& equality = final.continuous_set().constraint_models().back();
        ARIADNE_TESTING_PROVE(definitely(equality.lower_bound() == 0));
        ARIADNE_TESTING_PROVE(definitely(equality.upper_bound() == 0));
        ARIADNE_TESTING_PROVE(refines(FloatDPBounds(0, dp), equality.function()(witness)));
        ARIADNE_TESTING_PROVE(equality.function()(off_slice).upper_raw() < FloatDP(0, dp));
    }

    void test_outer_horizon_section_preserves_clock_cancellation_and_feasibility() {
        LinearGuardScenario scenario(ExactBoxType({
                                         {-1, -0.5_x},
                                         { 0,      0}
        }),
                                     Dyadic(1));
        const auto source_domain = scenario.initial.parameter_domain();
        const auto x0 = scenario.factory.create_coordinate(source_domain, 0u);
        // Only x0 >= -3/4 can reach the horizon within this window:
        // t0 = 3+x0, horizon = 13/4, elapsed = 1/4-x0 <= 1.
        scenario.initial.set_time_function(3 + x0);
        auto evolved = scenario.initial;
        evolved.apply_parameter_evolve_step(scenario.flow, scenario.timing.parameter_dependent_evolution_time);
        auto branches = pair_endpoint_branches(List<HybridEnclosure>{evolved});
        List<HybridEnclosure> reach{scenario.initial};
        reach.front().apply_parameter_reach_step(scenario.flow, scenario.timing.parameter_dependent_evolution_time);
        const auto original_clock = scenario.initial.time_function();
        auto timing = scenario.timing;
        timing.final_time = Real(3.25_x);
        timing.finishing_kind = FinishingKind::STRADDLE_FINAL_TIME;
        HybridEvolutionStepResult result;
        const auto publication = publish_step_contributions(reach, branches, timing, result, false, &original_clock);
        ARIADNE_TESTING_PROVE(publication.finishing);
        ARIADNE_TESTING_PROVE(publication.progress);
        SizeType finals = 0u;
        for (const auto& contribution: result.contributions) {
            if (contribution.kind != HybridEvolutionSetKind::FINAL)
                continue;
            ++finals;
            const auto& final = contribution.enclosure;
            ARIADNE_TESTING_EXPECT_EQUAL(final.parameter_domain(), source_domain);
            ARIADNE_TESTING_EXPECT_EQUAL(final.variable_kinds(), scenario.initial.variable_kinds());
            ARIADNE_TESTING_PROVE(subset(cast_exact_interval(final.time_range()), ExactIntervalType(3.25_x, 3.25_x)));
            ARIADNE_TESTING_PROVE(subset(cast_exact_interval(final.state_function()[0u].range()),
                                         ExactIntervalType(0x1.fff8p-3_x, 0x1.0004p-2_x)));
            const Vector<FloatDPBounds> witness{FloatDPBounds(-0.625_x, dp), FloatDPBounds(0, dp)};
            ARIADNE_TESTING_PROVE(refines(FloatDPBounds(0.25_x, dp), final.state_function()(witness)[0u]));
            ARIADNE_TESTING_PROVE(refines(FloatDPBounds(0.875_x, dp), final.dwell_time_function()(witness)));
            // A source point that needs more than the certified duration
            // must not be admitted by extrapolating the composed state map.
            ARIADNE_TESTING_PROVE(final.continuous_set().reduced_domain()[0u].lower_bound() >= FloatDP(-0x1.80000000dbe70p-1_x, dp));
        }
        ARIADNE_TESTING_EXPECT_EQUAL(finals, 1u);
    }

    void test_grazing_whose_maximum_is_in_the_past() {
        LogVerbosityScope logging(100u);
        DiscreteLocation q(1);
        DiscreteEvent event("past maximum");
        RealVariable x("x"), y("y");
        RealSpace space({x, y});
        ContinuousTimeHybridAutomaton system;
        system.new_mode(q, {dot(x) = 1, dot(y) = 0});
        StepProbe probe(system);
        auto initial = probe.enclosure(HybridExactBox(q, space,
                                                      ExactBoxType({
                                                          {1.0_x, 1.25_x},
                                                          {0.5_x, 0.75_x}
        })));
        auto factory = probe.function_factory();
        auto dynamic = system.dynamic_function(q);
        FlowFunctionModel flow = probe._compute_integration_step(dynamic, cast_exact_box(initial.state_bounding_box()), Dyadic(0.5_x)).reach_models()[0];
        auto elapsed = factory.create_constant(initial.parameter_domain(), 0.5_x);
        auto final_set = initial;
        final_set.apply_parameter_evolve_step(flow, elapsed);
        List<HybridEnclosure> sets{final_set};
        TransitionData transition;
        transition.event = event;
        transition.event_kind = EventKind::INVARIANT;
        transition.guard_function = make_function(space, y - sqr(x));
        const auto critical = -factory.create_coordinate(flow.space_domain(), 0u);
        auto critical_bounds = initial.state_bounding_box();
        critical_bounds[0u] = UpperIntervalType(0, 0);
        const CrossingData crossing(GuardMaximumCertificate(critical,
                                                            factory.create_coordinate(flow.space_domain(), 1u).range(), critical_bounds,
                                                            flow.result_size()));
        apply_flow_guard(sets,
                         {initial, flow, transition, crossing, Semantics::UPPER, probe.function_factory()}, elapsed);
        // x only increases from x>=1, so y-x^2 stays strictly negative.
        ARIADNE_TESTING_EXPECT_EQUAL(sets.size(), 1u);
        ARIADNE_TESTING_PROVE(!definitely(sets[0].is_empty()));
        ARIADNE_TESTING_PROVE(definitely(sets[0].inside(HybridExactBox(q, space,
                                                                       ExactBoxType({
                                                                           {1.484375_x, 1.765625_x},
                                                                           {0.484375_x, 0.765625_x}
        })))));
    }
};

int main(int argc, char** argv) {
    ARIADNE_TESTING_SUITE("test_hybrid_step_contracts");
    ARIADNE_TESTING_ADD_TEST(TestHybridStepContracts, test_transverse_and_permissive_handlers_keep_distinct_time_maps);
    ARIADNE_TESTING_ADD_TEST(TestHybridStepContracts, test_impact_direction_and_source_candidate_elapsed_time);
    ARIADNE_TESTING_ADD_TEST(TestHybridStepContracts, test_native_event_description_reuses_shared_extraction);
    ARIADNE_TESTING_ADD_TEST(TestHybridStepContracts, test_native_progress_invariant_adapter_preserves_main);
    ARIADNE_TESTING_ADD_TEST(TestHybridStepContracts, test_initial_guard_activation_classifies_the_complete_source);
    ARIADNE_TESTING_ADD_TEST(TestHybridStepContracts, test_shared_source_guard_matches_continuous_activation);
    ARIADNE_TESTING_ADD_TEST(TestHybridStepContracts, test_shared_lower_invariant_and_blocker_certificates);
    ARIADNE_TESTING_ADD_TEST(TestHybridStepContracts, test_unresolved_geometry_preserves_upper_lower_rules);
    ARIADNE_TESTING_ADD_TEST(TestHybridStepContracts, test_grazing_split_keeps_primary_and_additional_branch_order);
    ARIADNE_TESTING_ADD_TEST(TestHybridStepContracts, test_full_steps_use_independent_endpoint_and_keep_hybrid_metadata);
    ARIADNE_TESTING_ADD_TEST(TestHybridStepContracts, test_coordinated_equation_full_and_shortened_steps);
    ARIADNE_TESTING_ADD_TEST(TestHybridStepContracts, test_coordinated_inclusion_full_steps);
    ARIADNE_TESTING_ADD_TEST(TestHybridStepContracts, test_interval_coordinated_inclusion_full_steps);
    ARIADNE_TESTING_ADD_TEST(TestHybridStepContracts, test_standalone_directional_inclusion_native_history);
    ARIADNE_TESTING_ADD_TEST(TestHybridStepContracts, test_directional_equation_native_history);
    ARIADNE_TESTING_ADD_TEST(TestHybridStepContracts, test_dynamic_directional_clocked_equation_without_parameters);
    ARIADNE_TESTING_ADD_TEST(TestHybridStepContracts, test_coordinated_mixed_mode_restarts);
    ARIADNE_TESTING_ADD_TEST(TestHybridStepContracts, test_directional_coordinated_mixed_mode_restarts);
    ARIADNE_TESTING_ADD_TEST(TestHybridStepContracts, test_coordinated_event_successors_restart_history);
    ARIADNE_TESTING_ADD_TEST(TestHybridStepContracts, test_shortened_steps_use_the_tube_at_the_stopping_time);
    ARIADNE_TESTING_ADD_TEST(TestHybridStepContracts, test_constrained_source_stays_inside_the_certified_composition_domain);
    ARIADNE_TESTING_ADD_TEST(TestHybridStepContracts, test_native_coordinated_multipatch_checkpoint_lifecycle);
    ARIADNE_TESTING_ADD_TEST(TestHybridStepContracts, test_multipatch_equation_windows_preserve_native_endpoint);
    ARIADNE_TESTING_ADD_TEST(TestHybridStepContracts, test_multipatch_equation_events_respect_prefix);
    ARIADNE_TESTING_ADD_TEST(TestHybridStepContracts, test_heterogeneous_equation_windows_enclose_all_numerical_uncertainty);
    ARIADNE_TESTING_ADD_TEST(TestHybridStepContracts, test_multipatch_clock_creep_restarts_at_actual_checkpoint);
    ARIADNE_TESTING_ADD_TEST(TestHybridStepContracts, test_unsupported_step_shapes_are_rejected_before_publication);
    ARIADNE_TESTING_ADD_TEST(TestHybridStepContracts, test_constant_and_decreasing_guard_steps);
    ARIADNE_TESTING_ADD_TEST(TestHybridStepContracts, test_invariant_rejects_initial_jump_and_empty_source);
    ARIADNE_TESTING_ADD_TEST(TestHybridStepContracts, test_timing_straddles_final_time_without_unwinding);
    ARIADNE_TESTING_ADD_TEST(TestHybridStepContracts, test_rejected_step_and_guard_inputs);
    ARIADNE_TESTING_ADD_TEST(TestHybridStepContracts, test_grazing_whose_maximum_is_in_the_past);
    ARIADNE_TESTING_ADD_TEST(TestHybridStepContracts, test_clocked_equation_crossing_chart_reuses_original_geometry);
    ARIADNE_TESTING_ADD_TEST(TestHybridStepContracts, test_clocked_timing_preserves_original_horizon_creep_and_unwind);
    ARIADNE_TESTING_ADD_TEST(TestHybridStepContracts, test_bounded_reach_preserves_dwell_and_explicit_argument_chart);
    ARIADNE_TESTING_ADD_TEST(TestHybridStepContracts, test_reported_endpoint_keeps_its_own_unbounded_continuation);
    ARIADNE_TESTING_ADD_TEST(TestHybridStepContracts, test_horizon_publication_keeps_closed_reach_endpoint);
    ARIADNE_TESTING_ADD_TEST(TestHybridStepContracts, test_horizon_publication_records_nondyadic_target);
    ARIADNE_TESTING_ADD_TEST(TestHybridStepContracts, test_horizon_publication_keeps_correlated_arrival_constraints);
    ARIADNE_TESTING_ADD_TEST(TestHybridStepContracts, test_outer_horizon_section_preserves_clock_cancellation_and_feasibility);
    return Ariadne::Testing::run_logging_suite(ariadne_test_suite, argc, argv);
}
