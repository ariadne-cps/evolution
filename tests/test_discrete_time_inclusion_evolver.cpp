/***************************************************************************
 *            test_discrete_time_inclusion_evolver.cpp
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

/** @file tests/test_discrete_time_inclusion_evolver.cpp
 *  @brief Validated UPPER and LOWER propagation of independent input boxes.
 */

#include <memory>
#include <stdexcept>
#include <utility>
#include <vector>

#include "evolution/discrete_time_inclusion_evolver.hpp"
#include "evolution/discrete_trajectory_evidence.hpp"
#include "logging/test_runner.hpp"
#include "system/difference_algebraic_inclusion.hpp"

#include "ariadne-testing.hpp"

using namespace Ariadne;

class TestDiscreteTimeInclusionEvolver : public Ariadne::Testing::ContextFixture {
  public:
    using ContextFixture::ContextFixture;

    Void test_genealogical_execution() {
        const RealVariable x("x"), u("u");
        const DifferenceAlgebraicInclusion inclusion(
            List<PrimedRealAssignment>{next(x) = x + u},
            RealVariablesBox({-1 <= u <= 1}));
        DiscreteTimeInclusionEvolver evolver(inclusion);
        const auto initial = evolver.enclosure(ExactBoxType({
            {0.0_x, 0.0_x}
        }));
        using Bounds = std::vector<std::pair<double, double>>;
        const auto check_collection = [&](const auto& collection, const Bounds& expected) {
            ARIADNE_TESTING_REQUIRE(collection.size() == expected.size());
            for (std::size_t i = 0u; i != expected.size(); ++i) {
                const auto box = collection[i].euclidean_set().bounding_box();
                ARIADNE_TESTING_EXPECT_WITHIN(box[0u].lower_bound().raw().get_d(), expected[i].first, 1e-12);
                ARIADNE_TESTING_EXPECT_WITHIN(box[0u].upper_bound().raw().get_d(), expected[i].second, 1e-12);
            }
        };
        for (const auto semantics: {Semantics::UPPER, Semantics::LOWER}) {
            const auto run = evolver.evolution_history(initial, Integer(2), semantics);
            const auto root = run.history.root().value();
            const auto& entries = run.history.object(root).entries;
            ARIADNE_TESTING_REQUIRE(entries.size() == 3u);
            ARIADNE_TESTING_PROVE(run.history.children(root).empty());
            ARIADNE_TESTING_PROVE(run.history.metadata(root).complete());
            for (std::size_t i = 0u; i != entries.size(); ++i) {
                ARIADNE_TESTING_EXPECT_EQUAL(entries[i].work.enclosure.number_of_parameters(), i + 1u);
                for (std::size_t j = 1u; j <= i; ++j) {
                    ARIADNE_TESTING_PROVE(entries[i].work.enclosure.variable_kinds()[j] == EnclosureVariableKind::INPUT);
                }
                ARIADNE_TESTING_REQUIRE(entries[i].result.has_value());
                ARIADNE_TESTING_REQUIRE(entries[i].result->contribution_tick.has_value());
                const Integer expected_tick(static_cast<int>(i == 2u ? i : i + 1u));
                ARIADNE_TESTING_EXPECT_EQUAL(*entries[i].result->contribution_tick, expected_tick);
                if (i != 0u) {
                    ARIADNE_TESTING_REQUIRE(entries[i].origin.has_value());
                    ARIADNE_TESTING_EXPECT_EQUAL(entries[i].origin->entry, i - 1u);
                }
            }
            for (std::size_t i = 0u; i != 2u; ++i) {
                ARIADNE_TESTING_REQUIRE(entries[i].result->successors.size() == 1u);
                ARIADNE_TESTING_PROVE(entries[i].result->successors.front() == (EvolutionCheckpointId{root, i + 1u}));
            }
            ARIADNE_TESTING_PROVE(entries[2u].result->successors.empty());
            ARIADNE_TESTING_PROVE(entries[2u].result->kind == DiscreteEvolutionStepKind::HORIZON);
            const auto projected = run.project_orbit();
            ARIADNE_TESTING_PROVE(projected.semantics() == semantics);
            ARIADNE_TESTING_PROVE(projected.time_domain_type() == TimeDomainType::DISCRETE);
            ARIADNE_TESTING_PROVE(!projected.has_history());
            // x[0]=0, x[n+1]=x[n]+u[n], independent u[n] in [-1,1].
            check_collection(projected.reach(), {
                                                    {-1.0, 1.0},
                                                    {-2.0, 2.0}
            });
            check_collection(projected.intermediate(), {
                                                           {-1.0, 1.0},
                                                           {-2.0, 2.0}
            });
            check_collection(projected.final(), {
                                                    {-2.0, 2.0}
            });
            ARIADNE_TESTING_REQUIRE(projected.final().size() == 1u);
            const auto extent = projected.final()[0u].euclidean_set().bounding_box()[0u];
            ARIADNE_TESTING_PROVE(extent.lower_bound().raw().get_d() <= -2.0);
            ARIADNE_TESTING_PROVE(extent.upper_bound().raw().get_d() >= 2.0);
        }

        // A wide source remains one enclosure, retaining the full independent input box.
        evolver.configuration().set_maximum_enclosure_radius(0.75);
        const auto wide = evolver.enclosure(ExactBoxType({
            {-1.0_x, 1.0_x}
        }));
        const auto run_wide = evolver.evolution_history(wide, Integer(1), Semantics::UPPER);
        const auto root_wide = run_wide.history.root().value();
        ARIADNE_TESTING_PROVE(run_wide.history.children(root_wide).empty());
        const auto& path = run_wide.history.object(root_wide).entries;
        ARIADNE_TESTING_REQUIRE(path.size() == 2u);
        ARIADNE_TESTING_EXPECT_EQUAL(path[0u].work.enclosure.number_of_parameters(), 1u);
        ARIADNE_TESTING_EXPECT_EQUAL(path[1u].work.enclosure.number_of_parameters(), 2u);
        ARIADNE_TESTING_PROVE(path[1u].work.enclosure.variable_kinds()[1u] == EnclosureVariableKind::INPUT);
        const auto projected = run_wide.project_orbit();
        const Bounds expected{
            {-2.0, 2.0}
        };
        check_collection(projected.reach(), expected);
        check_collection(projected.intermediate(), expected);
        check_collection(projected.final(), expected);

        evolver.configuration().set_initial_subdivision_depth(1u);
        const auto partitioned = evolver.evolution_history(wide, Integer(1), Semantics::UPPER);
        const auto partition_root = partitioned.history.root().value();
        const auto children = partitioned.history.children(partition_root);
        ARIADNE_TESTING_REQUIRE(children.size() == 2u);
        for (const auto child: children) {
            ARIADNE_TESTING_PROVE(partitioned.history.children(child).empty());
            const auto& branch = partitioned.history.object(child).entries;
            ARIADNE_TESTING_REQUIRE(branch.size() == 2u);
            ARIADNE_TESTING_EXPECT_EQUAL(branch[0u].work.enclosure.number_of_parameters(), 1u);
            ARIADNE_TESTING_EXPECT_EQUAL(branch[1u].work.enclosure.number_of_parameters(), 2u);
            ARIADNE_TESTING_PROVE(branch[1u].work.enclosure.variable_kinds()[1u] == EnclosureVariableKind::INPUT);
        }
        const auto pieces = partitioned.project_orbit();
        check_collection(pieces.final(), {
                                             {-2.0, 1.0},
                                             {-1.0, 2.0}
        });
        // Both initial halves of this exact box are admissible LOWER sources.
        const auto lower_partitioned = evolver.evolution_history(wide, Integer(1), Semantics::LOWER);
        const auto lower_root = lower_partitioned.history.root().value();
        ARIADNE_TESTING_EXPECT_EQUAL(lower_partitioned.history.children(lower_root).size(), 2u);
        check_collection(lower_partitioned.project_orbit().final(), {
                                                                        {-2.0, 1.0},
                                                                        {-1.0, 2.0}
        });
    }

    Void test_discrete_inclusion_horizon_evidence() {
        const RealVariable x("x"), u("u");
        const DifferenceAlgebraicInclusion inclusion(
            List<PrimedRealAssignment>{next(x) = x + u},
            RealVariablesBox({-1 <= u <= 1}));
        DiscreteTimeInclusionEvolver evolver(inclusion);
        const auto initial = evolver.enclosure(ExactBoxType({
            {0.0_x, 0.0_x}
        }));
        const auto upper = evolver.evolution_history(initial, Integer(3), Semantics::UPPER);
        ARIADNE_TESTING_PROVE(upper.semantics == Semantics::UPPER);
        ARIADNE_TESTING_PROVE(upper.project_orbit().semantics() == Semantics::UPPER);
        const auto upper_evidence = discrete_horizon_evidence(upper, Integer(3));
        ARIADNE_TESTING_PROVE(upper_evidence.upper_coverage_under_source_contract);
        const auto lower = evolver.evolution_history(initial, Integer(3), Semantics::LOWER);
        ARIADNE_TESTING_PROVE(lower.semantics == Semantics::LOWER);
        ARIADNE_TESTING_PROVE(lower.project_orbit().semantics() == Semantics::LOWER);
        const auto lower_evidence = discrete_horizon_evidence(lower, Integer(3));
        ARIADNE_TESTING_PROVE(!lower_evidence.upper_coverage_under_source_contract);
        ARIADNE_TESTING_REQUIRE(lower_evidence.lower_candidates.size() == 1u);
        const auto& candidate = lower_evidence.lower_candidates.front();
        const auto& path = lower.history.object(candidate.seed.trajectory).entries;
        ARIADNE_TESTING_REQUIRE(path.size() == 4u);
        for (std::size_t i = 0u; i != path.size(); ++i)
            ARIADNE_TESTING_EXPECT_EQUAL(path[i].work.enclosure.number_of_parameters(), 1u + i);
        ARIADNE_TESTING_EXPECT_EQUAL(candidate.terminal.entry, 3u);
    }

    Void test_common_input_history_witness() {
        const RealVariable x("x"), u("u"), a("a");
        const DifferenceAlgebraicInclusion inclusion(
            List<PrimedRealAssignment>{next(x) = x + u},
            List<RealAssignment>{let(a) = x + u},
            RealVariablesBox({-1 <= u <= 1}));
        DiscreteTimeInclusionEvolver evolver(inclusion);
        const auto initial = evolver.enclosure(ExactBoxType({
            {0.0_x, 0.0_x}
        }));
        const auto run = evolver.evolution_history(initial, Integer(2), Semantics::LOWER);
        const auto evidence = discrete_horizon_evidence(run, Integer(2));
        ARIADNE_TESTING_REQUIRE(evidence.lower_candidates.size() == 1u);
        const auto candidate = evidence.lower_candidates.front();
        // x0=0, u0=1/2, u1=-1/4, u2=3/4.
        const ExactBoxType parameters({
            {  0.0_x,   0.0_x},
            {  0.5_x,   0.5_x},
            {-0.25_x, -0.25_x},
            { 0.75_x,  0.75_x}
        });
        const auto boxes = discrete_witness_parameter_boxes(run, Integer(2), candidate, parameters);
        ARIADNE_TESTING_REQUIRE(boxes.has_value() && boxes->size() == 3u);
        for (SizeType i = 0u; i != boxes->size(); ++i)
            ARIADNE_TESTING_EXPECT_EQUAL(boxes->at(i).dimension(), 2u + i);
        const auto state = EffectiveScalarMultivariateFunction::coordinate(1u, 0u);
        const auto auxiliary = EffectiveScalarMultivariateFunction::coordinate(2u, 1u);
        const auto states = discrete_witness_ranges(run, Integer(2), candidate, parameters, state);
        const auto outputs = discrete_witness_ranges(run, Integer(2), candidate, parameters, auxiliary,
                                                     EnclosureFunctionArguments::STATE_AUXILIARY);
        ARIADNE_TESTING_REQUIRE(states.has_value() && outputs.has_value());
        const double expected_state[] = {0.0, 0.5, 0.25};
        const double expected_aux[] = {0.5, 0.25, 1.0};
        for (SizeType i = 0u; i != 3u; ++i) {
            ARIADNE_TESTING_EXPECT_WITHIN(states->at(i).lower_bound().raw().get_d(), expected_state[i], 1e-12);
            ARIADNE_TESTING_EXPECT_WITHIN(states->at(i).upper_bound().raw().get_d(), expected_state[i], 1e-12);
            ARIADNE_TESTING_EXPECT_WITHIN(outputs->at(i).lower_bound().raw().get_d(), expected_aux[i], 1e-12);
            ARIADNE_TESTING_EXPECT_WITHIN(outputs->at(i).upper_bound().raw().get_d(), expected_aux[i], 1e-12);
        }
        auto invalid = parameters;
        invalid[2u] = ExactIntervalType(2, 2);
        ARIADNE_TESTING_PROVE(!discrete_witness_parameter_boxes(run, Integer(2), candidate, invalid));
    }

    Void test_upper_recombination_preserves_input_image() {
        const RealVariable x("x"), u("u"), a("a");
        const DifferenceAlgebraicInclusion inclusion(
            List<PrimedRealAssignment>{next(x) = x + u},
            RealVariablesBox({-1 <= u <= 1}));
        DiscreteTimeInclusionEvolver evolver(inclusion);
        const auto initial = evolver.enclosure(ExactBoxType({
            {-1.0_x, 1.0_x}
        }));
        evolver.configuration().set_initial_subdivision_depth(1u);
        evolver.configuration().set_recombination_group_size(2u);
        const auto merged = evolver.orbit(initial, Integer(2), Semantics::UPPER);
        const auto view = merged.history().genealogy();
        ARIADNE_TESTING_REQUIRE(view.has_value());
        view->validate_structure();
        ARIADNE_TESTING_REQUIRE(merged.final().size() == 1u);
        const auto bounds = merged.final()[0u].euclidean_set().bounding_box()[0u];
        ARIADNE_TESTING_PROVE(bounds.lower_bound().raw().get_d() <= -3.0);
        ARIADNE_TESTING_PROVE(bounds.upper_bound().raw().get_d() >= 3.0);

        // The current reference recombiner does not preserve the current
        // physical input map jointly with state for STATE_INPUTS auxiliaries.
        const DifferenceAlgebraicInclusion with_auxiliary(
            List<PrimedRealAssignment>{next(x) = x + a},
            List<RealAssignment>{let(a) = x + u},
            RealVariablesBox({-1 <= u <= 1}));
        DiscreteTimeInclusionEvolver auxiliary_evolver(with_auxiliary);
        auxiliary_evolver.configuration().set_initial_subdivision_depth(1u);
        const auto seed = auxiliary_evolver.enclosure(ExactBoxType({
            {-1.0_x, 1.0_x}
        }));
        const auto separate = auxiliary_evolver.orbit(seed, Integer(2), Semantics::UPPER);
        auxiliary_evolver.configuration().set_recombination_group_size(2u);
        const auto unsupported = auxiliary_evolver.orbit(seed, Integer(2), Semantics::UPPER);
        ARIADNE_TESTING_REQUIRE(unsupported.final().size() == separate.final().size());
        ARIADNE_TESTING_EXPECT_EQUAL(unsupported.final().size(), 2u);
        const auto unsupported_view = unsupported.history().genealogy();
        ARIADNE_TESTING_REQUIRE(unsupported_view.has_value());
        unsupported_view->validate_structure();
        unsupported_view->visit_edges([&](const GenealogyEdge& edge) {
            ARIADNE_TESTING_PROVE(edge.operation != GenealogyOperation::RECOMBINATION);
        });
        for (std::size_t i = 0u; i != unsupported.final().size(); ++i) {
            const auto& final = unsupported.final()[i];
            const auto& reference = separate.final()[i];
            ARIADNE_TESTING_EXPECT_EQUAL(final.number_of_parameters(), reference.number_of_parameters());
            ARIADNE_TESTING_EXPECT_EQUAL(final.auxiliary_arguments(), EnclosureFunctionArguments::STATE_INPUTS);
            const auto actual_range = final.auxiliary_function()[0u].range();
            const auto reference_range = reference.auxiliary_function()[0u].range();
            ARIADNE_TESTING_PROVE(same(actual_range, reference_range));
        }
    }

    Void test_full_box_each_tick_and_copy() {
        const RealVariable x("x"), u("u");
        const DifferenceAlgebraicInclusion inclusion(
            List<PrimedRealAssignment>{next(x) = x + u},
            RealVariablesBox({-1 <= u <= 1}));
        DiscreteTimeInclusionEvolver evolver(inclusion);
        const auto initial = evolver.enclosure(ExactBoxType({
            {0.0_x, 0.0_x}
        }));

        const auto zero = evolver.orbit(initial, Integer(0), Semantics::UPPER);
        ARIADNE_TESTING_EXPECT_EQUAL(zero.final().size(), 1u);
        ARIADNE_TESTING_EXPECT_EQUAL(zero.reach().size(), 0u);

        const auto result = evolver.orbit(initial, Integer(2), Semantics::UPPER);
        ARIADNE_TESTING_EXPECT_EQUAL(result.final().size(), 1u);
        ARIADNE_TESTING_EXPECT_EQUAL(result.reach().size(), 2u);
        ARIADNE_TESTING_EXPECT_EQUAL(result.intermediate().size(), 2u);
        ARIADNE_TESTING_EXPECT_EQUAL(result.final()[0u].number_of_parameters(), 3u);
        ARIADNE_TESTING_EXPECT_EQUAL(result.final()[0u].variable_kinds()[1u],
                                     EnclosureVariableKind::INPUT);
        ARIADNE_TESTING_EXPECT_EQUAL(result.final()[0u].variable_kinds()[2u],
                                     EnclosureVariableKind::INPUT);
        const auto extent = result.final()[0u].euclidean_set().bounding_box()[0u];
        // The independent input choices (+1,+1) and (-1,-1) must both be covered.
        ARIADNE_TESTING_PROVE(extent.lower_bound().raw().get_d() <= -2.0);
        ARIADNE_TESTING_PROVE(extent.upper_bound().raw().get_d() >= 2.0);
        ARIADNE_TESTING_EXPECT_EQUAL(initial.number_of_parameters(), 1u);

        // LOWER also applies the map to the entire set of possible inputs,
        // adding one full independent input axis at every tick.
        const auto lower = evolver.orbit(initial, Integer(2), Semantics::LOWER);
        ARIADNE_TESTING_REQUIRE(lower.final().size() == 1u);
        ARIADNE_TESTING_EXPECT_EQUAL(lower.reach().size(), 2u);
        ARIADNE_TESTING_EXPECT_EQUAL(lower.final()[0u].number_of_parameters(), 3u);
        ARIADNE_TESTING_EXPECT_EQUAL(
            lower.final()[0u].euclidean_set().number_of_constraints(), 0u);
        const auto& lower_domains = lower.final()[0u].parameter_domain();
        for (SizeType i = 1u; i != 3u; ++i) {
            ARIADNE_TESTING_EXPECT_EQUAL(lower.final()[0u].variable_kinds()[i],
                                         EnclosureVariableKind::INPUT);
            ARIADNE_TESTING_PROVE(
                lower_domains[i].lower_bound().raw().get_d() <= -1.0);
            ARIADNE_TESTING_PROVE(
                lower_domains[i].upper_bound().raw().get_d() >= 1.0);
        }
        const auto lower_extent = lower.final()[0u].euclidean_set().bounding_box()[0u];
        ARIADNE_TESTING_PROVE(lower_extent.lower_bound().raw().get_d() <= -2.0);
        ARIADNE_TESTING_PROVE(lower_extent.upper_bound().raw().get_d() >= 2.0);

        std::unique_ptr<DiscreteTimeInclusionEvolver> copy(evolver.clone());
        copy->configuration().set_enable_premature_termination(true);
        ARIADNE_TESTING_PROVE(!evolver.configuration().enable_premature_termination());
        ARIADNE_TESTING_EXPECT_EQUAL(copy->system().state_space(), RealSpace({x}));
    }

    Void test_constrained_multidimensional_inputs_preserve_history() {
        const RealVariable x("x"), u("u"), v("v");
        const DifferenceAlgebraicInclusion inclusion(
            List<PrimedRealAssignment>{next(x) = x + u + v},
            RealVariablesBox({-1 <= u <= 1, 0 <= v <= 2}));
        DiscreteTimeInclusionEvolver evolver(inclusion);
        const auto identity = EffectiveVectorMultivariateFunction::identity(1u);
        const auto coordinate = identity[0u];
        auto initial = evolver.enclosure(ExactBoxType({
            {-1.0_x, 1.0_x}
        }));
        initial.new_positive_state_constraint(coordinate - Real(1 / 4_q));
        initial.new_negative_state_constraint(coordinate - Real(1 / 2_q));

        const auto result = evolver.orbit(initial, Integer(2), Semantics::UPPER);
        ARIADNE_TESTING_EXPECT_EQUAL(result.final().size(), 1u);
        ARIADNE_TESTING_EXPECT_EQUAL(result.final()[0u].number_of_parameters(), 5u);
        ARIADNE_TESTING_EXPECT_EQUAL(result.final()[0u].euclidean_set().number_of_constraints(), 2u);
        for (SizeType i = 1u; i != 5u; ++i)
            ARIADNE_TESTING_EXPECT_EQUAL(result.final()[0u].variable_kinds()[i],
                                         EnclosureVariableKind::INPUT);

        // A single feasible source x0=3/8 and distinct extreme input
        // sequences are represented by the same UPPER enclosure.
        // Both tick choices are free; no first-tick input is frozen.
        const auto bounds = result.final()[0u].euclidean_set().bounding_box()[0u];
        ARIADNE_TESTING_PROVE(bounds.lower_bound().raw().get_d() <= -1.625);
        ARIADNE_TESTING_PROVE(bounds.upper_bound().raw().get_d() >= 6.375);
        ARIADNE_TESTING_EXPECT_EQUAL(initial.number_of_parameters(), 1u);
        ARIADNE_TESTING_EXPECT_EQUAL(initial.euclidean_set().number_of_constraints(), 2u);

        // The two original state constraints survive LOWER too, without
        // inserting any input-equality constraints.
        const auto lower = evolver.orbit(initial, Integer(2), Semantics::LOWER);
        ARIADNE_TESTING_REQUIRE(lower.final().size() == 1u);
        ARIADNE_TESTING_EXPECT_EQUAL(lower.final()[0u].number_of_parameters(), 5u);
        ARIADNE_TESTING_EXPECT_EQUAL(
            lower.final()[0u].euclidean_set().number_of_constraints(), 2u);
        const auto lower_bounds = lower.final()[0u].euclidean_set().bounding_box()[0u];
        ARIADNE_TESTING_PROVE(lower_bounds.lower_bound().raw().get_d() <= -1.625);
        ARIADNE_TESTING_PROVE(lower_bounds.upper_bound().raw().get_d() >= 6.375);

        // The public validated interface must retain its own UPPER orbit.
        const DiscreteTimeInclusionEvolver::Interface& generic = evolver;
        const auto interface_result = generic.orbit(initial, Integer(1), Semantics::UPPER);
        ARIADNE_TESTING_PROVE(interface_result.has_history());
        ARIADNE_TESTING_EXPECT_EQUAL(interface_result.final().size(), 1u);
    }

    Void test_unsplit_upper_covers_full_input_image() {
        const RealVariable x("x"), u("u");
        const DifferenceAlgebraicInclusion inclusion(
            List<PrimedRealAssignment>{next(x) = x + u},
            RealVariablesBox({-1 <= u <= 1}));
        DiscreteTimeInclusionEvolver evolver(inclusion);
        evolver.configuration().set_maximum_enclosure_radius(0.75);
        const auto initial = evolver.enclosure(ExactBoxType({
            {-1.0_x, 1.0_x}
        }));
        const auto result = evolver.orbit(initial, Integer(1), Semantics::UPPER);
        ARIADNE_TESTING_EXPECT_EQUAL(result.final().size(), 1u);
        bool covers_negative = false;
        bool covers_positive = false;
        for (const auto& leaf: result.final()) {
            const auto extent = leaf.euclidean_set().bounding_box()[0u];
            covers_negative = covers_negative ||
                              extent.lower_bound().raw().get_d() <= -2.0;
            covers_positive = covers_positive ||
                              extent.upper_bound().raw().get_d() >= 2.0;
        }
        ARIADNE_TESTING_PROVE(covers_negative);
        ARIADNE_TESTING_PROVE(covers_positive);
        // LOWER also preserves the whole source enclosure.
        const auto lower = evolver.orbit(initial, Integer(1), Semantics::LOWER);
        ARIADNE_TESTING_REQUIRE(lower.final().size() == 1u);
        const auto lower_bounds = lower.final()[0u].euclidean_set().bounding_box()[0u];
        ARIADNE_TESTING_PROVE(lower_bounds.lower_bound().raw().get_d() <= -2.0);
        ARIADNE_TESTING_PROVE(lower_bounds.upper_bound().raw().get_d() >= 2.0);
        ARIADNE_TESTING_EXPECT_EQUAL(
            lower.final()[0u].euclidean_set().number_of_constraints(), 0u);
        ARIADNE_TESTING_EXPECT_EQUAL(initial.number_of_parameters(), 1u);

        evolver.configuration().set_enable_premature_termination(true);
        const auto stopped = evolver.orbit(initial, Integer(1), Semantics::LOWER);
        ARIADNE_TESTING_EXPECT_EQUAL(stopped.final().size(), 0u);
        ARIADNE_TESTING_EXPECT_EQUAL(stopped.reach().size(), 0u);
        ARIADNE_TESTING_EXPECT_EQUAL(stopped.intermediate().size(), 0u);
        evolver.configuration().set_enable_premature_termination(false);
    }

    Void test_input_dependent_auxiliary_and_fresh_tick_inputs() {
        const RealVariable x("x"), u("u"), a("a");
        const DifferenceAlgebraicInclusion inclusion(
            List<PrimedRealAssignment>{next(x) = x + a},
            List<RealAssignment>{let(a) = x + u},
            RealVariablesBox({-1 <= u <= 1}));
        DiscreteTimeInclusionEvolver evolver(inclusion);
        const auto initial = evolver.enclosure(ExactBoxType({
            {0.0_x, 0.0_x}
        }));

        // u[0] is a free coordinate already at horizon zero: a[0]=u[0].
        const auto zero = evolver.orbit(initial, Integer(0), Semantics::UPPER);
        ARIADNE_TESTING_EXPECT_EQUAL(zero.initial().number_of_parameters(), 2u);
        ARIADNE_TESTING_EXPECT_EQUAL(zero.initial().auxiliary_space(), RealSpace({a}));
        ARIADNE_TESTING_EXPECT_EQUAL(zero.initial().auxiliary_arguments(),
                                     EnclosureFunctionArguments::STATE_INPUTS);
        ARIADNE_TESTING_EXPECT_EQUAL(zero.initial().variable_kinds()[1u],
                                     EnclosureVariableKind::INPUT);
        const auto zero_aux = zero.initial().auxiliary_function()[0u].range();
        ARIADNE_TESTING_PROVE(zero_aux.lower_bound().raw().get_d() <= -1.0);
        ARIADNE_TESTING_PROVE(zero_aux.upper_bound().raw().get_d() >= 1.0);

        // x[1]=u[0], x[2]=2*u[0]+u[1] and a[2]=x[2]+u[2].
        // The three inputs are universally quantified independently.
        const auto evolved = evolver.orbit(initial, Integer(2), Semantics::UPPER);
        ARIADNE_TESTING_EXPECT_EQUAL(evolved.final().size(), 1u);
        ARIADNE_TESTING_EXPECT_EQUAL(evolved.final()[0u].number_of_parameters(), 4u);
        ARIADNE_TESTING_EXPECT_EQUAL(evolved.final()[0u].auxiliary_space(), RealSpace({a}));
        for (SizeType i = 1u; i != 4u; ++i)
            ARIADNE_TESTING_EXPECT_EQUAL(evolved.final()[0u].variable_kinds()[i],
                                         EnclosureVariableKind::INPUT);
        const auto bounds = evolved.final()[0u].euclidean_set().bounding_box()[0u];
        ARIADNE_TESTING_PROVE(bounds.lower_bound().raw().get_d() <= -3.0);
        ARIADNE_TESTING_PROVE(bounds.upper_bound().raw().get_d() >= 3.0);
        const auto aux = evolved.final()[0u].auxiliary_function();
        const auto current_input = evolved.final()[0u].configuration().function_factory().create_coordinate(evolved.final()[0u].parameter_domain(), 3u);
        const auto relation = aux[0u] - evolved.final()[0u].state_function()[0u] - current_input;
        const auto error = relation.range();
        ARIADNE_TESTING_PROVE(error.lower_bound().raw().get_d() >= -1e-6);
        ARIADNE_TESTING_PROVE(error.upper_bound().raw().get_d() <= 1e-6);
        ARIADNE_TESTING_EXPECT_EQUAL(initial.number_of_parameters(), 1u);

        // The arrival input of the auxiliary mapping is fresh for LOWER
        // as well, and still ranges over its *whole* declared interval.
        const auto lower = evolver.orbit(initial, Integer(2), Semantics::LOWER);
        ARIADNE_TESTING_REQUIRE(lower.final().size() == 1u);
        ARIADNE_TESTING_EXPECT_EQUAL(lower.final()[0u].number_of_parameters(), 4u);
        ARIADNE_TESTING_EXPECT_EQUAL(
            lower.final()[0u].euclidean_set().number_of_constraints(), 0u);
        ARIADNE_TESTING_EXPECT_EQUAL(lower.final()[0u].auxiliary_space(), RealSpace({a}));
        const auto lower_state = lower.final()[0u].euclidean_set().bounding_box()[0u];
        ARIADNE_TESTING_PROVE(lower_state.lower_bound().raw().get_d() <= -3.0);
        ARIADNE_TESTING_PROVE(lower_state.upper_bound().raw().get_d() >= 3.0);
        const auto lower_input = lower.final()[0u].parameter_domain()[3u];
        ARIADNE_TESTING_PROVE(lower_input.lower_bound().raw().get_d() <= -1.0);
        ARIADNE_TESTING_PROVE(lower_input.upper_bound().raw().get_d() >= 1.0);
        const auto lower_auxiliary = lower.final()[0u].auxiliary_function();
        const auto lower_current_input = lower.final()[0u].configuration().function_factory().create_coordinate(lower.final()[0u].parameter_domain(), 3u);
        const auto lower_relation =
            lower_auxiliary[0u] - lower.final()[0u].state_function()[0u] - lower_current_input;
        const auto lower_error = lower_relation.range();
        ARIADNE_TESTING_PROVE(lower_error.lower_bound().raw().get_d() >= -1e-6);
        ARIADNE_TESTING_PROVE(lower_error.upper_bound().raw().get_d() <= 1e-6);

        // Reuse the last full current-input box without silently resampling
        // a[2]; progression consumes u[2] and allocates a new u[3].
        const auto resumed = evolver.orbit(evolved.final()[0u], Integer(1),
                                           Semantics::UPPER);
        ARIADNE_TESTING_EXPECT_EQUAL(resumed.final().size(), 1u);
        ARIADNE_TESTING_EXPECT_EQUAL(resumed.final()[0u].number_of_parameters(), 5u);
        ARIADNE_TESTING_EXPECT_EQUAL(resumed.final()[0u].auxiliary_space(), RealSpace({a}));
        ARIADNE_TESTING_EXPECT_EQUAL(resumed.final()[0u].variable_kinds()[4u],
                                     EnclosureVariableKind::INPUT);
    }

    Void test_rejection_is_explicit_even_at_zero_horizon() {
        const RealVariable x("x"), y("y"), u("u"), a("a");
        const DifferenceAlgebraicInclusion inclusion(
            List<PrimedRealAssignment>{next(x) = x + u},
            RealVariablesBox({-1 <= u <= 1}));
        DiscreteTimeInclusionEvolver evolver(inclusion);
        const auto initial = evolver.enclosure(ExactBoxType({
            {0.0_x, 1.0_x}
        }));
        // Both semantics accept ordinary discrete inclusion evolution.
        const auto lower_zero = evolver.orbit(initial, Integer(0), Semantics::LOWER);
        ARIADNE_TESTING_EXPECT_EQUAL(lower_zero.final().size(), 1u);
        const auto lower_one = evolver.orbit(initial, Integer(1), Semantics::LOWER);
        ARIADNE_TESTING_EXPECT_EQUAL(lower_one.final().size(), 1u);
        ARIADNE_TESTING_EXPECT_EQUAL(
            lower_one.final()[0u].euclidean_set().number_of_constraints(), 0u);
        ARIADNE_TESTING_EXPECT_THROWS(std::invalid_argument,
                                      evolver.orbit(initial, Integer(-1), Semantics::UPPER));
        ARIADNE_TESTING_EXPECT_THROWS(std::invalid_argument,
                                      evolver.enclosure(ExactBoxType({
                                          {0.0_x, 1.0_x},
                                          {0.0_x, 1.0_x}
        })));
        const LabelledEnclosure wrong(ExactBoxType({
                                          {0.0_x, 1.0_x}
        }),
                                      RealSpace({y}),
                                      EnclosureConfiguration(evolver.function_factory()));
        ARIADNE_TESTING_EXPECT_THROWS(std::invalid_argument,
                                      evolver.orbit(wrong, Integer(0), Semantics::UPPER));

        const DifferenceAlgebraicInclusion auxiliaries(
            List<PrimedRealAssignment>{next(x) = x + a},
            List<RealAssignment>{let(a) = x + u},
            RealVariablesBox({-1 <= u <= 1}));
        DiscreteTimeInclusionEvolver supported(auxiliaries);
        const auto zero = supported.orbit(
            supported.enclosure(ExactBoxType({
                {0.0_x, 0.0_x}
        })),
            Integer(0), Semantics::UPPER);
        ARIADNE_TESTING_EXPECT_EQUAL(zero.initial().auxiliary_space(), RealSpace({a}));
        ARIADNE_TESTING_EXPECT_EQUAL(zero.initial().number_of_parameters(), 2u);
        const auto lower_auxiliary_zero = supported.orbit(
            supported.enclosure(ExactBoxType({
                {0.0_x, 0.0_x}
        })),
            Integer(0), Semantics::LOWER);
        ARIADNE_TESTING_EXPECT_EQUAL(lower_auxiliary_zero.final().size(), 1u);
        ARIADNE_TESTING_EXPECT_EQUAL(lower_auxiliary_zero.initial().auxiliary_space(), RealSpace({a}));
        ARIADNE_TESTING_EXPECT_EQUAL(lower_auxiliary_zero.initial().number_of_parameters(), 2u);
        ARIADNE_TESTING_EXPECT_EQUAL(
            lower_auxiliary_zero.initial().euclidean_set().number_of_constraints(), 0u);
        // Reuse the current-input binding on a resumed LOWER enclosure,
        // rather than imposing an unrelated no-resume limitation.
        const auto resumed = supported.orbit(
            lower_auxiliary_zero.final()[0u], Integer(1), Semantics::LOWER);
        ARIADNE_TESTING_EXPECT_EQUAL(resumed.final().size(), 1u);
        ARIADNE_TESTING_EXPECT_EQUAL(resumed.final()[0u].number_of_parameters(), 3u);
        ARIADNE_TESTING_EXPECT_EQUAL(
            resumed.final()[0u].euclidean_set().number_of_constraints(), 0u);
    }

    Void test_lower_public_entries_and_constrained_source() {
        const RealVariable x("x"), u("u");
        const DifferenceAlgebraicInclusion inclusion(
            List<PrimedRealAssignment>{next(x) = x * x + u},
            RealVariablesBox({-1 <= u <= 1}));
        DiscreteTimeInclusionEvolver evolver(inclusion);

        const RealExpressionBoundedConstraintSet constrained(
            {0 <= x <= 1}, {x >= 1 / 4_q, x <= 1 / 2_q});
        const auto lower = evolver.orbit(constrained, Integer(2), Semantics::LOWER);
        ARIADNE_TESTING_REQUIRE(lower.final().size() == 1u);
        ARIADNE_TESTING_EXPECT_EQUAL(lower.reach().size(), 2u);
        ARIADNE_TESTING_EXPECT_EQUAL(lower.intermediate().size(), 2u);
        ARIADNE_TESTING_EXPECT_EQUAL(lower.final()[0u].number_of_parameters(), 3u);
        ARIADNE_TESTING_EXPECT_EQUAL(
            lower.final()[0u].euclidean_set().number_of_constraints(), 2u);
        for (SizeType i = 1u; i != 3u; ++i) {
            ARIADNE_TESTING_EXPECT_EQUAL(lower.final()[0u].variable_kinds()[i],
                                         EnclosureVariableKind::INPUT);
            ARIADNE_TESTING_PROVE(subset(lower.final()[0u].parameter_domain()[i],
                                         inclusion.inputs()[0u]));
        }

        // The generic validated interface exposes the same LOWER contract.
        const DiscreteTimeInclusionEvolver::Interface& generic = evolver;
        const auto continued = generic.orbit(lower.final()[0u], Integer(1),
                                             Semantics::LOWER);
        ARIADNE_TESTING_REQUIRE(continued.final().size() == 1u);
        ARIADNE_TESTING_EXPECT_EQUAL(continued.final()[0u].number_of_parameters(), 4u);
        ARIADNE_TESTING_EXPECT_EQUAL(
            continued.final()[0u].euclidean_set().number_of_constraints(), 2u);
        ARIADNE_TESTING_EXPECT_EQUAL(continued.final()[0u].variable_kinds()[3u],
                                     EnclosureVariableKind::INPUT);

        // x[0]=1/2 and u[0]=u[1]=u[2]=0 is an exact admissible trajectory.
        // Its x[3]=1/256 witness must remain inside the propagated enclosure.
        const auto bounds = continued.final()[0u].euclidean_set().bounding_box()[0u];
        ARIADNE_TESTING_PROVE(bounds.lower_bound().raw().get_d() <= 1.0 / 256.0);
        ARIADNE_TESTING_PROVE(bounds.upper_bound().raw().get_d() >= 1.0 / 256.0);
    }
};

int main(int argc, const char* argv[]) {
    ARIADNE_TESTING_SUITE("test_discrete_time_inclusion_evolver");
    ARIADNE_TESTING_ADD_TEST(TestDiscreteTimeInclusionEvolver, test_genealogical_execution);
    ARIADNE_TESTING_ADD_TEST(TestDiscreteTimeInclusionEvolver, test_discrete_inclusion_horizon_evidence);
    ARIADNE_TESTING_ADD_TEST(TestDiscreteTimeInclusionEvolver, test_common_input_history_witness);
    ARIADNE_TESTING_ADD_TEST(TestDiscreteTimeInclusionEvolver, test_upper_recombination_preserves_input_image);
    ARIADNE_TESTING_ADD_TEST(TestDiscreteTimeInclusionEvolver, test_full_box_each_tick_and_copy);
    ARIADNE_TESTING_ADD_TEST(TestDiscreteTimeInclusionEvolver, test_constrained_multidimensional_inputs_preserve_history);
    ARIADNE_TESTING_ADD_TEST(TestDiscreteTimeInclusionEvolver, test_unsplit_upper_covers_full_input_image);
    ARIADNE_TESTING_ADD_TEST(TestDiscreteTimeInclusionEvolver, test_input_dependent_auxiliary_and_fresh_tick_inputs);
    ARIADNE_TESTING_ADD_TEST(TestDiscreteTimeInclusionEvolver, test_rejection_is_explicit_even_at_zero_horizon);
    ARIADNE_TESTING_ADD_TEST(TestDiscreteTimeInclusionEvolver, test_lower_public_entries_and_constrained_source);
    return Ariadne::Testing::run_logging_suite(ariadne_test_suite, argc, argv);
}
