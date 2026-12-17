/***************************************************************************
 *            benchmark_spre22.cpp
 *
 *  Copyright  2020  Luca Geretti
 *
 ****************************************************************************/

/*
 *  This file is part of Ariadne.
 *
 *  Ariadne is free software: you can redistribute it and/or modify
 *  it under the terms of the GNU General Public License as published by
 *  the Free Software Foundation, either version 3 of the License, or
 *  (at your option) any later version.
 *
 *  Ariadne is distributed in the hope that it will be useful,
 *  but WITHOUT ANY WARRANTY; without even the implied warranty of
 *  MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
 *  GNU General Public License for more details.
 *
 *  You should have received a copy of the GNU General Public License
 *  along with Ariadne.  If not, see <https://www.gnu.org/licenses/>.
 */

/** @file benchmarks/benchmark_spre22.cpp
 *  @brief ARCH SPRE22 splitting and recombination baseline with optional drawing.
 *  @details Model and safety predicates adapted from ariadne-cps/arch
 *  at 0b6fcf333ef4018bbca0092dea8e3a6abe0263f1, suite/nln/SPRE22.hpp.
 */

#include <algorithm>
#include <array>
#include <cfenv>
#include <utility>
#include <cmath>
#include <exception>
#include <fstream>
#include <iomanip>
#include <optional>
#include <sstream>
#include <stdexcept>
#include <string>
#include <vector>

#include "algebra/matrix.hpp"
#include "drawing/drawer.hpp"
#include "drawing/drawer_manager.hpp"
#include "evolution/hybrid_graphics.hpp"
#include "set/function_set.hpp"
#include "evolution/enclosure.hpp"
#include "evolution/hybrid_enclosure.hpp"
#include "evolution/enclosure_recombiner.hpp"
#include "evolution/hybrid_bounded_constraint_set.hpp"
#include "evolution/hybrid_constraint_set.hpp"
#include "evolution/hybrid_continuous_time_evolver.hpp"
#include "evolution/hybrid_evolution_tree.hpp"
#include "evolution/hybrid_orbit.hpp"
#include "evolution/hybrid_time.hpp"
#include "evolution/scalings.hpp"
#include "function/taylor_remainder_policy.hpp"
#include "integration/integrator.hpp"
#include "integration/validated_integration_request.hpp"
#include "integration/validated_integration_step.hpp"
#include "logging/logging.hpp"
#include "system/hybrid_automata.hpp"
#include "system/system_function.hpp"
#include "threading/floating_point_environment.hpp"
#include "threading/thread_manager.hpp"
#include "threading/threading_command_line_interface.hpp"
#include "threading/workload.hpp"

#include "ariadne-benchmarking.hpp"
#include "../src/evolution_time.hpp"

using namespace Ariadne;
namespace Bench = Ariadne::Benchmarking;
namespace {

template<class IS, class SYS, class SS> struct Problem {
    IS initial_set; SYS system; SS safe_set; };
template<class IS, class SYS, class SS> Problem<IS,SYS,SS> make_problem(IS initial_set, SYS system, SS safe_set) {
    return Problem<IS,SYS,SS>{initial_set,system,safe_set}; }

decltype(auto) make_space_rendezvous_problem() {

    // Differential variables
    TimeVariable t;
    RealVariable x("x");
    RealVariable y("y");
    RealVariable vx("vx");
    RealVariable vy("vy");
    // Algebraic variables
    RealVariable rc("rc");
    RealVariable ux("ux");
    RealVariable uy("uy");

    RealConstant mu("mu",3.986e14_dec*3600_dec);
    RealConstant r("r",42164000);
    RealConstant mc("mc",500);
    RealConstant n("n",sqrt(mu/pow(r,3)));

    Matrix<Real> K1({{-28.8287_dec, 0.1005_dec, -1449.9754_dec, 0.0046_dec},{-0.087_dec, -33.2562_dec, 0.00462_dec, -1451.5013_dec}});
    Matrix<Real> K2({{-288.0288_dec, 0.1312_dec, -9614.9898_dec, 0},{-0.1312_dec, -288, 0, -9614.9883_dec}});

    StringVariable spacecraft("spacecraft");
    StringConstant approaching("approaching");
    StringConstant rendezvous("rendezvous");
    StringConstant aborting("aborting");

    DiscreteEvent attempt("attempt");
    DiscreteEvent can_timeout("can_timeout");
    DiscreteEvent must_timeout("must_timeout");

    ContinuousTimeHybridAutomaton space_rendezvous("space_rendezvous");

    HybridBoundedConstraintSet initial_set(spacecraft|approaching,{-925<=x<=-875,-425<=y<=-375,0<=vx<=5,0<=vy<=5});

    HybridConstraintSet safe_set;
    safe_set.adjoin(spacecraft|rendezvous,{y>=x*tan(Ariadne::pi/6u),-y>=x*tan(Ariadne::pi/6u),sqrt(sqr(vx)+sqr(vy))<=3.3_dec});
    // In aborting, safety means staying outside the rendezvous keep-out box.
    // That disjunctive condition is checked directly on reach boxes below.

    auto rc_dyn = sqrt(sqr(r+x)+sqr(y));
    auto vx_dyn = sqr(n)*x+2*n*vy+mu/sqr(r)-mu/pow(r,3)*(r+x)+ux/mc;
    auto vy_dyn = sqr(n)*y-2*n*vx-mu/pow(rc,3)*y+uy/mc;

    space_rendezvous.new_mode(spacecraft|approaching, List<RealAssignment>{let(rc)=rc_dyn,
                                                       let(ux)=K1[0][0]*x+K1[0][1]*y+K1[0][2]*vx+K1[0][3]*vy,
                                                       let(uy)=K1[1][0]*x+K1[1][1]*y+K1[1][2]*vx+K1[1][3]*vy},
                                                      List<DottedRealAssignment>{dot(x)=vx, dot(y)=vy, dot(vx)=vx_dyn, dot(vy)=vy_dyn});
    space_rendezvous.new_mode(spacecraft|rendezvous, List<RealAssignment>{let(rc)=rc_dyn,
                                                      let(ux)=K2[0][0]*x+K2[0][1]*y+K2[0][2]*vx+K2[0][3]*vy,
                                                      let(uy)=K2[1][0]*x+K2[1][1]*y+K2[1][2]*vx+K2[1][3]*vy},
                                                     List<DottedRealAssignment>{dot(x)=vx, dot(y)=vy, dot(vx)=vx_dyn, dot(vy)=vy_dyn});
    space_rendezvous.new_mode(spacecraft|aborting, List<RealAssignment>{let(rc)=rc_dyn, let(ux)=0, let(uy)=0}, List<DottedRealAssignment>{dot(x)=vx, dot(y)=vy, dot(vx)=vx_dyn, dot(vy)=vy_dyn});

    space_rendezvous.new_transition(spacecraft|approaching,attempt,spacecraft|rendezvous, next({x,y,vx,vy})={x,y,vx,vy}, x>=-100, EventKind::URGENT);
    space_rendezvous.new_transition(spacecraft|approaching,can_timeout,spacecraft|aborting, next({x,y,vx,vy})={x,y,vx,vy}, t>=120, EventKind::PERMISSIVE);
    space_rendezvous.new_transition(spacecraft|rendezvous,can_timeout,spacecraft|aborting, next({x,y,vx,vy})={x,y,vx,vy}, t>=120, EventKind::PERMISSIVE);

    space_rendezvous.new_invariant(spacecraft|approaching, t<=150, must_timeout);
    space_rendezvous.new_invariant(spacecraft|rendezvous, t<=150, must_timeout);


    return make_problem(initial_set,space_rendezvous,safe_set);
}

SizeType check_space_rendezvous_properties(const HybridOrbit& orbit, const HybridConstraintSet& safe_set)
{
    LOGGING_SCOPE_CREATE;

    StringVariable spacecraft("spacecraft");
    StringConstant rendezvous("rendezvous");
    StringConstant aborting("aborting");

    RealVariable x("x"), y("y");
    const ExactIntervalType abort_keepout(-1, 1);

    const DiscreteLocation rendezvous_location(spacecraft|rendezvous);
    const DiscreteLocation aborting_location(spacecraft|aborting);
    const auto& reaches = orbit.reach();
    const SizeType count = reaches.size();
    const int rounding_mode = std::fegetround();

    std::vector<unsigned char> violations(count, 0u);
    std::vector<std::exception_ptr> errors(count);

    StaticWorkload<SizeType> workload([&](const SizeType& i) {
        try {
            ScopedRoundingMode rounding(rounding_mode);
            const auto& reach = reaches[i];
            const auto location = reach.location();
            Bool safe = true;

            if (location == rendezvous_location) {
                for (const auto& predicate : safe_set.continuous_set(location).constraints()) {
                    const RealExpression expression = indicator(predicate, Sign::NEGATIVE);

                    if (not definitely(reach.range_of(expression).upper_bound() <= 0)) {
                        safe = false;
                        break;
                    }
                }
            }
            else if (location == aborting_location) {
                safe = definitely(disjoint(reach.range_of(RealExpression(x)), abort_keepout))
                       or
                       definitely(disjoint(reach.range_of(RealExpression(y)), abort_keepout));
            }

            violations[i] = safe ? 0u : 1u;
        } catch (...) {
            errors[i] = std::current_exception();
        }
    });

    for (SizeType i = 0u; i < count; ++i)
        workload.append(i);

    workload.process();

    // Report violations in the original orbit order, outside worker threads.
    SizeType num_possible_violations = 0u;
    for (SizeType i = 0u; i < count; ++i) {
        if (errors[i])
            std::rethrow_exception(errors[i]);

        if (violations[i]) {
            ++num_possible_violations;
        }
    }

    return num_possible_violations;
}

struct Options {
    double duration = 200.0;
    unsigned events = 3u, samples = 1u;
    bool recombine = true, require_safe = false, require_recombination = false;
    std::string csv = "spre22.csv";
    bool compare_models = false, parallel_patches = true, arch_continuation = false, plot = false;
    unsigned partition_depth = 2u, bounding_depth = 0u;
    double fixed_step = 1.0 / 16.0;
};

List<ArgumentParser> argument_parsers(Options& options) {
    List<ArgumentParser> parsers;
    parsers.append(make_valued_argument_parser("d", "duration", "Time horizon (default: 200)",
        [&options](const String& value) -> VoidFunction {
            std::size_t used = 0u;
            const std::string input(value);
            const double n = std::stod(input, &used);
            if (used != input.size() || !std::isfinite(n) || n <= 0.0)
                throw std::invalid_argument("expected a finite positive duration");
            return [&options, n] { options.duration = n; };
        }));
    auto count = [&](const String& short_id, const String& name, const String& description,
                     unsigned& setting, bool allow_zero) {
        parsers.append(make_valued_argument_parser(short_id, name, description,
            [&setting, allow_zero](const String& value) -> VoidFunction {
                const auto n = Bench::parse_unsigned<unsigned>(value);
                if (!allow_zero && n == 0u)
                    throw std::invalid_argument("expected a positive count");
                return [&setting, n] { setting = n; };
            }));
    };
    count("e", "events", "Maximum discrete events (default: 3)", options.events, true);
    count("n", "samples", "Measured runs (default: 1)", options.samples, false);
    count("", "partition-depth", "Comparison: bisection levels, alternating x/y (default: 2)", options.partition_depth, true);
    count("", "bounding-depth", "Comparison: maximum physical bisection depth after a shortened bound (default: 0)", options.bounding_depth, true);
    parsers.append(make_valued_argument_parser("", "fixed-step", "Comparison: prescribed step or ARCH continuation observation window (default: 0.0625)",
        [&options](const String& value) -> VoidFunction {
            std::size_t used = 0u;
            const std::string input(value);
            const double n = std::stod(input, &used);
            if (used != input.size() || !std::isfinite(n) || n <= 0.0)
                throw std::invalid_argument("expected a finite positive fixed step");
            return [&options, n] { options.fixed_step = n; };
        }));
    auto flag = [&](const String& name, const String& description, bool& setting) {
        parsers.append(make_valued_argument_parser("", name, description,
            [&setting](const String& value) -> VoidFunction {
                const unsigned n = Bench::parse_unsigned<unsigned>(value);
                if (n > 1u)
                    throw std::invalid_argument("expected 0 or 1");
                return [&setting, n] { setting = n == 1u; };
            }));
    };
    flag("compare-models", "Compare autonomous and shared-model approaching evolution (default: 0)", options.compare_models);
    flag("parallel-patches", "Comparison: parallel local evaluations in shared mode (default: 1)", options.parallel_patches);
    flag("arch-continuation", "Comparison: native QR and symbolic carried continuation (default: 0)", options.arch_continuation);
    flag("plot", "Write native Ariadne reach plots (default: 0)", options.plot);
    flag("recombine", "Enable ARCH proximity recombination (default: 1)", options.recombine);
    flag("require-safe", "Return failure if safety is not certified (default: 0)", options.require_safe);
    flag("require-recombination", "Return failure if no replacement is recorded (default: 0)", options.require_recombination);
    parsers.append(make_valued_argument_parser("", "csv", "Per-sample CSV output (default: spre22.csv)",
        [&options](const String& value) -> VoidFunction {
            const std::string name(value);
            if (name.empty()) throw std::invalid_argument("expected a CSV filename");
            return [&options, name] { options.csv = name; };
        }));
    return parsers;
}

GradedTaylorSeriesIntegrator comparison_integrator(bool arch_continuation) {
    GradedTaylorSeriesIntegrator integrator(StepMaximumError(8e-5));
    integrator.set_dynamic_directional_continuation(false);
    if (arch_continuation) {
        integrator.set_remainder_policy(SymbolicRemainderPolicy(32u));
        integrator.set_affine_preconditioning(AffinePreconditioningStrategy::QR, ExactDouble(8e-5));
    }
    return integrator;
}

void configure(HybridContinuousTimeEvolver<ValidatedTag>& evolver, bool recombine) {
    auto integrator = comparison_integrator(true);
    evolver.set_integrator(integrator);
    evolver.configuration().set_maximum_enclosure_radius(12.0);
    evolver.configuration().set_maximum_step_size(1.0);
    evolver.configuration().set_maximum_spacial_error(1e-2);
    evolver.configuration().set_enable_subdivisions(true);

    const Scalings scales(1.0_x, {{RealVariable("x"), 12.0_x}, {RealVariable("y"), 12.0_x}});
    const auto admission = LocationCheckpointAdmissionPolicy{};
    const auto trigger = EveryNStepsRecombinationTriggerPolicy(512u);
    const auto context = EnclosureRecombinationContext(12.0_x);
    if (recombine) {
        evolver.set_evolution_backend_factory(TreeHybridEvolutionBackendFactory(
            admission, ProximityRecombinationPolicy(12.0, 512u, 12.0, scales),
            trigger, ReferenceEnclosureRecombiner{}, context));
    } else {
        evolver.set_evolution_backend_factory(TreeHybridEvolutionBackendFactory(
            admission, NoRecombinationPolicy{}, trigger, ReferenceEnclosureRecombiner{}, context));
    }
}

// Diagnostic model groups, not production multipatch Enclosures. Each group
// owns one joint chart and persistent active domains in its original coordinates.
// Independent groups are executed in parallel; the shared case has one group
// and may instead parallelize its read-only local evaluations.
struct ComparisonGroup {
    Enclosure model;
    std::vector<ExactBoxType> domains;
    std::optional<ValidatedIntegrationStep> carried;
};

using Widths = std::array<double, 4>;
using StateAxes = std::array<SizeType, 4>;

// Retain each native reach map once, with its active parameter domains.
// No functional restrictions or drawing are needed during the numerical run.
struct ComparisonPlotSlab {
    ValidatedVectorMultivariateFunctionPatch map;
    std::vector<ExactBoxType> domains;
    SizeType time_index;
};

class ComparisonPlot : public HybridDrawableInterface {
  public:
    ComparisonPlot(const std::vector<ComparisonPlotSlab>& slabs, const RealSpace& space)
        : _slabs(slabs), _space(space) {}

    Void draw(CanvasInterface& canvas, const Set<DiscreteLocation>&, const Variables2d& axes) const override {
        const auto proj = projection(_space, axes);
        const auto& drawer = DrawerManager::instance().drawer();
        for (const auto& slab: _slabs) {
            for (const auto& d: slab.domains) {
                auto domain = slab.map.domain();
                for (SizeType j = 0u; j < d.dimension(); ++j)
                    domain[j < slab.time_index ? j : j + 1u] = d[j];
                const ValidatedConstrainedImageSet set(domain, slab.map, List<ValidatedConstraint>());
                drawer.draw(canvas, proj, set);
            }
        }
    }

  private:
    const std::vector<ComparisonPlotSlab>& _slabs;
    const RealSpace& _space;
};

struct ModelWork {
    SizeType bounding_calls = 0u, shortened_bounds = 0u, bounding_splits = 0u;
    SizeType flow_calls = 0u, reach_compositions = 0u, endpoint_sections = 0u;
    SizeType parallel_patch_batches = 0u, parallel_patch_tasks = 0u;
    SizeType native_step_calls = 0u, native_steps = 0u, native_reach_slabs = 0u;
    double native_step_ms = 0.0;
    Widths last_endpoint_width{};
    double bounding_ms = 0.0, integration_ms = 0.0, composition_ms = 0.0, range_ms = 0.0;
    Widths endpoint_width{}, reach_width{};
    double endpoint_error = 0.0;
    bool guard_inactive = true;
    std::vector<ComparisonPlotSlab> plot_slabs;
};

struct ModelComparison {
    bool completed = false;
    SizeType models = 0u, materializations = 0u, accepted_steps = 0u;
    double accepted_time = 0.0, setup_ms = 0.0, total_ms = 0.0;
    ModelWork work;
    Widths final_width{};
    std::string error;
};

std::vector<ExactBoxType> comparison_partition(const ExactBoxType& original, const StateAxes& axes, unsigned depth) {
    std::vector<ExactBoxType> domains{original};
    for (unsigned level = 0u; level < depth; ++level) {
        std::vector<ExactBoxType> children;
        children.reserve(2u * domains.size());
        for (const auto& d: domains) {
            const auto halves = Ariadne::split(d, axes[level % 2u]);
            children.push_back(halves.first);
            children.push_back(halves.second);
        }
        domains = std::move(children);
    }
    return domains;
}

void accumulate_widths(Widths& widths, const UpperBoxType& box, const StateAxes& axes) {
    for (SizeType i = 0u; i < widths.size(); ++i) {
        const auto& interval = box[axes[i]];
        const double width = interval.upper_bound().raw().get_d() - interval.lower_bound().raw().get_d();
        if (!std::isfinite(width) || width < 0.0)
            throw std::runtime_error("Nonfinite or empty SPRE comparison range");
        widths[i] = std::max(widths[i], width);
    }
}

void merge_widths(Widths& target, const Widths& source) {
    for (SizeType i = 0u; i < target.size(); ++i)
        target[i] = std::max(target[i], source[i]);
}

// Every accepted leaf is certified for the complete prescribed duration.
// Bisection covers the entire physical flow domain, not merely the union of
// the local images of the parameter chart (which need not cover that box).
// The hull of certified swept bounds is therefore a sound a priori bound
// for the ordinary SERIES remainder on the original, unsplit flow domain.
UpperBoxType comparison_flow_bounds(const ValidatedVectorMultivariateFunction& field,
                                    const GradedTaylorSeriesIntegrator& integrator,
                                    const ExactBoxType& box, const StepSizeType& h,
                                    const StateAxes& axes, unsigned level, unsigned max_depth,
                                    ModelWork& work) {
    ++work.bounding_calls;
    const auto bounds = integrator.flow_bounds(field, box, suggest(h));
    if (!(bounds.first < h))
        return bounds.second;

    ++work.shortened_bounds;
    const SizeType axis = axes[level % axes.size()];
    if (level >= max_depth ||
        !definitely(box[axis].lower_bound() < box[axis].upper_bound())) {
        std::ostringstream message;
        message << std::setprecision(17)
                << "SPRE comparison bounder shortened the step: requested=" << h.get_d()
                << ", returned=" << bounds.first.get_d()
                << ", bounding depth=" << level << ", box=" << box;
        throw std::runtime_error(message.str());
    }
    const auto children = Ariadne::split(box, axis);
    ++work.bounding_splits;
    const auto left = comparison_flow_bounds(field, integrator, children.first, h, axes, level + 1u, max_depth, work);
    const auto right = comparison_flow_bounds(field, integrator, children.second, h, axes, level + 1u, max_depth, work);
    return hull(left, right);
}

// Execute the same range/guard workload for ordinary and native carried maps.
template<class EvaluateDomain>
void evaluate_comparison_domains(const ComparisonGroup& group, bool parallel_patches,
                                 ModelWork& work, const EvaluateDomain& evaluate_domain) {
    // The shared group's outer execution is serial; only its local range
    // queries may enter the existing pool. Both backing charts remain
    // unchanged until all tasks have joined. Each task handles a contiguous
    // batch of domains, avoiding one scheduling operation per restriction.
    const SizeType task_count = parallel_patches
        ? std::min<SizeType>(group.domains.size(), ThreadManager::instance().concurrency())
        : 1u;
    if (task_count <= 1u) {
        for (const auto& d: group.domains)
            evaluate_domain(d, work.reach_width, work.endpoint_width, work.guard_inactive);
    } else {
        struct LocalRanges {
            Widths reach_width{}, endpoint_width{};
            bool guard_inactive = true;
            std::exception_ptr error;
        };
        std::vector<LocalRanges> results(task_count);
        const int rounding_mode = std::fegetround();
        const auto run_batch = [&](const SizeType& i) {
            LocalRanges local;
            try {
                ScopedRoundingMode rounding(rounding_mode);
                const SizeType begin = group.domains.size() * i / task_count;
                const SizeType end = group.domains.size() * (i + 1u) / task_count;
                for (SizeType j = begin; j < end; ++j)
                    evaluate_domain(group.domains[j], local.reach_width, local.endpoint_width, local.guard_inactive);
            } catch (...) {
                local.error = std::current_exception();
            }
            results[i] = std::move(local);
        };
        StaticWorkload<SizeType> workload(run_batch);
        for (SizeType i = 0u; i < task_count; ++i) workload.append(i);
        ++work.parallel_patch_batches;
        work.parallel_patch_tasks += task_count;
        workload.process();

        // Deterministic reduction in domain-batch order. No worker writes
        // to the common widths or guard flag; any exception rejects the step.
        for (const auto& local: results) {
            merge_widths(work.reach_width, local.reach_width);
            merge_widths(work.endpoint_width, local.endpoint_width);
            work.guard_inactive = work.guard_inactive && local.guard_inactive;
        }
        for (const auto& local: results)
            if (local.error) std::rethrow_exception(local.error);
    }
}

void compare_model_step(ComparisonGroup& group, const ValidatedVectorMultivariateFunction& field,
                        const GradedTaylorSeriesIntegrator& integrator, const StepSizeType& h,
                        const StateAxes& axes, unsigned bounding_depth, bool parallel_patches, bool retain_plot, ModelWork& work) {
    const auto bounding_start = Bench::Clock::now();
    // Native whole-chart composition requires coverage of the entire model
    // argument range, not just a narrower box obtained from a local domain.
    const auto box = cast_exact_box(UpperBoxType(group.model.state_function().range()));
    const auto bound = comparison_flow_bounds(field, integrator, box, h, axes, 0u, bounding_depth, work);
    const auto integration_start = Bench::Clock::now();
    work.bounding_ms = Bench::elapsed_ns(bounding_start, integration_start) / 1e6;
    ++work.flow_calls;
    const auto flow = integrator.flow_step(field, box, h, bound);
    const auto integration_stop = Bench::Clock::now();
    work.integration_ms = Bench::elapsed_ns(integration_start, integration_stop) / 1e6;
    const auto flow_domain = flow.domain();
    const auto elapsed = flow_domain[flow_domain.dimension() - 1u];
    if (!definitely(elapsed.lower_bound() == 0) || !definitely(elapsed.upper_bound() == h))
        throw std::runtime_error("Integrator did not certify the prescribed duration");

    // One reach composition per model. The endpoint is a time section of
    // the already composed reach, not a second composition with the source.
    auto reach = group.model;
    reach.apply_full_reach_step(flow);
    ++work.reach_compositions;
    const auto endpoint = partial_evaluate(reach.state_function(), reach.number_of_parameters() - 1u, h);
    ++work.endpoint_sections;
    group.model.apply_parameterised_fixed_evolve_step(endpoint, h);
    const auto composition_stop = Bench::Clock::now();
    work.composition_ms = Bench::elapsed_ns(integration_stop, composition_stop) / 1e6;

    const auto reach_view = reach.patches().at(0u);
    const auto endpoint_view = group.model.patches().at(0u);
    const auto evaluate_domain = [&](const ExactBoxType& d, Widths& reach_width,
                                     Widths& endpoint_width, bool& guard_inactive) {
        const auto tube = reach_view.restricted(product(d, elapsed)).state_range();
        const auto endpoint_range = endpoint_view.restricted(d).state_range();
        // Certify the urgent approaching guard stays inactive throughout
        // the swept tube. Timeout guards are excluded by duration < 120.
        if (!definitely(tube[axes[0]].upper_bound() < -100))
            guard_inactive = false;
        accumulate_widths(reach_width, tube, axes);
        accumulate_widths(endpoint_width, endpoint_range, axes);
    };

    evaluate_comparison_domains(group, parallel_patches, work, evaluate_domain);
    work.last_endpoint_width = work.endpoint_width;
    const auto errors = group.model.state_function().errors();
    for (SizeType i = 0u; i < errors.size(); ++i) {
        const double error = errors[i].get(dp).raw().get_d();
        if (!std::isfinite(error) || error < 0.0)
            throw std::runtime_error("Nonfinite or invalid SPRE comparison model error");
        work.endpoint_error = std::max(work.endpoint_error, error);
    }
    work.range_ms = Bench::elapsed_ns(composition_stop, Bench::Clock::now()) / 1e6;
    if (retain_plot)
        work.plot_slabs.push_back({reach.state_function(), group.domains, reach.number_of_parameters() - 1u});
}

// The native numerical result owns the QR frame and symbolic remainder.
// Carry it intact, rather than composing or restarting from its materialized
// physical endpoint. Fixed observation windows synchronize the two modes;
// the native solver may take several certified substeps inside a window.
void compare_arch_window(ComparisonGroup& group, const ValidatedVectorMultivariateFunction& field,
                         const GradedTaylorSeriesIntegrator& integrator,
                         const StepSizeType& start, const StepSizeType& duration,
                         const StateAxes& axes, bool parallel_patches, bool retain_plot, ModelWork& work) {
    const auto master = group.model.parameter_domain();
    const StepSizeType stop = start + duration;
    StepSizeType time = start;
    while (time < stop) {
        if (work.native_step_calls >= 100000u)
            throw std::runtime_error("Too many native integration requests in one observation window");
        // Adaptive durations are binary64 values, but their exact dyadic
        // sum and the remaining time need not themselves be binary64.
        // Match the validated evolver: round the positive cap downward,
        // never round the accumulated time or advance past the window.
        const auto remaining = stop - time;
        const auto maximum_step = EvolutionDetail::limit_step_to_remaining_time(duration, remaining);
        const auto request = group.carried
            ? ValidatedIntegrationRequest(field, *group.carried, suggest(maximum_step))
            : ValidatedIntegrationRequest(field, group.model.state_function(), suggest(maximum_step), time);
        const auto step_start = Bench::Clock::now();
        ++work.native_step_calls;
        auto step = [&]() {
            try {
                return integrator.step(request);
            } catch (const std::exception& error) {
                std::ostringstream message;
                message << std::setprecision(17)
                        << "Native SPRE integration failed: time=" << time
                        << ", window end=" << stop << ", remaining=" << remaining
                        << ", requested maximum=" << maximum_step << ": " << error.what();
                throw std::runtime_error(message.str());
            }
        }();
        const auto range_start = Bench::Clock::now();
        work.native_step_ms += Bench::elapsed_ns(step_start, range_start) / 1e6;
        const auto h = step.time_step();
        if (!(h > StepSizeType(0u)) || h > maximum_step || h > remaining ||
            step.initial_time() != time || !step.has_evolve_model() ||
            !step.has_reach_models() || !step.reach_time_index() ||
            !step.has_affine_continuation() || step.symbolic_continuation() == nullptr)
            throw std::runtime_error("Invalid or missing native QR/symbolic continuation certificate");
        if (step.evolve_model().domain() != master)
            throw std::runtime_error("Native endpoint changed the original parameter domain");
        const SizeType time_index = *step.reach_time_index();
        const auto& reaches = step.reach_models();
        for (SizeType i = 0u; i < reaches.size(); ++i) {
            if (time_index >= reaches[i].argument_size() || step.reach_parameter_domain(i) != master)
                throw std::runtime_error("Native reach changed the original parameter domain");
        }
        ++work.native_steps;
        work.native_reach_slabs += reaches.size();

        ModelWork local_ranges;
        const auto evaluate_domain = [&](const ExactBoxType& d, Widths& reach_width,
                                         Widths& endpoint_width, bool& guard_inactive) {
            for (const auto& reach: reaches) {
                auto tube_domain = reach.domain();
                for (SizeType j = 0u; j < d.dimension(); ++j)
                    tube_domain[j < time_index ? j : j + 1u] = d[j];
                const auto tube = UpperBoxType(Ariadne::apply(reach, tube_domain));
                if (!definitely(tube[axes[0]].upper_bound() < -100))
                    guard_inactive = false;
                accumulate_widths(reach_width, tube, axes);
            }
            const auto endpoint_range = UpperBoxType(Ariadne::apply(step.evolve_model(), d));
            accumulate_widths(endpoint_width, endpoint_range, axes);
        };
        evaluate_comparison_domains(group, parallel_patches, local_ranges, evaluate_domain);
        work.parallel_patch_batches += local_ranges.parallel_patch_batches;
        work.parallel_patch_tasks += local_ranges.parallel_patch_tasks;
        merge_widths(work.reach_width, local_ranges.reach_width);
        merge_widths(work.endpoint_width, local_ranges.endpoint_width);
        work.last_endpoint_width = local_ranges.endpoint_width;
        work.guard_inactive = work.guard_inactive && local_ranges.guard_inactive;
        const auto errors = step.evolve_model().errors();
        for (SizeType i = 0u; i < errors.size(); ++i) {
            const double error = errors[i].get(dp).raw().get_d();
            if (!std::isfinite(error) || error < 0.0)
                throw std::runtime_error("Nonfinite or invalid native SPRE comparison model error");
            work.endpoint_error = std::max(work.endpoint_error, error);
        }
        work.range_ms += Bench::elapsed_ns(range_start, Bench::Clock::now()) / 1e6;
        if (!work.guard_inactive)
            throw std::runtime_error("Cannot certify approaching throughout the native reach step");
        if (retain_plot)
            for (const auto& reach: reaches)
                work.plot_slabs.push_back({reach, group.domains, time_index});
        time = time + h;
        group.carried.emplace(std::move(step));
    }
}

ModelComparison measure_model_comparison(const Enclosure& source, const std::vector<ExactBoxType>& domains,
                                         const ValidatedVectorMultivariateFunction& field,
                                         const GradedTaylorSeriesIntegrator& integrator,
                                         const StateAxes& axes, const Options& options, bool shared) {
    ModelComparison m;
    m.models = shared ? 1u : domains.size();
    const auto start = Bench::Clock::now();
    try {
        std::vector<ComparisonGroup> groups;
        groups.reserve(m.models);
        if (shared) {
            groups.push_back({source, domains, std::nullopt});
        } else {
            for (const auto& d: domains) {
                if (d == source.parameter_domain()) {
                    groups.push_back({source, {d}, std::nullopt});
                } else {
                    groups.push_back({restriction(source, d), {d}, std::nullopt});
                    ++m.materializations;
                }
            }
        }
        m.setup_ms = Bench::elapsed_ns(start, Bench::Clock::now()) / 1e6;
        const StepSizeType horizon(options.duration), fixed_step(options.fixed_step);
        StepSizeType time(0u);
        while (time < horizon) {
            const StepSizeType remaining = horizon - time;
            const StepSizeType h = remaining < fixed_step ? remaining : fixed_step;
            std::vector<ModelWork> work(groups.size());
            std::vector<std::exception_ptr> errors(groups.size());
            const int rounding_mode = std::fegetround();
            const auto run_group = [&](const SizeType& i) {
                try {
                    ScopedRoundingMode rounding(rounding_mode);
                    // The integrator is configured identically for each group;
                    // avoid sharing any mutable solver state across workers.
                    const GradedTaylorSeriesIntegrator local(integrator);
                    if (options.arch_continuation)
                        compare_arch_window(groups[i], field, local, time, h, axes,
                                            shared && options.parallel_patches, options.plot, work[i]);
                    else
                        compare_model_step(groups[i], field, local, h, axes, options.bounding_depth,
                                           shared && options.parallel_patches, options.plot, work[i]);
                } catch (...) {
                    errors[i] = std::current_exception();
                }
            };
            if (groups.size() == 1u) {
                run_group(0u);
            } else {
                StaticWorkload<SizeType> workload(run_group);
                for (SizeType i = 0u; i < groups.size(); ++i) workload.append(i);
                workload.process();
            }
            Widths step_width{};
            for (const auto& w: work) {
                m.work.bounding_calls += w.bounding_calls;
                m.work.shortened_bounds += w.shortened_bounds;
                m.work.bounding_splits += w.bounding_splits;
                m.work.bounding_ms += w.bounding_ms;
                m.work.flow_calls += w.flow_calls;
                m.work.reach_compositions += w.reach_compositions;
                m.work.endpoint_sections += w.endpoint_sections;
                m.work.parallel_patch_batches += w.parallel_patch_batches;
                m.work.parallel_patch_tasks += w.parallel_patch_tasks;
                m.work.native_step_calls += w.native_step_calls;
                m.work.native_steps += w.native_steps;
                m.work.native_reach_slabs += w.native_reach_slabs;
                m.work.native_step_ms += w.native_step_ms;
                m.work.integration_ms += w.integration_ms;
                m.work.composition_ms += w.composition_ms;
                m.work.range_ms += w.range_ms;
                m.work.guard_inactive = m.work.guard_inactive && w.guard_inactive;
                merge_widths(step_width, w.last_endpoint_width);
                merge_widths(m.work.endpoint_width, w.endpoint_width);
                merge_widths(m.work.reach_width, w.reach_width);
                m.work.endpoint_error = std::max(m.work.endpoint_error, w.endpoint_error);
            }
            for (const auto& error: errors)
                if (error) std::rethrow_exception(error);
            if (!m.work.guard_inactive)
                throw std::runtime_error("Cannot certify approaching throughout the prescribed reach step");

            // Plot only the same accepted prefix used by the numerical comparison.
            if (options.plot)
                for (auto& w: work)
                    for (auto& slab: w.plot_slabs)
                        m.work.plot_slabs.push_back(std::move(slab));
            // Only a completely certified common step advances the clock.
            time = time + h;
            ++m.accepted_steps;
            m.accepted_time = time.get_d();
            m.final_width = step_width;
        }
        m.completed = true;
    } catch (const std::exception& error) {
        m.error = error.what();
    }
    m.total_ms = Bench::elapsed_ns(start, Bench::Clock::now()) / 1e6;
    return m;
}

template<class ProblemType>
int run_model_comparison(const ProblemType& problem, const Options& options, Bench::CommandLine& cli) {
    if (options.duration >= 120.0 || options.fixed_step > 1.0 || options.partition_depth > 8u ||
        options.bounding_depth > 8u || options.duration / options.fixed_step > 100000.0 || options.require_recombination)
        throw std::invalid_argument("Comparison requires duration < 120, fixed step <= 1, partition and bounding depths <= 8, at most 100000 steps and no recombination gate");
    if (options.arch_continuation && options.bounding_depth != 0u)
        throw std::invalid_argument("ARCH continuation owns its affine bounding; use bounding-depth 0");

    const auto location = problem.initial_set.location();
    const auto space = problem.system.continuous_state_space(location);
    const StateAxes axes{space.index(RealVariable("x")), space.index(RealVariable("y")),
                         space.index(RealVariable("vx")), space.index(RealVariable("vy"))};
    // The hybrid argument space also includes the clock if a guard or
    // invariant refers to time. That does not make the ODE nonautonomous.
    // Rebuild the state-only field from the original declarations, rejecting
    // genuine time dependence rather than fixing the clock to an arbitrary value.
    const auto auxiliary = problem.system.auxiliary_assignments(location);
    const auto dynamics = problem.system.dynamic_assignments(location);
    if (const auto clock = problem.system.time_variable(location)) {
        for (const auto& assignment: auxiliary)
            if (assignment.rhs.arguments().contains(*clock))
                throw std::logic_error("SPRE comparison requires time-independent auxiliary assignments");
        for (const auto& assignment: dynamics)
            if (assignment.rhs.arguments().contains(*clock))
                throw std::logic_error("SPRE comparison requires time-independent differential equations");
    }
    const ValidatedVectorMultivariateFunction field = make_dynamic_function(space, auxiliary, dynamics);
    auto integrator = comparison_integrator(options.arch_continuation);
    const EnclosureConfiguration config(integrator.function_factory());
    const HybridEnclosure initial(problem.initial_set, space, config);
    const auto& source = initial.continuous_set();
    if (source.state_dimension() != 4u || field.argument_size() != source.state_dimension() ||
        field.result_size() != source.state_dimension() || source.number_of_parameters() != source.state_dimension())
        throw std::logic_error("SPRE comparison dimension mismatch: state=" +
            std::to_string(source.state_dimension()) + ", field arguments=" + std::to_string(field.argument_size()) +
            ", field results=" + std::to_string(field.result_size()) +
            ", initial parameters=" + std::to_string(source.number_of_parameters()));
    const auto domains = comparison_partition(source.parameter_domain(), axes, options.partition_depth);

    std::ofstream csv(options.csv, std::ios::out | std::ios::trunc);
    if (!csv) throw std::runtime_error("Cannot open SPRE model comparison CSV");
    csv << std::setprecision(17);
    csv << "sample,mode,duration,fixed_step,partition_depth,bounding_depth,concurrency,parallel_patches,completed,accepted_time,accepted_steps,"
           "domains,models,materializations,bounding_calls,shortened_bounds,bounding_splits,flow_calls,reach_compositions,endpoint_sections,parallel_patch_batches,parallel_patch_tasks,setup_ms,total_ms,"
           "bounding_work_ms,integration_work_ms,composition_work_ms,range_work_ms,max_endpoint_error";
    for (const char* prefix: {"max_endpoint_width", "max_reach_width", "final_width"})
        for (const char* component: {"x", "y", "vx", "vy"})
            csv << ',' << prefix << '_' << component;
    csv << ",arch_continuation,native_step_calls,native_steps,native_reach_slabs,native_step_work_ms\n";
    Bench::Runner runner(cli);
    unsigned round = 0u;
    bool complete = true;
    ModelComparison autonomous, shared;
    const auto completed = runner.run("spre22-model-comparison", options.samples, [] {}, [&] {
        // Alternate order to limit first-run and cache bias.
        if (round % 2u == 0u) {
            autonomous = measure_model_comparison(source, domains, field, integrator, axes, options, false);
            shared = measure_model_comparison(source, domains, field, integrator, axes, options, true);
        } else {
            shared = measure_model_comparison(source, domains, field, integrator, axes, options, true);
            autonomous = measure_model_comparison(source, domains, field, integrator, axes, options, false);
        }
    }, [&] {
        if (round >= cli.warmups()) {
            const auto write = [&](const char* mode, const ModelComparison& m) {
                csv << round - cli.warmups() + 1u << ',' << mode << ',' << options.duration << ','
                    << options.fixed_step << ',' << options.partition_depth << ',' << options.bounding_depth << ','
                    << ThreadManager::instance().concurrency() << ',' << options.parallel_patches << ',' << m.completed << ',' << m.accepted_time << ','
                    << m.accepted_steps << ',' << domains.size() << ',' << m.models << ',' << m.materializations << ','
                    << m.work.bounding_calls << ',' << m.work.shortened_bounds << ',' << m.work.bounding_splits << ','
                    << m.work.flow_calls << ',' << m.work.reach_compositions << ',' << m.work.endpoint_sections << ','
                    << m.work.parallel_patch_batches << ',' << m.work.parallel_patch_tasks << ','
                    << std::llround(m.setup_ms) << ',' << std::llround(m.total_ms) << ','
                    << std::llround(m.work.bounding_ms) << ',' << std::llround(m.work.integration_ms) << ',' << std::llround(m.work.composition_ms) << ','
                    << std::llround(m.work.range_ms) << ',' << m.work.endpoint_error;
                for (const auto& widths: {m.work.endpoint_width, m.work.reach_width, m.final_width})
                    for (const double width: widths) csv << ',' << width;
                csv << ',' << options.arch_continuation << ',' << m.work.native_step_calls << ','
                    << m.work.native_steps << ',' << m.work.native_reach_slabs << ','
                    << std::llround(m.work.native_step_ms) << '\n';
                LOGGING_PRINTLN("SPRE22 model comparison | mode=" << mode << " | complete=" << m.completed
                    << " | steps=" << m.accepted_steps << " | bounding calls=" << m.work.bounding_calls
                    << " | shortened bounds=" << m.work.shortened_bounds << " | bounding splits=" << m.work.bounding_splits
                    << " | flow calls=" << m.work.flow_calls
                    << " | reach compositions=" << m.work.reach_compositions
                    << " | patch batches=" << m.work.parallel_patch_batches
                    << " | patch tasks=" << m.work.parallel_patch_tasks
                    << " | native steps=" << m.work.native_steps
                    << " | native calls=" << m.work.native_step_calls
                    << " | native ms=" << std::llround(m.work.native_step_ms)
                    << " | range ms=" << std::llround(m.work.range_ms) << " | ms=" << std::llround(m.total_ms))
                if (!m.completed) {
                    LOGGING_PRINTLN("SPRE22 model comparison failed: " << m.error)
                }
                complete = complete && m.completed;
                if (options.plot && !m.work.plot_slabs.empty()) {
                    const RealVariable x("x"), y("y");
                    const ComparisonPlot shape(m.work.plot_slabs, space);
                    const std::string name = "SPRE22-" + std::string(mode) + "-sample-" +
                                             std::to_string(round - cli.warmups() + 1u) +
                                             (m.completed ? "" : "-partial");
                    // Same native hybrid plot, axes and colour as ARCH.
                    Ariadne::plot(name.c_str(), {-1000 <= x <= 200, -450 <= y <= 0},
                                  Colour(1.0, 0.75, 0.5), shape);
                    LOGGING_PRINTLN("SPRE22 reach plot written: " << name)
                }
            };
            write("autonomous", autonomous);
            write("shared", shared);
            csv.flush();
            if (!csv) throw std::runtime_error("Failed to write SPRE model comparison CSV");
        }
        ++round;
    });
    if (completed.size() != options.samples)
        throw std::runtime_error("Incorrect SPRE model comparison sample count");
    return complete ? 0 : 2;
}

struct Measurement {
    double evolution_ms = 0.0, projection_ms = 0.0, safety_ms = 0.0, verification_total_ms = 0.0, genealogy_ms = 0.0;
    SizeType reach = 0u, intermediate = 0u, final = 0u;
    SizeType approaching = 0u, rendezvous = 0u, aborting = 0u;
    SizeType possible_violations = 0u;
    SizeType checkpoints = 0u, committed = 0u, retired = 0u, pending = 0u;
    SizeType split_edges = 0u, transition_edges = 0u, recombination_sources = 0u, recombinations = 0u;
};

Measurement measure(const HybridContinuousTimeEvolver<ValidatedTag>& evolver,
                    const HybridBoundedConstraintSet& initial, const HybridConstraintSet& safe_set,
                    const HybridTime& horizon, const std::string& plot_name) {
    Measurement m;
    const auto start = Bench::Clock::now();
    const auto orbit = evolver.orbit(initial, horizon, Semantics::UPPER);
    const auto evolved = Bench::Clock::now();
    m.reach = orbit.reach().size();
    m.intermediate = orbit.intermediate().size();
    m.final = orbit.final().size();
    const auto projected = Bench::Clock::now();
    m.evolution_ms = Bench::elapsed_ns(start, evolved) / 1e6;
    m.projection_ms = Bench::elapsed_ns(evolved, projected) / 1e6;
    if (m.reach == 0u || m.final == 0u)
        throw std::runtime_error("SPRE produced an empty reach or final collection");

    const auto safety_start = Bench::Clock::now();
    m.possible_violations = check_space_rendezvous_properties(orbit, safe_set);
    const auto checked = Bench::Clock::now();
    m.safety_ms = Bench::elapsed_ns(safety_start, checked) / 1e6;
    m.verification_total_ms = Bench::elapsed_ns(start, checked) / 1e6;

    const StringVariable spacecraft("spacecraft");
    const DiscreteLocation approaching(spacecraft | "approaching");
    const DiscreteLocation rendezvous(spacecraft | "rendezvous");
    const DiscreteLocation aborting(spacecraft | "aborting");
    for (const auto& enclosure: orbit.reach()) {
        if (enclosure.location() == approaching) ++m.approaching;
        else if (enclosure.location() == rendezvous) ++m.rendezvous;
        else if (enclosure.location() == aborting) ++m.aborting;
        else throw std::runtime_error("Unexpected SPRE location");
    }

    const auto history_start = Bench::Clock::now();
    const auto history = orbit.history().genealogy();
    if (!history) throw std::runtime_error("Expected retained SPRE tree genealogy");
    history->visit_checkpoints([&](const GenealogyCheckpoint& checkpoint) {
        ++m.checkpoints;
        switch (checkpoint.status) {
            case GenealogyCheckpointStatus::COMMITTED: ++m.committed; break;
            case GenealogyCheckpointStatus::RETIRED: ++m.retired; break;
            case GenealogyCheckpointStatus::PENDING: ++m.pending; break;
            default: throw std::logic_error("Unknown genealogy checkpoint status");
        }
        bool replacement = false;
        for (const auto& edge: checkpoint.incoming) {
            if (edge.operation == GenealogyOperation::INITIAL_SUBDIVISION ||
                edge.operation == GenealogyOperation::SUBDIVISION) ++m.split_edges;
            if (edge.operation == GenealogyOperation::TRANSITION) ++m.transition_edges;
            if (edge.kind == GenealogyEdgeKind::RECOMBINATION) {
                ++m.recombination_sources;
                replacement = true;
            }
        }
        if (replacement) ++m.recombinations;
    });
    m.genealogy_ms = Bench::elapsed_ns(history_start, Bench::Clock::now()) / 1e6;
    if (m.pending != 0u)
        throw std::runtime_error("SPRE genealogy contains pending checkpoints");
    if (!plot_name.empty()) {
        const RealVariable x("x"), y("y");
        Ariadne::plot(plot_name.c_str(), {-1000 <= x <= 200, -450 <= y <= 0},
                      Colour(1.0, 0.75, 0.5), orbit.reach());
    }
    return m;
}

} // namespace

int main(int argc, const char* argv[]) {
    try {
        Options options;
        Bench::CommandLine cli;
        // SPRE is expensive: opt into hardware concurrency before applying explicit CLI overrides.
        ThreadManager::instance().set_maximum_concurrency();
        cli.add(threading_command_line_contribution());
        cli.add(CommandLineContribution("evolution-spre22-benchmark", argument_parsers(options)));
        if (!cli.acquire(argc, argv)) return 0;
        if (!options.recombine && options.require_recombination)
            throw std::invalid_argument("cannot require recombination with recombination disabled");

        if (!options.compare_models && ThreadManager::instance().concurrency() < 2u) {
            LOGGING_PRINTLN("Warning: SPRE reference requires multithreading for practical runtimes; use --concurrency max.")
        }
        if (!options.recombine && options.duration >= 200.0) {
            LOGGING_PRINTLN("Warning: full SPRE without recombination can be prohibitively expensive; prefer a bounded diagnostic horizon.")
        }

        const auto problem = make_space_rendezvous_problem();
        if (options.compare_models) return run_model_comparison(problem, options, cli);
        HybridContinuousTimeEvolver<ValidatedTag> evolver(problem.system);
        configure(evolver, options.recombine);
        const HybridTime horizon(ExactDouble(options.duration), options.events);
        std::ofstream csv(options.csv, std::ios::out | std::ios::trunc);
        if (!csv) throw std::runtime_error("Cannot open SPRE CSV output");
        csv << std::setprecision(17);
        csv << "sample,recombine,duration,events,concurrency,evolution_ms,projection_ms,"
               "safety_ms,verification_total_ms,genealogy_ms,reach,intermediate,final,approaching_reach,rendezvous_reach,"
               "aborting_reach,possible_violations,checkpoints,committed,retired,pending,"
               "split_edges,transition_edges,recombination_sources,recombinations\n";

        Bench::Runner runner(cli);
        Bench::Samples durations;
        std::optional<Measurement> last;
        unsigned round = 0u;
        bool requirements_met = true;
        const auto completed = runner.run("spre22", options.samples, [] {}, [&] {
            const std::string plot_name = options.plot && round >= cli.warmups()
                ? "SPRE22-sample-" + std::to_string(round - cli.warmups() + 1u) : "";
            last = measure(evolver, problem.initial_set, problem.safe_set, horizon, plot_name);
        }, [&] {
            if (!last) throw std::runtime_error("missing SPRE measurement");
            if (round >= cli.warmups()) {
                const auto& m = *last;
                durations.add(m.verification_total_ms);
                csv << round - cli.warmups() + 1u << ',' << options.recombine << ','
                    << options.duration << ',' << options.events << ','
                    << ThreadManager::instance().concurrency() << ',' << std::llround(m.evolution_ms) << ','
                    << std::llround(m.projection_ms) << ',' << std::llround(m.safety_ms) << ',' << std::llround(m.verification_total_ms) << ',' << std::llround(m.genealogy_ms) << ','
                    << m.reach << ',' << m.intermediate << ',' << m.final << ',' << m.approaching << ','
                    << m.rendezvous << ',' << m.aborting << ',' << m.possible_violations << ','
                    << m.checkpoints << ',' << m.committed << ',' << m.retired << ',' << m.pending << ','
                    << m.split_edges << ',' << m.transition_edges << ',' << m.recombination_sources << ','
                    << m.recombinations << '\n';
                csv.flush();
                if (!csv) throw std::runtime_error("Failed to write SPRE CSV output");
                if ((!options.recombine && m.recombinations != 0u) ||
                    (options.require_safe && m.possible_violations != 0u) ||
                    (options.require_recombination && m.recombinations == 0u))
                    requirements_met = false;
                LOGGING_PRINTLN("SPRE22 | possible violations=" << m.possible_violations
                    << " | split edges=" << m.split_edges << " | recombinations=" << m.recombinations
                    << " | reach=" << m.reach << " | final=" << m.final)
            }
            ++round;
        });
        if (completed.size() != options.samples || durations.size() != options.samples)
            throw std::runtime_error("incorrect SPRE sample count");
        Bench::Report report("SPRE22 evolution and property verification duration (milliseconds)", cli.summary_fields());
        report.set_parameter_header("Original ARCH numerical configuration; includes orbit projection and safety verification, excludes genealogy and plotting.");
        report.set_dimension_columns({{"Mode"}, {"Duration"}, {"Events"}, {"Samples"}});
        report.set_table_options(Bench::TableOptions::ruled());
        report.add_row({options.recombine ? "ARCH recombination" : "No recombination",
                        Bench::Table::number(options.duration), std::to_string(options.events),
                        std::to_string(options.samples)}, Bench::summarize(durations));
        report.print();
        return requirements_met ? 0 : 2;
    } catch (const std::exception& error) {
        LOGGING_PRINTLN("benchmark_spre22: " << error.what())
        return 1;
    }
}
