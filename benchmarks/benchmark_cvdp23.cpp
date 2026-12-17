/***************************************************************************
 *            benchmark_cvdp23.cpp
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

/** @file benchmarks/benchmark_cvdp23.cpp
 *  @brief ARCH CVDP23 autonomous/shared numerical comparison.
 *  @details Model, safety predicates and integrator settings adapted from
 *  ariadne-cps/arch suite/nln/CVDP23.hpp (blob 28c3fa3dc6c684d783948cabfe6429be4eff2140).
 */

#include <algorithm>
#include <array>
#include <cfenv>
#include <utility>
#include <cmath>
#include <exception>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <optional>
#include <sstream>
#include <stdexcept>
#include <string>
#include <vector>

#include "drawing/drawer.hpp"
#include "drawing/drawer_manager.hpp"
#include "evolution/hybrid_graphics.hpp"
#include "system/odae.hpp"
#include "expression-set/expression_set.hpp"
#include "symbolic/assignment.hpp"
#include "symbolic/space.hpp"
#include "set/function_set.hpp"
#include "evolution/enclosure.hpp"
#include "integration/integrator.hpp"
#include "integration/validated_integration_request.hpp"
#include "integration/validated_integration_step.hpp"
#include "logging/logging.hpp"
#include "threading/floating_point_environment.hpp"
#include "threading/thread_manager.hpp"
#include "threading/threading_command_line_interface.hpp"
#include "threading/workload.hpp"

#include "ariadne-benchmarking.hpp"
#include "../src/evolution_time.hpp"

using namespace Ariadne;
namespace Bench = Ariadne::Benchmarking;
namespace {

struct Options {
    double duration = 7.0;
    double step_maximum_error = 1e-7, qr_tolerance = 1e-7;
    unsigned spatial_order = 5u, temporal_order = 5u, symbolic_remainder = 0u;
    std::string mode = "both";
    std::optional<unsigned> partition_depth;
    unsigned samples = 1u;
    bool parallel_patches = true, plot = false, require_safe = false;
    std::string csv = "cvdp23.csv";
};

List<ArgumentParser> argument_parsers(Options& options) {
    List<ArgumentParser> parsers;
    parsers.append(make_valued_argument_parser("d", "duration", "Time horizon (default: 7)",
        [&options](const String& value) -> VoidFunction {
            std::size_t used = 0u;
            const std::string input(value);
            const double n = std::stod(input, &used);
            if (used != input.size() || !std::isfinite(n) || n <= 0.0)
                throw std::invalid_argument("expected a finite positive duration");
            return [&options, n] { options.duration = n; };
        }));
    auto count = [&](const String& name, const String& description, unsigned& setting, bool allow_zero) {
        parsers.append(make_valued_argument_parser("", name, description,
            [&setting, allow_zero](const String& value) -> VoidFunction {
                const auto n = Bench::parse_unsigned<unsigned>(value);
                if (!allow_zero && n == 0u) throw std::invalid_argument("expected a positive count");
                return [&setting, n] { setting = n; };
            }));
    };
    parsers.append(make_valued_argument_parser("", "partition-depth",
        "Override ARCH initial radius admission with cyclic bisection depth (default: ARCH radius 0.08)",
        [&options](const String& value) -> VoidFunction {
            const auto n = Bench::parse_unsigned<unsigned>(value);
            if (n > 16u) throw std::invalid_argument("Partition depth must not exceed 16");
            return [&options, n] { options.partition_depth = n; };
        }));
    count("samples", "Measured runs (default: 1)", options.samples, false);
    count("symbolic-remainder", "Symbolic remainder capacity (0: default interval policy)", options.symbolic_remainder, true);
    auto add_order_option = [&](const String& name, const String& description, unsigned& setting) {
        parsers.append(make_valued_argument_parser("", name, description,
            [&setting](const String& value) -> VoidFunction {
                const auto n = Bench::parse_unsigned<unsigned>(value);
                if (n < 5u || n > 16u) throw std::invalid_argument("expected an order between 5 and 16");
                return [&setting, n] { setting = n; };
            }));
    };
    add_order_option("spatial-order", "Fixed spatial order (default: 5; range: 5-16)", options.spatial_order);
    add_order_option("temporal-order", "Fixed temporal order (default: 5; range: 5-16)", options.temporal_order);
    auto positive = [&](const String& name, const String& description, double& setting) {
        parsers.append(make_valued_argument_parser("", name, description,
            [&setting](const String& value) -> VoidFunction {
                const std::string input(value);
                std::size_t used = 0u;
                const double n = std::stod(input, &used);
                if (used != input.size() || !std::isfinite(n) || n <= 0.0)
                    throw std::invalid_argument("expected a finite positive tolerance");
                return [&setting, n] { setting = n; };
            }));
    };
    positive("step-maximum-error", "Local step error budget (default: 1e-7)", options.step_maximum_error);
    positive("qr-tolerance", "Independent physical QR tolerance (default: 1e-7)", options.qr_tolerance);
    parsers.append(make_valued_argument_parser("", "mode", "Models to run: autonomous, shared or both (default: both)",
        [&options](const String& value) -> VoidFunction {
            const std::string mode(value);
            if (mode != "autonomous" && mode != "shared" && mode != "both")
                throw std::invalid_argument("expected autonomous, shared or both");
            return [&options, mode] { options.mode = mode; };
        }));
    auto flag = [&](const String& name, const String& description, bool& setting) {
        parsers.append(make_valued_argument_parser("", name, description,
            [&setting](const String& value) -> VoidFunction {
                const unsigned n = Bench::parse_unsigned<unsigned>(value);
                if (n > 1u) throw std::invalid_argument("expected 0 or 1");
                return [&setting, n] { setting = n == 1u; };
            }));
    };
    flag("parallel-patches", "Parallel shared-domain evaluations (default: 1)", options.parallel_patches);
    flag("plot", "Write native Ariadne reach plots (default: 0)", options.plot);
    flag("require-safe", "Return failure if safety is not certified (default: 0)", options.require_safe);
    parsers.append(make_valued_argument_parser("", "csv", "Per-sample CSV output (default: cvdp23.csv)",
        [&options](const String& value) -> VoidFunction {
            const std::string name(value);
            if (name.empty()) throw std::invalid_argument("expected a CSV filename");
            return [&options, name] { options.csv = name; };
        }));
    return parsers;
}

struct ComparisonGroup {
    Enclosure model;
    std::vector<ExactBoxType> domains;
    std::optional<ValidatedIntegrationStep> carried;
    std::optional<AdaptiveStepProposal> step_history;
};

using Widths = std::array<double, 5>;
using StateAxes = std::array<SizeType, 5>;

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
    SizeType possible_violations = 0u;
    SizeType parallel_patch_batches = 0u, parallel_patch_tasks = 0u;
    SizeType native_step_calls = 0u, native_steps = 0u, native_reach_slabs = 0u;
    double native_step_ms = 0.0;
    Widths last_endpoint_width{};
    double range_ms = 0.0;
    Widths endpoint_width{}, reach_width{};
    double endpoint_error = 0.0;
    Widths endpoint_errors{}, last_endpoint_errors{};
    bool safe = true;
    std::vector<ComparisonPlotSlab> plot_slabs;
};

struct ModelComparison {
    bool completed = false;
    SizeType models = 0u, materializations = 0u, accepted_steps = 0u;
    double accepted_time = 0.0, setup_ms = 0.0, total_ms = 0.0;
    ModelWork work;
    Widths final_width{}, final_errors{};
    std::string error;
};

std::vector<ExactBoxType> comparison_partition(const ExactBoxType& original, const StateAxes& axes, unsigned depth) {
    std::vector<ExactBoxType> domains{original};
    for (unsigned level = 0u; level < depth; ++level) {
        std::vector<ExactBoxType> children;
        children.reserve(2u * domains.size());
        for (const auto& d: domains) {
            const auto halves = Ariadne::split(d, axes[level % axes.size()]);
            children.push_back(halves.first);
            children.push_back(halves.second);
        }
        domains = std::move(children);
    }
    return domains;
}

// CVDP starts from an unconstrained identity chart. The ARCH radius
// admission and zeroth-order splitting criterion reduce to the radius
// and longest coordinate of the initial box (Jacobian = identity).
// Partition boxes directly, without constructing temporary Taylor maps.
void arch_initial_domains(const ExactBoxType& domain, std::vector<ExactBoxType>& domains) {
    if (!possibly(UpperBoxType(domain).radius() > ExactDouble(0.08))) {
        domains.push_back(domain);
        return;
    }
    const auto pieces = domain.split();
    if (pieces.first == domain || pieces.second == domain)
        throw std::runtime_error("CVDP initial box bisection did not reduce the domain");
    arch_initial_domains(pieces.first, domains);
    arch_initial_domains(pieces.second, domains);
}

void accumulate_widths(Widths& widths, const UpperBoxType& box, const StateAxes& axes) {
    for (SizeType i = 0u; i < widths.size(); ++i) {
        const auto& interval = box[axes[i]];
        const double width = interval.upper_bound().raw().get_d() - interval.lower_bound().raw().get_d();
        if (!std::isfinite(width) || width < 0.0)
            throw std::runtime_error("Nonfinite or empty CVDP comparison range");
        widths[i] = std::max(widths[i], width);
    }
}

void merge_widths(Widths& target, const Widths& source) {
    for (SizeType i = 0u; i < target.size(); ++i)
        target[i] = std::max(target[i], source[i]);
}

// Execute the same range and safety workload for native carried maps.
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
            evaluate_domain(d, work.reach_width, work.endpoint_width, work.safe);
    } else {
        struct LocalRanges {
            Widths reach_width{}, endpoint_width{};
            bool safe = true;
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
                    evaluate_domain(group.domains[j], local.reach_width, local.endpoint_width, local.safe);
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
        // to the common widths or safety flag; any exception rejects the step.
        for (const auto& local: results) {
            merge_widths(work.reach_width, local.reach_width);
            merge_widths(work.endpoint_width, local.endpoint_width);
            work.safe = work.safe && local.safe;
        }
        for (const auto& local: results)
            if (local.error) std::rethrow_exception(local.error);
    }
}

// The native numerical result owns the QR frame and continuation.
// Carry it intact, rather than composing or restarting from its materialized
// physical endpoint. Fixed observation windows synchronize the two modes;
// the native solver may take several certified substeps inside a window.
void compare_arch_window(ComparisonGroup& group, const ValidatedVectorMultivariateFunction& field,
                         const GradedTaylorSeriesIntegrator& integrator,
                         const StepSizeType& start, const StepSizeType& duration,
                         const StateAxes& axes, bool parallel_patches, bool retain_plot, bool progress,
                         bool require_symbolic, ModelWork& work) {
    const auto master = group.model.parameter_domain();
    const StepSizeType stop = start + duration;
    const StepSizeType configured_step(0.02);
    StepSizeType time = start;
    while (time < stop) {
        if (work.native_step_calls >= 100000u)
            throw std::runtime_error("Too many native integration requests in one observation window");
        // Adaptive durations are binary64 values, but their exact dyadic
        // sum and the remaining time need not themselves be binary64.
        // Match the validated evolver: round the positive cap downward,
        // never round the accumulated time or advance past the window.
        const auto remaining = stop - time;
        if (!group.step_history) group.step_history.emplace(configured_step);
        const auto proposed = group.step_history->propose(remaining);
        const auto maximum_step = EvolutionDetail::limit_step_to_remaining_time(proposed, remaining);
        const auto request = group.carried
            ? ValidatedIntegrationRequest(field, *group.carried, suggest(maximum_step))
            : ValidatedIntegrationRequest(field, group.model.state_function(), suggest(maximum_step), time);
        const auto step_start = Bench::Clock::now();
        ++work.native_step_calls;
        if (progress && (work.native_step_calls == 1u || work.native_step_calls % 50u == 0u))
            std::cerr << "CVDP23: native request " << work.native_step_calls
                      << " at t=" << time.get_d() << ", cap=" << maximum_step.get_d() << std::endl;
        auto step = [&]() {
            try {
                return integrator.step(request);
            } catch (const std::exception& error) {
                std::ostringstream message;
                message << std::setprecision(17)
                        << "Native CVDP integration failed: time=" << time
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
            !step.has_affine_continuation())
            throw std::runtime_error("Invalid or missing native QR continuation certificate");
        if (require_symbolic && step.symbolic_continuation() == nullptr)
            throw std::runtime_error("Requested symbolic remainder but native step has no symbolic continuation");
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
                                         Widths& endpoint_width, bool& safe) {
            for (const auto& reach: reaches) {
                auto tube_domain = reach.domain();
                for (SizeType j = 0u; j < d.dimension(); ++j)
                    tube_domain[j < time_index ? j : j + 1u] = d[j];
                const auto tube = UpperBoxType(Ariadne::apply(reach, tube_domain));
                if (!definitely(tube[axes[1]].upper_bound() < FloatDP(2.75_x, dp)) ||
                    !definitely(tube[axes[3]].upper_bound() < FloatDP(2.75_x, dp)))
                    safe = false;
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
        work.safe = work.safe && local_ranges.safe;
        const auto errors = step.evolve_model().errors();
        if (errors.size() != axes.size())
            throw std::runtime_error("Native CVDP endpoint error dimension mismatch");
        for (SizeType i = 0u; i < axes.size(); ++i) {
            const double error = errors[axes[i]].get(dp).raw().get_d();
            if (!std::isfinite(error) || error < 0.0)
                throw std::runtime_error("Nonfinite or invalid native CVDP comparison model error");
            work.endpoint_error = std::max(work.endpoint_error, error);
            work.endpoint_errors[i] = std::max(work.endpoint_errors[i], error);
            work.last_endpoint_errors[i] = error;
        }
        work.range_ms += Bench::elapsed_ns(range_start, Bench::Clock::now()) / 1e6;
        if (!local_ranges.safe) ++work.possible_violations;
        if (retain_plot)
            for (const auto& reach: reaches)
                work.plot_slabs.push_back({reach, group.domains, time_index});
        EvolutionDetail::observe_adaptive_step(group.step_history, configured_step, maximum_step, h);
        time = time + h;
        if (progress && work.native_step_calls == 1u)
            std::cerr << "CVDP23: first native step accepted, h=" << h.get_d()
                      << ", integration ms=" << work.native_step_ms << std::endl;
        group.carried.emplace(std::move(step));
    }
}

ModelComparison measure_model_comparison(const Enclosure& source, const std::vector<ExactBoxType>& domains,
                                         const ValidatedVectorMultivariateFunction& field,
                                         const GradedTaylorSeriesIntegrator& integrator,
                                         const StateAxes& axes, const Options& options, bool shared) {
    ModelComparison m;
    m.models = shared ? 1u : domains.size();
    const char* mode = shared ? "shared" : "autonomous";
    std::cerr << "CVDP23 " << mode << ": preparing " << m.models << " initial model(s)" << std::endl;
    const auto start = Bench::Clock::now();
    try {
        std::vector<ComparisonGroup> groups;
        groups.reserve(m.models);
        if (shared) {
            groups.push_back({source, domains, std::nullopt, std::nullopt});
        } else {
            for (const auto& d: domains) {
                if (d == source.parameter_domain()) {
                    groups.push_back({source, {d}, std::nullopt, std::nullopt});
                } else {
                    // The initial chart is identity on an unconstrained box.
                    // Construct the exact child identity directly; no generic
                    // restriction/composition/constraint reduction is needed.
                    groups.push_back({Enclosure(d, source.configuration()), {d}, std::nullopt, std::nullopt});
                    ++m.materializations;
                }
            }
        }
        m.setup_ms = Bench::elapsed_ns(start, Bench::Clock::now()) / 1e6;
        std::cerr << "CVDP23 " << mode << ": initial models ready in " << m.setup_ms
                  << " ms; starting integration" << std::endl;
        const StepSizeType horizon(options.duration), fixed_step(1u);
        StepSizeType time(0u);
        while (time < horizon) {
            const StepSizeType remaining = horizon - time;
            const StepSizeType h = remaining < fixed_step ? remaining : fixed_step;
            std::cerr << "CVDP23 " << mode << ": integrating window [" << time.get_d()
                      << ", " << (time + h).get_d() << "]" << std::endl;
            std::vector<ModelWork> work(groups.size());
            std::vector<std::exception_ptr> errors(groups.size());
            const int rounding_mode = std::fegetround();
            const auto run_group = [&](const SizeType& i) {
                try {
                    ScopedRoundingMode rounding(rounding_mode);
                    // The integrator is configured identically for each group;
                    // avoid sharing any mutable solver state across workers.
                    const GradedTaylorSeriesIntegrator local(integrator);
                    compare_arch_window(groups[i], field, local, time, h, axes,
                                        shared && options.parallel_patches, options.plot, i == 0u,
                                        options.symbolic_remainder != 0u, work[i]);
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
            Widths step_width{}, step_errors{};
            for (const auto& w: work) {
                m.work.possible_violations += w.possible_violations;
                m.work.parallel_patch_batches += w.parallel_patch_batches;
                m.work.parallel_patch_tasks += w.parallel_patch_tasks;
                m.work.native_step_calls += w.native_step_calls;
                m.work.native_steps += w.native_steps;
                m.work.native_reach_slabs += w.native_reach_slabs;
                m.work.native_step_ms += w.native_step_ms;
                m.work.range_ms += w.range_ms;
                m.work.safe = m.work.safe && w.safe;
                merge_widths(step_width, w.last_endpoint_width);
                merge_widths(step_errors, w.last_endpoint_errors);
                merge_widths(m.work.endpoint_errors, w.endpoint_errors);
                merge_widths(m.work.endpoint_width, w.endpoint_width);
                merge_widths(m.work.reach_width, w.reach_width);
                m.work.endpoint_error = std::max(m.work.endpoint_error, w.endpoint_error);
            }
            for (const auto& error: errors)
                if (error) std::rethrow_exception(error);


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
            m.final_errors = step_errors;
        }
        m.completed = true;
    } catch (const std::exception& error) {
        m.error = error.what();
    }
    m.total_ms = Bench::elapsed_ns(start, Bench::Clock::now()) / 1e6;
    std::cerr << "CVDP23 " << mode << ": completed=" << m.completed
              << ", accepted time=" << m.accepted_time << ", total ms=" << m.total_ms
              << (m.error.empty() ? "" : "; error: ") << m.error << std::endl;
    return m;
}

int run_model_comparison(const Options& options, Bench::CommandLine& cli) {
    std::cerr << "CVDP23: constructing model and initial box" << std::endl;
    RealVariable x1("x1"), y1("y1"), x2("x2"), y2("y2"), b("b");
    RealConstant mu("mu",1.0_dec);
    OrdinaryDifferentialAlgebraicEquation dynamics({dot(x1)=y1, dot(y1)=mu*(1-sqr(x1))*y1+b*(x2-x1)-x1,
        dot(x2)=y2, dot(y2)=mu*(1-sqr(x2))*y2-b*(x2-x1)-x2, dot(b)=0});
    const auto space = dynamics.state_space();
    const StateAxes axes{space.index(x1), space.index(y1), space.index(x2), space.index(y2), space.index(b)};
    const ValidatedVectorMultivariateFunction field = dynamics.function();
    GradedTaylorSeriesIntegrator integrator(StepMaximumError(options.step_maximum_error));
    integrator.set_maximum_spacial_order(static_cast<DegreeType>(options.spatial_order));
    integrator.set_minimum_spacial_order(static_cast<DegreeType>(options.spatial_order));
    integrator.set_maximum_temporal_order(static_cast<DegreeType>(options.temporal_order));
    integrator.set_minimum_temporal_order(static_cast<DegreeType>(options.temporal_order));
    if (options.symbolic_remainder != 0u)
        integrator.set_remainder_policy(SymbolicRemainderPolicy(options.symbolic_remainder));
    integrator.set_affine_preconditioning(AffinePreconditioningStrategy::QR, ExactDouble(options.qr_tolerance));
    const EnclosureConfiguration config(integrator.function_factory());
    const RealVariablesBox initial_set({1.25_dec<=x1<=1.55_dec,2.35_dec<=y1<=2.45_dec,1.25_dec<=x2<=1.55_dec,2.35_dec<=y2<=2.45_dec,1<=b<=3});
    const LabelledEnclosure initial(initial_set, space, config);
    const auto& source = initial.euclidean_set();
    if (source.state_dimension() != 5u || field.argument_size() != 5u ||
        field.result_size() != 5u || source.number_of_parameters() != 5u)
        throw std::logic_error("CVDP comparison dimension mismatch");
    std::cerr << "CVDP23: initial box ready; partitioning" << std::endl;
    const auto partition_start = Bench::Clock::now();
    std::vector<ExactBoxType> domains;
    if (options.partition_depth)
        domains = comparison_partition(source.parameter_domain(), axes, *options.partition_depth);
    else
        arch_initial_domains(source.parameter_domain(), domains);
    std::cerr << "CVDP23: " << domains.size() << " domains ready in "
              << Bench::elapsed_ns(partition_start, Bench::Clock::now()) / 1e6 << " ms" << std::endl;

    std::ofstream csv(options.csv, std::ios::out | std::ios::trunc);
    if (!csv) throw std::runtime_error("Cannot open CVDP model comparison CSV");
    csv << std::setprecision(17);
    csv << "sample,mode,duration,maximum_step,partition_depth,concurrency,parallel_patches,completed,accepted_time,accepted_windows,"
           "domains,models,materializations,parallel_patch_batches,parallel_patch_tasks,setup_ms,total_ms,"
           "range_work_ms,max_endpoint_error";
    for (const char* prefix: {"max_endpoint_width", "max_reach_width", "final_width"})
        for (const char* component: {"x1", "y1", "x2", "y2", "b"})
            csv << ',' << prefix << '_' << component;
    csv << ",native_step_calls,native_steps,native_reach_slabs,native_step_work_ms,steps_with_possible_violations,safe"
           ",step_maximum_error,qr_tolerance,spatial_order,temporal_order,remainder_policy,symbolic_remainder";
    for (const char* prefix: {"max_endpoint_error", "final_error"})
        for (const char* component: {"x1", "y1", "x2", "y2", "b"})
            csv << ',' << prefix << '_' << component;
    csv << '\n';
    Bench::Runner runner(cli);
    unsigned round = 0u;
    bool complete = true;
    ModelComparison autonomous, shared;
    const auto completed = runner.run("cvdp23-model-comparison", options.samples, [] {}, [&] {
        // Alternate order to limit first-run and cache bias in paired runs.
        if (options.mode == "shared") {
            shared = measure_model_comparison(source, domains, field, integrator, axes, options, true);
        } else if (options.mode == "autonomous") {
            autonomous = measure_model_comparison(source, domains, field, integrator, axes, options, false);
        } else if (round % 2u == 0u) {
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
                    << 0.02 << ',' << (options.partition_depth ? std::to_string(*options.partition_depth) : "arch-radius") << ','
                    << ThreadManager::instance().concurrency() << ',' << options.parallel_patches << ',' << m.completed << ',' << m.accepted_time << ','
                    << m.accepted_steps << ',' << domains.size() << ',' << m.models << ',' << m.materializations << ','
                    << m.work.parallel_patch_batches << ',' << m.work.parallel_patch_tasks << ','
                    << std::llround(m.setup_ms) << ',' << std::llround(m.total_ms) << ','
                    << std::llround(m.work.range_ms) << ',' << m.work.endpoint_error;
                for (const auto& widths: {m.work.endpoint_width, m.work.reach_width, m.final_width})
                    for (const double width: widths) csv << ',' << width;
                csv << ',' << m.work.native_step_calls << ','
                    << m.work.native_steps << ',' << m.work.native_reach_slabs << ','
                    << std::llround(m.work.native_step_ms) << ',' << m.work.possible_violations << ','
                    << (m.completed && m.work.safe) << ','
                    << options.step_maximum_error << ',' << options.qr_tolerance << ','
                    << options.spatial_order << ',' << options.temporal_order << ','
                    << (options.symbolic_remainder == 0u ? "interval" : "symbolic") << ','
                    << options.symbolic_remainder;
                for (const auto& errors: {m.work.endpoint_errors, m.final_errors})
                    for (const double error: errors) csv << ',' << error;
                csv << '\n';
                LOGGING_PRINTLN("CVDP23 model comparison | mode=" << mode << " | complete=" << m.completed
                    << " | windows=" << m.accepted_steps << " | accepted time=" << m.accepted_time
                    << " | possible violation steps=" << m.work.possible_violations
                    << " | patch batches=" << m.work.parallel_patch_batches
                    << " | patch tasks=" << m.work.parallel_patch_tasks
                    << " | native steps=" << m.work.native_steps
                    << " | native calls=" << m.work.native_step_calls
                    << " | native ms=" << std::llround(m.work.native_step_ms)
                    << " | range ms=" << std::llround(m.work.range_ms) << " | ms=" << std::llround(m.total_ms))
                if (!m.completed) {
                    LOGGING_PRINTLN("CVDP23 model comparison failed: " << m.error)
                }
                complete = complete && m.completed && (!options.require_safe || m.work.safe);
                if (options.plot && !m.work.plot_slabs.empty()) {
                    const RealVariable x("x1"), y("y1");
                    const ComparisonPlot shape(m.work.plot_slabs, space);
                    const std::string name = "CVDP23-" + std::string(mode) + "-sample-" +
                                             std::to_string(round - cli.warmups() + 1u) +
                                             (m.completed ? "" : "-partial");
                    // Native drawing of the reach images, with ARCH axes and colour.
                    Ariadne::plot(name.c_str(), Axes2d(-2.5, x, 2.5, -4.05, y, 4.05), orange, shape);
                    LOGGING_PRINTLN("CVDP23 reach plot written: " << name)
                }
            };
            if (options.mode != "shared") write("autonomous", autonomous);
            if (options.mode != "autonomous") write("shared", shared);
            csv.flush();
            if (!csv) throw std::runtime_error("Failed to write CVDP model comparison CSV");
        }
        ++round;
    });
    if (completed.size() != options.samples)
        throw std::runtime_error("Incorrect CVDP model comparison sample count");
    return complete ? 0 : 2;
}


} // namespace

int main(int argc, const char* argv[]) {
    try {
        Options options;
        Bench::CommandLine cli;
        ThreadManager::instance().set_maximum_concurrency();
        cli.add(threading_command_line_contribution());
        cli.add(CommandLineContribution("evolution-cvdp23-benchmark", argument_parsers(options)));
        if (!cli.acquire(argc, argv)) return 0;
        return run_model_comparison(options, cli);
    } catch (const std::exception& error) {
        LOGGING_PRINTLN("benchmark_cvdp23: " << error.what())
        return 1;
    }
}
