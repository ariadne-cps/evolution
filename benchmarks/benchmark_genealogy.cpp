/***************************************************************************
 *            benchmark_genealogy.cpp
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

/** @file benchmarks/benchmark_genealogy.cpp
 *  @brief Compare flat evolution with native and projected retained genealogy.
 */

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <optional>
#include <sstream>
#include <stdexcept>
#include <string>
#include <vector>

#if defined(__linux__) || defined(__APPLE__)
#include <sys/resource.h>
#endif
#if defined(__linux__)
#include <unistd.h>
#endif

#include "evolution/continuous_time_evolver.hpp"
#include "evolution/discrete_time_evolver.hpp"
#include "evolution/discrete_time_inclusion_evolver.hpp"
#include "evolution/hybrid_continuous_time_evolver.hpp"
#include "evolution/hybrid_evolution_tree.hpp"
#include "integration/integrator.hpp"
#include "system/difference_algebraic_equation.hpp"
#include "system/difference_algebraic_inclusion.hpp"
#include "system/hybrid_automata.hpp"
#include "threading/thread_manager.hpp"
#include "threading/threading_command_line_interface.hpp"

#include "ariadne-benchmarking.hpp"

using namespace Ariadne;
namespace Bench = Ariadne::Benchmarking;

namespace {

struct Options {
    std::string scenario = "continuous-equation";
    std::string mode = "verify";
    std::string csv = "genealogy-benchmark.csv";
    std::string semantics = "upper";
    unsigned ticks = 16u;
    unsigned samples = 1u;
    double duration = 1.0;
    double step = 0.0625;
    double radius = 2.0;
    double accuracy = 1e-6;
    bool split = false;
};

/** @brief Use the common logging/threading/benchmark command line. */
List<ArgumentParser> argument_parsers(Options& options) {
    List<ArgumentParser> parsers;
    auto string_arg = [&](const String& name, const String& description, std::string& setting) {
        parsers.append(make_valued_argument_parser("", name, description,
            [&setting](const String& value) -> VoidFunction {
                const std::string parsed(value);
                if (parsed.empty())
                    throw std::invalid_argument("expected nonempty text");
                return [&setting, parsed] { setting = parsed; };
            }));
    };
    auto positive = [&](const String& name, const String& description, double& setting) {
        parsers.append(make_valued_argument_parser("", name, description,
            [&setting](const String& value) -> VoidFunction {
                const std::string token(value);
                std::size_t used = 0u;
                const double parsed = std::stod(token, &used);
                if (used != token.size() || !std::isfinite(parsed) || parsed <= 0.0)
                    throw std::invalid_argument("expected finite positive number");
                return [&setting, parsed] { setting = parsed; };
            }));
    };
    auto count = [&](const String& name, const String& description, unsigned& setting) {
        parsers.append(make_valued_argument_parser("", name, description,
            [&setting](const String& value) -> VoidFunction {
                const unsigned parsed = Bench::parse_unsigned<unsigned>(value);
                if (parsed == 0u)
                    throw std::invalid_argument("expected positive integer");
                return [&setting, parsed] { setting = parsed; };
            }));
    };
    string_arg("scenario", "discrete-equation, discrete-inclusion, continuous-equation, continuous-inclusion, hybrid-urgent, hybrid-permissive", options.scenario);
    string_arg("mode", "verify, flat (where supported), tree-native or tree-projected", options.mode);
    string_arg("csv", "Output CSV path (timed modes only)", options.csv);
    string_arg("semantics", "upper or lower", options.semantics);
    count("ticks", "Discrete horizon (default: 16)", options.ticks);
    count("samples", "Measured samples (default: 1)", options.samples);
    positive("duration", "Continuous horizon (default: 1)", options.duration);
    positive("step", "Maximum continuous step (default: 1/16)", options.step);
    positive("radius", "Maximum enclosure radius (default: 2)", options.radius);
    positive("accuracy", "Integrator step maximum error (default: 1e-6)", options.accuracy);
    parsers.append(make_valued_argument_parser("", "split", "Enable UPPER subdivision: 0 or 1",
        [&options](const String& value) -> VoidFunction {
            const unsigned parsed = Bench::parse_unsigned<unsigned>(value);
            if (parsed > 1u)
                throw std::invalid_argument("split requires 0 or 1");
            return [&options, parsed] { options.split = parsed == 1u; };
        }));
    return parsers;
}

struct Memory {
    std::optional<std::uint64_t> resident_bytes;
    std::optional<std::uint64_t> peak_bytes;
};

/** @brief Process-wide memory diagnostics, never an allocation/ownership estimate. */
Memory memory_snapshot() {
    Memory result;
#if defined(__linux__)
    std::ifstream statm("/proc/self/statm");
    std::uint64_t total_pages = 0u;
    std::uint64_t resident_pages = 0u;
    const auto page_size = sysconf(_SC_PAGESIZE);
    if ((statm >> total_pages >> resident_pages) && page_size > 0)
        result.resident_bytes = resident_pages * static_cast<std::uint64_t>(page_size);
#endif
#if defined(__linux__) || defined(__APPLE__)
    struct rusage usage {};
    if (getrusage(RUSAGE_SELF, &usage) == 0 && usage.ru_maxrss >= 0) {
        auto peak = static_cast<std::uint64_t>(usage.ru_maxrss);
#if defined(__linux__)
        peak *= 1024u; // Linux reports KiB; macOS reports bytes.
#endif
        result.peak_bytes = peak;
    }
#endif
    return result;
}

struct Counts {
    std::size_t reach = 0u;
    std::size_t intermediate = 0u;
    std::size_t final = 0u;
    friend bool operator==(const Counts&, const Counts&) = default;
};

struct NativeCounts {
    std::size_t roots = 0u;
    std::size_t checkpoints = 0u;
    std::size_t edges = 0u;
    std::size_t committed = 0u;
    std::size_t pending = 0u;
    std::size_t retired = 0u;
    Counts outputs;
};

template<class OrbitType>
Counts collection_counts(const OrbitType& orbit) {
    return {orbit.reach().size(), orbit.intermediate().size(), orbit.final().size()};
}

/** @brief Traverse local results without requesting any aggregate collection. */
template<class OrbitType>
NativeCounts native_counts(const OrbitType& orbit) {
    const auto view = orbit.history().genealogy();
    if (!view)
        throw std::runtime_error("Missing native genealogy");
    NativeCounts counts;
    counts.roots = view->roots().size();
    view->visit_checkpoints([&](const GenealogyCheckpoint& entry) {
        ++counts.checkpoints;
        counts.edges += entry.incoming.size();
        switch (entry.status) {
            case GenealogyCheckpointStatus::COMMITTED: ++counts.committed; break;
            case GenealogyCheckpointStatus::PENDING: ++counts.pending; break;
            case GenealogyCheckpointStatus::RETIRED: ++counts.retired; break;
            default: throw std::runtime_error("Unknown checkpoint status");
        }
        const auto local = view->local_result(entry.id);
        if (local.has_value() != (entry.status == GenealogyCheckpointStatus::COMMITTED))
            throw std::runtime_error("Checkpoint status/result mismatch");
        if (!local)
            return;
        for (const auto& contribution: local->contributions) {
            switch (contribution.kind) {
                case EvolutionSetKind::REACH: ++counts.outputs.reach; break;
                case EvolutionSetKind::INTERMEDIATE: ++counts.outputs.intermediate; break;
                case EvolutionSetKind::FINAL: ++counts.outputs.final; break;
                default: throw std::runtime_error("Unknown contribution kind");
            }
        }
    });
    return counts;
}

template<class Collection>
std::vector<std::string> descriptions(const Collection& collection) {
    std::vector<std::string> result;
    result.reserve(collection.size());
    for (const auto& enclosure: collection) {
        std::ostringstream stream;
        stream << enclosure;
        result.push_back(stream.str());
    }
    std::sort(result.begin(), result.end());
    return result;
}

/** @brief Untimed equivalence check; not a general constrained-set proof. */
template<class Flat, class Tree>
void verify(Flat flat_run, Tree tree_run) {
    const auto flat = flat_run();
    const auto tree = tree_run();
    if (flat.has_history() || !tree.has_history() ||
        flat.semantics() != tree.semantics() || flat.time_domain_type() != tree.time_domain_type())
        throw std::runtime_error("Unexpected backend or evolution metadata");
    const auto native = native_counts(tree);
    const auto expected = collection_counts(flat);
    if (native.outputs != expected || collection_counts(tree) != expected)
        throw std::runtime_error("Flat/native/projected contribution counts differ");
    if (descriptions(flat.reach()) != descriptions(tree.reach()) ||
        descriptions(flat.intermediate()) != descriptions(tree.intermediate()) ||
        descriptions(flat.final()) != descriptions(tree.final()))
        throw std::runtime_error("Flat/tree enclosure descriptions differ");
    if (expected.final == 0u)
        throw std::runtime_error("No horizon result; choose a completed scenario");
    std::cout << "verified " << native.checkpoints << " checkpoints, "
              << native.edges << " edges, " << expected.reach << " reach, "
              << expected.intermediate << " intermediate, " << expected.final << " final\n";
}

struct Measurement {
    double generation_ns = 0.0;
    std::optional<double> native_query_ns;
    std::optional<double> first_read_ns;
    std::optional<double> repeated_read_ns;
    Memory before;
    Memory generated;
    Memory accessed;
    Counts outputs;
    std::optional<NativeCounts> native;
};

template<class Run>
Measurement measure(Run run, const std::string& mode) {
    Measurement result;
    result.before = memory_snapshot();
    const auto start = Bench::Clock::now();
    const auto orbit = run();
    result.generation_ns = Bench::elapsed_ns(start, Bench::Clock::now());
    result.generated = memory_snapshot();
    if (orbit.has_history() != (mode != "flat"))
        throw std::runtime_error("Unexpected backend ownership");

    if (mode == "tree-native") {
        const auto query_start = Bench::Clock::now();
        result.native = native_counts(orbit);
        result.native_query_ns = Bench::elapsed_ns(query_start, Bench::Clock::now());
        result.outputs = result.native->outputs;
    } else {
        const auto first_start = Bench::Clock::now();
        result.outputs = collection_counts(orbit);
        result.first_read_ns = Bench::elapsed_ns(first_start, Bench::Clock::now());
        const auto repeat_start = Bench::Clock::now();
        const auto repeated = collection_counts(orbit);
        result.repeated_read_ns = Bench::elapsed_ns(repeat_start, Bench::Clock::now());
        if (repeated != result.outputs)
            throw std::runtime_error("Collection counts changed after first read");
    }
    result.accessed = memory_snapshot();
    if (result.outputs.final == 0u)
        throw std::runtime_error("No horizon result; choose a completed scenario");
    return result;
}

template<class T>
void field(std::ostream& out, const std::optional<T>& value) {
    out << ',';
    if (value)
        out << *value;
}

void memory_fields(std::ostream& out, const Memory& memory) {
    field(out, memory.resident_bytes);
    field(out, memory.peak_bytes);
}

void write_header(std::ostream& out) {
    out << "scenario,mode,semantics,ticks,duration,step,radius,accuracy,split,concurrency,sample,"
           "generation_ns,native_query_ns,first_read_ns,repeated_read_ns,"
           "rss_before_bytes,peak_before_bytes,rss_generated_bytes,peak_generated_bytes,"
           "rss_accessed_bytes,peak_accessed_bytes,reach,intermediate,final,"
           "roots,checkpoints,edges,committed,pending,retired\n";
}

void write_row(std::ostream& out, const Options& options, unsigned sample, const Measurement& result) {
    out << std::setprecision(17) << options.scenario << ',' << options.mode << ',' << options.semantics
        << ',' << options.ticks << ',' << options.duration << ',' << options.step << ',' << options.radius
        << ',' << options.accuracy << ',' << options.split << ',' << ThreadManager::instance().concurrency()
        << ',' << sample << ',' << result.generation_ns;
    field(out, result.native_query_ns);
    field(out, result.first_read_ns);
    field(out, result.repeated_read_ns);
    memory_fields(out, result.before);
    memory_fields(out, result.generated);
    memory_fields(out, result.accessed);
    out << ',' << result.outputs.reach << ',' << result.outputs.intermediate << ',' << result.outputs.final;
    if (result.native) {
        const auto& native = *result.native;
        out << ',' << native.roots << ',' << native.checkpoints << ',' << native.edges
            << ',' << native.committed << ',' << native.pending << ',' << native.retired;
    } else {
        out << ",,,,,,";
    }
    out << '\n';
}

template<class Measure>
void run_measurements(const Options& options, unsigned warmups, Measure one) {
    std::ofstream csv(options.csv);
    if (!csv)
        throw std::runtime_error("Cannot open benchmark CSV");
    write_header(csv);
    for (unsigned i = 0u; i != warmups; ++i)
        (void)one();
    for (unsigned i = 0u; i != options.samples; ++i) {
        const auto result = one();
        write_row(csv, options, i + 1u, result);
        if (!csv)
            throw std::runtime_error("Cannot write benchmark CSV");
    }
    std::cout << "Wrote " << options.samples << " sample(s) to " << options.csv << '\n';
}

template<class Flat, class Tree>
void run_case(const Options& options, unsigned warmups, Flat flat_run, Tree tree_run) {
    if (options.mode == "verify") {
        verify(flat_run, tree_run);
        return;
    }
    run_measurements(options, warmups, [&]() {
        return options.mode == "flat" ? measure(flat_run, options.mode) : measure(tree_run, options.mode);
    });
}

/** @brief Check the projected collections against native contributions, not a retired Flat execution. */
template<class EnclosureType, class Tree>
void run_tree_case(const Options& options, unsigned warmups, Tree tree_run) {
    if (options.mode == "flat")
        throw std::invalid_argument("Flat execution retired for this scenario; use historical revision 8bd15b9");
    if (options.mode == "verify") {
        const auto orbit = tree_run();
        const auto native = native_counts(orbit);
        const auto projected = collection_counts(orbit);
        if (native.outputs != projected || native.pending != 0u || projected.final == 0u)
            throw std::runtime_error("Native/projected counts differ or run is incomplete");
        const auto view = orbit.history().genealogy();
        std::vector<std::string> reach, intermediate, final;
        view->visit_checkpoints([&](const GenealogyCheckpoint& entry) {
            const auto local = view->local_result(entry.id);
            if (!local)
                return;
            for (const auto& contribution: local->contributions) {
                const auto enclosure = contribution.enclosure.template get<EnclosureType>();
                if (!enclosure)
                    throw std::runtime_error("Unexpected native enclosure type");
                std::ostringstream stream;
                stream << *enclosure;
                switch (contribution.kind) {
                    case EvolutionSetKind::REACH: reach.push_back(stream.str()); break;
                    case EvolutionSetKind::INTERMEDIATE: intermediate.push_back(stream.str()); break;
                    case EvolutionSetKind::FINAL: final.push_back(stream.str()); break;
                    default: throw std::runtime_error("Unknown contribution kind");
                }
            }
        });
        std::sort(reach.begin(), reach.end());
        std::sort(intermediate.begin(), intermediate.end());
        std::sort(final.begin(), final.end());
        if (reach != descriptions(orbit.reach()) || intermediate != descriptions(orbit.intermediate()) ||
            final != descriptions(orbit.final()))
            throw std::runtime_error("Native/projected enclosure descriptions differ");
        std::cout << "verified native/projected " << native.checkpoints << " checkpoints, "
                  << native.edges << " edges, " << projected.reach << " reach, "
                  << projected.intermediate << " intermediate, " << projected.final
                  << " final (no independent Flat execution)\n";
        return;
    }
    run_measurements(options, warmups, [&]() { return measure(tree_run, options.mode); });
}

template<class Evolver, class Horizon>
void ordinary_case(Evolver& evolver, const Horizon& horizon, Semantics semantics,
                   const Options& options, unsigned warmups) {
    const auto initial = evolver.enclosure(ExactBoxType({{-1.0_x, 1.0_x}}));
    evolver.configuration().set_enable_subdivisions(options.split);
    const auto tree_run = [&] { return evolver.orbit(initial, horizon, semantics); };
    if constexpr (requires { evolver.orbit_flat(initial, horizon, semantics); }) {
        run_case(options, warmups,
            [&] { return evolver.orbit_flat(initial, horizon, semantics); }, tree_run);
    } else {
        run_tree_case<typename Evolver::EnclosureType>(options, warmups, tree_run);
    }
}

void continuous_case(ContinuousTimeEvolver<ValidatedTag>& evolver, Semantics semantics,
                     const Options& options, unsigned warmups) {
    evolver.configuration().set_maximum_step_size(ApproximateDouble(options.step));
    evolver.configuration().set_maximum_enclosure_radius(ApproximateDouble(options.radius));
    ordinary_case(evolver, Real(ExactDouble(options.duration)), semantics, options, warmups);
}

void hybrid_case(const Options& options, unsigned warmups, Semantics semantics) {
    const RealVariable x("x"), y("y");
    const DiscreteLocation source(1), target(2);
    ContinuousTimeHybridAutomaton system;
    system.new_mode(source, {dot(x) = 1, dot(y) = 0});
    system.new_mode(target, {dot(x) = 0, dot(y) = 0});
    system.new_transition(source, DiscreteEvent("jump"), target,
        {next(x) = x, next(y) = y}, x >= 0,
        options.scenario == "hybrid-urgent" ? EventKind::URGENT : EventKind::PERMISSIVE);

    HybridContinuousTimeEvolver<ValidatedTag> flat(system), tree(system);
    const TaylorPicardIntegrator integrator(StepMaximumError(options.accuracy));
    for (auto* evolver: {&flat, &tree}) {
        evolver->set_integrator(integrator);
        evolver->configuration().set_maximum_step_size(ApproximateDouble(options.step));
        evolver->configuration().set_maximum_enclosure_radius(ApproximateDouble(options.radius));
        evolver->configuration().set_enable_subdivisions(options.split);
    }
    flat.set_evolution_backend_factory(FlatHybridEvolutionBackendFactory());
    tree.set_evolution_backend_factory(TreeHybridEvolutionBackendFactory(
        ParentCheckpointAdmissionPolicy{}, NoRecombinationPolicy{}));
    const auto initial = flat.enclosure(HybridExactBox(source, RealSpace({x, y}),
        ExactBoxType({{-0.5_x, -0.25_x}, {0.0_x, 0.0_x}})));
    const HybridTime horizon(ExactDouble(options.duration), 2u);
    run_case(options, warmups,
        [&] { return flat.orbit(initial, horizon, semantics); },
        [&] { return tree.orbit(initial, horizon, semantics); });
}

} // namespace

int main(int argc, const char* argv[]) {
    try {
        Options options;
        Bench::CommandLine cli;
        ThreadManager::instance();
        cli.add(threading_command_line_contribution());
        cli.add(CommandLineContribution("evolution-genealogy-benchmark", argument_parsers(options)));
        if (!cli.acquire(argc, argv))
            return 0;
        if (options.mode != "verify" && options.mode != "flat" &&
            options.mode != "tree-native" && options.mode != "tree-projected")
            throw std::invalid_argument("Unknown mode");
        if (options.semantics != "upper" && options.semantics != "lower")
            throw std::invalid_argument("Unknown semantics");
        const auto semantics = options.semantics == "upper" ? Semantics::UPPER : Semantics::LOWER;
        if (options.split && semantics == Semantics::LOWER)
            throw std::invalid_argument("Independent LOWER subdivision is not supported");
        const RealVariable x("x"), u("u");
        if (options.scenario == "discrete-equation") {
            const DifferenceAlgebraicEquation system(List<PrimedRealAssignment>{next(x) = x + 1});
            DiscreteTimeEvolver<ValidatedTag> evolver(system);
            evolver.configuration().set_maximum_enclosure_radius(options.radius);
            ordinary_case(evolver, Integer(options.ticks), semantics, options, cli.warmups());
        } else if (options.scenario == "discrete-inclusion") {
            const DifferenceAlgebraicInclusion system(List<PrimedRealAssignment>{next(x) = x + u},
                RealVariablesBox({Real(-1 / 128_q) <= u <= Real(1 / 128_q)}));
            DiscreteTimeInclusionEvolver evolver(system);
            evolver.configuration().set_maximum_enclosure_radius(options.radius);
            ordinary_case(evolver, Integer(options.ticks), semantics, options, cli.warmups());
        } else if (options.scenario == "continuous-equation") {
            const OrdinaryDifferentialAlgebraicEquation system({dot(x) = 1});
            TaylorPicardIntegrator integrator(StepMaximumError(options.accuracy));
            ContinuousTimeEvolver<ValidatedTag> evolver(system, integrator);
            continuous_case(evolver, semantics, options, cli.warmups());
        } else if (options.scenario == "continuous-inclusion") {
            const OrdinaryDifferentialAlgebraicInclusion system({dot(x) = u},
                RealVariablesBox({Real(-1 / 128_q) <= u <= Real(1 / 128_q)}));
            TaylorPicardIntegrator integrator(StepMaximumError(options.accuracy));
            ContinuousTimeEvolver<ValidatedTag> evolver(system, integrator,
                ConstantApproximation(), ConstantApproximation());
            continuous_case(evolver, semantics, options, cli.warmups());
        } else if (options.scenario == "hybrid-urgent" || options.scenario == "hybrid-permissive") {
            hybrid_case(options, cli.warmups(), semantics);
        } else {
            throw std::invalid_argument("Unknown scenario");
        }
        return 0;
    } catch (const std::exception& error) {
        std::cerr << "benchmark_genealogy: " << error.what() << '\n';
        return 1;
    }
}
