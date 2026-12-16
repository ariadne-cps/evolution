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
 *  @brief ARCH SPRE22 splitting and recombination baseline without drawing.
 *  @details Model and safety predicates adapted from ariadne-cps/arch
 *  at 0b6fcf333ef4018bbca0092dea8e3a6abe0263f1, suite/nln/SPRE22.hpp.
 */

#include <cfenv>
#include <cmath>
#include <exception>
#include <fstream>
#include <iomanip>
#include <optional>
#include <stdexcept>
#include <string>
#include <vector>

#include "algebra/matrix.hpp"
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
#include "logging/logging.hpp"
#include "system/hybrid_automata.hpp"
#include "threading/floating_point_environment.hpp"
#include "threading/thread_manager.hpp"
#include "threading/threading_command_line_interface.hpp"
#include "threading/workload.hpp"

#include "ariadne-benchmarking.hpp"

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
    auto flag = [&](const String& name, const String& description, bool& setting) {
        parsers.append(make_valued_argument_parser("", name, description,
            [&setting](const String& value) -> VoidFunction {
                const unsigned n = Bench::parse_unsigned<unsigned>(value);
                if (n > 1u)
                    throw std::invalid_argument("expected 0 or 1");
                return [&setting, n] { setting = n == 1u; };
            }));
    };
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

void configure(HybridContinuousTimeEvolver<ValidatedTag>& evolver, bool recombine) {
    StepMaximumError max_err = 8e-5;
    GradedTaylorSeriesIntegrator integrator(max_err);
    integrator.set_dynamic_directional_continuation(false);
    integrator.set_remainder_policy(SymbolicRemainderPolicy(32u));
    integrator.set_affine_preconditioning(AffinePreconditioningStrategy::QR, ExactDouble(8e-5));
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
                    const HybridTime& horizon) {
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

        if (ThreadManager::instance().concurrency() < 2u) {
            LOGGING_PRINTLN("Warning: SPRE reference requires multithreading for practical runtimes; use --concurrency max.")
        }
        if (!options.recombine && options.duration >= 200.0) {
            LOGGING_PRINTLN("Warning: full SPRE without recombination can be prohibitively expensive; prefer a bounded diagnostic horizon.")
        }

        const auto problem = make_space_rendezvous_problem();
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
            last = measure(evolver, problem.initial_set, problem.safe_set, horizon);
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
