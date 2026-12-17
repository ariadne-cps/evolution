# Evolution contracts by numerical paradigm

The numerical paradigm is an explicit template argument, without a default:

| Family | Approximate trajectories | Validated enclosures |
| --- | --- | --- |
| Continuous | `ContinuousTimeEvolver<ApproximateTag>` | `ContinuousTimeEvolver<ValidatedTag>` |
| Hybrid continuous | `HybridContinuousTimeEvolver<ApproximateTag>` | `HybridContinuousTimeEvolver<ValidatedTag>` |
| Discrete | Planned; incomplete primary template | `DiscreteTimeEvolver<ValidatedTag>` |
| Hybrid discrete | Native system and both algorithms planned | Native system and both algorithms planned |

The canonical family headers include the implemented specializations. Each
specialization owns its numerical implementation, in a corresponding
`*_approximate_evolver` or `*_validated_evolver` header/source. The former
evolver names and headers are removed, without compatibility aliases or
wrappers. Discrete iteration keeps its own numerical kernel.

## Distinct interfaces and results

`EvolverInterface<P, System, Initial, Termination>` has two explicit partial
specializations. Each exposes `Paradigm`, `SystemType`, `InitialType`,
`TerminationType`, `OrbitType`, and `ResultType`, plus polymorphic `system()`
and owning `clone()` access.

- The approximate interface accepts `orbit(initial, termination)`. Continuous
  initial data are lists of labelled approximate points; hybrid initial data
  are hybrid approximate points. Their orbits contain sampled curves. The
  native box/set and multiple-trajectory overloads remain available.
- The validated interface accepts `orbit(initial, termination, semantics)`.
  Initial data and results use labelled or hybrid enclosures. `EnclosureType`
  and `EnclosureListType` belong to this interface only. Existing box/set
  overloads, integration selection, flat/tree backends and certificates remain.

UPPER/LOWER is independent of the paradigm. An approximate trajectory cannot
request LOWER or UPPER, and a validated call must supply its set semantics.
The numerical capability gates still apply: for example ODAI and timed hybrid
flows currently support UPPER only. This migration adds no inner certificates.

Configurations and hybrid interfaces, bases and factories also carry the
paradigm. `EvolutionTraits<P, System>` associates only implemented combinations:
ODAE and ODAI have both continuous paradigms, with explicit sampling policies
required for approximate ODAI, and
`DifferenceAlgebraicEquation` has validated discrete evolution. Hybrid model traits select the
corresponding hybrid interface; its runtime model capability checks remain.
Structured approximate ODAI use an explicit input policy; interval-Taylor
multifunctions remain rejected. No approximate discrete algorithm is hidden
behind a fallback. Unsupported template combinations remain incomplete.
Tag inheritance does not enable dispatch to another paradigm specialization.

## Python and migration boundary

The existing bindings use the established Python template registry:
`ContinuousTimeEvolver[ApproximateTag]`,
`ContinuousTimeEvolver[ValidatedTag]`,
`DiscreteTimeEvolver[ValidatedTag]`, and
`HybridContinuousTimeEvolver[ApproximateTag]`.
The registered concrete classes have explicit names such as
`ContinuousTimeApproximateEvolver` and `ContinuousTimeValidatedEvolver`.
Existing configuration/result bindings are migrated with their owning types.
The hybrid validated bindings and full Python/C++ tutorial parity remain the
final Evolution activity, as previously agreed. An absent Python registry
entry does not claim an absent C++ implementation.

## Verification and remaining work

Compile-time contracts check paradigm identity, distinct initial/result types,
the two orbit signatures, unsupported systems and incomplete combinations.
Polymorphic runtime tests exercise continuous approximate/validated clocks and
hybrid approximate flow through owning clones. Existing numerical suites cover
the migrated specializations, including global time, inclusions and events.
Python tests check specialization selection, unsupported registry keys and
rejection of invalid orbit signatures. Installation and the existing C++/Python
tutorials must still work with the new names.

Next, complete missing numerical capabilities and the native hybrid discrete
model in the [system-family roadmap](system_families_design.md). Factor common
infrastructure only where input/result and certificate contracts agree. Keep
sampling policies, further parameter capabilities, contact handling, converters and final
Python tutorial parity as explicit unfinished activities.

Explicit fixed parameter values are now supported by ordinary and hybrid ODAE
approximate constructors, retaining the same paradigm interface and physical
state dimension. See [approximate parameter selection](approximate_constant_parameters_design.md).
The corresponding Python constructor bindings remain deferred to the final
binding/tutorial phase.

ContinuousDynamics is now shared metadata without a paradigm tag, extracted
into its own public header/source. Both continuous SystemType aliases use this
owning ODAE/ODAI view; numerical kernels and policies stay in the evolvers. The
original declarations are retained. Existing Python ODAE construction is ported
to the explicit equation overload; new sampling bindings remain deferred.

For state-only downstream paving representations, `ContinuousDynamics` exposes
`StateSpaceType` and `state_auxiliary_mapping()`. The latter returns the exact
auxiliary function of an autonomous, unparameterised equation (or an empty
mapping for an inclusion) and rejects models with time or parameter arguments.
It does not project away arguments or change the evolution algorithms.

## Temporal domain type

`TimeDomainType` (`DISCRETE`, `CONTINUOUS`, `UNSPECIFIED`) classifies the temporal
model, not the numerical representation of time or the presence of hybrid events.
Its declaration is in `evolution/time_domain_type.hpp`. The generic evolver
interface exposes `time_domain_type()` as a static constexpr query of the
system-family trait; the branching approximate hybrid discrete evolver follows
the same contract. The producing evolver transfers the classification to the
returned Orbit, including hybrid projections and continuous backend results.
Orbit keeps this metadata at runtime so shared enclosure and sampled result types
need no additional template parameter. Unannotated manually constructed orbits
can retain `UNSPECIFIED`. This metadata alone provides no coverage or interpolation
certificate.

## Hybrid orbit generating semantics

Hybrid enclosure orbits now share the ordinary `semantics()` contract. A manual or default orbit has NONE; approximate continuous single/list orbits and the discrete branching path collection always report NONE. Discrete UPPER and LOWER projections retain the semantics of their typed explorations, including blocked or uncertified results. Flat and Tree continuous backends retain explicit generating semantics; a standalone backend without an explicit declaration reports NONE (the tree's internal conservative scheduling default is unchanged). The continuous evolver fills missing metadata from custom backends and rejects contradictions, as for time domain type. Python exposes the same query on the existing hybrid orbit bindings. Generating semantics does not certify coverage, nonemptiness, horizon completion, or compatible witnesses across time. Hybrid STL monitoring and jump-time semantics remain separate future design work.

## Revised ordinary evolution policy (2026-12-17)

Numerical subdivision is being removed from Evolution. Ordinary validated
continuous and discrete equations and inclusions no longer split initial
or evolved enclosures, including UPPER. The radius limit only affects the
existing LOWER stopping policy. One ordered enclosure sequence represents
the entire numerical evolution of the admitted source, not a single
physical solution. Independent approximate samples remain independent
sequences. The goal is flat ordinary histories and hybrid genealogies
only for genuine alternatives and recombination. See evolution_tree_design.md
for migration status; hybrid numerical subdivision is not removed by this
first change.

The hybrid validated continuous numerical producer also no longer subdivides
wide UPPER enclosures. Radius-based LOWER stopping is preserved. Genuine
physical transition alternatives and recombination remain supported. The
legacy synthetic scheduler subdivision operation is scheduled for removal
in the following change, not used by the built-in numerical producers.

## Common genealogy with initial partition only (2026-12-17)

Retain EvolutionHistory and its linear per-node checkpoint sequences for
ordinary and hybrid models. Optional initial-domain partitioning is allowed,
including at zero horizon. Runtime numerical subdivision is prohibited.
Initial partitioning requires collective UPPER coverage and independently
certified LOWER initial witnesses; it is not the radius-based LOWER stopping
policy. Physical hybrid transitions and recombination remain supported.
The runtime subdivision operation is removed from the hybrid scheduler;
initial partition admission and ordinary recombination are subsequent work.

The initial subdivision setting is shared by ordinary and hybrid validated
configurations, independently of UPPER and LOWER. Admission occurs before
any step or event processing; an initial partition edge is not a propagation
step. The caller supplies the actual admissible source, never reached work.
No runtime subdivision is permitted. The hybrid discrete hard node budget
includes admission nodes; custom hybrid continuous backends must implement
admission explicitly or reject a nonzero depth. See the evolution tree design
journal for implementation and verification details.
