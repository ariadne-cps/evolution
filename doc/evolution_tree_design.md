# Evolution tree design

The hybrid evolver separates numerical propagation from execution and result
storage. Flat and Tree implement the same step/result contract. Tree has one
checkpoint scheduler with configurable admission, grouping, evaluation timing,
dispatch, numerical recombination and acceptance. All modes use the same
DynamicWorkload for sequential and concurrent execution.

The generic append/prune genealogy belongs to
`ariadne-cps/tree/doc/derivation_tree_design.md`. Hybrid trajectory semantics and
all scheduling decisions belong to Evolution.

## Numerical work and Orbit contributions

`HybridEvolutionWorkItem` contains a HybridEnclosure and a processing phase:
PROCESS_STARTING_EVENTS or EVOLVE_CONTINUOUSLY. The enclosure retains its own
numerical configuration. The evolver's callback returns a complete
`HybridEvolutionStepResult` containing:

- explicitly classified reach, intermediate and final contributions;
- successors classified as continuation, transition, subdivision or reconditioning;
- transition event, kind, crossing information and whole-source resolution evidence;
- a local stop reason.

An intermediate contribution does not schedule work implicitly. A final
contribution can coexist with successors. Exhausting work does not invent a
final contribution. The backend publishes a successful result before any of its
successors executes. A failed callback leaves incomplete history and prohibits
Orbit release; outstanding workers are joined before propagating failure.

`HybridContinuousTimeEvolverBase<ValidatedTag>::set_evolution_backend_factory()` clones immutable factory
settings. Each orbit() call creates independent run state, supplies semantics,
runs the same numerical callback and releases a conventional Orbit. Numerical
propagation and termination rules are independent of the selected backend.

## Flat backend

`FlatHybridEvolutionBackendFactory{}` is the evolver default. It has no
backend-specific configuration. All successors enter DynamicWorkload
immediately; contributions are accumulated directly into Orbit under a result
lock. It records no genealogy and performs no recombination.

Both backends use ThreadManager's concurrency setting: zero executes directly,
positive concurrency uses available workers. Concurrency is not duplicated in
backend configuration.

## Trajectory history

`HybridEvolutionTree` is
`DerivationTree<HybridEvolutionTrajectory, HybridEvolutionTrajectoryMetadata>`.
Each node owns an ordered vector of entries. An entry stores a work item, its
optional same-trajectory predecessor and its optional committed result.
`HybridEvolutionCheckpointId` identifies a node and entry index.

Pure continuous continuations and reconditioning append entries in the same
node. A sole urgent/impact transition continues that node only with certified
FULL_SOURCE resolution and whole-trajectory eligibility. Permissive/unresolved
transitions and distinct alternatives create child trajectories. Every
subdivision creates explicit child trajectories, under every admission policy;
scheduling no longer changes how splitting is represented.

Node metadata records the origin entry/successor, local completion, pending
entry count, whole-trajectory eligibility, recombined checkpoint provenance and
an optional recombination time barrier. A complete node can have incomplete
descendants. Completion is published only after its results and children.

There is one retirement representation: the trajectory's retired_entries.
Processed entries retain their original results; replaced pending entries retain
provenance and have no fabricated result. There is one replacement-provenance
representation: recombined_checkpoints, including for sibling-only merges.
Replacements are attached below their nearest common ancestor. Their position
in the genealogy does not override admission dependencies.

## One checkpoint scheduler

Every policy shares:

- ready: eligible checkpoints, each backed by a workload token;
- waiting: unprocessed checkpoints withheld from execution;
- in-flight count: claimed numerical computations that have not published.

There is no second parent-first execution branch or separate per-parent
ready/waiting data structure. The scheduler claims and snapshots work under its
lock, performs numerical evolution without the lock, then publishes results,
creates successor records and applies admission under the same lock.
Recombination currently runs under that publication lock as well. Numerical
propagation can run in parallel; concurrent merge construction is not implemented.

A batch is complete only when ready is empty and the in-flight count is zero.
Retired workload tokens can outlive their checkpoints and become harmless
no-ops. A policy cannot select unknown, retired or duplicate pending work; it
must admit a nonempty selection if the batch is complete and waiting remains.

### Admission

`HybridCheckpointAdmissionPolicy` separates admission from genealogy and dispatch.
It decides whether a successor is immediately ready, selects eligible waiting
IDs after publication and chooses the queue used for recombination. select_next
receives batch_complete and can return no work at intermediate publications.

| Policy | Immediately ready | Waiting release | Merge queue |
| --- | --- | --- | --- |
| ParentCheckpointAdmissionPolicy | Continuations, reconditioning, subdivisions and certified same-node transitions | When the producing continuous family has finished | WAITING |
| ImmediateCheckpointAdmissionPolicy | Every successor | No ordinary waiting | READY |
| LocationCheckpointAdmissionPolicy | Continuous successors in the current location | At the batch barrier, all waiting IDs in the first waiting location | WAITING |

Parent admission is the default. A continuous family includes a trajectory and
all descendants born by subdivision, excluding its discrete descendants.
Discrete successors wait for all pieces of that family. Independent completed
families can release descendants while other families still run, so parent
admission does not impose a global level barrier. For a recombined replacement,
all source-family dependencies are followed through checkpoint provenance;
attachment below a completed common ancestor cannot release it prematurely.

Location admission runs one location at a time. Every transition waits,
including self-loops and certified transitions preserving trajectory identity.
At a barrier all compatible waiting checkpoints can be recombined across
parents, then all checkpoints of the first waiting location become ready.
Waiting for other locations can persist through multiple batches and absorb
later compatible arrivals. There is no physical-time synchronisation or clock
shift. Arrival order decides the next location, not a configurable priority.

### Grouping

`HybridRecombinationGroupingPolicy` is the single grouping interface. It receives
explicit pending checkpoint IDs rather than deriving eligibility from topology.

- NoRecombinationPolicy disables numerical recombination.
- AllCompatibleRecombinationPolicy groups all compatible pending checkpoints,
  without time-spread or cardinality limits. Disjoint physical time intervals
  are allowed; the numerical recombiner covers their clock values.
- WindowRecombinationPolicy(max_group_size, max_time_spread, scope) bounds group
  cardinality and the hull of time ranges. ANY allows nonadjacent checkpoints
  but requires overlap with the group anchor. SIBLINGS selects consecutive
  compatible sibling seeds and permits disjoint times within the time span.
- ProximityRecombinationPolicy(maximum_center_distance, max_group_size,
  maximum_enclosure_radius, scalings) groups spatially nearby checkpoints across
  arbitrary parents and disjoint clock intervals. Its normalized infinity-norm
  diameter bounds every pair of centres, rather than linking a chain of close
  neighbours. State bounds are evaluated over the current reduced parameter
  domain; the optional preview radius bounds their unscaled bounding hull.
  The numerical context must also specify a radius limit when the actual
  recombined output must satisfy it: a small source hull does not guarantee a
  small validated output.

AllCompatible and Window share HybridRecombinationScope: ANY or SIBLINGS.
SIBLINGS requires the same immediate genealogy parent and successor meaning
(kind, event and event kind). Replacement provenance preserves that meaning
when an early merge is considered again. ANY imposes no parent restriction.

Proximity uses an immutable balanced spatial index built for each selection,
evaluates each candidate's geometry once, and greedily selects disjoint groups
of at most the requested size. It does not promise an optimal partition.
Unprocessed replacement seeds are excluded until they execute: repeatedly
merging a held replacement can accumulate residual parameters without any
reconditioning or physical evolution. Original singleton candidates remain
available for later arrivals. The numerical recombiner still preserves all
source constraints and clocks; grouping only controls which union is attempted.

The backend independently requires equal locations, processing phases, state
and auxiliary spaces, exact previous-event histories and structurally identical
symbolic auxiliary maps. Neither common ancestry nor geometric overlap proves
compatibility or the numerical covering contract.

### Evaluation timing

`HybridRecombinationTriggerPolicy` receives a publication/admission boundary,
the pending queue and the global committed-step count. The count has the same
meaning under every admission policy.

- BeforeAdmissionRecombinationTriggerPolicy is the default: before releasing
  eligible waiting work, or after each publication for immediate ready admission.
  It replaces separate parent-completion and location-synchronisation triggers.
- AfterEachStepRecombinationTriggerPolicy inspects the selected queue after
  every committed numerical result, allowing early waiting merges.
- EveryNStepsRecombinationTriggerPolicy(n) inspects every n global steps and
  flushes waiting work before admission. Immediate admission does not turn the
  flush into an inspection on every step.

At most one evaluation is made per publication. After recombination, eligibility
is recalculated before admitting replacements. Early waiting replacements stay
waiting until their admission conditions hold.

### Dispatch and acceptance

`HybridCheckpointDispatchPolicy` orders ready work independently of admission.
ImmediateCheckpointDispatchPolicy preserves FIFO. BoundedTimeLagCheckpointDispatchPolicy
moves a candidate to the tail while an earlier-time checkpoint of a different
trajectory is ready within max_time_lag, at most max_deferrals times. This
preserves the checkpoint and its physical time and does not wait indefinitely
for partners. Under location admission it only affects order inside that location;
it does not change when waiting sets become merge candidates.

`HybridRecombinationAcceptancePolicy` assesses a numerically valid result.
AcceptAllRecombinationsPolicy accepts every sound effective reduction.
RadiusTrendRecombinationAcceptancePolicy additionally requires a previously
executed continuous continuation with positive time progress, bounded observed
radius growth and bounded output amplification. It is an empirical quality gate,
not a contraction proof. It supports READY only: choosing it with enabled
WAITING recombination is rejected by both backend and factory. With no-op
grouping the unused acceptance gate has no effect.

## Temporal progress toward the run horizon

Flat and Tree share HybridEvolutionProgressTracker and expose a consistent
HybridEvolutionProgress snapshot through backend.progress(). Let t0 be the
initial enclosure's lower absolute-time bound, T the requested final time, and
D=max(0,T-t0). For the currently represented pending branches:

```text
C = sum(clamp(lower_time(checkpoint) - t0, 0, D)) + completed_terminal_branches * D
R = sum(max(0, T - lower_time(checkpoint)))
progress = C / (C + R)
```

C is credited_time, not accumulated numerical computation cost. Every new branch
inherits its elapsed prefix: splitting or a permissive transition at time 120
with t0=0 and T=200 creates another branch already 60% through the horizon,
not a new branch starting at zero. All sums include ready, waiting and in-flight
checkpoints. Claiming work, changing admission state or reordering the queue does
not alter the estimate. The bounds are conservative clock estimates, without
synchronising clocks or averaging a time interval's endpoints.

Publication removes the source's credit and remainder and registers every
successor's corresponding credit and remainder. An early-terminal checkpoint
has no future evolution to perform and contributes one complete horizon of
completion credit. A committed merge removes its source estimates and adds
its replacements' estimates; retired sources are not counted as terminal branches.
Rejected merges and retired no-op workload tokens leave the accounting unchanged.

For example, one set at time 120 with horizon 200 gives C=120, R=80 and 60%.
Two split pieces at the same time give C=240, R=160 and still 60%. Merging them
back into one gives 60% again. Accumulating hundreds of permissive branches
born at or after time 120 cannot by itself reset the indicator to zero.
The percentage can still change when topology changes the relative weights of
branches at different times, or when a replacement widens its clock bounds.
No monotonic smoothing hides these changes.

The numerical callback's continuous_evolution_time remains a separate diagnostic.
processed_time sums that value once per published computation, independently of
its number of Orbit contributions or successors. The built-in evolver reports
the upper range of its chosen parameter-dependent flow duration, clipped to the
remaining horizon. Structural steps contribute zero. This cumulative cost is
not used as the progress numerator: counting shared prefixes once in the numerator
but every new branch's future in the denominator would collapse progress during
progressive permissive transitions. Invalid cost metadata marks processed_time
unavailable (NaN) without resetting valid clock-based temporal progress.

These estimates are not CPU-time estimates, geometric probabilities or certified
completion bounds. Without a finite horizon or a finite initial/pending time
bound, remaining_time is unavailable and no temporal percentage is estimated
until successful exhaustion. Zero-length horizons avoid division by zero.
The displayed percentage is capped at 99 while work remains; complete is set
only after successful workload exhaustion, independent of final Orbit contributions.

Counters are updated incrementally under the publication mutex, without traversing
the full trajectory history. Snapshots are safe while numerical workers execute.
Factory-created Tree runs receive the same horizon as Flat. A directly constructed
Tree backend can call set_time_horizon() before run(); omission leaves the finite-time
estimate unavailable.

## Structural-operation diagnostics

Recombination logs selection, a begin marker before numerical construction, and
accepted, rejected or failed outcomes. Events include the source count, location,
source time span, maximum source parameter count and numerical elapsed seconds;
accepted merges also report output count, radius and clock range. No-compatible-group
and no-time-progress skips are explicit. These events use the normal structural
logging level, visible at verbosity 3 through the standard evolver entry point.

ADMIT reports the next cohort's location and clock, ready/waiting/active checkpoint
counts and its temporal-progress estimate. In particular, Workload's generic
w/p/c counters count workload tokens, not all hybrid checkpoints. Tree waiting
checkpoints have no runnable token until admission. Thus w=0,p=1 can mean that
the last publisher is serially grouping or recombining many waiting sets under
the publication lock; it does not establish that those sets have already merged.
A begin marker without an outcome identifies numerical construction still in
progress (or a subsequent interrupted execution), whereas an accepted marker
confirms the replacement was committed before the next ADMIT event.

## Numerical construction and acceptance contract

Only UPPER semantics permits enabled recombination. A proposal must have at
least one output, strictly fewer outputs than inputs, no discarded sources,
complete source-index provenance and a satisfied radius request. Failure or
quality rejection leaves all original work runnable. The backend relies on the
recombiner's validated upper-covering contract; it does not infer coverage from
outer projection overlap or source-index bookkeeping alone.

EnclosureRecombinationContext supplies an optional maximum output radius
explicitly. It is not automatically copied from maximum_enclosure_radius in the
evolver. ReferenceEnclosureRecombiner constructs at most one output and does not
partition it to fit a requested radius. Without a recombination radius limit,
the evolver can subsequently subdivide a large replacement.

READY replacements inherit a time-progress barrier preventing immediate
split/recombine cycles at the same physical time. WAITING replacements can absorb
later arrivals without advancing time, since they cannot execute or resplit
before admission. All merged clock ranges must remain finite.

## Configuration examples

One constructor is shared by the concrete backend and its factory. Its arguments
are admission, grouping, trigger, recombiner, context, dispatch and acceptance;
the concrete backend additionally takes the initial enclosure first. Policies
are cloned. Defaults select parent admission and no recombination.

```cpp
// Parent admission, conventional Orbit, no recombination.
evolver.set_evolution_backend_factory(TreeHybridEvolutionBackendFactory{});

// One active location; merge all compatible waiting checkpoints at its barrier.
evolver.set_evolution_backend_factory(TreeHybridEvolutionBackendFactory(
    LocationCheckpointAdmissionPolicy{}, AllCompatibleRecombinationPolicy{}));

// Immediate admission with periodic time-window grouping of ready checkpoints.
evolver.set_evolution_backend_factory(TreeHybridEvolutionBackendFactory(
    ImmediateCheckpointAdmissionPolicy{}, WindowRecombinationPolicy(8u, 0.125),
    EveryNStepsRecombinationTriggerPolicy(8u)));

// One active location; compact waiting work periodically in spatial groups.
// Position units are scaled separately from other state variables.
const Scalings scales(1.0_x, {{RealVariable("x"), 12.0_x}, {RealVariable("y"), 12.0_x}});
evolver.set_evolution_backend_factory(TreeHybridEvolutionBackendFactory(
    LocationCheckpointAdmissionPolicy{}, ProximityRecombinationPolicy(1.0, 8u, 12.0, scales),
    EveryNStepsRecombinationTriggerPolicy(128u), ReferenceEnclosureRecombiner{},
    EnclosureRecombinationContext(12.0_x)));

// Parent admission, bounded consecutive sibling groups before release.
evolver.set_evolution_backend_factory(TreeHybridEvolutionBackendFactory(
    ParentCheckpointAdmissionPolicy{},
    WindowRecombinationPolicy(8u, 0.125, HybridRecombinationScope::SIBLINGS)));
```

## Verification and deferred work

Tests compare sorted complete descriptions and exact collection counts against
Flat without recombination, for urgent/permissive transitions, splitting,
invariants and termination limits. Enabled recombination tests cover numerical
injection, rejection without work loss, provenance, cross-parent grouping,
resplitting progress, early waiting merges, parent dependencies after a merge,
independent family release, location batches and simultaneous numerical workers.
Periodic triggers and admission boundaries are tested separately.
Spatial grouping tests cover normalized group diameter, cardinality, hull radius,
reduced constraint domains, semantic compatibility, unrelated parents, a dispersed
frontier and periodic compaction without repeatedly merging waiting replacements.

The backend supports forward evolution. Backtracking, numerical-configuration
alternatives, explicit recombinable-family keys, numerical radius-oriented
partitioning and concurrent merge construction remain future
work. General insertion/moving of genealogy nodes is outside the generic tree's
append/prune contract. The normal evolver return value remains a conventional
Orbit; exposing history alongside it is a separate API decision.

### Continuous enclosure recombination

`EnclosureRecombiner` is a `Handle<const EnclosureRecombinerInterface>`, owning a
polymorphic clone when constructed from an interface reference. Handle copies
share an immutable strategy; numerical work belongs to each invocation. The
interface transforms a collection into an upper covering collection without
changing its sources. `ReferenceEnclosureRecombiner` implements the existing
nonlinear-reference algorithm and produces at most one output. Grouping and
partitioning strategies can supply other concrete implementations later.

Each call receives an `EnclosureRecombinationContext`. Its optional maximum
enclosure radius is a finite, nonnegative per-run value supplied explicitly
when configuring the backend. It is not automatically copied from the evolver's
maximum_enclosure_radius and is not mutable strategy state.
An omitted value means unrestricted recombination. The result contains:

- `outputs`: records containing an enclosure and its original `source_indices`;
- `discarded_sources`: indices removed only after proving emptiness;
- `radius_limit_satisfied`: whether every output is certified within the request,
  measured by the existing `Enclosure::radius()`, or no limit was requested.

Indices refer to the original input list, before contraction or empty-source
removal. A future partitioning strategy may reference the same source from more
than one output. Provenance is recorded during construction; it is not inferred
later from bounding-box overlap. The result's joint upper-coverage contract is
independent of whether a radius request succeeds. The reference implementation
reports an unmet limit while retaining the covering output; it does not split
or discard nonempty sources to force compliance.

Empty batch input produces an empty result. All-proven-empty input produces no
outputs and reports all input indices as discarded. The existing free operation
`recombine(const List<Enclosure>&)` remains a single-output convenience wrapper
around the reference implementation, retaining its nonempty-list precondition
and returning a typed empty enclosure when no output survives. These operations
do not change trajectory identity or modify a backend. The tree backend uses
the independent grouping, admission and trigger policies described above. The existing
C++ benchmark still recombines post-reset checkpoint enclosures externally,
so its measurements do not quantify the integrated scheduler overhead.

Contract source copies with their own constraints and discard only proven-empty
ones. A singleton surviving source is returned without reparameterisation.
Require initialised models, matching state dimensions,
bounded reduced domains and structurally identical symbolic auxiliary mappings.
The first surviving source supplies the numerical configuration and reference.
The default ReferenceEnclosureRecombiner strategy parallelizes independent
source emptiness checks and image/contractor calculations when the global
ThreadManager has positive concurrency and there are at least four relevant
sources. It schedules at most one task per configured worker in each bounded
64-source batch and dynamically assigns source indices to those tasks.
Source-local models and profiles are written by one task only; surviving
sources and residual hulls are assembled in input order by the caller after
joining. The serial strategy can be requested explicitly, and the parallel
strategy falls back to serial at zero concurrency or insufficient source
cardinality. This changes only scheduling and model transfer, not the
validated residual/image bounds or the inclusion witness.

Map a common unit parameter box onto each source's reduced domain with explicit
affine maps. Pad unused coordinates when parameter counts differ. This defines
the parameter correspondence; no identity between unrelated source coordinates
is assumed. Named physical identities are checked separately before normalization.
Compose state, absolute time, dwell time, any named
physical parameter map and every source predicate with that source's own affine map. Let the resulting joint state/clock/physical-parameter
maps be `F_i(u)` and take `P(u)=F_0(u)` as the nonlinear reference.

Bound each residual `F_i(u)-P(u)` on that source's feasible parameter set. Use
its predicates both to bound expressions directly by
`g(u) in C => f(u) in C+range(f-g)` and to contract the graph of the image with
`ConstraintSolver`. This uses constraints even when their coordinate-domain box
cannot shrink. The reference residual is zero. Hull the validated residual bounds
over the alternatives and append an independent parameter for each nonzero
component. The result is `P(u)+r`, with `r` in the residual box. There are at most
`state_dimension+2` residual coordinates without physical bindings, plus at most
one residual coordinate per bound physical parameter. Exposing parameter-map
rounding errors may require additional persistent coordinates, independently
of the number of sources; see [physical parameter maps](constant_parameter_maps_design.md).

For each reference predicate, bound its values separately over every source's
feasible normalised parameters and hull those bounds. Retain that predicate with
the widened bounds, then contract the resulting enclosure. Source predicate
lists need not have matching lengths or ordering. They are never concatenated
as a conjunction across alternatives. Auxiliary variables are derived from the
common declared auxiliary mapping of state, time and physical parameters,
rather than independently hulled.

For any feasible source parameter, its normalised parameter remains permitted by
each widened reference predicate, and its state/clock difference from `P` lies
in the residual box. This establishes the upper inclusion. The construction
relaxes the disjunction and may lose correlations between residual components;
it does not claim an exact union or preservation of every state-space equality.
Results can depend on reference order and cannot be used as lower enclosures.
For named bindings, the hull of the declared physical domains contains every
source's physical values. Constraining the output physical map to that hull
therefore preserves the same constructive witness.
An oriented residual representation or additional transported predicates may
later improve tightness; they are not part of this implementation.

#### Constructive upper-coverage proof and numerical obligations

The following is a **semantic inclusion argument**, not a statement about
the inclusion of independently computed interval projections. It applies to
the *joint* state/absolute-time/dwell-time/physical-parameter set represented by each input
`Enclosure` under upper semantics. Write a source as

\[
 S_i = \{ F_i(p) : p\in D_i,\ c_{ij}(p)\in C_{ij}\ (j=1,\ldots,q_i)\},
\]

where \(F_i=(x_i,t_i,d_i)\) includes all state coordinates and both clocks.
Each source's functions and predicates are validated function patches and
may include their own uniform error terms. The feasible parameter set is
interpreted in that validated enclosure semantics, not as the bare
parameter box \(D_i\).

**1. Exact affine parameter witnesses.** The implementation first contracts
each source copy and excludes it only if emptiness is *proved*. Let
\(D_i=\prod_k[\ell_{ik},h_{ik}]\) be its remaining bounded parameter box
and \(m=\max_i\dim D_i\). On \(U=[0,1]^m\), define

\[
 \phi_i(u)_k=\ell_{ik}(1-u_k)+h_{ik}u_k
 \quad (k<\dim D_i).
\]

Every original feasible parameter \(p\in D_i\) has at least one
\(u\in U\) with \(\phi_i(u)=p\), including degenerate intervals and
zero-dimensional boxes; the remaining coordinates are unused. This
is a *mathematical* affine map. Its implementation uses
`FloatDPBounds` coefficients to enclose the exact value.
The over-rounded model of \(\phi_i\) may report a range extending beyond
\(D_i\) at a boundary; that does not place the exact \(\phi_i(u)\)
outside \(D_i\). Consequently `unchecked_compose` is used
to avoid a false domain-error precondition, **with the obligation** that
validated model composition still encloses evaluations along the exact
admissible map. The unchecked operation itself does not prove that
obligation. Let \(\bar F_i(u)=F_i(\phi_i(u))\), and similarly
\(\bar c_{ij}(u)\).

**2. Sound residual and reference-predicate images.** Set
\(P(u)=\bar F_0(u)\), where index zero denotes the first surviving source.
For each source \(i\), use its *own* feasible normalised parameters
\(E_i=\{u\in U:\bar c_{ij}(u)\in C_{ij}\}\). The validated
`constrained_image_bounds` bounds the joint image of

\[
 H_i(u)=\big(\bar F_i(u)-P(u),\
                 \bar c_{01}(u),\ldots,\bar c_{0q_0}(u)\big),
 \qquad u\in E_i .
\]

For the reference, the first difference is identically zero. Direct
validated function-image bounds are intersected with implications
from each *source* constraint
\(\bar c_{ij}(u)\in C_{ij}\), using the identity
\(h(u)=\bar c_{ij}(u)+(h(u)-\bar c_{ij}(u))\).
A graph contractor then propagates the source constraints and
\(z=H_i(u)\); it may only remove points proved infeasible. The returned
box \(B_i\) therefore includes every value \(H_i(u)\) for feasible
\(u\in E_i\). Conversion via `cast_exact_box` copies the
outward-computed endpoints exactly; it does not narrow them.

Graph construction introduces variables only for non-singleton image bounds.
If an image component has the certified bound `[c,c]`, its graph variable is
eliminated by substitution and the predicate `H_i(u)[k] in [c,c]` is retained.
This preserves its propagation into parameter and other image bounds without
carrying a fixed coordinate through every model and shaving pass. If every
component is fixed, the certified image bounds can be returned directly.
Models already defined on the requested parameter domain are reused rather
than recomposed with the identity. The graph uses the constraint solver's
prepared propagation API: each scalar function and its forward/backward
procedure are compiled once per graph, so shaving visits genuine variable
dependencies rather than all graph coordinates. Hull propagation and adaptive
shaving run to the solver's fixed point, without derivative-assisted monotone
contraction. Preparation and mutable propagation statistics belong to this
call; no global cache or scheduler state is introduced. These optimizations
retain source constraints and their bounds and use the existing validated
contractors rather than a cheaper unvalidated approximation.

**3. Explicit witness in the output.** Hull the validated boxes:
\(B=\operatorname{hull}_i B_i\). Let \(R\) be the first
\(\dim(F_i)\) coordinates of \(B\), and \(K_j\) its coordinates
for the reference predicates. The output is parametrised by

\[
 G(u,r)=P(u)+r,\quad
 u\in U,\quad r\in R,\quad
 \bar c_{0j}(u)\in K_j\quad (j=1,\ldots,q_0).
\]

Zero residual components are omitted only when their entire validated
range is exactly \([0,0]\); the remaining residual coordinates are
independent. For **any** \(v\in S_i\), choose one feasible source
parameter \(p\) representing it, a corresponding \(u\) with
\(\phi_i(u)=p\), and the residual
\(r=\bar F_i(u)-P(u)\) associated with that representation
(choosing compatible values of the validated patch models).
Since \(H_i(u)\in B_i\subseteq B\), this choice is admitted by
every output residual bound and every widened reference predicate.
It satisfies \(G(u,r)=v\) in *all* state and clock components at once.
The output's final validated `reduce()` contraction can
only remove infeasible output parameters, so it cannot remove this
feasible witness. Hence, conditional on the numerical obligations above,

\[
 \boxed{\ \bigcup_i S_i\ \subseteq\ S_{\mathrm{recombined}}\ } .
\]

The same state inclusion preserves any auxiliary values derived from
the **identical** symbolic auxiliary mapping required for all sources.
The radius request is advisory: a failed radius test does not truncate
the output.

**4. Scope and verification responsibilities.** The proof depends on
(a) validated source models and composition including the exact affine
maps, (b) outward image arithmetic and sound hull/intersection,
(c) sound graph/parameter-domain contractors and proved-empty
classification, and (d) exact copying of outward bounds. It does **not**
depend on projection-hull nesting, numerical speedup, guard equality
being satisfied by every *newly added* point, or source parameter maps
representing the same physical parameters. A different recombination
strategy requires its own argument; this proof covers the reference
upper-enclosure algorithm, not hybrid trajectory scheduling or lower
semantics.

The implementation uses `ConstraintSolver::reduce` for both
graph and final parameter contraction; its contract is validated
feasible-point preservation. `cast_exact_box` preserves
raw outward endpoints in `geometry/box.hpp`. Scaled patch
`unchecked_compose` delegates to validated Taylor-model
composition in `function/scaled_function_patch.tpl.hpp`;
its explicit domain compatibility check is skipped, and this is the
most important contract to guard with regression tests on rounded
non-dyadic parameter endpoints. The existing tests for different
constraints, source dimensions, clocks and guard equality exercise the
other steps. These checks support the implementation contracts but do
not replace their mathematical assumptions.

The C++ suite checks whole nonlinear curves through symbolic identities and
residual-domain inclusion, non-dyadic affine normalisation with differently
sized (including degenerate) source parameter domains and clock maps,
disjoint constrained sources, contraction without
coordinate-box shrinkage, differing predicate ordering and parameter dimensions,
clock dependence and subsequent nonlinear evolution, rounding and uniform errors,
point and empty sources, singleton/duplicate behaviour and auxiliary compatibility.
It also verifies interface dispatch with a separate implementation, polymorphic
clone lifetime and handle copying, original source indices after empty removal,
and radius reporting without coverage loss. Python exposes the interface, handle,
reference implementation, context and result records as well as the free operation.
Its checks cover source-list conversion, clone ownership, provenance, radius
requests and the distinct empty-list contracts of the batch and free operations.

### Representative recombination tests and benchmarks

Hybrid trajectory-level recombination is not integrated into the evolver.
The external C++ benchmark already recombines post-reset enclosures generated
by actual hybrid evolution, including guard, time and progress constraints,
instead of synthesising a list of translated boxes.
Correctness tests and performance measurements must use the same scenario
definitions. Recombination is initially an upper-semantics operation.

Both baseline scenarios have two locations, source and target, one transition
with guard `x+y >= 0`, and the identity reset `(x,y) -> (x,y)`. The vector fields
are different and nonlinear:

```text
source: dx/dt = 1,       dy/dt = x^2
target: dx/dt = 1+y^2,   dy/dt = 1
```

Both flows have curved trajectories. Different entry points on the guard give
different target trajectories: in the target, `d(x+y)/dt = 2+y^2 > 0`, so a
trajectory cannot meet the guard boundary twice. The identity reset preserves
entry geometry; it does not make the two vector fields interchangeable.

These nonlinear fields also admit explicit flow maps. From `(a,b)` in the
source, after elapsed time `t`,

```text
x(t) = a+t
y(t) = b+((a+t)^3-a^3)/3.
```

From an entry point `(p,q)` in the target, after elapsed time `delta`,

```text
x(delta) = p+(1+q^2)*delta+q*delta^2+delta^3/3
y(delta) = q+delta.
```

Use these formulas as independent mathematical references, evaluated with
validated arithmetic for numerical checks. They are references for verification,
not replacements for the production evolver when generating benchmark inputs.

#### Progressive urgent crossing

Start at absolute time zero with `a in [-2,-1]`, `b in [-1/2,1/2]` and make the
transition urgent. The whole initial set is strictly outside the guard. Along
the source flow, `d(x+y)/dt = 1+x^2 > 0`, so each initial point has a unique
crossing time `tau`. Writing `p=a+tau`, it satisfies

```text
p+p^3/3 = a^3/3-b.
```

The crossing equation is strictly monotone in `p`; it can be bounded independently
by validated scalar root isolation. All crossings occur by time `5/2`, since
the initial guard value is at least `-5/2` and its derivative is at least one.
A generation horizon of three therefore includes the entire crossing.

With integration step `h` much smaller than the spread of crossing times, each
step produces only the portion whose crossing belongs to that step. The guard
and timing constraints must cut the feasible source parameters accordingly.
Do not construct these portions manually or replace them by unconstrained boxes.
Immediately after the reset the reference coordinates are

```text
(x,y,time,dwell) = (p,-p,tau,0).
```

The zero dwell and the spatial guard equality must hold jointly with the crossing
time dependence. Contraction should be exercised on the generated constraints.
Some portions, particularly near the extremes of crossing time, permit strict
coordinate-domain reduction. Do not require every portion to shrink its box:
a nonlinear or oblique constraint can cut out points without changing any
coordinate projection.

#### Repeated permissive transition of the whole set

Start at absolute time zero with `a in [1,2]`, `b in [-1/2,1/2]`, and make the
same transition permissive. The entire initial set is enabled and remains
enabled along the source flow. The no-jump continuation remains in the source;
the whole population can also jump at every later time. Generate jump
enclosures over a jump-time window `tau in [0,1]`, including any immediate
transition at zero. Their reference coordinates immediately after reset are

```text
(x,y,time,dwell) = (a+tau,b+((a+tau)^3-a^3)/3,tau,0).
```

The numerical representation still has parameter and time constraints, but the
guard must not select a different proper subset of initial points in each time
window. This distinguishes repeated optional jumps from progressive urgent
crossing. Filter generated checkpoints by target location and transition
provenance; the source's final no-jump contribution is not a recombination input.

#### Collection, contraction and continued evolution

Collect actual post-reset checkpoints at trajectory birth, before target
evolution. A generation run may stop on the transition event and use its target
final enclosures as this dataset. Continuing the dataset is a separate run with
that event removed from the terminating-event criterion and with a sufficient
discrete-step budget. Do not clear event history merely to bypass termination.

For each dataset, retain an untouched source collection for comparison. Contract
each source with its own constraints before measuring reduced geometry or
constructing a common parameterisation. Constraints belonging to different
sources are alternatives; concatenating their lists would impose an incorrect
intersection. If a recombination relaxes their union, measure that relaxation
as part of the enclosure inflation.

Compare independent continuation of all sources with continuation of the
recombined enclosure to a common absolute horizon: for example, four for the
urgent case and two for the permissive case. For a checkpoint born at `tau`,
substitute `delta=T-tau` into the target flow above. Check the resulting state,
absolute time and dwell jointly. The original guard equality holds at urgent
entry, not at later target states; copying it as a current-state equality would
incorrectly cut away valid target evolution.

Correctness tests cover certified coverage of the selected source union,
constraints and clock dependencies, proven-empty sources, singleton inputs,
and continued-evolution coverage. Analytic bounds and selected reference points
provide useful regression checks; sampled points alone are not a certificate
of inclusion. The grouping distance is a separate criterion and cannot certify
coverage. Derive centres and widths from maps evaluated over reduced domains:
the current `Enclosure::centre()` uses the unreduced state bounding box and does
not automatically account for `reduce()`.

Benchmark the following phases separately:

1. Hybrid generation of the source dataset, outside recombination timing.
2. Source constraint contraction, starting from fresh copies for each sample.
3. Construction of the recombined enclosure and its final contraction.
4. Continued evolution, both independently and after recombination.

Also report the total contraction-plus-construction cost; otherwise an algorithm
could appear faster by moving work into dataset preparation. Verification and
diagnostic reporting remain outside the measured phases. Do not hardwire logging
redirection into the benchmark or tests.

For window-width comparisons, fix the maximum step and window midpoint
and vary the physical birth-time interval width. Record the selected
checkpoint count and the costs of contraction, recombination and both
continuations separately. Algebraic whole-domain witnesses on
guard-constrained sources exercise joint state/time coverage, while
per-source validated analytic overlap checks on generated sources
remain necessary rather than sufficient for general inclusion.

For step-resolution comparisons, fix an absolute post-reset birth-time window,
impose it as a constraint on each generated enclosure, and include every
feasible checkpoint intersecting that window. The source count may then
change with the step; do not also fix group cardinality in this experiment.
Use the separate adjacent-cardinality sweep to measure the grouping effect.

Start with maximum integration steps `1/16`, `1/64` and `1/256`; record the actual
accepted steps and generated checkpoint count rather than assuming fixed steps.
Vary initial-set extent and local error tolerance independently. Avoid incidental
radius-driven subdivision in the baseline, and record any subdivision or
reconditioning that does occur. Subsequent cases can deliberately exercise them.
Use compatible nearby groups with fixed distance scales; do not force the entire
dataset into one enclosure to obtain a desired reduction factor.

Alongside timing, record source/group/output counts, parameters, constraints,
domain contraction, maximum normalised centre distance, validated state/time
bounds, and the cost and enclosure growth of continued evolution. Volumes alone
are unsuitable for urgent post-reset sets, which lie on a guard surface. Neither
small runtime nor a reduced enclosure count is sufficient if uncertainty growth
makes subsequent evolution more expensive or less informative.

## Shared genealogy extraction (ordinary evolution migration)

`evolution_history.hpp` now owns stable entry origins, checkpoint IDs, generic
checkpoint/result entries, trajectory histories, local completion and multiple-source
replacement provenance. `EvolutionHistory<W,R,M>` is an alias of the existing
DerivationTree, not a second tree implementation. The hybrid public names remain
aliases, with hybrid-specific urgent continuation and recombination scheduling
metadata extending the common metadata. `evolution_contribution.hpp` owns the
common explicit reach/intermediate/final classification and projection helper;
Flat and Tree use the same contribution projection. Tree projection still rejects
unprocessed non-retired checkpoints and omits retired unprocessed checkpoints.
The ordinary labelled-enclosure projection regression checks that explicit outputs
and retirement are independent of hybrid location and time. No changes to the
numerical kernel, scheduler, stopping rules or backend selection are intended.
This extraction does not make ordinary evolvers genealogical yet, nor attach a
history to a returned Orbit. The common history is provenance, not a proof of
existence or coverage. Flat remains the baseline until the migration and benchmark
are completed.

## Architectural target: one genealogy for every evolver

The target is not restricted to validated evolution or to hybrid continuous
systems. Every evolution family must ultimately use the same tree-based
history infrastructure, for the full product of:

- computational paradigm: approximate and validated;
- temporal domain: discrete and continuous;
- dynamics: equations and inclusions;
- system structure: ordinary and hybrid.

This is a requirement on the common representation and execution architecture,
not merely on an optional diagnostic export after an evolution. A genealogy
must preserve how the numerical computation actually produced its successors,
and its history must be retained for downstream consumers. Existing Orbit
collections and point-path interfaces are projections or views of that
history; do not reconstruct ancestry from flattened reach/final collections
or from time proximity. A single unbranched approximate trajectory is a
degenerate tree (one trajectory with a sequence of checkpoints). Independent
initial samples or alternative inputs and events retain distinct origins.
A multi-seed run must not invent a physical predecessor for its seeds; the
exact root/forest representation is a design decision to settle during
migration.

Use the existing DerivationTree and common EvolutionHistory abstractions;
do not introduce a separate genealogy per paradigm, time domain or model
family. Numerical work items, local step results and admissible successor
policies can differ where the model requires it. Share scheduling and
publication mechanisms when their contracts coincide, without forcing a
simple sampled evolution to use hybrid-event or validated-enclosure policies.
Keep exact discrete clocks, accepted continuous steps, input histories,
reset events, subdivisions, reconditioning and recombination provenance
where applicable.

Generating semantics and genealogical structure remain independent.
Approximate orbits retain NONE and permit numerical STL evaluation; they
must not be treated as validated evidence. Validated UPPER and LOWER
histories must distinguish recorded ancestry from certified existence,
coverage, continuation and compatibility of witnesses. A complete
computation tree alone is not a certificate for every trajectory of
an inclusion or a branching hybrid system.

### Migration and acceptance

1. Consolidate the shared history and projection layer and keep the existing
   hybrid tree behaviour as a regression reference.
2. Port ordinary discrete validated equation and inclusion evolution, then
   ordinary continuous validated equation and inclusion evolution. Preserve
   step selection, input handling, branching, stopping and concurrency.
3. Bring approximate ordinary and hybrid discrete and continuous producers
   onto the same history model, including point sampling, input policies and
   event branching. Integrate the typed validated discrete hybrid
   explorations with the common model rather than retaining parallel
   genealogical structures.
4. Retain the history in returned results and expose appropriate read-only
   inspection and Orbit projections in C++ and Python. Preserve existing
   tutorial scenarios and public functionality.
5. Compare the tree-based implementation against the current flat/sampled
   baselines using the same numerical methods and scheduling conditions.
   Measure runtime, memory and numerical/semantic equivalence on representative
   cases across the family matrix, including unbranched paths. Do not remove
   baselines or switch defaults before correctness and performance have been
   evaluated. The eventual goal is tree-based evolution for all producers,
   not permanent dual implementations.
6. Build explicit certificates and downstream quantified STL on the common
   history, without introducing validated claims into approximate monitoring.

The order is a working migration plan, not a dependency between all individual
families. The endpoint applies to every supported evolver; any additional
producer discovered in the inventory must be included rather than silently
left on a separate history representation. Separate numerical solvers that
are not evolvers are not implicitly redesigned by this requirement.
C++ regressions cover behaviour and provenance; Python tests remain binding
smoke tests.

## Ordinary validated discrete execution

Equations and inclusions expose `evolution_history(initial, termination, semantics)`
returning a DiscreteEvolutionRun with actual checkpoint/result ancestry and
publication order. A common sequential runner retains the original LIFO scheduling:
ordinary progression stays within a trajectory; subdivision creates children at the
same tick; horizon and LOWER radius termination are explicit and distinct. The
ordinary flat Orbit remains the default baseline and both paths use the same local
numerical step, including the equation's virtual step hook and the inclusion's
fresh input coordinates. The projection preserves publication order, not merely
ancestor traversal order. The history is not yet attached to the ordinary Orbit;
read-only bindings and benchmark-driven default selection remain subsequent work.

## Ordinary validated continuous execution

The ordinary ODAE/ODAI kernel returns explicit local contributions and successor
checkpoints rather than writing to an Orbit and scheduling directly. Both Flat
and genealogy execution use this kernel. The complete TimedEnclosureType is
retained in each entry: exact relative Dyadic time, chart, accepted carried step,
adaptive proposal and immutable coordinated controller. Reconditioning resets
numerical continuation without advancing time; subdivision creates children;
initial UPPER subdivision is a separate recursive admission pass as before,
with proven-empty pieces omitted. LOWER is not initially split. Horizon and
radius-limit termination remain distinct. The shared publish_evolution_step
helper is also used by the ordinary discrete runner. The continuous runner
uses DynamicWorkload and serializes history publication, not numerical work.
Successors are dispatched after publication, outside the history lock. The flat
Orbit remains the default. Across concurrent runs the exact contribution order
is not a deterministic numerical invariant; projection preserves the order of
publication of each completed run. The history is not yet attached to Orbit.

## Native discrete hybrid migration

The UPPER and LOWER discrete hybrid traversals now execute directly on
EvolutionHistory, preserving actual tick decisions, absolute integer clocks,
correlated enclosures and distinct BLOCKED/UNCERTIFIED/HORIZON local results.
The node budget still counts computational checkpoints, not trajectory nodes;
breadth-first admission and all numerical branch policies are unchanged.
A sole progression stays in its trajectory, while alternatives and transitions
create children conservatively. The existing typed indexed explorations are
breadth-first projections of the committed history and retain a read-only
shared genealogy. Manually assembled explorations have no genealogy. The
existing Orbit projection of the indexed API remains compatible; the run also
projects its explicit contributions directly. Neither representation turns
uncertain LOWER admission into a witness or a blocked UPPER branch into a
horizon result. No separate flat traversal is introduced: the previous indexed
exploration already retained ancestry, so its public representation remains
the comparison reference.

## Independent approximate roots and ordinary discrete evolution

EvolutionForest groups independent EvolutionHistory runs in initial-sample order.
This is a forest of the existing tree type, not a second genealogy implementation
or an artificial physical root. The empty initial collection has no roots; identical
samples remain distinct roots, including their input sampling trajectory indices.
The ordinary discrete approximate equation/inclusion path retains exact integer
ticks, the corresponding numerical clock, labelled state/auxiliary samples, and the
actual input sampled at every tick (including the terminal sample). Both Flat and
the new evolution_history API use the same local update and input policy. All
initial inputs are sampled before any path advances, as before. Projection reads
the recorded samples without calling the input policy again. The terminal checkpoint
has a committed result without successors. Semantics remains NONE. Flat is still
the default until comparisons and integration into Orbit are complete. The common
forest also provides the representation for later continuous and hybrid sampled
runs, which may have branching within individual physical roots.

## Ordinary approximate continuous evolution

The existing RK4 numerical loop is shared by the sampled Orbit and history
paths. Each independent initial sample owns one EvolutionForest tree, allocated
before StaticWorkload dispatch; workers never mutate another trajectory's tree.
Every accepted checkpoint retains its numerical clock and labelled point.
The outgoing result records the actual duration (including a shortened final
step) and the input held constant through that RK4 step, not a resampled
terminal input. The common input-field helper optionally records the validated
sample after the existing numerical-domain checks, without calling the policy
again. The terminal checkpoint has no duration or successors. Initial
canonicalization, parameter binding, explicit time, and sampling policy remain
unchanged. Flat is the default until comparison and Orbit integration.

## Approximate discrete hybrid execution

Independent initial samples use EvolutionForest; alternatives and transitions
create children, while sole progression appends a checkpoint. Actual states,
inputs, labelled outputs, integer ticks and incoming branch decisions are
retained. A single global breadth-first frontier preserves the existing
sampling path indices across roots, even when paths branch or block. The
maximum_paths budget still counts live next-frontier paths plus stopped paths,
not genealogy nodes. Flat and history share initialization, planning and
numerical branch imaging. Terminal order retains blocked leaves followed by
horizon survivors as in the original API. The legacy complete paths are projected
by following ancestry backwards and reversing the samples and events; no
numerical computation or input sampling is repeated. Semantics remains NONE.
Flat remains the comparison baseline.

## Approximate continuous hybrid execution

Single and multiple initial samples retain their existing numerical loops and
selection of the first enabled event. Each loop has a common Flat/history path;
only one output representation is built per run. EvolutionForest groups independent
initial samples. FLOW records exact hybrid physical time, numerical RK4 duration,
held inputs and the input-policy continuous-step index. RESET derives a child with
the same physical time and incremented jump index, recording the selected event.
No alternative events are invented. The terminal checkpoint records time or jump
limit, terminating event, invariant/progress stop, or an unresolved limit test.
This describes the existing numerical stopping behaviour, not a certificate.
Single and list projections replay recorded samples and hybrid clocks without
resampling or integration. The bounded-set overload retains the existing
first-location sampling policy. Flat remains the comparison baseline.

## Orbit ownership: first ordinary validated implementation

OrbitHistoryHandle owns a completed native run as shared const storage, with
exact-type checked access and no dependency on a concrete evolver header.
An absent handle means no retained genealogy, not absence of trajectories.
The ordinary validated discrete and continuous runs offer consuming
`into_orbit() &&` operations. Orbit<LabelledEnclosure> takes ownership by move;
its initial enclosure and declared metadata come from the same run. Existing
`project_orbit() const` remains an explicit detached comparison projection.
The retained history is the sole source for the aggregate collections: the first
read materializes the existing projection once, thread-safely, with a shared
immutable cache. Copies share both history and projection cache. Mutating a
history-backed projection through adjoin operations is rejected; manual and
Flat results remain mutable and do not claim history. The handle can outlive
the producing Orbit or evolver. This is native typed inspection through a
common ownership handle, not yet a uniform traversal/certificate interface.
The default evolution path remains Flat. The first-read cache still stores
aggregate contributions and must be included in the benchmark. Other Orbit
families and Python exposure remain to be migrated.

## Validated hybrid Orbit ownership

Orbit<HybridEnclosure> uses the same shared read-only history handle and
lazy projection as ordinary validated Orbit. Native discrete UPPER and LOWER
orbit producers retain their existing shared genealogy directly; the blocked
collection remains separate. Explicit projection of the public, mutable indexed
exploration remains detached, since edits to that representation need not match
the recorded genealogy. Continuous Tree backend release shares its completed
tree without moving or copying the underlying history, preserving the existing
backend tree() inspection contract even after release. The native run projects
in the former trajectory order and skips retired unprocessed checkpoints as
before. Flat and custom backends without recorded history remain detached.
All history-backed aggregate mutations are rejected. No scheduling, numerical
method, semantics or coverage guarantees change. No default backend switch
for continuous evolution is made. Benchmark and approximate ownership remain
open.

## Ordinary approximate Orbit ownership

The labelled sampled Orbit shared by ordinary discrete and continuous evolvers
now supports consuming EvolutionRun::into_orbit(), using OrbitHistoryHandle and
LazyOrbitProjection. No sample curves are populated at acquisition; the first
read (or drawing) projects the immutable forest, and copies share that cache.
Curve access is const; insert rejects any mutation of a retained result, whereas
manual and flat sampled Orbits preserve their existing insertion behaviour.
A retained empty forest is distinct from an absent history. The sampled result
keeps NONE semantics and its declared temporal domain. Native input samples
are not replayed during projection. Detached project_orbit() remains available
for comparison. Default orbit() paths, numerical kernels, Python tests and
CI workflows are unchanged.

## Approximate hybrid Orbit ownership

The discrete hybrid sampled Orbit retains an immutable native forest and
projects its complete paths only on demand; shared prefixes are expanded
only by that projection, which is cached and shared by copies. Both continuous
hybrid sampled Orbit specializations retain the native forest using the same
handle and lazy projection. The list operation consumes any number of roots;
the single-point operation consumes exactly one root, rejecting empty or
multi-root runs to avoid attaching unrelated ancestry to a single path.
Access, size and drawing use the projected curves, and insertion into retained
continuous results is rejected. Manual and flat projections remain detached.
No flow, reset, event selection, input sampling or branch policy is changed.
This completes the initial ownership integration across the supported family
matrix, not the default switch, benchmark or uniform traversal contract.

## Approximate discrete hybrid ownership header fix

The first approximate hybrid ownership commit (fb2177e) failed to compile
with Clang 16 because the standalone discrete hybrid approximate evolver
header used OrbitHistoryHandle and LazyOrbitProjection without including
orbit_history.hpp. Include that dependency directly, as well as type_traits
for remove_cvref_t. The corresponding regression translation unit now includes
the concrete evolver header before all other headers to detect missing direct
dependencies rather than relying on the umbrella header. No ownership,
projection, numerical or scheduling behaviour changes. The initial ownership
integration remains subject to successful compilation and regression tests;
uniform traversal and benchmarking are not yet completed.

## Uniform structural genealogy traversal

OrbitHistoryHandle::genealogy() exposes an optional owning
EvolutionGenealogyView, independently of the concrete evolver and of the
lazy Orbit projection. A detached Orbit or an unsupported custom run has no
view; an actual empty sampled forest has a present view with no roots.
The adapter accepts the common value-owned history, shared const history
and independent forest without copying numerical checkpoints or results.
Native tree identities are qualified by the physical root index; identities
are process-local and checked against the owning tree. The view retains the
run even after the Orbit and handle are destroyed.

The first contract exposes semantics, temporal domain, roots, checkpoint
status and exact directed provenance. Ordinary same-trajectory and child
derivations retain their successor ordinal. Replacement seeds expose every
recorded recombination source, not a fabricated edge from the structural
parent; later entries in a replacement trajectory have their own ordinary
origins. Retired and pending entries remain visible. Traversal order is
structural rather than physical time, publication order or topological
order. A committed result is not necessarily a successful physical
continuation or a horizon terminal. No edge is a certificate.

The view stores a small dispatch record per physical tree and builds
transient structural descriptions only on inspection. visit_checkpoints()
and visit_edges() traverse the native storage; successors() scans its
owning tree to discover incoming references, including recombinations.
Repeated successor queries may be expensive; use whole-graph edge
traversal to construct a consumer-side index if needed. No persistent
reverse index or numerical projection is introduced. Common numerical
payload/temporal observation contracts, benchmark-driven optimization,
default selection, Python and certificate semantics remain subsequent work.

A standalone regression exercises continuation, branching, multiple-source
replacement, retirement, pending work, foreign identities, empty/independent
roots and view lifetime. No numerical scheduling or Orbit projection
behaviour changes. Full build and regressions are to be verified by CI.

## Native derivation meaning and continuous-time STL contract

The uniform genealogy edge now exposes the native numerical operation
separately from its structural relation. PROGRESSION, TRANSITION,
INITIAL_SUBDIVISION, SUBDIVISION, RECONDITIONING and RECOMBINATION are
distinct. Each supported producer resolves the operation through its local
result and successor ordinal; custom results without that contract return
UNKNOWN. A hybrid continuous progression may be local event processing
without physical time advance; a transition can be a same-trajectory
continuation structurally or a child branch. Neither topology nor an
operation label is evidence of physical coverage or existence. Explicit
initial admission is classified separately where already recorded (ordinary
continuous validated); other subdivision operations must not be promoted
to initial-admission evidence solely because the clock is zero.

### Quantified monitoring and splitting

- Universal and existential quantifiers retain their physical trajectory
  meaning independently of the numerical paradigm and set semantics.
  UPPER coverage and LOWER witness evidence support different directions
  of proof. A computation branch is not itself a physical witness.
- Conservative splitting during evolution preserves collective coverage
  but does not certify that any particular child contains a reachable
  state, even if its numerical set is nonempty. Initial subdivision can
  carry individual existence evidence only where nonempty admissible
  initial subsets are established. Independent LOWER splitting remains
  prohibited by the current implementation; bundled splitting is a future
  research direction described below.
- A known existing trajectory covered by all split descendants and a
  universally satisfied property over those descendants suffice for an
  existential conclusion, provided the same trajectory continues over
  the required horizon. A single satisfactory outer child is insufficient.
  Collective existence can be inferred from native split provenance and
  coverage, not stored as redundant groups or per-child witness flags.
- Whole-trajectory compatibility, including across temporal operators,
  resets and recombination, is essential. Distinct local witnesses must
  not be composed into a fictitious global witness. Incomplete coverage,
  premature stops and unresolved compatibility require UNKNOWN whenever
  neither truth nor falsity can be certified.

### No mandatory STL time step

Evolution and Reasoning have separate numerical responsibilities.
Continuous branches evolve independently with their native adaptive step
choices, clocks, resets and numerical charts. Do not impose lock-step,
a shared integration grid or artificial synchronized checkpoints after
splitting or physical branching as a requirement of STL monitoring. A
voluntary common step within a numerical subdivision bundle is a separate
future optimization, described below. Preserve native validated reach
contributions and the state/time dependence needed to restrict them to
requested time intervals. In particular hybrid absolute time can be
set-valued and event ordering at coincident physical times matters.

Continuous-time STL should use the actual interval semantics (infima and
suprema of robustness, and the corresponding temporal operator contracts)
over native flowtube pieces, with rigorous temporal restriction and
adaptive refinement as needed. Do not require a fixed STL verification
step or replace rigorous restrictions by interpolation between endpoints.
A temporal refinement tolerance, robustness tolerance and computational
budget may be optional verification controls; exhausted refinement can
return UNKNOWN. Refinement of a tube is distinct from reintegration or
spatial subdivision. Discrete-time systems use their native integer ticks.
Approximate sampled paths have no validated dense-flow certificate and
must not acquire one from numerical interpolation.

Temporal indexing is a possible downstream optimization, not an invariant
of the native genealogy. Consumers may query different accepted segments
on different branches at the same physical time without changing the
integrator. Preserve genealogy rather than flattening time slices for
temporal formulas. These are design requirements for the subsequent
numerical observation and Reasoning implementation, not a claim that the
continuous-time STL monitor or certificates already exist.

This commit only exposes derivation meanings and adds C++ regressions.
It does not change scheduling, splitting policies, integration, lazy
projection, or default backend selection.

## Future work: bundled splitting and collective LOWER evolution

Currently splitting separates a set into independently evolved numerical
pieces. Independent adaptive step selection is valuable for flexibility,
but sibling pieces may in practice admit similar integration steps; this
is a hypothesis to measure, not an established performance result.

Investigate an alternative representation in which subdivision restricts
the parameter domain into a collection of pieces of the same original
parametric set, while retaining the collection as one logical evolution
bundle. The pieces would evolve in local lockstep, using a common accepted
integration step within the bundle. This could permit shared numerical
operations, representation and continuation data wherever they remain
valid across the parameter subdomains, avoiding redundant work and
potentially reducing storage. Compare this against independent evolution,
which can exploit different local step sizes, charts and refinements.
Do not require unrelated bundles or physical branches to synchronize.
This is a numerical evolution strategy, not an STL verification grid.

The principal additional motivation is validated LOWER semantics. An
individual split piece of a reachable-witness enclosure need not contain
any reachable state. However, the union of a conservative partition of
the original parameter domain retains the original witness, collectively.
A bundle may therefore replace the unsplit LOWER enclosure if the
partition and subsequent bundle evolution preserve that collective
witness guarantee. No individual member acquires LOWER witness semantics
merely by belonging to the bundle. No splitting policy is enabled by
this proposal.

### Work plan and acceptance conditions

- Investigate the bundle abstraction at the parametric enclosure and
  numerical continuation levels, with shared data only where the
  representation and error bounds remain valid for every piece.
- Specify conservative subdivision of the parameter domain, including
  constraints, state/time correlation and trajectory-constant parameters.
  Prove preservation of the collectively represented witness under each
  accepted bundled evolution step. A common time step alone is not a
  certificate; local failures, premature stops, filtering, hybrid resets,
  reconditioning and recombination must not silently lose the witness.
- Expose the bundle as one logical LOWER object while preserving its
  constituent domains and genuine provenance for downstream monitoring.
  Avoid promoting individual pieces to independently certified LOWER
  orbits. Preserve compatibility of a witness across the required horizon.
- Benchmark independent and bundled subdivision on representative
  validated equations and inclusions, and later hybrid systems where
  the event-handling contract permits. Measure accepted step-size
  distributions, rejected steps, runtime, memory, sharing opportunities,
  enclosure quality and the cost of the limiting piece on the bundle.
  Compare against an unsplit LOWER baseline and test collective witness
  preservation; do not assume speedup or an existence proof.
- Evaluate the design alongside the planned Flat/Tree benchmarks,
  before deciding whether to adopt a bundle implementation. Keep the
  current independent splitting policy and LOWER restriction unchanged
  until the numerical and semantic contracts have been established.
  The independent-branch genealogy and grid-free continuous-time STL
  requirements remain in force.

This is a documented future research and implementation task, not a
change to the current architecture or a claim that bundled LOWER
evolution is already supported.

### Generalized enclosure: shared functional chart with domain selections

A bundle of fully materialized Enclosures is not necessarily the most
effective representation. Investigate separating the common parametric
chart from the active domain selections. A single chart may carry the
state map, absolute and dwell time maps, constant physical parameter map,
auxiliary mapping, common constraints, variable layout and applicable
certificates. Each selection denotes a parameter subdomain with its own
conservative reduced domain, optional additional constraints and local
certification data. The represented set is the union of the constrained
images of these selections, not the image of their interval hull.
Selection identity and provenance must survive further refinement.

The present implementation already selects split axes from the Jacobian
range and parameter radii. However, Enclosure::split and
Enclosure::restrict restrict the defining function patches themselves;
HybridEnclosure::split constructs copies and restricts each copy.
Separating selections from the common chart can avoid eager materialization
of these restrictions, although the actual allocation and copy savings
depend on the existing function-patch ownership implementation and must
be measured. Common immutable maps and constraints may be shared, with
local reductions and evaluation caches kept selection-specific.

For a common accepted discrete map or flow map, compose the shared state
map and common auxiliary/clock/constraint transformations once where
the validation contract allows. Extend each selection consistently for
fresh input, uncertainty and temporal coordinates. Local range evaluation,
constraint contraction, predicate robustness and directional bounds
remain selection-sensitive. A validated flow map constructed over a
larger chart is not necessarily as accurate or as easy to validate as
separate restricted maps. In particular a common uniform remainder is
not reduced just by selecting a smaller parameter box. Different local
expansions, remainder certificates or reconditioning may still be needed.
Permit lazy restriction or specialization into separate charts rather
than forcing an unsuitable common map. A common time step alone does not
imply a common flow certificate.

Audit the existing Enclosure contract before changing its representation:
bounding_box() and codomain() currently use whole-map bounds; range_of()
uses the reduced domain; apply_parameterised_full_reach_step() currently
requires equality between the flowpipe domain and the enclosure domain
extended by time. Distinguish the validity domain of the shared chart,
the union of active selections, and each selection's reduced domain.
Do not replace the union by its hull for selection-local radius, guard,
range or feasibility decisions. The global hull radius may not decrease
at all under splitting, so the existing radius-driven subdivision and
LOWER stopping rules need an explicit selection-local accuracy contract.
Maintain conservative coverage when contracting or discarding selections.

Consider three progressively more ambitious designs:

1. Immutable shared chart and lazy selected-domain views, with no numerical
   kernel change; materialize existing Enclosures only when required.
2. Native collection of selections on one shared chart, with per-selection
   range/reduction/constraint operations and a common validated evolution
   operation when available.
3. Adaptive groups of compatible charts, allowing selective specialization
   or independent evolution for numerical benefit without treating
   individual pieces as independent LOWER witnesses. Physical branching
   and hybrid resets require their own provenance and semantic evidence.

For LOWER, keep one collectively certified logical object across
selection refinement and any permitted chart specialization. A common
chart can preserve parameter/state/time correlations more directly than
an arbitrary collection of unrelated images, but cannot by itself prove
existence, continued evolution or temporal witness compatibility.
Do not infer a witness from numerical nonemptiness or remove a selection
unless the collective guarantee is preserved. If the required guarantee
cannot be established, stop or report insufficient evidence rather than
publishing unsupported LOWER results.

Prototype the shared representation first at the Enclosure level, with
regressions for constrained selections, disconnected unions, nested splits,
constant parameters, time restrictions and selection-wise bounds. Compare
eager independent restrictions, shared selection evaluation and native
bundled integration under the same correctness requirements. Measure
memory, map construction/restriction/composition counts, validation cost,
accepted steps, remainder quality and the overhead of any chart
specialization. Include discrete and ordinary continuous validated cases
before hybrid integration. For STL, a shared chart can also allow one
symbolic predicate composition followed by selection-wise rigorous
temporal range evaluation; keep the selection's joint parameter/time
constraints and genealogy intact. No fixed STL grid is introduced.

Do not modify current Enclosure, evolver or LOWER behaviour until the
representation invariants, integration interfaces and tradeoffs have
been established. This refinement is a future design investigation.

## Native numerical and temporal observation access

EvolutionGenealogyView::observation(id) exposes owning, read-only state
and clock references independently of the concrete evolver, for all
eight family/paradigm combinations. It distinguishes ordinary/hybrid
enclosures and ordinary/hybrid samples. Native clock types are Integer
tick, Dyadic relative evolution clock, FloatDP sampled time, HybridTime
(sampled physical time and jump count), or the hybrid validated
parametric absolute-time function. A relative evolution clock need not
equal the enclosure's absolute time map. The original enclosure retains
its parameter domain, state/time correlation, dwell clock, constraints
and hybrid event history. No clock is rounded to double and no set-valued
time is replaced by a single timestamp.

local_result(id) exposes a committed result, native successor count
when available, and explicitly recorded reach/intermediate/final
contributions in local order. Continuous contributions expose their
correlated time functions alongside the enclosure. Discrete contribution
ticks are not guessed from their roles or enclosure clocks; checkpoint
ticks and the full native result remain available. Approximate results
expose sampled observations and native step data, not fabricated
validated reach tubes. Pending and retired entries have no committed
result. Custom work/result types without adapters remain inspectable
through exact native references, with unknown state/clock classifications.

All numerical references alias shared ownership of the immutable run
(or its retained tree), not copies. They can outlive the Orbit, handle
and view. The transient contribution list contains roles and references,
not a new global Orbit collection. Numerical observations are requested
separately from structural traversal. Neither an observation nor a local
contribution constitutes a coverage, existence or witness certificate.

Regressions inspect native addresses and clock types, distinguish
absent results and sampled outputs, and exercise reference lifetime.
No integration, scheduling, default selection or lazy projection policy
changes. This is the data-access layer, not yet rigorous flowtube
restriction or STL monitoring; those contracts and CI verification
remain subsequent work.

## Exact discrete contribution clocks

Every output of a native validated discrete local result has an explicit
Integer tick, exposed through GenealogyContribution::discrete_tick as an
owning native reference. A result shares one tick for its outputs: all
are at the same native index. No timestamp is inferred from the
REACH/INTERMEDIATE/FINAL role, enclosure clock, or tree depth. Ordinary
discrete equation and inclusion advancement produces outputs at the
next relative tick; a horizon result produces them at the current tick.
The legacy virtual equation one-step callback's next-tick output
contract is documented. Subdivision and premature LOWER stops emit no
outputs. Hybrid discrete traversal emits outputs at the already reached
absolute index, including resumed runs starting at a nonzero index.
The latter convention holds under both UPPER and LOWER.

Continuous outputs have no discrete tick; their correlated time map is
unchanged. Sampled results continue to have no fabricated validated
contributions. No numerical kernel, scheduler, projection order, or
default backend changes. Tests check ordinary tick advancement and
horizon, inclusion and subdivision, absolute resumed hybrid clocks,
and separation from continuous output clocks. CI verification of this
change remains required. Rigorous continuous time restriction is a
separate subsequent contract.

## Genealogy observation compiler portability

MSVC /W4 /WX diagnoses C4100 for the local-result dispatch lambda's
time-domain parameter in approximate instantiations: their native step
results have no validated contribution collection, so the if-constexpr
branch that consumes the parameter is discarded. The parameter is also
conditionally unused for custom result types. Mark it [[maybe_unused]]
at the declaration, preserving its use for validated contribution clock
dispatch and retaining the existing compiler warning policy. No runtime
or numerical behaviour, tests or public API contracts change.

The reported Windows build failure is addressed at its source.
The parent revision also has GCC Debug test-build failures and a
coverage failure; their diagnostic logs were not accessible through
the publication connector. Do not treat those failures as resolved
without obtaining diagnostics or a successful CI run.

## Genealogy observation regression compiler portability

GCC 13 Debug and Coverage compile the hybrid evolution tree regression
with -Wshadow and -Werror. In the native contribution inspection lambda
the local expected result shadows the enclosing flat reference Orbit
named expected. Rename only the lambda-local variable to native_result,
retaining every existing assertion and compiler warning policy. The
reported test-build diagnostic is independent of the MSVC unused-domain
warning. Successful CI is still required to establish the corrected
baseline before continuing the temporal query contract.

## Outer restriction of continuous contributions to absolute-time intervals

Enclosure::restrict_time_outer(lower, upper) adds the two necessary
inequalities on the existing parametric absolute clock (one equality for
a singleton) and conservatively contracts the reduced domain. Bounds are
finite exact Rational values, including non-dyadic endpoints; reversed
or non-finite bounds are rejected. No integration, interpolation, clock
replacement or forced time grid is involved. HybridEnclosure delegates
to its continuous representation, retaining location, event history,
labels, parameter layout, existing constraints and dwell clock.

The operation is an outer section: validated clock error and relaxed
constraints can retain spurious points. It does not imply a reachable
point in the selected interval or an independent LOWER certificate;
the caller must preserve the evidence of the original genealogy and
handle possible emptiness and witness compatibility. Check emptiness
before evaluating a potentially empty section (notably zero-dimensional
domains). Existing whole-map codomain/bounding-box queries are not
changed: use reduced-domain-aware or constrained queries, e.g. range_of,
for section-local numerical bounds.

The separate genealogy_time_slice.hpp helper outer_time_slice consumes
a continuous GenealogyContribution and returns an owning copy of its
native LabelledEnclosure or HybridEnclosure in a variant. The retained
run is unchanged. The helper checks that the original correlated clock
belongs to the enclosure and rejects discrete and unsupported
contributions. It does not infer a dense segment from an output role,
and the absolute-time bounds do not refer to an ordinary relative
checkpoint clock. Sampled histories have no validated contribution to
restrict. This permits branch-local interval queries without synchronizing
any evolver. For relative STL windows the consumer must use the correct
clock origin and preserve hybrid ordering at coincident physical times.

Regressions cover correlated state/time, non-dyadic bounds, singleton
and disjoint sections, invalid ordering, zero-dimensional emptiness,
hybrid reset provenance, actual retained ordinary reach contributions
and rejection of discrete contributions. No scheduler, numerical
integration, splitting policy or Orbit projection changes. CI remains
necessary. This is the outer temporal query primitive; full validated
continuous-time STL robustness, coverage and collective/existential
witness reasoning remain subsequent work.

## Flat/Tree benchmark campaign: first validated cases

Introduce benchmark_genealogy, separate from CTest and from the existing
watertank and numerical recombination benchmarks. Compare actual flat
generation, native retained tree generation plus local-result traversal
without projection, and tree generation plus cold and warm collection
access. All samples report native/aggregate output counts as appropriate;
the native-only mode never materializes the aggregate Orbit. Verify
counts and sorted numerical enclosure descriptions in a separate untimed
mode before measuring. A mismatch requires investigation; it is not a
general proof of constrained-set inclusion/equivalence.

The first cases cover ordinary discrete and continuous equations and
inclusions, and continuous hybrid urgent/permissive crossing with
recombination disabled. Use identical input, solver and configuration
within each comparison. Parent admission may change scheduling relative
to Flat; retain this limitation in interpreting any measured differences.
Study unbranched cases before subdivision, then vary horizon, step,
radius and concurrency independently. Independent LOWER splitting stays
disabled. Discrete hybrid and approximate cases need separate baselines:
do not mislabel a projection of the retained computation as an
independent historical flat execution.

Measure generation, one native traversal or first and repeated
aggregate reads as distinct phases. Record process RSS snapshots
(Linux) and process lifetime peak RSS (Linux/macOS), normalized to
bytes, before generation, after generation and after access while
the Orbit is live. Blank fields denote unavailable or inapplicable
metrics. Fresh process, one sample and zero warmups are required for
independent peak-memory comparisons; warm repeated measurements are
for timing. RSS includes allocator/solver/runtime memory and does not
measure exact ownership of the tree. External heap profiling remains a
possible follow-up. Document CSV fields and reproducible commands.

No numerical kernel, backend default, or projection semantics change.
The harness is the first step of phase 3, not measured evidence for
adopting Tree. Build and verify each case and collect actual data before
drawing performance conclusions; the broader family matrix and
decision on defaults remain open.

## Flat/Tree performance decision and default migration

The user-provided UPPER benchmark runs on the initial validated matrix
support migration on computational-time grounds. Representative median
Tree-native generation differences relative to Flat, in percent:

| Scenario | Tree-native overhead |
| --- | ---: |
| Ordinary equation, discrete 1024 ticks | -3.87 |
| Ordinary inclusion, discrete 256 ticks | +10.48 |
| Ordinary equation, continuous 1024 steps | +6.34 |
| Ordinary inclusion, continuous | +1.08 |
| Hybrid continuous urgent | -2.07 |
| Hybrid continuous permissive | -2.22 |
| Discrete equation, 16 split terminal pieces | +0.65 |
| Continuous equation, 16 split terminal pieces | +3.75 |

These are descriptive medians of the supplied experiments, not statistical
speedup claims or evidence of full numerical equivalence. The 1024-tick
discrete inclusion comparison was interrupted; its parameter dimension
grows with fresh independent inputs, a separate numerical scaling issue.
The lazy projection remains substantially more costly than counting native
outputs, but neither operation measures STL monitoring. Memory overhead
is expected because the native history retains more information than
Flat; monitor anomalous duplication rather than require a memory saving.
Computation time is the principal performance criterion.

The architectural objective applies equally to APPROXIMATE and VALIDATED.
Quantification over sampled paths is necessary even without validated
coverage or witness certificates. It is not a proof over all physical
trajectories. A shared genealogical representation and traversal are
required, while numerical conclusions depend on the paradigm.

Make the existing retained execution path the default public orbit()
for ordinary discrete equations/inclusions, ordinary continuous
equations/inclusions, sampled ordinary discrete/continuous, and sampled
hybrid discrete/continuous (single-point and list forms). All delegating
initial-set overloads continue through the public entry point.
Validated hybrid discrete already retains its native genealogy; validated
hybrid continuous now defaults to Tree with parent admission and no
recombination. No change to splitting policy, numerical method, event
selection, or input sampling is intended.

Preserve the independent previous implementations as explicit orbit_flat()
reference calls for the ordinary and sampled kernels; the hybrid
validated continuous Flat factory remains explicitly selectable. These
are temporary migration baselines, not alternate default representations.
The benchmark and regression comparisons explicitly select them. Tests
exercise public retained Orbit generation, immutable history ownership,
and the existing detached reference comparisons. The public Orbit
collection accessors remain lazy compatibility projections; attempts to
mutate a retained Orbit remain rejected by the existing ownership contract.
A caller needing a mutable detached Orbit must explicitly obtain a
projection. The protected legacy discrete _evolution hook is now invoked
only by the reference path; retained evolution uses the existing local
step contract.

Do not remove the independent Flat execution paths until this migration
passes CI and downstream compatibility is assessed. No Python binding
or Reasoning changes yet. This is a default-selection step toward the
single native representation, not a claim that the migration is finished.

## Retiring redundant ordinary APPROXIMATE execution paths

After the default migration, retire the independent ordinary sampled Flat
loops first. The discrete sampled evolver has one traversal through its
native history. The continuous sampled evolver has one accepted-step
observer path: the old synchronized flat Orbit sink, workload type and
conditional input-retention flag are unnecessary. Record held inputs
for every native step. Keep the existing per-root scheduling and numerical
methods unchanged, as well as manual/detached Orbit construction and
projection of retained histories.

Do not turn Flat/Tree regression comparisons into comparisons of two
calls to the same integrator. Replace the removed ordinary sampled
reference executions with analytic values at every sample of the
existing deterministic fixtures: alternating discrete inputs with
x[0]=0 and a[i]=x[i]+u[i]; continuous x=t, y=2 and z=t+4,
including the fractional last step. Retain the tests for input-policy
call order, native ancestry, clock, terminal results, projection,
ownership, and the previous numerical tolerances. The validated
benchmark paths and hybrid sampled reference paths remain independent
until their respective cleanup steps. No new Python or Reasoning API
is needed for this change. CI verification of the retirement is required.

### Restore shared sampled initial-point canonicalization

The ordinary APPROXIMATE Flat retirement accidentally removed the
definition of ContinuousTimeEvolver<ApproximateTag>::_canonical_initial
along with the adjacent Flat function. The declaration and the retained
evolution_history call remained, leaving an unresolved symbol when
linking consumers of the continuous sampled evolver. The reported Clang
16 Release linker diagnostic for benchmark_watertank and
benchmark_recombination confirms this defect. Restore the exact previous
definition from the default-migration revision (8bd15b9).
This is shared initialization, not a Flat-only helper: it preserves
state-variable label ordering and validation for sampled trajectories.
The existing reordered-input regression remains unchanged. No Flat
execution path is reintroduced. Verify CI before retiring hybrid
sampled paths.

## Retiring redundant hybrid APPROXIMATE execution paths

Keep the native hybrid discrete breadth-first traversal as the sole
execution path. Remove the detached path-copying Frontier and orbit_flat
loop; retain the shared preparation, planning, reset/advance, input
sampling, path-budget and projection logic. The deterministic two-root
regression now has an independent explicit five-path oracle, checking
initial indices, states, modes, both event slots, terminal status and
the global input-sampling order, including equality at the progression
invariant. Projection must not sample inputs again.

Remove the optional Flat result sinks from both hybrid continuous sampled
simulation forms. The private helpers now require an EvolutionRun
reference, always record held inputs and reset/flow/terminal results,
and return void. Single and list scheduling, numerical methods, event
selection, initial-label preparation and physical clocks are unchanged.
The list regression checks the two mode segments and their analytic
endpoints, including the reset and truncated last flow step; the
detached ownership check uses the existing explicit projection, not a
second simulation. The other existing native-history and numerical
tests are preserved. No validated Flat benchmark path is removed here.
Verify the previous fix and this change in CI before proceeding.

## Retiring ordinary VALIDATED discrete Flat execution

Remove orbit_flat from ordinary discrete equation and inclusion evolvers,
the generic run_discrete_evolution_flat runner and the legacy protected
virtual _evolution hook. Preserve the virtual _evolution_step numerical
contract, shared initial preparation, LIFO scheduler, contributions,
and native history publication. The previous default migration already
passed all five CI workflows. No downstream override of _evolution was
found in the available organization search; this retirement is an
intentional protected extension-point change, not a claim about all
external clients.

Replace independent Flat execution in the genealogical tests with
explicit analytic interval and count oracles for every projected
reach, intermediate and final contribution in the existing linear
fixtures. Preserve original LIFO split order, premature LOWER stop and
zero-horizon cases, and all ancestry, exact tick, parameter, input and
ownership checks. The detached assignment test uses explicit projection.

The benchmark retains its CSV and timing modes. Discrete Flat is
explicitly unavailable, not simulated by projecting Tree. Verify
for these scenarios checks native/projection counts, completeness
and sorted enclosure descriptions, not independent numerical
equivalence. Use the historical default-migration revision 8bd15b9
with its pinned dependencies for genuine Flat timing and comparison.
Other validated Flat scenarios remain independent for now.

## Additional genealogy consolidation before completing phase 4

All eight families already instantiate EvolutionHistory (or
EvolutionForest of the same type) over DerivationTree and use a common
read-only EvolutionGenealogyView. Preserve this abstraction. After
retiring Flat, audit common publication, initialization, local result
projection and scheduling for genuinely redundant code. The hybrid
continuous validated publisher has additional concurrency, admission
and recombination invariants; do not erase those differences simply
to unify the implementation.

The current generic publisher copies a successor work object from the
committed local result into a new entry. The hybrid continuous publisher
also retains successor work in its result and entry. These are distinct
objects even when underlying numerical handles share storage. Aim for
one canonical checkpoint payload, with ordered references/identities
and per-edge provenance in committed results. Distinguish transient
unpublished work from retained local results, preserve public native
observations and exact edge ordinals, retired/recombined sources and
lifetime guarantees. Audit repeated contribution payloads and lazy
projection separately; do not equate value-copy counts with deep heap
duplication. Verify correctness and benchmark time before/after any
representation change. This is future consolidation work, not an
implementation of canonical ownership in this commit.

## Retiring ordinary VALIDATED continuous Flat execution

Remove orbit_flat, its synchronized detached Orbit accumulator and the
Flat-only workload adapters _append_initial_set and _process_timed_enclosure.
The retained path continues using the same initial subdivision,
_local_step, _process_timed_enclosure_step, inclusion integration,
controller state, publication lock and DynamicWorkload. Numerical
algorithms, logging reach counts and scheduling are unchanged. The
removed protected helpers used a private Flat-only workload type.

Replace the initial-subdivision Flat comparison with independent
analytic per-piece tube and endpoint bounds for x'=1, checking both
serial and concurrent scheduling without assuming publication order.
Keep LOWER premature termination checks for all three collections.
The limited-integrator regression verifies the complete sequence of
dispatched step proposals, all six analytic tubes and endpoints, the
seven native checkpoints, and fresh proposal state on repeated calls.
The existing directional continuation test still checks reproducibility;
its result is not described as an independent Flat baseline.

Ordinary benchmark scenarios now all use run_tree_case directly. Flat
is rejected explicitly; the original benchmark and pinned dependencies
remain reproducible at 8bd15b9. Current verify checks native/projection
consistency. Only the hybrid validated continuous benchmark still
selects a real Flat execution. No new backend, representation or
numerical integration mechanism is introduced.

The preceding discrete retirement passed macOS and seven of eight
Ubuntu jobs; the remaining Ubuntu job failed at optional sccache
initialization before compilation. This is not a diagnosed numerical
regression. Check the baseline and run CI for this change before
further retirement.

## Retiring the final built-in Flat execution backend

Remove FlatHybridEvolutionBackend and FlatHybridEvolutionBackendFactory.
Keep HybridEvolutionStepResult and progress accounting, the backend
and factory interfaces, and TreeHybridEvolutionBackendFactory with
its configurable admission, grouping, dispatch, acceptance and
recombination policies. The custom backend extension point remains
supported; it is not another built-in execution implementation.
No numerical kernel, scheduler policy or projection is changed.

The existing small independent LIFO test consumer is extracted into
a shared test-only header, hybrid_reference_stack.hpp, and reused
by the hybrid tree regression comparisons. It is not linked into the
library, installed as an evolver, or used by the benchmark. This
preserves the independent scheduler/output-collection oracle across
urgent/permissive transitions, initial activation, horizon limits,
subdivision, and invariant-restricted or excluded sets. It shares the
numerical kernel, as the retired Flat comparator did; it is not a
second independent numerical integrator. Exact progress, concurrency,
error and one-time release tests now exercise actual Tree policies.
The custom factory contract test and its incompatible-semantics
case remain unchanged.

All benchmark scenarios now use the same native/projection check and
measurement implementation. The historical Flat baseline remains at
8bd15b9 with its pinned dependencies. No current scenario pretends
to provide a Flat timing. All eight built-in evolution families
use the common genealogy representation as their only production
execution path after this retirement passes CI.

The next consolidation concerns the common publisher, canonical
checkpoint payload ownership, contributions and projection. The
test-only oracle is intentionally independent of this infrastructure,
so that it can continue to detect regressions in scheduling and
output collection rather than share the implementation under test.

## Canonical checkpoint ownership: ordinary VALIDATED discrete

Separate transient numerical step output from the committed local result.
The generic publish_evolution_step now supports a distinct transient
type S and retained type R. It transfers each produced work object to
its new entry, preserves origin and ordinal, then invokes the transient
rvalue commit(ids) to construct the retained result. The ordered IDs
are also returned to the scheduler. No successful publication is
exposed to the scheduler before this operation completes. Existing
same-type publishers remain supported during migration; exceptions
discard unsuccessful runs rather than promise transactional rollback.

Ordinary discrete equations and inclusions share the new
DiscreteEvolutionResult<Successor> schema: the transient
DiscreteEvolutionStepResult owns generated work and the retained
DiscreteEvolutionCommittedResult stores only EvolutionCheckpointId
successors. The checkpoint entry owns the canonical successor payload.
The native result type changes intentionally; callers resolving a
successor use the history and its ID. Uniform read-only genealogy
observations, contribution roles, exact ticks, edge operations and
projection order are unchanged. Retained contribution enclosures
remain value-owned for now: duplicated contributions and detached
projection storage are separate ownership questions.

Test the shared publication path with noncopyable unique payloads,
including continuation, branching, terminal publication, exact origins,
completion, and duplicate-publication rejection. The discrete equation
and inclusion regressions verify ordered target IDs, native retained
result identity and agreement with uniform genealogy edges. Preserve
the analytic output tests. No numerical kernel, scheduling order,
splitting rule or semantics changes. After CI verification, migrate
the other publishers incrementally, including the specialized hybrid
continuous scheduler with its recombination invariants. Remove the
legacy same-type publication path when the migration is complete.

## Canonical checkpoint ownership: ordinary VALIDATED continuous

Adopt the common transient-to-committed publish_evolution_step contract
for ContinuousTimeEvolver<ValidatedTag>, covering ordinary equations
and inclusions. LocalResult<Successor> specializes as StepResult with
TimedEnclosureType work during numerical computation and CommittedResult
with ordered EvolutionCheckpointId successors in retained history.
Publication transfers the complete timed checkpoint, including the
carried integration step, adaptive proposal history and accepted
controller. No second retained work object is stored in the predecessor.

Both recursive initial UPPER admission and the concurrent workload
already use the same common publisher. Their locking, admission and
dispatch order are unchanged. Keep the existing worker-local work
snapshot taken under the history mutex; moving or borrowing that
snapshot is a separate concurrency/lifetime question. No numerical
kernel, time slicing, contribution payload or splitting policy changes.

Extend the initial-subdivision regression to verify committed successor
IDs in serial and concurrent runs and the absence of successors on
terminal and prematurely stopped work. The uniform genealogy view
must expose the committed native result and consistent edge ordinals,
targets and operations. Check the IDs along the adaptive proposal and
directional carried-state histories, retaining the existing analytic
bounds, time-section and integration-request oracles.

The ordinary discrete migration d61a98a passed all five CI workflows.
This second migration uses the same publisher, without a new scheduler.
Remaining families still use their earlier retained result type until
migrated. Native typed results now distinguish StepResult (transient)
from CommittedResult (retained), just as for ordinary discrete.

## Canonical checkpoint ownership: hybrid VALIDATED discrete

Use the common transient-to-committed publisher for the shared UPPER
and LOWER breadth-first traversal. HybridDiscreteEvolutionResult<Successor>
specializes as HybridDiscreteEvolutionStepResult (owning generated work)
and HybridDiscreteEvolutionCommittedResult (retaining ordered IDs).
The canonical destination owns the enclosure, absolute tick and entire
incoming planned branch, including event and predicate evidence.
Do not duplicate the branch metadata in the predecessor.

Extend the type-erased genealogy adapter to accept a tree-aware native
genealogy_operation(ordinal, history), falling back to the existing
one-argument operation for other result types. The hybrid discrete
committed result resolves the successor ID and derives the operation
from the actual incoming branch of that checkpoint. The transient
result uses the same branch classification on its generated work.
Neither the view's public interface nor the operation enum changes.
No lookup scans the tree: the destination is addressed by its ID.

Preserve branch admission, global breadth-first order, tick checks,
budget accounting, terminal classifications and existing indexed
exploration/Orbit projections. Contributions remain unchanged.
The historical indexed exploration is still an explicit copied
projection; eliminating that compatibility representation is not part
of this change.

Extend regressions for UPPER progression/transition alternatives,
resumed absolute clocks, zero horizon, and LOWER alternatives and
uncertified termination. Verify native result aliases, successor counts,
ordered IDs, destination observation identity and edge operation
against the canonical branch. Preserve independent existing numerical
and event-history checks. No new publisher or scheduler is introduced.

## Revised architecture: remove numerical splitting (2026-12-17)

The preceding splitting and bundled LOWER subdivision proposals are superseded.
Ordinary validated equations and inclusions propagate a single enclosure
sequence, with no numerical subdivision even during initial admission.
UPPER retains the whole enclosure when the former split radius is exceeded;
LOWER size-limit termination remains a distinct existing policy, not a
subdivision. Reconditioning remains allowed and does not create physical
alternatives. A single enclosure sequence still represents a family of
physical trajectories, including nondeterministic inputs. Approximate
independent initial samples remain independent sequences, not tree branches.

This first migration removes ordinary validated splitting and its configuration
from C++ and Python, replacing the branching worklist with a sequential loop
and retaining the read-only genealogy interface temporarily for compatibility.
Regressions assert analytic coverage of the entire wide source, single
successors, terminal results, and LOWER stopping and witness preservation.
The next steps remove hybrid numerical subdivision while retaining physical
transitions and recombination, then replace ordinary tree storage with flat
checkpoint sequences behind a uniform observation contract. The previous
candidate for discrete approximate canonical tree ownership is superseded.

## Remove splitting from the hybrid numerical producer

The validated hybrid continuous kernel now retains wide UPPER enclosures
without numerical subdivision. The radius limit only stops LOWER; physical
transitions, local reconditioning and recombination remain unchanged.
Remove the hybrid subdivision configuration and benchmark command-line
switch. Real-evolver tests no longer rely on artificial split descendants:
wide translation sources cannot produce a merge, while permissive jumps
at distinct admissible times provide compatible physical alternatives.
Exercise accepted/rejected recombination, retired source provenance,
independently evolved checkpoints and fresh coordinated integration history.
The test-only location-frontier admission adapter keeps physical alternatives
in batches and inspects the ready frontier; it adds no production policy.

The hybrid scheduler's old SUBDIVISION edge support and synthetic scheduler
regressions are retained temporarily until their separate migration. Removing
that internal legacy path, simplifying parent admission, and replacing
ordinary tree storage with flat histories remain explicit next steps.
Geometric subdivision for initial point sampling or internal numerical
certification is distinct from branching a validated evolution trajectory.

## Final splitting boundary and common genealogy (2026-12-17)

The earlier proposal to replace ordinary histories with flat storage is
superseded. Keep the shared EvolutionHistory/EvolutionForest and linear
checkpoint sequences inside their nodes for all families. A run without
initial subdivision or recombination needs only one ordinary history node.
Optional partitioning is allowed exclusively at initial admission, including
for hybrid evolution. Retain the original initial source and its admission
provenance; no initial subdivision is a numerical evolution step. Initial
UPPER pieces must collectively cover the admissible source. Independently
used LOWER initial pieces must have certified admissible witnesses; an
already-reached outer enclosure cannot manufacture witnesses by partitioning.
Initial partitioning will use a separate explicit bounded admission policy,
not the LOWER stopping radius. Keep enclosure restriction and split primitives.

Remove the runtime SUBDIVISION successor and genealogy operation, retaining
INITIAL_SUBDIVISION for future admission records. Parent admission now checks
completion of the direct parent, recursively traversing all recombination
sources, instead of searching continuous subdivision families. Keep the
ready-frontier progress barrier for same-time physical event alternatives.
Synthetic scheduler tests use transition provenance rather than numerical
pieces; concurrent parent tests hold reset alternatives until the appropriate
parent completions. A certified whole-source urgent reset may continue the
same node. Real numerical tests continue to exercise physical event
alternatives, native history and recombination. Guard/event restrictions
remain distinct from arbitrary numerical splitting; audit multiple local
continuations and their duplicate work separately before changing that logic.

Next implement optional initial admission, finish canonical ownership for
all families, and generalize recombination to ordinary histories. The common
read-only STL genealogy remains the public observation contract. This change
does not yet implement initial partitioning or ordinary recombination.

## Optional ordinary initial admission (UPPER and LOWER)

Introduce a shared bounded initial partition helper and the explicit
`initial_subdivision_depth` option (default zero) on ordinary validated
continuous and discrete configurations, including inclusions. The initial
source must be the actual admissible initial set for either semantics.
Already reached enclosures are never partitioned. Enabling the policy is
an explicit caller declaration of this initial-source contract; an arbitrary
enclosure cannot establish its own origin merely from its clock or chart.
A caller restarting from reached work must keep the policy disabled.

Restrict copies of the prepared initial chart to closed parameter subdomains,
retaining constraints, time and constant parameter maps. Drop only proved-empty
pieces; stop bisection on a degenerate domain. Record INITIAL_SUBDIVISION edges
and canonical successor identities before numerical propagation starts.
Each admitted leaf then executes a linear sequence, without consulting the
partition policy again. The original source stays at the root and zero-horizon
runs use the same admission policy. No semantics-specific partition gate is
needed. The partition itself is not a certificate that every constrained
piece is nonempty; STL still needs admissible witness evidence for existential
conclusions. This is not a reason to forbid LOWER initial partitioning.
No runtime splitting or ordinary recombination is introduced. Hybrid initial
admission remains subsequent work.

## Optional initial admission for validated hybrid discrete evolution

Extend the common partition helper to hybrid enclosures by restricting the
continuous chart of each copy, preserving location, event history and the
other labelled maps. The same initial_subdivision_depth option is available
for both semantics; default zero preserves existing indexed explorations.
Forbid opt-in initial subdivision of an enclosure with prior discrete events;
absence of events is not itself proof of original initial-source provenance.
The caller still must not request subdivision of already reached work.
Admission publishes INITIAL_SUBDIVISION edges, at the same integer index,
with no incoming physical branch and no reach or intermediate contribution.
All admission nodes count against maximum_nodes before any tick runs; budget
exhaustion throws instead of dropping an initial piece. Preserve the indexed
breadth-first projection by recording admission nodes before subsequent
numerical work and excluding them from propagated outputs. Physical tick
branches and LOWER whole-source branch certification are unchanged. Test two
levels of subdivision, exact translated endpoints, zero horizon, cloned
configuration, native edge identities, budget exhaustion and both semantics.
Hybrid continuous admission remains a separate subsequent integration.

## Optional initial admission for validated hybrid continuous evolution

The common initial_subdivision_depth setting now reaches the hybrid continuous
backend as well. The tree backend partitions the actual initial enclosure
before launching any numerical worker, records INITIAL_SUBDIVISION edges
with zero continuous processing time, and replaces the root's pending work
in the progress tracker with the admitted leaves. Each leaf starts with
fresh starting-event processing and no integration controller history.
The ordinary runtime callback explicitly rejects an INITIAL_SUBDIVISION
successor; this operation belongs exclusively to initial admission.
Custom backends reject nonzero depth unless they implement initial admission;
zero preserves existing behavior. The root remains the original initial
source. Prior event history is rejected for opt-in admission; the caller
must not partition reached work, even if it has no prior events.
Regression scenarios exercise both semantics, zero and positive horizon,
canonical observation provenance, absence of in-trajectory subdivision,
cloning, and exact analytic translation of the four initial pieces.
Initial admission uses the scheduler mutex to serialize progress snapshots.
A synthetic accounting regression checks all initial leaves are pending
before the first callback, that admission contributes no processed time,
and that exactly the four admitted leaves are executed.
The hybrid continuous committed result still stores successor work by value;
its existing canonical ownership migration remains to be completed.

## Canonical successor ownership for ordinary approximate discrete evolution

Resume the canonical ownership migration after the initial-only subdivision
changes. Ordinary approximate discrete equations and inclusions now use
LocalResult<Checkpoint> for transient work and LocalResult<EvolutionCheckpointId>
for committed results. The common publisher transfers each generated sample,
including its actual sampled inputs and auxiliary values, into the next
canonical entry. The producing result retains only ordered successor IDs.
The independent sampled roots, all-initial-inputs-first ordering, exact
integer indices, per-path input sampling and Orbit projection remain unchanged.
The regression verifies the committed payload type, native successor IDs,
reverse origins, public genealogy edges and pointer identity of observations,
in addition to the preexisting analytic sample and input-order assertions.
Zero horizon, empty sampling, invalid samples and projection without
resampling remain covered. This is a storage migration, not a change to the
approximate semantics or a new numerical branching policy.

## Canonical successor ownership for ordinary approximate continuous evolution

Migrate the ordinary sampled continuous equation and inclusion history to
LocalResult<Checkpoint> and LocalResult<EvolutionCheckpointId>. An accepted
sample is transferred by the private integration observer to the transient
result and then into its canonical entry; the retained local result stores
only the ordered successor IDs. The actual integration duration and held
input vector remain attached to the outgoing computation, and are moved
into its committed result, not associated with the arrival sample. The
RK4 kernel, independent worker-owned trees, sampling contexts, explicit-time
handling, truncated final step and Orbit projection remain unchanged.
The equation regression checks payload types, native successor and reverse
origin identities, the sampled clock difference, and alias identity through
the public genealogy. The inclusion regression checks the same identities
and clock difference against the existing alternating input and duration
expectations at both supported concurrency settings, without resampling.
Zero horizon retains a terminal entry without successor, duration or input.

## Canonical successor ownership for approximate discrete hybrid evolution

Separate transient LocalResult<Checkpoint> from committed
LocalResult<EvolutionCheckpointId>. The common publisher transfers each
sampled successor, including its state, sampled inputs, path index and
incoming planned branch, into the canonical destination entry. Resolve
committed genealogy operations through that destination using the tree-aware
operation accessor already used by validated discrete hybrid evolution.
No duplicate successor sample or branch is retained by the producer.
The global breadth-first frontier, branch ordering, sampling contexts,
path budget, stopped and horizon terminals, and lazy path projection remain
unchanged. Regression checks cover ordered native IDs, public edge and
observation identity, tick advancement, child and same-node origins, and
blocked results without successors. Existing analytical paths and recorded
input calls continue to exercise competing resets and progression.

## Canonical successor ownership for approximate continuous hybrid evolution

Separate transient LocalResult<Checkpoint> from committed
LocalResult<EvolutionCheckpointId>. Both the single-sample and list
simulation paths transfer the accepted sample into the destination entry.
The producer retains the operation kind, physical and numerical duration,
selected event, held inputs and ordered destination identities. No second
copy of the successor sample survives publication. The existing numerical
integrator and event selection are unchanged; flows append to the current
node and resets derive a child at the same physical time with incremented
jump index. Regressions verify native and public identities, pointer aliases,
flow duration, reset clock semantics, event identity, reverse origins, and
held input data without changing analytical expectations or terminal rules.
Only the validated continuous hybrid scheduler remains to migrate.

## Canonical successor ownership for validated continuous hybrid evolution

Separate the transient HybridEvolutionStepResult from the retained
HybridEvolutionCommittedResult. A committed successor holds its stable
checkpoint ID and outgoing operation evidence (kind, event, event kind,
crossing summary and transition resolution), but not a second work item.
Move the generated enclosure, proposal history, carried integration step
and controller into the canonical destination entry. Keep the transient
callback and admission interfaces intact: progress accounting and admission
inspect the intact numerical result before its work is transferred. The
scheduler still serializes publication, and queues the new checkpoints only
after their producer result and all destinations have been installed.
Preserve contribution order, local stopping reason, global step counting,
whole-source continuation, parent/location admission and recombination
barriers. Initial admission directly creates committed edges without a
transient duplicate. Recombination provenance continues to refer to retired
canonical entries; the source edge is not rewritten to the replacement.
The worker-local copy taken under the scheduler mutex remains necessary
because appending to a trajectory can invalidate references while workers
are outside the lock. This migration removes retained duplicate successor
payloads, not that safety snapshot or explicit Orbit contributions.
Regression checks resolve controller history through canonical destinations
and validate native IDs, public observations, reverse origins, and initial
admission edges while preserving the original numerical assertions.
All eight production genealogy families now distinguish transient numerical
work from committed successor references. The hybrid scheduler retains its
specialized publication logic because of admission and recombination.

## Retire the legacy value-owned publication path

All eight production families now use canonical successor ownership, and
all five CI workflows passed the validated continuous hybrid migration.
Remove the equal-transient-and-retained-type branch from the common
publish_evolution_step implementation. Require distinct result types and an
rvalue commit(ids) returning the exact retained type at compile time. Move
all generated work into canonical destination entries before committing the
producer and recording publication order. Reject already committed, retired,
and unregistered or completed sources before modifying the tree, preventing
pending-count underflow and accidental re-execution after recombination.
The failure contract is unchanged: a failure after mutation invalidates the
run, not a transactional rollback. The generic read-only history adapter can
still represent opaque synthetic result types; it is not a publication API.
The move-only regression now explicitly checks the publication contract and
that duplicate publication cannot modify the tree or order. A separate
regression checks unregistered and retired source rejection and permits an
independent pending entry to complete normally. The validated continuous
hybrid scheduler still has its specialized publication path; sharing that
logic safely with the common publisher is the next consolidation step.

## Share the canonical publication core across all eight families

Extract a single publish_canonical_step implementation for installing
successor work, origin links, pending counts and the committed producer.
The existing ordinary and discrete hybrid publication function delegates
to this core with uniform child/continuation placement and separately
records publication order for its projection. The continuous hybrid
backend delegates with per-successor placement, transfers work from its
transient successor wrapper, and retains operation evidence in its committed
edge. Admission decisions still inspect intact work and remain ordered;
whole-source continuation eligibility and inherited merge barriers are
preserved. Scheduling, progress accounting and recombination remain
backend responsibilities. No extra publication-order history is stored for
continuous hybrid evolution. Initial hybrid partitioning uses the same
core, with zero-time contributions and fresh child metadata, and still
registers only its admitted leaves as pending work. Both hybrid publication
paths now share the generic pending-source validation. Failure invalidates
the run, without transactional rollback. Recombination replacement creation
is a separate operation and is not changed here.
A new move-only mixed-placement regression exercises interleaved children
and same-node continuation, policy metadata, exact origin ordinals, retained
edge evidence, pointer identity, and installation before producer commit.
Existing numerical and scheduler regressions retain their expectations.

## Common canonical genealogy invariant audit

Add an explicit read-only audit to the shared history and the uniform
genealogy view. It checks canonical successor identities in both directions
against native origins, including retired destinations. It checks seed
provenance, local pending counts and completion, valid retirement records,
and representation of retired checkpoints by replacement provenance.
Recombination can reference multiple sources, and the same source may
contribute to several replacement outputs. A topological check of the
actual checkpoint graph detects cycles even across replacement edges.
The audit works on quiescent partial or completed canonical histories;
opaque custom results cannot be certified by this audit. It uses temporary
structural storage, not numerical copies or a persistent reverse index.
It is an explicit diagnostic, not part of the numerical scheduling hot path.

Structural validity is not a certificate of coverage, nonemptiness,
continuation to the requested horizon, or witness compatibility. The
next consolidation steps remain ordinary recombination, simplification
of metadata and policies, comprehensive validation, and then quantified
STL. Tests exercise valid pending and completed histories, continuation,
branching and replacement, and deliberately corrupted provenance,
accounting, retirement and cycles. CI validation remains required.

## Common canonical recombination publication

Extract the structural replacement operation into the common history layer.
The caller supplies numerically accepted replacement work with exact source
provenance and its own policy metadata. Before modifying the history, the
common publisher checks distinct pending sources, available pending counts,
effective reduction of checkpoint count, and representation of every
selected source. A source may contribute to several outputs. Replacement
seeds use the closest existing common ancestor for structural placement,
and retain their actual source identities without altering original
producer results. Retire each source exactly once and update local pending
and completion metadata. Move the replacement payload into the canonical
entry; no extra publication-order record is created for the structural
operation itself.

The continuous hybrid scheduler delegates to this operation, retaining its
existing grouping, numerical acceptance, adaptive-history reset, timing
barriers, admission and progress bookkeeping. The shared core does not
imply physical trajectory compatibility or numerical soundness. A move-only
regression covers rejected incomplete and duplicate sources, multi-output
provenance, repeated replacement, canonical identity and local accounting.

This is the first ordinary recombination prerequisite. Ordinary discrete
and continuous scheduling and configuration remain to be integrated.
The current reference numerical recombiner preserves state, absolute and
dwell clocks and bound constant parameters; current-input-dependent
auxiliaries (STATE_INPUTS) need a separate joint-image preservation
contract before ordinary multi-source recombination may use them.

## Optional ordinary validated discrete recombination

Ordinary equations and inclusions share the discrete history runner.
The new opt-in group-size setting (zero by default, otherwise at least
two) enables tick-frontier execution under UPPER only. After one
actual propagation step, compatible pending checkpoints at the same
native tick are grouped in bounded consecutive collections. Do not
merge initial admission or horizon checkpoints. No runtime subdivision
is reintroduced. Default and LOWER execution retain their independent
linear traversal order. The recombination radius context is separate
from the LOWER stopping radius.

The ordinary scheduler uses the existing reference numerical recombiner
and common canonical replacement publisher. Chart compatibility and
complete output provenance checks are shared with the hybrid scheduler.
Accept only effective reductions, with no discarded source, a satisfied
radius request and complete original-source provenance. Rejected groups
continue unchanged. Old reach contributions are retained at their native
ticks, and original producer IDs are not rewritten. Current-input
dependent auxiliary charts and unbound generic physical parameters are
ineligible. Inclusions without current-input auxiliaries introduce the
next independent whole input box as before; historical input choices
remain in their original checkpoints rather than being interpreted as
physical input axes of the replacement chart. This is a covering outer
operation, not a witness or cross-time compatibility certificate.

The configuration is exposed in C++ and Python. Regressions cover
positive same-tick replacement, radius rejection, unchanged LOWER and
zero/one-step horizons, independent input images and conservative
abstention for unsupported auxiliary charts. Continuous ordinary
recombination and the joint-current-input image contract remain open.

## Optional ordinary validated continuous recombination

Share ordinary numerical grouping and replacement between the discrete
and continuous runners, with native clock and chart accessors and a
callback to construct fresh replacement work. The continuous opt-in
scheduler orders pending checkpoints by their exact relative Dyadic
clock. It considers groups only at equal positive native clocks before
the upper dyadic horizon. A later branch can wait for an earlier branch,
but no integrator request or accepted step is changed to align clocks.
No numerical subdivision or STL sampling grid is introduced. The
default and LOWER execution retain their original linear traversal.

The common reference recombiner preserves state, absolute and dwell time,
and bound constant parameters jointly. Relative clock equality is
required separately, since the ordinary integrator uses that clock to
compute its remaining horizon. A replacement starts with no carried
step, adaptive proposal, or coordinated controller. Existing reach and
intermediate contributions and source provenance remain intact.
Unsupported current-input-dependent auxiliary charts remain excluded.
The C++ and Python configurations use the same group-size and radius
context contract as ordinary discrete evolution.

Regressions exercise an accepted equal-clock merge, fresh numerical
history, radius rejection, unchanged initial/horizon and LOWER
semantics, an independent-input inclusion, and Python configuration
access. A separate validated solver probe forces distinct accepted
durations on two initial branches. It compares actual integrator
requests with the no-recombination baseline up to a natural meeting at
3/8, and throughout a nonmeeting run whose other branch reaches 5/16.
The latter must not introduce a step at 5/16 on the earlier branch.
Only the natural meeting produces a replacement. CI validation remains
necessary before declaring ordinary recombination complete.

## Common recombination configuration and acceptance

Ordinary discrete and continuous validated configurations now own the same
value type for the group-size bound and the numerical radius context.
Existing C++ and Python accessors delegate to that type; the defaults,
validation and copy semantics are identical. These settings carry no
trajectory, admission or controller state.

Both ordinary and hybrid scheduling use one replacement acceptance
classification. Effective reduction, absence of discarded sources,
certified radius compliance and complete input-index provenance are
mandatory before canonical replacement. The separate hybrid quality
gate, group selection, timing and dispatch policies retain their existing
semantics. A structurally acceptable numerical result still relies on
the recombiner's outer-coverage contract, not on a new proof of physical
existence. Tests cover each rejection class, valid overlapping provenance,
configuration validation and independent value copies.

Local completion is presently stored both as a flag and a pending count.
Eliminating that redundancy requires migrating native history consumers;
it is deliberately separate from this policy refactor. The hybrid
whole-source transition eligibility and recombination time barrier have
distinct scheduling meanings and must not be collapsed into completion
or interpreted as trajectory witness certificates.

## Derived local completion

Remove the redundant writable completion flag from the common trajectory
metadata. Local completion is now the constant-time read-only query
`complete()`, derived from `pending_entries == 0`. It includes processed
and retired checkpoints but remains independent of descendants, physical
horizon coverage and existence of a physical witness. Canonical publication
and retirement only update the pending count. The structural audit still
independently counts unprocessed, nonretired entries and detects both false
completion and false incompletion. Parent admission uses the derived query;
whole-run completion and progress flags are unaffected. Native C++ history
consumers must use `complete()` instead of the former field. Synthetic
fixtures explicitly initialize their pending counts where appropriate.

Hybrid whole-source urgent continuation eligibility and the recombination
time barrier are intentionally retained as distinct scheduling information,
not as additional structural completion flags or STL certificates.

## Common native stopping observations

The uniform genealogy local result now exposes a read-only stopping
classification derived from the native result. Ordinary validated
horizon and lower size-limit decisions, hybrid blocked and uncertified
decisions, and continuous hybrid time/jump/event stops remain distinct.
Ordinary sampled terminal results denote numerical horizon completion;
opaque custom results default to UNKNOWN. NONE is the absence of a
recorded stopping reason, not a proof of continuation. Pending and
retired entries still have no committed local result. Mixed hybrid
results may record both a stopping reason and successors.

These labels do not establish physical horizon coverage, nonemptiness,
exact-time existence or compatible witnesses. In particular a numerical
horizon stop is not a quantified STL certificate. No additional stored
state or numerical scheduling policy is introduced. Tests exercise
native-to-view adaptation, ordinary sampled and validated horizons,
lower size-limit and uncertified stops, blocked sampled paths, hybrid
time limits and opaque results.

## Conditional ordinary discrete horizon evidence

The native ordinary discrete equation and inclusion producers record their
numerical image contract once per run. A generic callback or derived
equation evolver with a potentially overridden numerical step does not
automatically assert this contract. The inclusion contract requires a
nonempty independent input box. These are producer contracts, not
independent re-verification of arbitrary numerical payloads.

The explicit discrete_horizon_evidence query checks canonical structure,
native integer ticks, full-horizon terminal roles, initial admission,
same-tick outer replacement, and the required progression contributions.
It separates recorded horizon completeness from conditional UPPER
coverage under the recognized native image contract and the caller's
admissible source and defined dynamics. Empty or unresolved admission
without successors is conservatively not certified by this query.

LOWER candidates identify one uninterrupted admitted trajectory from
its tick-zero seed to the requested horizon, with no recombination.
A stopped or malformed sibling need not invalidate a different candidate.
Each candidate still requires evidence of an actual admissible initial
witness; arbitrary nonempty outer images and independently chosen
intermediate states cannot serve as physical witnesses. The candidate
does not assert satisfaction of any temporal formula. No exact-time
existence is inferred from numerical horizon completion.

Tests cover recognized and opaque producers, full-horizon mismatch,
same-tick replacement, independent input history, zero horizon, early
LOWER stopping, and a temporally malformed sibling with intact canonical
provenance. Prefix queries, proof of admissible seed existence, and
hybrid/continuous evidence remain subsequent work.

## Common parameter witness queries for ordinary discrete LOWER

A full-horizon LOWER candidate can now be checked against one nonempty
finite exact parameter box in its terminal chart. Every earlier tick
uses its prefix, including the initial state and previously introduced
inputs. The query checks native layout preservation and appended INPUT
coordinates, containment in both parameter and reduced domains, and
validated inclusion of every constraint range in its allowed interval.
No success is inferred from failure to prove emptiness. The query
requires the existing physical source and defined-dynamics contract;
it cannot turn an arbitrary outer reached set into an admissible source.

The associated observable-range query evaluates the native correlated
maps on those same prefixes, including tick zero. Several formula atoms
may use the same terminal box. This supplies conservative bounds for
a common choice, rather than independently chosen witnesses at each
tick. It is not a general satisfiability solver: unresolved constraints,
an unsupported layout, or a box outside the domain produce no certificate.
Search/refinement, joint temporal-formula evaluation, and more general
continuous and hybrid witness contracts remain separate work.

Regressions cover a constrained interior seed, a sign-flipping equation
that cannot have independently selected positive witnesses at successive
ticks, rejected infeasible boxes, and a single inclusion input history
with the correct current-input auxiliary at every tick.

## Whole-path witness evidence for ordinary continuous LOWER

The native continuous LOWER run can certify a witness-bearing path without
requiring the same numerical coordinates in all charts. A complete admitted
path is audited for singleton endpoint clocks, positive flow durations,
reach-clock coverage, canonical linear continuation and same-clock
reconditioning. A stopped or malformed sibling cannot invalidate another
complete path. Numerical flow and chart-replacement guarantees belong to
the validated evolver; topology alone does not supply these guarantees.

A feasible nonempty parameter box in the actual admitted initial source
establishes a physical seed witness, using validated constraint ranges.
The native LOWER continuation preserves a physical trajectory within the
whole path's reach and endpoint enclosures. The seed box is not a parameter
restriction on later charts, since continuous integration can introduce or
change coordinates. This is intentionally a sufficient coarse certificate;
a formula that is inconclusive on the whole path may remain inconclusive
even if a particular physical trajectory satisfies it. No reached outer
point or independently chosen time-section is treated as an existence proof.

## Native discrete hybrid path evidence

The discrete hybrid scheduler already retains canonical successors for
progressions, transitions and initial admission. A new read-only visitor
streams whole horizon paths using those successors; no projected Orbit
or second exploration tree is used. Initial subdivision consumes no tick.
The audit checks absolute integer clocks, current-index contribution roles,
transition target and event provenance, and whole-source certainty on
LOWER edges. Missing, blocked or unsupported paths conservatively prevent
an UPPER completeness certificate; they do not prevent finding a complete
LOWER sibling. No extra producer classification is introduced.

A LOWER path can certify existence by finding a nonempty feasible box in
its admitted initial chart. Native whole-source branch guarantees preserve
a physical continuation through resets, progressions and independent
input introduction. No common parameter prefix across resets is assumed.
The same constructive source feasibility helper is used by ordinary
continuous evolution. The resulting evidence is deliberately whole-path
and does not promise that tightening the seed automatically tightens
reached numerical images.

## Native continuous hybrid outer paths

The UPPER hybrid continuous genealogy is consumed as a checkpoint graph.
An admitted initial chart starts each path; local finals are emitted even
when their computation also produced successors. Every retired checkpoint
is followed through each accepted replacement, so a merged suffix can be
shared by multiple original paths. A path retains the local reach pieces
and both sides of resets as outer observations in physical time; it does
not flatten unrelated alternatives into a single signal. A local final
must have the requested absolute singleton clock. Incomplete or unsupported
leaves prevent a complete outer cover, and the visitor can stop at a proof
budget. The producer's UPPER semantics supplies the numerical guarantee;
there is no additional image classification.

LOWER is deliberately not inferred from this visitor. In particular, some
certified inclusion first-contact paths currently publish a boundary
section and reset but not the complete preceding flow tube. A clock-range
union alone cannot certify that those sections enclose an uninterrupted
physical witness. That numerical publication/evidence issue must be
addressed before using such paths for existential STL conclusions.

## Retaining the certified first-contact flow prefix

The existing first-contact certificate for inclusion tubes proves a legal
continuous prefix for each actual incoming trajectory up to an admitted
contact. Previously only the guard-restricted contact enclosure and reset
were published. This lost the earlier physical-time observations needed
by trajectory consumers, even though the numerical tube was already
available. Publish that tube as a REACH contribution, restricted by the
existing necessary source flow conditions. The first-contact proof, not
these outer restrictions, justifies retaining the prefix. This enclosure
may contain spurious points; it is not evidence that flow continues past
the first contact. The common prefix is published once, and only after
at least one reset has passed the existing admission checks. The original
contact and reset outputs are preserved. No new event algorithm, semantic
flag, solver or projection format is introduced.

The native/clocked equation and inclusion parity regression now also
requires an observation at an analytic point strictly before the urgent
contact, using both the physical clock and the state range. The existing
positive reset and negative guard/invariant regressions are unchanged.

## Continuous hybrid LOWER horizon witnesses

Reuse the existing checkpoint traversal for native LOWER paths. Unlike
UPPER, LOWER never follows recombination; stopped siblings do not prevent
visiting other horizon candidates. Starting-event processing and numerical
chart replacement consume no time. Each advancing edge and final requires
recorded REACH clock intervals covering the elapsed outer clock span.
This check is necessary, not a new numerical existence proof. It can
conservatively exclude a valid but insufficiently observed path.

Physical existence is established from a nonempty feasible box in the
admitted initial chart together with the producer's certified LOWER
continuations. The observation remains the whole path, including the
source prefix and both sides of resets. No restriction of later charts,
interpolation, or independent time-section witness selection is justified
by seed refinement. No new event criterion or producer classification
is introduced. Regression checks exact-time urgent reset paths, sibling
admission, premature stops, invalid source boxes, wrong semantics, budget
cancellation and independent permissive inclusion continuations.


## Self-contained native termination metadata

OrbitHistory is the immutable shared value returned by Orbit::history(). Native
validated runs retain the original requested relative duration (ordinary) or
absolute stopping index/criterion (hybrid), independently of actual terminal
checkpoints and numerical rounding. A stopping criterion is not a certificate
that a branch reached it. Arbitrary callbacks and manually assembled histories
may lack this metadata. Native consumers can inspect the run internally; public
reasoning calls need no typed access or caller-supplied run horizon. Python
validated orbits expose the same history value.


## Native physical-horizon terminal selections

Hybrid local and committed results retain the producer's time-selected FINAL
contribution ordinals and original Real targets, independently of numerical
clock rounding. Transactional equation windows rebase these ordinals when
appending outputs. Jump-limit and event terminals remain ordinary FINALs.
The native path audit accepts a rounded terminal only with a matching target
record and enclosing clock range. Target identity or certified singleton
numerical equality is required; overlapping intervals are not equality.
LOWER additionally requires continuation evidence for rounded sections and
retains its existing prefix audit. This does not certify every rounded
starting-event terminal or establish relative-time monitoring when initial
clocks vary. The legacy exact-clock terminal case remains supported.

An admitted initial chart must certify that its latest possible start is no
later than the lower bound of the target. Otherwise a final time slice alone
cannot establish complete path coverage. The audit uses the admitted clock
intersected with the root clock, so a wider numerical root is not itself a
reason to discard a more precise path. The native regression checks the
retained original target in a complete UPPER run to a non-dyadic horizon,
and rejects missing selection metadata and rounded outer-only LOWER finals.

The rounded equation endpoint certificate is supplied explicitly by the
LOWER producer: it requires the elapsed-time map to lie inside the accepted
flow domain and all blocking predicates to be certified on the unfiltered
tube. Inclusion reach slices use the whole-source certificate only when one
slab covers the target for every source; a multi-slab tube does not identify
such a slab by itself. The legacy exact-clock fallback is restricted to its
original singleton-initial-clock case. A native LOWER regression starts with
a parameter-dependent clock and a non-dyadic target, and checks constructive
seed feasibility and the producer's explicit continuation record.
