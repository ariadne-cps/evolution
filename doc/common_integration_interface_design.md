# Common integration interface in Evolution

## 2026-12-05 — Native numerical solvers

Update Integration to bcabdfb. Use IntegratorInterface::step(request) directly
in continuous equation, inclusion, clocked and hybrid numerical preparation.
The selected and first-order inclusion classes retain their existing distinct
certification policies. Keep all reach patches and the independent endpoint
through the existing enclosure bridge. Do not select or retry a solver in
Evolution. The autonomous carried QR/identity path uses preconditioned_step
and retains its original state and independent endpoint. No change to its
numerical algorithm or reconditioning policy.

The equation constructor no longer requires a downcast to IntegratorBase.
Retain its configured factory when available; otherwise use the same default
DP Taylor enclosure factory as first-order box evolution (threshold 1e-10).
This factory represents the enclosure, not the numerical solver's tolerance.
The common interface already clones the solver polymorphically.

Hybrid event analysis still explicitly requires one structured reach patch
and an independent endpoint over the entire local interval. Do not merge
piecewise tubes or silently truncate them. Generalizing event analysis to
multiple slabs is separate from propagating the common numerical contract.

C++ orbit regressions exercise both native new solver families, two steps,
UPPER and LOWER, analytic enclosure and correlated endpoint/time maps.
Python smoke tests exercise construction, orbit and auxiliary output.
Existing bridge and hybrid regressions retain their assertions. Functional
CI and formatting verification remain pending.

## 2026-12-05 — Consume the common integrator hierarchy

Update Integration to 9c7cb1c. Use IntegratorInterface::function_factory()
for continuous equation and box-only inclusion constructors. Remove the
transitional runtime downcast and fallback factory. Restrict high-order
inclusion construction and hybrid backend selection to SingleFlowIntegratorBase
in C++ and Python, as required by the underlying inclusion algorithm. Keep the
hybrid evolver's independently configured enclosure factory and existing
carried-preconditioning and certification policies. No numerical changes.
Exercise custom factory propagation for the native equation solvers and
Python rejection of inappropriate high-order inclusion backends.

## 2026-12-05 — Finite Taylor charts and physical-time publication

The pinned Function backend (b408c62) explicitly rejects nonfinite Taylor
coefficients and rounding-error bounds with std::overflow_error. An infinite
identity chart is no longer a valid Taylor enclosure; test its rejection
rather than an is_bounded() result for an unconstructible object.

For time-limited hybrid results, reducing a box subject to the old clock
constraint does not necessarily give a singleton interval range, notably
with correlated arrival and elapsed times. Use a shared final-time slicing
helper in the native equation, inclusion and jumped-set publications. Keep
the original clock equality constraint before replacing the exposed global
clock by the horizon constant; retain state, dwell, inputs, guards, and
parameter maps. Do not normalize discrete-limit or terminating-event results
or ordinary reach/continuation charts. Preserve the existing exact-horizon
assertions and add a correlated-arrival regression with an off-slice point.

## 2026-12-05 — Regression checks for final-slice representation

The correlated-arrival regression must borrow its equality from the stable
constraint_models() list, not from constraints(), which returns a temporary.
The straddling-initial-times scenario must verify the unconditional x-t=1/8
identity on the original reach charts and the same identity on the final
constrained set. The normalized final clock is exactly the horizon; the
original time equality still proves the state relation if the raw final
chart has a larger unconstrained image. Retain the original numerical
midpoint and horizon checks and their tolerances. No algorithm changes.

## 2026-12-05 — Adaptive proposals in continuous validated evolution

Reuse Integration's AdaptiveStepProposal for ordinary and hybrid validated
continuous equations and inclusions, including clocked/parameterized paths,
box and structured inclusion certificates and carried preconditioning.
Enable by default; set_enable_adaptive_step_proposal(false) restores the
maximum-cap strategy in C++ and Python. Each pending work item owns a value
copy of history. Subdivision copies it; reconditioning preserves it without
recording a step; discrete resets and tree recombination start fresh.
Observe the certified numerical duration only after successful continuation,
not the number of reach patches or a guard-shortened physical duration.
Keep existing horizon clipping for ordinary and inclusion paths and native
hybrid equation look-ahead for guard timing. No changes to fixed-step RK4
simulation or discrete-time evolution. No numerical certificate changes.
Test actual numerical requests, fresh orbit isolation and hybrid checkpoint
history with the policy enabled and disabled.

## 2026-12-05 — Adaptive history recovery after structural changes

The reported continuous evolver CTest timeout (240 s) does not identify
its individual failing scenario. Two concrete problems in the policy:
a split/reconditioned chart inherited a duration chosen on a different
numerical domain; and a sub-default-bounder-minimum accepted duration
could be reused as the next proposal, bypassing the normal retry budget
of a new maximum-step call. Start fresh after subdivision or
reconditioning as already done after resets/recombination. After a
sub-threshold certificate, clear history if the configured cap exceeds
the default retry minimum. This is a proposal recovery heuristic, not a
new minimum accepted duration or a change to the local certificate.
Preserve explicit small caps, terminal remainders and growth on ordinary
continuations. Test the recovery policy and hybrid split isolation;
retain all previous scenarios and their timeouts. The exact source of
the reported slowdown and the effectiveness of the correction still
require the individual test logs and CI.

The supplied individual test log confirms that adaptive_step_proposal_per_orbit
and single_trajectory pass, while failure blocks inside the expected-throw
check for y'=100*y^2, y(0)=1 (finite-time pole at 1/100). This supports
restoring the original full-cap retry behavior after very short steps;
it does not identify which internal retry stalls. Remove the unconditional
full-orbit NOTE in single_trajectory, retaining all numerical assertions,
plotting and the finite-time failure test unchanged. No local execution
or format run; the targeted test and full CI must still verify recovery.

## 2026-12-10 — Consume the reorganized Integration API

The directional-slabs dependency alignment (Evolution 3ed49ef, Integration
a72b4ef) exposed the removed validated_step_integrator.hpp header in Ubuntu
Sanitizers. Include validated_integration_request.hpp at all five former
include sites. The same Integration revision removed the specialized
PreconditionedGradedTaylorSeriesIntegrator and its state/result types; use
IntegratorBase's configured affine capability and the public common request
and step instead. For ordinary autonomous carried affine continuation, keep
the previous certified step in the work item, use it for the next request,
and apply the returned physical maps in PARAMETERS coordinates. Do not
compose the carried maps a second time or reconstruct a numerical certificate.
Preserve the existing history reset on chart changes, reconditioning bypass
for configured affine equations, and rejection of affine inclusion selection
until the inclusion consumer is migrated. The existing clocked/parameterized
and hybrid local-map bridges are otherwise unchanged in this increment.

Migrate the consumer regressions to native GradedTaylorSeriesIntegrator with
explicit affine configuration, TRANSLATE/QR, the former fixed orders 5/5 and
unchanged step tolerances. The old specialized diagnostic-only probes and
logging switches no longer exist; remove the comparative probes from the
production orbit path, retaining the numerical assertions and the full
2048-step stationary orbit regression (renamed to reflect its actual test).
The new common configuration uses native bounding and endpoint evaluation;
this is not a claim of exact legacy numerical equivalence. Adapt the limited
integrator test to override the protected native step hook because the public
step is now final; retain the exact proposal, cap and assertions.

This is API migration needed for compilation, not adoption of the coordinated
accuracy controller or a change to its policies. No local build or apply-format;
new CI must verify both compilation and numerical regressions.

## 2026-12-10 — Native first-order Taylor inclusion consumer

The macOS build of fff3950 reported the removed FirstOrderMultifunctionIntegrator
in the continuous bridge. The replacement TaylorMultifunctionIntegrator is
not a box-only adapter: its native certificates are x(s)+elapsed*v and
x(s)+h*v, with v enclosed by a certified mean-velocity box. Replace all
C++ consumer and Python binding/test references; select the new type with
its existing Integration header and binding. Preserve the existing bounds,
clock/parameter argument maps, independent endpoint and reach, and UPPER/LOWER
and event semantics. Require structured certificates for both native inclusion
methods; do not strip the new maps in production or label velocity axes ERROR.
The generic explicit box fallback remains supported and is tested separately
by deliberately projecting the certified native bounds in the test only.
Test the actual native two-step continuation, parameter prefix, INPUT axes,
time and analytic enclosure as well. In the orbit tests, adapt representation
assertions to the new independent velocity axes (rather than ERROR axes or
physical input values); retain analytic, event and horizon assertions. No
changes to Integration or gitlinks. No local compilation or apply-format;
CI must validate the migration and the event regressions.

## 2026-12-10 — Triage the first post-migration functional regressions

The macOS CTest run of 42fa731 compiled and passed 55/59 executables. Two
consumer regressions (hybrid constant parameters and ordinary dynamics)
raised "Preconditioned flow exceeds the supplied physical bound". The old
consumer chart first asks Euler for a physical box and then prescribes that
box to the affine solver. Its widened affine chart and reconstructed maps
need not fit that earlier bound; the new contract correctly rejects them.
Use the adaptive timed request for affine equations on the existing local
state/clock/parameter chart. Integration owns the bound, local certification
and accepted duration. Preserve the non-affine prescribed path and all
analytic tolerances. The hybrid consumer still uses its local-map chart,
not a carried endpoint or coordinated controller.

The hybrid inclusion horizon/copy regression now receives a structured
Taylor reach map rather than a constant outer box. The existing final-time
equality contracts the feasible parameter domain through is_empty(), but
the state bounding box evaluates the full model domain. Restrict only the
published final reach slice to the certified reduced domain, preserving its
state, clock, dwell, parameter and constraint maps via Enclosure::restrict.
Do not change the horizon, bounds or test expectations. This is the inferred
cause of the precision failure; the next CI must confirm the fix.

The multipatch bridge regression supplied reverse-ordered slabs, incompatible
with the new chronological covering contract. Keep that case as an explicit
rejection test; run the original reach/endpoint correlation and mixed-box
assertions in chronological order with identical patches and point samples.
No numerical tolerances or physical scenarios changed. No local compilation
or apply-format; CI validation remains pending.

## 2026-12-10 — Activity 15: opt-in coordinated autonomous UPPER equations

The dependency migration checkpoint 17990d0 passed all five functional
workflows. Work remains on directional-slabs. Format is deferred until the
checkpoint before propagation to Reasoning, as requested by the maintainer.

Add optional CoordinatedAccuracyConfiguration to the continuous validated
configuration. An absent configuration preserves every existing path. The
first supported path is autonomous, unparameterized UPPER equations with
an explicitly selected non-affine, non-directional symbolic integrator and
reconditioning disabled. Reject unsupported combinations before starting an
orbit, including zero duration. Do not silently downgrade an explicit policy.

Each pending continuation carries an immutable accepted controller snapshot
and a shared immutable ValidatedIntegrationStep. A new orbit or subdivision
starts with neither. Copy the controller before attempting the step; pass
its previous native certified result directly into the next request, rather
than using the materialized enclosure endpoint to recreate symbolic state.
The initial request uses the actual state map and its full parameter domain.
Only after a successful numerical result and enclosure bridge, publish the
independent reach/endpoint and the new continuation snapshot. The public
step result retains the native symbolic state; materialized physical maps
are used for orbit reporting and are not composed with the state again.
The configured Evolution maximum and horizon are hard outer caps; the
controller owns its proposal/retries, with downward binary64 rounding at
the caller boundary. Legacy AdaptiveStepProposal is not run on this path.

The initial regressions exercise an analytic two-state orbit with a carried
clock, constraint and auxiliary output, and a known native local radius
forcing a controller retry, subsequent proposals and isolation between two
orbit calls. Existing tests are untouched. Coordinated reconditioning,
affine/conditioned paths, inclusions, LOWER and hybrid semantics remain
separate work. C++ opt-in only at this stage; Integration does not yet expose
its coordinated settings to Python. Python configuration/tutorial parity and
additional lifecycle/transactional regression coverage remain activity 18.
No production defaults changed; no local build or apply-format was run.

### Carried sweeper requirement for controlled composition

The first functional run of b8bcaaf compiled and passed 58/59 test
executables, with both newly added coordinated cases rejecting their
ordinary carried sweeper. Composition accuracy targets require a carried
DP Taylor model whose sweeper supports graded threshold trials; symbolic
remainder policy alone does not provide that capability. The local solver
and carried-map factory are distinct. These regressions explicitly supply
a graded threshold carried factory (degree 6, threshold 2^-30) before
constructing the evolver, following the public Integration controller tests.
Keep the local solver, synthetic local radius, budgets, accepted-duration
expectations and all analytic assertions unchanged. The external factory
configuration does not enable native local retuning; neither test requests
it. A caller requesting native retuning must select a compatible native
solver/factory configuration instead. An externally supplied initial
enclosure must itself have compatible carried properties. No implicit
sweeper replacement is performed by Evolution. CI validation is pending.

## 2026-12-10 — Activity 16a: coordinated symbolic error exposure

The carried-sweeper checkpoint 387e22c passed macOS, Coverage and Sanitizers;
Ubuntu and Windows were still running when this increment was prepared.
On the opt-in autonomous UPPER path, enable Integration's transactional
step_reconditioned when the existing enable_reconditioning setting is true.
The existing maximum_spacial_error is passed as a policy input, never used
for a second materialized-state trigger on that path. The legacy paths keep
their previous reconditioning behavior. Do not pre-clip the request with an
old controller proposal: a Ready decision resets history inside Integration
and must be allowed to dispatch afresh up to the Evolution/horizon cap.

This increment deliberately protects every existing parameter and supplies
no dimension cap. Integration exposes its native symbolic directions in
fresh ERROR coordinates; no existing coordinate is discarded or reassigned.
Check the returned plan and endpoint domain before extending the private
source enclosure through adjoin_parameters. That operation embeds state,
clock, dwell, constant parameter maps, constraints and reduced domain and
preserves metadata. The materialized source state is only a temporary
bridge map; the certified carried reach and endpoint replace it directly.
Only after the numerical solve and bridge succeed are the new maps and
controller snapshot published. No separate zero-time reconditioning work
item is created. The non-ready and disabled paths retain their original
charts. A blocked/no-step decision is an error, never a silent fallback.

Extend the existing synthetic-radius regression to exercise two real
reconditioning decisions, the history reset, ERROR-coordinate growth,
retained parameter prefix, state/time/dwell and constraint correlations.
Keep the disabled-path retry/analytic regressions and budgets unchanged.
The previous rejection of enabled reconditioning is superseded by this
supported case. Parameter-cap-driven abstraction, correlated fixed model
parameters, QR and hybrid paths remain subsequent work; this is not full
completion of activity 16. No production default is changed, and neither
local compilation nor apply-format was run.

## 2026-12-10 — One coordinated equation continuation, not a Cartesian product of paths

387e22c passed all five functional workflows. At preparation time af33871
was still in functional CI. The earlier UPPER/autonomous/non-affine restriction
was a staging choice, not a numerical contract. Remove it: UPPER and LOWER
use precisely the same controller, native continuation, reconditioning and
reach/endpoint bridge. Evolution still owns subdivision eligibility, radius
termination and outward/inward representable horizon selection. Integration
already dispatches compatible affine and non-affine backends and retains the
frame; do not add Evolution-level branches for QR or TRANSLATE. Only request
construction distinguishes an equation needing actual clock/parameter maps
from an ordinary autonomous equation; use with_conditioning with the original
field and correlated maps, without lifting a parameter-only field in Evolution.
Directional continuation remains unsupported by the public controller itself.
Inclusion requests still need a separately audited prescribed certified bound
and field lifetime, not a different controller or a semantics-specific solver.

Replace the exposure-only enclosure update by one common plan executor.
Integration decides the retained axes and error slots, using the existing
spatial threshold and an optional explicit parameter cap (absent by default).
Evolution supplies a protection mask for all dependencies of the clock, dwell,
constraints, fixed parameter bindings and current inputs needed by auxiliary
maps. The plan transforms the full source enclosure and its reduced domain;
conditioned clock/parameter maps returned by the controller replace the START
maps so exposed slots are not lost. Non-state constraints remain certified and
auxiliary expressions keep their argument metadata. The intermediate abstracted
state is never supplied back to the solver: the actual certified physical
reach and independent endpoint replace it. The same executor works for pure
exposure, pure abstraction or both. Blocked decisions are not downgraded.
No production defaults or legacy paths changed.

Parameterize the existing retry, reconditioning and analytic regressions over
both semantics instead of duplicating tests. Exercise supported affine modes
with the same analytic checks. Add a conditioned regression over parameter-only
and explicitly timed fields, both semantics and all three affine settings,
with an unused initial coordinate that must be removed under a hard cap;
check retained clock and fixed-parameter correlation and the analytic endpoint.
No local compilation or apply-format. The functional CI must verify this
increment. Hybrid event publication, certified inclusion requests, Python
parity, failed-step and branching lifecycle regressions remain to be audited.

## 2026-12-10 — Shared coordinated dispatch for continuous inclusions and equations

bf1d65a passed the macOS and Ubuntu functional workflows; other functional
workflows were still running when this increment was prepared. Use one
coordinated continuation branch before model dispatch. It forks the accepted
history, selects the existing Integration reconditioning policy, runs a
request, applies the same carried reach/endpoint bridge, and publishes the
next snapshot only on success. Extract solve_coordinated_step so equations
and inclusions execute the same controller and chart change. No semantics,
QR, first-order or high-order controller variants are introduced.

The actual numerical distinction is the request: the public Integration
controller currently requires prescribed bound-supplied inclusion steps
without native retuning. Reuse EulerBounder and interval-model domain
certification, with symbolic_flow_domain for the complete carried physical
and conditioning ranges. Borrow the timed numerical field only during the
synchronous call; retain physical clock/parameter maps via with_conditioning.
For interval Taylor fields, an autonomous-to-timed argument adapter preserves
both the original box evaluation and the structured provider. It does not
introduce a clock state or replace the field by its widened provider in
first-order evaluation. Reuse the existing padding and ignored-clock helper.
No extra accuracy retry is introduced for a prescribed inclusion. The bound
is prepared before reconditioning because the current Integration API takes
it as input; if a changed chart exceeds it, Integration must reject the step,
not silently enlarge or reuse an uncertified bound. An adaptive inclusion
bound contract, if required, belongs in Integration rather than Evolution.

Accept a fully configured SelectedParametricMultifunctionIntegrator just as
we already accept a TaylorMultifunctionIntegrator; the convenience constructor
still creates the same selected wrapper from a local solver and two input
approximations. Its local integrator is not the selected solver's policy.
Preserve the old noncoordinated paths. Add a common correlated timed inclusion
regression with the two native solver types, affine off/QR, reconditioning
on/off and both semantics. The endpoint must retain clock and fixed-parameter
correlations and contain analytically reachable extremes. First-order velocity
axes are absorbed in the native symbolic remainder; high-order fresh input
axes are carried. No defaults, gitlinks, Python bindings, or hybrid event
logic changed. No local compilation or apply-format; CI validation pending.

### Separate effective field domain from the physical tube bound

The d613f21 build passed and 58/59 test executables passed. The new
coordinated inclusion matrix stopped in the affine chart check with
"Local inclusion domain exceeds physical field domain". The input-function
adapter had incorrectly declared the Euler tube bound as its state validity
domain. An inverse affine box transformation can wrap out of that bound.
An effective input function has no declared finite state box in ODAI;
use the entire state box as its evaluation domain, while retaining exactly
the same certified finite physical bound in the request. Integration still
checks the local continuation and the reconstructed physical result. The
interval Taylor adapter retains its actual model domain. No test expectations,
budgets, step sizes or local certification checks are changed. This corrects
the observed domain exception; subsequent CI must verify the whole matrix.

## 2026-12-10 — Hybrid chart prerequisite for the common coordinated path

36f03e4 passed all five functional workflows. Audit the existing hybrid
algorithm before enabling coordinated requests. The physical flow may be
expressed on a carried parameter domain whose dimension differs from the
state/clock/physical-parameter output dimension. Crossing analysis and
hybrid timing previously assumed these dimensions were identical. The
implicit solver operates on flow inputs; physical Lie derivatives operate
on flow outputs. Separate those contracts. Creep compares a guard with
its actual initial physical chart, supplied explicitly, rather than a
projection of input coordinates. Existing local-chart callers supply the
identity; carried-chart callers supply the physical source map. The same
crossing, timing, horizon and unwind algorithms are retained. The ordinary
coordinated equation request/dispatch is also extracted into the existing
continuous integration adapter for reuse by the hybrid consumer.

Add a crossing regression with a genuine extra non-state parameter and
parameterize the existing clocked timing regression over both the local
and carried chart (fewer inputs than outputs). Keep root, maximum, creep,
horizon and unwind checks. Do not substitute conservative whole-tube event
publication for the equation crossing/timing machinery. Full hybrid
adoption still requires a general carried guard-chart bridge, preserving
constraints and independent endpoints, and continuation ownership through
full steps versus shortened steps, resets, splits and chart changes.
Multi-slab event analysis must not assume a single complete tube. This
increment does not enable coordinated accuracy in hybrid configuration or
alter hybrid numerical policy. No defaults, gitlinks, Python bindings or
format changes. Functional CI pending; no local compilation was run.

### Guard maximum certificate on independent input and output charts

The 53794b4 functional regression compiled and passed 58/59 executables.
The carried crossing root was certified; constructing the concave maximum
failed because GuardMaximumCertificate still equated the physical bounds
dimension to the critical-time map's argument dimension. Require the
producer to pass the expected physical output dimension explicitly. Both
construction sites use flow.result_size(); preserve all finite/nonempty
checks and the dimension mismatch rejection. Update all known direct test
constructors, test smaller and larger output dimensions independently, and
strengthen the carried maximum regression with physical bound and guard
range checks. No change to the crossing or timing algorithms or tolerance.
CI validation pending.

## 2026-12-10 — Prepared source map and carried guard handlers

ca675bb passed all five functional workflows. Before enabling the hybrid
controller, correct an ownership gap in the common reconditioning bridge.
Integration 1d5fcc8 returns the actual prepared physical START map for a
successful Ready decision. A separately abstracted materialized state is
not a suitable source for hybrid guard predicates: it loses the dependence
on newly exposed error axes. Update ss/int on directional-slabs only and
require this map in the single Enclosure plan executor. No state map is
independently abstracted by Evolution. An unused persistent physical binding
survives a timed mode whose request carries zero current model parameters;
its map is transformed using the common plan instead of being replaced.

Complete the guard-handler chart generalization: determine [x] or [x,t,p]
from the physical output dimension, not the number of carried inputs.
Validate the input map arity separately. Construct lifted crossing maps
from actual physical, clock and parameter maps on a shared reach domain;
the local chart uses the same lifting operation. Exercise the existing
urgent, permissive, impact and first-entry restriction regression on local
and carried charts. Add an actual coordinated reconditioning regression
verifying that source state queries distinguish exposed uncertainty axes
and retain an unused fixed binding, clock and dwell time. These changes
are prerequisites to the hybrid dispatcher and work-item history; they do
not yet enable hybrid coordinated accuracy. Both new commits need CI.
No format invocation or main changes.

### Certify the minimum exposed-direction separation with mignitude

The ac00e61 macOS run passed 58/59 executables, with one inconclusive
assertion in the new reconditioned source map regression. All other
checks, including the independent endpoint and guard chart regressions,
passed. The assertion used mag(difference), an upper bound on the
absolute difference, to prove a lower-bound inequality. Use the raw
certified lower bound returned by mig instead. Retain the exact 1/32
threshold and the existing sign, clock, fixed-parameter, dwell and
endpoint checks. No change to numerical code or tolerance; CI must
confirm the lower-bound assertion.


## 2026-12-10 — Activity 17: coordinated single-slab hybrid equations

1e469ac and the pinned Integration 1d5fcc8 passed all five functional
workflows. PR #38 is open. Remove directional-slabs from the six explicit
push triggers; pull_request, main and Format workflow_dispatch remain.

Introduce the opt-in controller in hybrid configuration, with the same
optional reconditioning cap and native equation dispatch as continuous
Evolution. Validate supported symbolic equation solvers, reject directional
continuation and inclusion modes explicitly. Fork the accepted controller
and use the native previous step, applying any prepared source chart to
the private hybrid enclosure. Use a normalized carried single-slab map and
identity input chart; clock/parameter outputs and creep source maps are
constructed from the prepared source maps. Keep the existing event geometry,
timing, guard restrictions and independent full endpoint. No numerical
policy or default changes. Publish history only for an unfiltered full step
with no crossings before the horizon; conservatively restart after any
crossing, shortening, split, reset or recombination. Tree recombination
clears both history fields explicitly. Configuration copies retain settings,
not history. Multi-slab event analysis and coordinated inclusion modes
remain open; further guard, transaction and lifecycle regressions needed.

Add a real native equation orbit regression over both semantics, two full
steps and a shortened horizon, repeated independent orbits, with analytic
point, clock, dwell, auxiliary and domain checks. No local compilation,
format or benchmarks; CI must verify this increment.

The macOS Debug compiler diagnostic for 3eb25b3 identifies the new
analytic residual assertion: FloatDPBounds is not an interval accepted
by cast_exact_interval. Use refines(residual, FloatDPBounds(-2^-16,
2^-16, dp)) directly, preserving the certified error bound and both
analytic point checks. No change to production code, numerical settings,
or test coverage. Release builds passed on macOS and Ubuntu; the new
functional test execution remains pending after this compilation fix.


## 2026-12-10 — Hybrid carried history and conditioned regression

The corrected 2ebda01 passed the Ubuntu Clang 16 Debug tests on arm
and x86; remaining functional jobs were still running when this test
increment was prepared. Add separate regressions, without altering the
legacy tests or production path. Exercise a first unfiltered full step
followed by a genuine crossing (URGENT, IMPACT, PERMISSIVE) in UPPER
and LOWER, observing the work item directly: accepted native history on
the first continuation, no inherited history on event successors, and
an unchanged incoming checkpoint after processing. Check first contact
and its time correlation, and the uninterrupted permissive alternative.
Exercise autonomous parameterized and explicit-clock equation flow in
both semantics and backend implementations with NONE, TRANSLATE and QR,
including independent full endpoints and a shortened final horizon.
Analytic state, auxiliary, clock, dwell and fixed parameter contracts
remain the same. No local compilation or format was performed.


## 2026-12-10 — Process multiple equation slabs as ordinary geometric windows

Remove the equation consumer's single-patch rejection at dispatch, for both
ordinary and coordinated evolution. Reuse the existing geometric crossing,
timing and guard machinery; no new numerical solves or outer-box event
fallback. Prepare chronological windows over the ORIGINAL argument chart,
clip overlaps to the unprocessed suffix, and rebase elapsed time locally.
Intermediate boundary sections are not independent numerical endpoints.
The last window receives the independent original endpoint. Internal
windows keep the reported guard restrictions on the next source (unlike
the legacy deferred unbounded work item), without publishing extra orbit
intermediates or scheduling integrations. Disable creep/unwind at internal
boundaries so the next native chart retains its actual fixed origin;
keep them at the final window. LOWER guarded internal continuations require
the existing whole-tube prefix certificate rather than selecting a witness
from an uncertain restriction. Resets and horizon contributions stay
independent. Publish the entire computed result transactionally; retain
only the original native step/controller after an unfiltered full step.
The ordinary single-patch dispatch remains unchanged. This first increment
accepts multiple structured equation slabs on the original equation chart
(local domains may differ while covering the original arguments); additional
unproven input coordinates and absent endpoints remain rejected. The broader
heterogeneous uncertainty-axis and coordinated native multi-slab regression
remain to be checked explicitly. Replace the old multipatch rejection with
positive analytic overlapping-slab tests for endpoint independence, horizon
shortening, integration count and cross-window urgent-event ordering, in
both semantics. No local compilation, formatting or dependency changes.

The Ubuntu Clang 16 compilation diagnostic for 4d579fa identifies a
wrong-layer time query in the LOWER internal-window prefix check:
AppliedIntegrationStep::evolved is an Enclosure, not a HybridEnclosure.
Evaluate its time_function on its reduced_domain, exactly as
HybridEnclosure::time_range does. The certified horizon predicate,
prefix check and test scenarios are unchanged. Functional CI pending;
no local build or format was performed.

The 628e7d5 test execution exposed a shared fixture error in both
multipatch cases: Dyadic division only accepts the divisor two. Compute
the half and quarter durations by successive exact halvings. The overlap,
step duration, analytic expectations and production code remain unchanged.
The multipatch behavior still requires functional CI validation after this
fixture correction. No local build or format was performed.


## 2026-12-10 — Native coordinated multipatch and checkpoint lifecycle

The ae1f60c macOS and Ubuntu workflows passed the corrected overlapping
slab regressions; the other functional workflows were still running.
Add a separate regression using a real TaylorPicard local solve, split
its validated reach map into two overlapping restrictions and preserve its
independent endpoint and numerical metadata. This goes through the actual
Integration controller and symbolic composition rather than overriding
the Evolution numerical dispatcher. In UPPER and LOWER check both complete
reach certificates, the independent endpoint, one native integration,
two swept contributions, one numerical checkpoint and native history.
Exercise subdivision with an accepted checkpoint (LOWER size stop rather
than selecting a child), a blocked reconditioning cap before numerical
trial, then a successful abstraction of an unused coordinate with the
clock/constraint-protected axis retained. Fork the same input twice and
check independent controller snapshots, state, correlated clock, dwell,
auxiliary and constraint maps. No change to production code, existing
tests, dependencies, defaults or formatting. Heterogeneous additional
uncertainty axes and tree recombination remain separate open validation
items. No local compilation was performed.

The bb262d5 Ubuntu Clang 16 Debug diagnostic identifies three assertions
returning a reference to a member of the temporary last_attempt_summary()
result through the decltype(auto) test lambda. Store a value-owned summary
after the blocked attempt, after both forks, and for each child before
checking its accepted flag. Preserve the same checkpoint inspections and
all test expectations. No production changes, local build or format.

The f94ad61 macOS arm64 Debug link exposed a pre-existing missing
implementation of the public HybridEnclosure::variable_kinds() const
accessor, already declared in the header. Define it by forwarding to
its owned labelled enclosure, preserving the const-reference contract.
Keep the lifecycle regression unchanged: its variable-kind check now
exercises the intended public API rather than bypassing it. No numerical
policy, dependency or format changes. No local build was performed.


## 2026-12-11 — Audit coordinated tree recombination on accepted history

The 2534eab macOS and Ubuntu workflows passed, including the native
multipatch lifecycle regression; remaining functional workflows were
still running when preparing this increment. Extend the existing real
frontier audit with observations of retired native certificates and
controller snapshots, clean replacement roots and fresh accepted
continuations after recombination (including subsequent subdivisions).
Add a separate UPPER regression of x'=1, y'=0 with real TaylorPicard
coordinated continuation, independent initial subdivisions and the
production reference recombiner. Require history-bearing retired sources,
no inherited native or legacy history in each replacement, processing of
all replacements, fresh native certificates on their actual parameter
charts, valid provenance and completed frontier. Retain the analytic
horizon and check that both extreme trajectories remain represented by
final outer enclosures. LOWER recombination is intentionally not enabled
because the existing recombination contract is outer-only. No numerical
policy, production implementation, dependency or existing test expectation
changes. No local compilation or format was performed.

The 0e45148 macOS Debug build exposed four existing local test vectors
named order that now shadow Ariadne::order after the integrator header
was included. Rename all four vectors and all their uses to execution_order;
preserve the exact ordering assertions and the new recombination regression.
No production changes, local build or format. Review the full translation
unit for identifier conflicts when introducing new headers in subsequent
aggregated regression increments.


## 2026-12-11 — Aggregated equation multipatch chart and timing completion

The c62ef87 macOS and Ubuntu workflows passed, including the actual tree
recombination regression; remaining functional jobs were still running.
Generalize the structured deterministic equation consumer: retain the
original argument prefix, permit different full-source local domains and
independent suffix dimensions, normalize numerical time offsets and axis
positions, and use validated interval substitution over the entire domain
of each additional numerical uncertainty coordinate. The extra axes do not
represent physical controls of an equation or certified correlations
between different slab representations; selecting their midpoint or
identifying their values across slabs would be unjustified. The native
certificate is unchanged, and the original source coordinates, constraints,
clock, dwell and fixed parameters remain correlated. The independent
endpoint is transformed separately. This deterministic-equation adapter
must not be used to marginalize actual inclusion input trajectories. A
slab which does not cover the original arguments remains an invalid
certificate for this consumer; overlapping full-source slabs (including
equal starts and point sections) can be processed once by uniqueness of
the equation flow. Structured maps with missing endpoints remain rejected.

Restore the ordinary geometric creep and unwind decisions within each
window. Transfer internal guard constraints only on a full fixed-duration
advance; any genuine shortened continuation becomes an ordinary numerical
checkpoint and discards the unused native tail. Do not attach the original
controller history to a different endpoint domain. Correct the no-creep
horizon classification for a positive remaining interval straddling a full
step. Add one aggregated set of regressions: heterogeneous original domains
and independent suffixes, nonzero time offset, point and nested overlaps,
endpoint independence, correlated clocks/constraints/auxiliaries, previously
rejected redundant suffix, invalid uncovered source, exact internal-boundary
urgent contact and true clock creep before a subsequent slab. Preserve
previous coverage and expectations. No dependency changes, apply-format or
local build. CI must validate the aggregate.

The 1b0eb34 Ubuntu Clang 16 Release diagnostic identifies mixed bool
and Ariadne::Boolean return types in the chart compatibility lambda.
Give the lambda an explicit bool result and convert the domain predicate
with definitely(), consistently with existing certified domain checks.
The dimension rejection, exact carried-prefix equality, local argument
coverage and all regression expectations are unchanged. No local build,
dependency or format changes.

The 042c594 arm64 Debug compilation rejects arithmetic on ExactDouble
literals in the correlated-clock regression: the two expressions have
ApproximateDouble type, which is not an ExactIntervalType endpoint.
Use exact hexadecimal literals 0x1.7ff8p-3_x and 0x1.8008p-3_x, equal to
3/16 minus and plus 2^-16 respectively. The same certified containment
and tolerance are tested. In the same commit, update ss/int from
1d5fcc897bdf0a3aa39b884b204966a08e670fda to
75308ba4b03c0e1c4cfeefc380ecd255f469fcfb (Integration directional-slabs
HEAD, Apply format), as requested. No other dependency changes, local
compilation or apply-format in Evolution.


## 2026-12-11 — Keep correlated outer terminal sections precise

The 20cc9bc dependent_step_policies regression fails its existing spatial
containment check, both normally and with diagnostics. The new positive-time
STRADDLE_FINAL_TIME classification exposes a terminal tube slice before the
next numerical checkpoint, whose state and elapsed-time coordinates remain
independent in the reduced box despite the horizon equality. Keep the
correct classification and original test expectations. For UPPER equation
reach publication, use the known initial clock to substitute horizon minus
that clock for the appended elapsed coordinate. Transport state, dwell,
constant parameters, and all constraints on the same original source chart;
retain contracted elapsed bounds as constraints and the exact fixed clock.
This conditional outer composition is valid on every feasible horizon
witness; it does not certify extrapolated trajectories or a LOWER witness.
Keep the existing equality-only section for callers without this source
chart and for LOWER. Add a partial-horizon regression where clock/state
cancellation yields x=1/4 and the certified window excludes x0<-3/4; retain
the existing equality-only regression and all dependent timing assertions.
No dependencies or format changes. No local build; functional CI required.

The 8684857 Clang 16 Release build rejects the two arithmetic expressions
combining the elapsed function patch with raw FloatDP domain endpoints.
Wrap both endpoints in singleton FloatDPBounds, matching existing patch
arithmetic with FloatDPBounds in enclosure.cpp. No change to the elapsed
bounds, constraint signs, section algorithm or regression expectations.
No dependency or format changes; compilation and tests remain to be verified.

The c16613f run reports 31 passed step-contract cases and one exception
in the new outer horizon section regression, at the exact-literal
precondition rather than at a failed numerical predicate. Replace the
nonrepresentable decimal _x literal -0.7500000001_x by the nearest
binary64 value written exactly as -0x1.80000000dbe70p-1_x. The effective
threshold is -0.75 minus approximately 1.000000082740371e-10, preserving
the intended tolerance to binary64 rounding. No production code, test
scenario, inequality, dependency or format changes. Functional CI required.


## 2026-12-11 — Activity 18: coordinated hybrid inclusion continuation

The exact e1b3fcd baseline passed all five functional workflows. Issue
#19 is closed. Extend the existing hybrid inclusion path to use the same
prescribed coordinated inclusion request and reconditioning executor as
ordinary continuous evolution. Validate the actual selected solver for
each mode, not the equation solver; retain the explicit rejection of
directional continuation and inclusion local retuning. Accept a fully
configured SelectedParametricMultifunctionIntegrator independently of the
equation solver, just as for first-order Taylor. No default changes.

Fork accepted controller history through the shared hybrid helper. Apply
the actual prepared source chart and the native parameter-coordinate
reach/endpoint bridge, preserving each slab's independent input suffix.
Reuse the existing inclusion whole-tube event publication for both
semantics, not equation crossing or equation suffix abstraction. Keep
native history only on a single certified uninterrupted full endpoint
strictly before the horizon, with no added filtering constraints or
contracted chart, and an exact match to the independent native endpoint
domain (which may grow with input axes). Resets and other checkpoints
restart. No change to existing noncoordinated dispatch, event policy,
or inclusion first-contact capabilities.

Add a targeted regression for the newly introduced ordinary full-step
hybrid continuation using first- and high-order inclusion backends,
UPPER and LOWER, native history ownership and growing endpoint charts,
analytic bounds and terminal clock/dwell. Further mixed-mode, guarded,
conditioned and multipatch inclusion behavior remains to be validated
as part of Activity 18. General coverage work is delegated to Mistral;
only regressions associated with newly implemented behavior are added
here. No local build, apply-format, dependency updates or benchmarks.
Functional CI must qualify this increment.

### Activity 18 — Clock-only inclusion adapter fix

The new hybrid full-step regression exposed an Integration assertion in
ClockedTimedInclusion::evaluate when the physical parameter space is
zero-dimensional. Integration commit 0f48f4c686f03d49b9e0ecd946adbe989c353e52 handles the empty
parameter suffix without invoking the nonempty generator constructor.
Update only the Integration gitlink; retain the regression unchanged.
Functional CI must qualify this dependency update.


### Activity 18 — Common hybrid numerical dispatch and mixed-mode continuation

Evolution 0881408 passes Ubuntu, macOS and Coverage with the Integration
clock-only fix. The maintainer reaffirms the architectural scope:
UPPER and LOWER have identical continuous numerical evolution, including
directional continuation and coordinated accuracy, where supported.
For the same numerical checkpoint and duration request, solver selection,
error allocation, certificates, reconditioning, numerical retry and
accepted history must not depend on orbit semantics. Do not introduce
semantics-specific numerical paths or use this migration to alter
existing event, subdivision, stopping or horizon publication policies.
The existing capability restriction on combining directional continuation
and the coordinated controller is independent of UPPER/LOWER; do not
silently disable either requested feature.

Extract a single hybrid coordinated numerical dispatcher without a
Semantics parameter. It selects the actual local field and solver, forks
accepted history, prepares the same reconditioning policy, dispatches
through the ordinary shared adapter and commits the prepared source and
trial controller only after a native symbolic continuation is available.
No change to the geometric equation consumer or inclusion event and
horizon publication. No new defaults, dependencies or capability changes.

Add one mixed-mode regression for equation -> inclusion -> equation
with actual urgent resets, both inclusion backends and both semantics.
Require accepted histories before the resets, fresh history on the
reset branches and successful continuation with the destination solver,
analytic inclusion bounds, stationary final state and reset dwell time.
Do not add tests solely for coverage; no local build or apply-format.
Functional CI must qualify this increment.

Build correction for 1d86228: last_attempt_summary returns a report by
value. ARIADNE_TESTING_PROVE's decltype(auto) lambda would return a
reference to a member of the temporary report. Store the three reports
in named const locals before proving their accepted flags, as in the
other controller regressions. All scenarios and assertions remain
unchanged; no production, tolerance or dependency changes. CI pending.


### 2026-12-11 — Standalone directional equation continuation in Evolution

Evolution 8a2d38e passes all five functional workflows. Adopt carried
requests for explicitly configured directional equations, ordinary and
hybrid, without enabling coordinated accuracy. Share request construction
with the coordinated adapter, including correlated clock and parameter
maps. Retain the native result on ordinary continuations and unchanged
full hybrid checkpoints, using the existing carried geometric consumer.
Directional certificates remain optional native evidence, not state axes.
No change to event policies, default paths or legacy adaptive duration
proposals. Structural checkpoints restart history. UPPER and LOWER use
the identical numerical dispatch and native-history rules.

Two targeted regressions observe carried ordinary requests and native
hybrid directional rows, clock metadata and shortened terminal steps in
both semantics. Directional inclusion adoption and use of certificates
for enclosure or guard refinement remain separate work. The combined
directional/controller configuration remains unsupported in Integration.
No local compilation, coverage campaign, apply-format or dependencies.
Functional CI must qualify this increment.


### 2026-12-11 — Compose directional and coordinated integration in Evolution

Integration cce3efe makes directional evidence orthogonal to the controller,
including reconditioning, on the accepted physical step. Consume the
maintainer-formatted tip 23cf42e55764b3c7d708e246c4e49fe83cb95219.
This supersedes earlier staging restrictions in this journal. Remove the
Evolution-level exclusions and keep the supported symbolic backend and
prescribed inclusion/no-local-retuning requirements. Both orbit semantics
use precisely the same numerical path; no special combination solver,
new numerical policy, event handling or default change. Evolution already
retains the complete native step for coordinated continuation, including
its directional metadata. Integration owns the directional endpoint
transformation during reconditioning.

Add composition variants of the existing ordinary equation, ordinary
conditioned inclusion and hybrid mixed-mode regressions without altering
the original scenarios or assertions. Verify native directional rows on
all three hybrid modes and that reset checkpoints restart history. No
coverage campaign or apply-format. The standalone equation increment
607093a passed all five functional workflows; Integration's formatted tip
is in CI at preparation time. This Evolution increment requires functional
CI; standalone inclusion support and consumption of directional evidence
by enclosures remain separate tasks.

## 2026-12-11 — Adopt completed Integration and native inclusion continuation

Integration 7361ddb passed all five functional workflows. Adopt the
maintainer-formatted b8ab912 at the maintainer's request; its exact-SHA
functional CI is in progress and Format still fails at preparation.
It pins qualified Function 4ab783e (six green workflows).
Evolution e3b0a5f passed its five functional workflows. Do not modify
Function or Integration. Remove the obsolete symbolic-only controller
restriction in continuous and hybrid evolution; validate the symbolic
continuation only when the requested policy is symbolic. Prepare the
inclusion's physical bound from the actual native policy, retaining
symbolic perturbation domains or interval ranges as appropriate. Reuse
one carried inclusion request preparation for both standalone directional
and coordinated dispatch. The same selected solver, borrowed field and
prescribed bound are used in both orbit semantics. No extra controller
on standalone paths. Preserve native history on unfiltered full endpoints,
including independent input suffixes. Structural checkpoints still restart;
legacy noncoordinated reconditioning and adaptive proposals remain intact.

Extend the existing analytic equation and correlated inclusion regressions
and hybrid full-step consumer to native interval control and standalone
directional inclusion for both methods, both semantics and appropriate
affine modes. First-order interval retains independent velocity axes;
symbolic abstracts them. Existing symbolic cases remain. No event policy
change or new defaults. Next remaining functional objective is actual
use of directional evidence in enclosure/guard refinement, not another
Integration refactoring. No apply-format or coverage campaign; CI pending.

The 28b94d6 Evolution CI reaches the test suite after dependency alignment.
The two new continuous inclusion cases abort because the sample used zero
for every appended coordinate, including native interval first-order
velocity axes whose certified domains are strictly positive. Select an
exact lower endpoint of every appended domain instead, preserving the
original source coordinate and all chart, clock, parameter, dwell and
analytic enclosure assertions. This is a test-domain correction, not a
numerical defect or tolerance change. No source or dependency changes;
functional CI pending.

## 2026-12-11 — Consume directional certificates in geometric range queries

The sample correction e4ac351 passed Ubuntu and macOS; other functional
workflows were still running at preparation. Retain independently certified
physical linear observable ranges on the corresponding enclosure. Require
singleton finite coefficients; non-singleton directions are conservatively
ignored. Each original reach slab uses its own range and the full endpoint
its independent certificate. Derived hybrid equation windows and shortened
endpoints use the hull of the native reach certificates, never a later
endpoint bound. At the final full window the independent endpoint is valid.
No coordinate is added and the physical state function is unchanged.

Refine an enclosure predicate by intersecting the ordinary carried range
with the directional bound plus a rigorously evaluated residual on the
physical argument box (also the opposite sign). Thus affine aligned guards
benefit from the independently certified correlation; nonlinear and clocked
predicates retain their residual terms. Axis-aligned unit directions refine
Cartesian component bounds. Other enclosure representations remain outer
approximations. Copying/restricting the same physical set may retain bounds;
state replacement, reconditioning and recombination discard them unless a
new numerical certificate is attached. Hybrid range queries and existing
whole-source guard checks use this evidence; no change to guard admission,
LOWER witness obligations, timing or default solver policies. The ordinary
range remains available if extra residual evaluation fails.

Regression: a native symbolic equation with antisymmetric carried error
conserves x+y. Require both reach and endpoint to exclude a guard whose
ordinary physical map range straddles zero, in both semantics; verify the
analytic range and that a reset invalidates the old directional certificate.
No change to Function, Integration or gitlinks; no apply-format, coverage
campaign or local build. CI qualification remains required.

The 1b26995 CI exposed a compilation error in Enclosure::bounding_box:
`auto` inferred the exact-interval box of the state codomain, whereas
intersecting with an upper directional bound returns an upper interval.
Initialize the accumulator explicitly as UpperBoxType, matching the public
return type and preserving outward bounds throughout the intersection.
No change to the refinement algorithm, tests or dependencies. CI pending.

The efed58c CI reports an inconclusive assertion in the new directional
range regression: testing an UpperBound against zero in the positive
direction cannot establish positivity of the underlying quantity. The
intended assertion concerns the stored numerical upper endpoint of the
ordinary outer enclosure, not existence of a positive actual guard value.
Compare the raw endpoint with exact zero. Retain the strict validated
negative refined range, analytic containment, both semantics, reach and
endpoint checks, and reset invalidation. No change to numerical code,
tolerances, test scenario or dependencies. CI pending.

## 2026-12-11 — Standalone symbolic continuation

The symbolic remainder policy selects the native carried-step path in ordinary
and hybrid evolution, even when coordinated accuracy is not configured. Both
equations and inclusions reuse the existing carried requests and retain the
accepted native symbolic endpoint. The coordinated controller still owns only
its optional accuracy trials and numerical reconditioning plans. Without it,
existing adaptive duration proposals and chart-changing reconditioning remain
available; a replacement chart, subdivision or hybrid event invalidates the
old continuation under the existing rules. A standalone symbolic request must
return native symbolic evidence rather than silently fall back to a local flow.

## 2026-12-11 — Validated observable ranges

`range_of` accepts positional effective scalar functions and, on labelled and
hybrid enclosures, real expressions converted with `make_function` in the
local ordered variable space. The smallest supported layout covering all
names is selected from state, time and auxiliary coordinates. Unknown names
are rejected. Evaluation reuses the correlated reduced-domain composition and
physical directional evidence, never the bounding box alone. Collections take
the hull of individual validated ranges; empty collections yield an empty
interval. Hybrid expressions are resolved per location. The free `range_of`
operation also covers the generic Euclidean `ListSet<Enclosure>` without
changing the Set dependency; labelled and hybrid collections additionally
provide member overloads. Python exposes the same labelled/hybrid overloads.

## 2026-12-12 — Directional certificates in plotting

Use the formatted Drawing main with exact rational support clipping. The
ordinary enclosure drawing is unchanged when no directional certificate is
present. Otherwise, compute two-sided supports in the projected axes and
both diagonal directions using the existing validated range operation;
include every certified physical row whose nonzero components are entirely
in the selected state axes. The chosen drawer intersects each ordinary outer
polygon with these support halfplanes before conversion to display coordinates.
Custom drawers may ignore optional cuts; unavailable support evaluations do
not invalidate the ordinary drawing. The labelled and hybrid paths share the
same logic, including recorded collection drawing and the duplicate global-time
coordinate convention.

For auxiliary observables, retain the original correlated range and refine
it after substituting the effective auxiliary mapping on its physical input
layout. State coordinates remain the leading arguments, and global time,
constant parameters and current inputs retain their bindings. An auxiliary
is not an independent coordinate in the residual calculation. Regression:
constrain x+2*y=1, certify the same physical row, plot its named auxiliary
against time and the state projection with both drawers, including hybrid
forwarding. No changes to the numerical evolution or the stored chart.
CI and formatting remain to be checked.

## 2026-12-12 — Clocked carried equations without constant parameters

The ARCH SPRE22 run with automatic directional continuation exposed an
empty-vector embedding precondition in Function. The supplied LLDB stack
locates the call in the carried hybrid equation window consumer, while
building the crossing chart. A time-dependent guard or invariant makes
an autonomous equation clocked even without constant physical parameters.
When their count is zero, construct the state/clock chart directly, with
no parameter embedding. For nonempty parameters retain the existing
validated embedding and crossing flow. No change to numerical policy,
event semantics, Function, Integration or dependency Gitlinks.

Add a hybrid step-contract regression with GradedTaylorSeriesIntegrator,
automatic directional continuation, an autonomous equation, a temporal
permissive guard and invariant, and no constant parameters. Check both
semantics over multiple steps and a shortened horizon against the
analytic state and global time, with no transition before the horizon.
No local compilation or apply-format; functional CI remains to qualify
this increment. The general empty-vector embedding contract in Function
is a separate issue.

The 26af721 CI reaches the final range assertion but throws while
constructing its non-dyadic ExactDouble literals (0.312_x and 0.438_x).
Use exactly representable endpoints 0.31201171875 and 0.43798828125,
a symmetric margin of 2^-11 about the analytic interval. This is
slightly stricter than the intended original margin of 0.0005.
Keep the analytic containment, both semantics and the entire scenario
unchanged. No production code or dependency changes; CI pending.
