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
