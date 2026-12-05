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
