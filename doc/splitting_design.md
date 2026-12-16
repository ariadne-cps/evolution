# Enclosure splitting and recombining — design and development journal

- Repository: `ariadne-cps/evolution`
- Working branch: `splitting`
- Baseline: `2951ce8a41d7aaa3f371dd2a4f954d40380b8207` (main)
- Status: design established; implementation and benchmarks not started.
- Last update: 2026-12-16
- Canonical path: `doc/splitting_design.md`

## 1. Objective and binding design decisions

Splitting and recombining are numerical representation operations intended to simplify the integration problem, and nothing more. An enclosure may contain a collection of parameter-domain pieces (a bundle), but externally remains one Enclosure. A numerical split does not create independent evolution branches. Recombining may operate both on patches inside one Enclosure and on multiple independent Enclosures, regardless of common ancestry, when the result is a sound representation of their union for subsequent evolution. Its purpose in either case is numerical simplification, not a change to the system's branching semantics.

- Keep Enclosure as the externally visible set abstraction. Do not introduce a separate orbit element or use tree ancestry to recover the bundle.
- Keep the pieces in lockstep at the external evolution-step boundary. Start with a common numerical step; local substeps are a possible later optimization, not a requirement.
- Preserve the distinction between numerical partitioning and genuine hybrid branching due to guards, events, resets and locations. Independent Enclosures may be recombined when compatible with the intended continuation (including location, time/event context, physical parameters and other required metadata); independence or different provenance alone is not a reason to prohibit recombination. Preserve any provenance required by the external history contract.
- Use the same numerical propagation and representation policy for UPPER and LOWER where supported. Semantic acceptance, witness obligations and event handling remain independent of that policy.
- Start in Evolution. Modify another repository only if an actual interface or numerical limitation requires it; document the rationale, dependency changes and validation.
- Do not silently change existing public split/recombine contracts while their callers are being migrated. Distinguish internal refinement from explicit extraction of independent sets.

## 2. Baseline audit

At the baseline revision:

| Area | Observed behavior |
| --- | --- |
| `include/evolution/enclosure.hpp`, `src/enclosure.cpp` | One parameter box, reduced box, state/time/dwell models, constraints, physical parameter binding, auxiliary mapping, variable kinds, directional slabs and configuration. |
| `Enclosure::split()`, `split(SizeType)` | Selects a parameter axis using a Jacobian column score weighted by the reduced-domain radius; restricts models and constructs separate enclosures. The direct split uses the state model domain. |
| `splitting_subdomains_zeroth_order()`, `HybridEnclosure::split()` | Hybrid split uses reduced-domain subboxes and restricts copies; this differs from the direct continuous split path. |
| `Enclosure::restrict()` | Restricts state, time, dwell, constant parameters and constraints; intersects the reduced domain and runs reduction. |
| `ContinuousTimeEvolver<ValidatedTag>` | Initial UPPER subdivision and runtime UPPER subdivision create independent work items. LOWER avoids initial subdivision and stops at its runtime size limit. |
| `HybridContinuousTimeEvolver<ValidatedTag>` | UPPER can emit SUBDIVISION successors; LOWER stops with LOWER_SIZE_LIMIT on excessive radius. |
| `DiscreteTimeEvolver<ValidatedTag>` | UPPER may split at the same tick; LOWER may terminate early. |
| `ReferenceEnclosureRecombiner` | Builds an outer enclosure using reference models and validated residuals; not an exact union. Existing frontier recombination is UPPER-only. |
| `src/continuous_integration.cpp` | Bridges native integration certificates to Enclosure; carried integration steps and adaptive controllers depend on the accepted chart. |

Inspect the full set of callers, especially discrete inclusions, hybrid discrete models, orbit/history, drawing, paving, Python bindings and dependent repositories, before changing public interfaces. Audit reduced-domain and directional-certificate preservation across the different split paths; no defect is declared here without a regression.

Useful existing design records: [discrete_time_lower_witness_audit.md](discrete_time_lower_witness_audit.md), [common_integration_interface_design.md](common_integration_interface_design.md), [evolver_paradigms_design.md](evolver_paradigms_design.md).

## 3. Mathematical contract

Let E denote the represented joint set of state, absolute time, dwell time and physical parameters, subject to all relevant constraints and certificates. A bundle represents the union of its patches, not their convex hull or a Cartesian product of their projected ranges.

A pure parameter partition covers the parent feasible domain. Ideally the represented set is unchanged; validated restriction may introduce conservative numerical overestimation. For a representation-only split or recombination, require E_before ⊆ E_after (or a stronger equality certificate). For recombination across independent Enclosures, E_before is the union of all selected source Enclosures; one resulting Enclosure may contain several patches or a compressed model. No shared parameter chart or common split ancestor is required. Check this in the joint space, not just state coordinates. Proven infeasible parameter regions may be removed. Never discard an unresolved patch because it is inconvenient to integrate.

For a sound deterministic flow, union distributes over the image. For inclusions, the corresponding relation image distributes over union; preserve the distinction between physical constants, admissible inputs and enclosure errors. A common flow certificate can be reused only when its domain covers every relevant patch argument and the accepted duration.

### LOWER is a witness contract, not INNER

Ariadne LOWER requires E ∩ R ≠ ∅ for an actually reachable set R, under the existing initial witness assumptions. It does not claim E ⊆ R. A conservative internal refinement/recombination preserves this existential obligation at the representation level. Recombining independent witness-bearing Enclosures at a compatible continuation context also preserves at least one reachable witness in the result. This is not permission to mix arbitrary semantic contexts, to publish a witness for each constituent, or to bypass the global LOWER quality bound. The existing UPPER-only frontier recombination is a baseline implementation restriction, not a mathematical prohibition; audit and qualify any LOWER extension explicitly. Subsequent propagation must preserve at least one valid continuation; no individual patch is automatically a LOWER enclosure.

For any x in a witness-bearing bounded E, dist(x,R) ≤ diam(E). The maximum patch diameter cannot replace the bundle diameter without additional per-patch witness certificates. Retain the global LOWER quality/stopping contract until an independently justified change is approved. Separate local numerical difficulty thresholds from global semantic quality limits. Internal splitting can avoid unnecessary numerical failures, but cannot by itself justify bypassing LOWER_SIZE_LIMIT.

Hybrid guard filtering, terminal restrictions and reset successors still require their existing witness guarantees. An aggregate witness does not certify every possible event branch. Do not weaken the existing LOWER event rules.

## 4. Representation and API

Proposed implementation, subject to profiling and API audit:

1. Introduce a private patch representation containing an active parameter domain, a reduced domain, and references to validated state/time/dwell/constraint/parameter models and local certificates.
2. Allow several patches to share immutable functional models on a common chart. Restrict lazily where the existing function-patch interfaces permit it. Use value semantics and copy-on-write or equivalent safe ownership; mutable contractor state must remain local.
3. Materialize local models only when required for validity or when it improves numerical quality. Allow chart-changing reconditioning locally, preserving protected axes and physical-parameter bindings.
4. Share functions selectively when only some maps diverge. Do not equate errors or input coordinates of distinct patches merely because they have common ancestry.
5. The single-patch case must retain current semantics and avoid material overhead.

Maintain global geometric queries as conservative union queries. Bounding boxes are hulls of patch bounds; emptiness and separation require all relevant pieces to be certified empty/separated; indeterminate results must remain indeterminate. Evaluate directional observables with local certificates and combine conservatively. Distinguish global radius from maximum local patch radius.

Audit singular accessors such as domain(), reduced_domain(), state_function(), time_function(), and constraint_function(): heterogeneous charts cannot in general be returned as a single existing function patch. Do not manufacture a hull model or return the first patch. Decide whether to use an internal adapter, a patch-aware numerical interface, or an explicitly documented compatibility boundary. Externally treating the bundle as one set does not guarantee unchanged signatures for representation-specific accessors.

## 5. Numerical optimization

The external step is one transaction: produce the swept reach and endpoint representations for the whole enclosure, then publish the accepted result. No patch may advance independently in the external orbit. Internal splitting and recombination do not produce evolution successors. Cross-Enclosure recombination is a separate numerical frontier operation that can replace several compatible independent work items with a single Enclosure; retire sources and publish the replacement atomically, retaining provenance and restarting or transferring numerical history only as justified.

- Start with a common accepted duration h. If any patch cannot certify h, retry or refine under a documented policy; never publish partial success.
- Compare three modes: one flow and one shared composition; one flow with local compositions; local flows and local compositions.
- A global hull can recreate the original integration difficulty. Use common certificates only where validity and measured efficiency support them.
- Preserve carried certificates and controller histories only when their original validity conditions and charts remain valid; otherwise restart or transfer through a verified adapter.
- Treat splitting, exact coalescing, conservative recombining and reconditioning as complementary choices. First try exact coalescing of compatible adjacent domains where their union is representable without extra points.
- Use local integration difficulty (accepted step, rejected trials, error, nonlinearity, coefficient/parameter growth) to guide refinement. Radius is a useful candidate indicator, not necessarily the objective.
- Evaluate both intra-Enclosure and inter-Enclosure recombination by their total cost, induced error, correlation preservation and impact on the next integration step. Candidate selection must not be restricted to siblings or descendants of a common split. Use compatible continuation context and numerical benefit instead. Add hysteresis or a cooldown to avoid split/recombine oscillations if measurements justify it.
- Optimize cost per unit of certified evolution time, subject to validity and accuracy. Do not assume that fewer patches, fewer integrator calls or strict lockstep always improve runtime.

## 6. Incremental implementation plan

All stages are pending. Each stage must preserve existing supported numerical and semantic behavior unless an explicitly documented contract change is accepted.

| Stage | Deliverable and gate |
| --- | --- |
| S0 — baseline | Audit callers, record CI and benchmark baseline, measure sibling accepted/proposed steps, restrictions, compositions and recombination costs. No policy change. |
| S1 — representation | Private patch abstraction and single-patch compatibility; shared model and local domain ownership; tests for joint-set coverage and value semantics. |
| S2 — internal partitioning | Implement conservative partitioning, local contraction, union queries and lazy restriction/materialization; no new orbit branches. |
| S3 — deterministic discrete | First end-to-end migration; common tick, shared map when valid, UPPER/LOWER witness and global size rules preserved. |
| S4 — continuous equations | Common-duration integration; atomic reach/endpoint publication; compare shared and local integration; carry chart metadata safely. |
| S5 — recombining and policy | Internal exact coalescing and validated recombination across patches and independent Enclosures; adapt thresholds from benchmarks; retain frontier recombination capability and determine shared implementation boundaries and semantic eligibility. |
| S6 — remaining families | Continuous inclusions, discrete inclusions and hybrid consumers; preserve physical parameters, input semantics, time/dwell, event certificates and genuine branching. |
| S7 — completion | API/binding/tutorial parity where affected, downstream integration and full regression; document measured results, remaining limits and merge readiness. |

Ordering may be revised based on evidence. Record any deviation in the journal before or with its implementation.

## 7. Verification and benchmark protocol

- Unit tests: exact parameter coverage including boundaries; constrained or empty patches; repeated splitting/coalescing; physical parameter, time/dwell and state correlations; directional slabs; copy/mutation isolation; singular-accessor behavior.
- Semantic tests: analytic affine and nonlinear trajectories; witness in only one patch; conservative recombination within a bundle and across independent sources without common ancestry; incompatible continuation contexts rejected; global LOWER radius failure despite small local patches; unknown emptiness; no additional numerical successor or orbit element; genuine hybrid branches still distinct.
- Numerical tests: invalid common-flow domain rejection; retry after one local failure; accepted endpoint and swept certificates; carried history invalidation on chart changes; fixed parameters and inclusion inputs; repeated partition/recombination without unbounded growth.
- Existing regression suites: preserve assertions and scenarios; distinguish implementation defects from incorrect test expectations. Check flat and tree modes without relying on ancestry for bundle correctness.
- Benchmark on linear, nonlinear, stiff or strongly varying dynamics and representative hybrid systems. Compare at the same horizon, tolerances, solver, thread count and semantic coverage; report incomplete runs explicitly.
- Record wall time, CPU time where available, peak memory, patch counts, shared model counts, restriction/composition counts and time, integration calls and retries, accepted step distribution, coefficient/parameter counts, reconditioning/recombination counts and cost, certified error/radius and reached horizon. Include single-patch overhead and concurrency behavior.
- Require functional CI appropriate to the exact commit and report pending/failed checks as such. Do not claim tests passed without evidence. Do not change tolerances or weaken assertions merely to pass CI.

## 8. Literature and open questions

Starting references (bibliographic metadata verified; not an exhaustive novelty review):

- L. Benvenuti et al., *Reachability computation for hybrid systems with Ariadne*, IFAC 2008, pp. 8960–8965. https://doi.org/10.3182/20080706-5-KR-1001.01513 — historical context for Ariadne lower reachability; the current witness audit is the operative contract.
- A. Wittig et al., *Propagation of large uncertainty sets in orbital dynamics by automatic domain splitting*, 2015. https://doi.org/10.1007/s10569-015-9618-3 — error-driven domain decomposition in differential algebra; do not assume its guarantees coincide with validated reachability.
- X. Chen, E. Ábrahám, S. Sankaranarayanan, *Taylor Model Flowpipe Construction for Non-linear Hybrid Systems*, RTSS 2012. https://doi.org/10.1109/RTSS.2012.70 — validated Taylor-model flowpipes and treatment of transitions.

Open questions: measured similarity of sibling step sizes; restriction and composition costs in the actual function-patch implementation; when global certificates outperform local ones; which singular API accessors can be migrated internally; preserving directional and carried certificates; exact versus conservative recombination; impact on LOWER horizon completion without weakening the global quality contract. Investigate Taylor-model domain decomposition and merging literature further before claiming novelty.

## 9. Development workflow

Work on `splitting`, not main. Before each change, read this journal and inspect the current branch head. Keep commits scoped, with source, targeted tests and journal changes in the same commit. For every activity commit append a dated entry with:

- Purpose, baseline parent and implementation scope.
- Decisions, invariants and any deviation from the plan.
- Changed files/interfaces and any cross-repository dependency changes.
- Tests/benchmarks executed, exact results, CI state and known limitations.
- Next concrete action and remaining risks.

Use the commit subject or parent SHA to identify the entry (the commit cannot contain its own final hash). Record later CI outcomes in the next journal update, identifying the tested SHA. Keep earlier entries as history; update the current design sections when decisions change. Refresh the downloadable Markdown copy from the canonical repository file when delivering each increment. No independent scheduled activity is implied.

## 10. Journal

### 2026-12-16 — Establish splitting design

- Baseline: 2951ce8a41d7aaa3f371dd2a4f954d40380b8207 (main).
- Establish the branch and this working document only. No source, test, dependency or workflow changes.
- Initial scope: splitting and recombining are numerical operations; Enclosure remains the externally visible unit. Initial synchronization is lockstep, with optimizations to be justified by measurements. The subsequent clarification below explicitly preserves inter-Enclosure recombination.
- Design audit based on baseline sources and existing documentation; related-work metadata checked. No baseline benchmark or functional CI qualification performed in this activity.
- Next: S0, inventory all representation-specific callers and establish instrumentation/baseline measurements before selecting the minimal implementation boundary.

### 2026-12-16 — Clarify inter-Enclosure recombination scope

- Parent: 03000132531d25771aa2ef48677901e95d8cbf42.
- Maintainer clarification: recombining is not restricted to patches inside a bundle; independent Enclosures may also be recombined, with no common ancestry requirement.
- Updated objective, joint-set and LOWER contracts, frontier policy, S5 and semantic tests. Numerical splitting remains internal; inter-Enclosure recombination remains a legitimate numerical optimization and must preserve compatible continuation context and required provenance.
- Documentation only; no source, test, dependency or workflow changes. No tests or benchmarks run.
- Next: S0 audit and baseline; include both intra- and inter-Enclosure recombination in the inventory and profiling.
