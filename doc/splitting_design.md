# Enclosure splitting and recombining — design and development journal

- Repository: `ariadne-cps/evolution`
- Working branch: `splitting`
- Baseline: `2951ce8a41d7aaa3f371dd2a4f954d40380b8207` (main)
- Status: S0 audit and reference benchmark implementation in progress; production refactoring and benchmark execution not started.
- Last update: 2026-12-16
- Canonical path: `doc/splitting_design.md`

## 1. Objective and binding design decisions

Splitting and recombining are numerical representation operations intended to simplify the integration problem, and nothing more. An enclosure may contain a collection of parameter-domain pieces (a bundle), but externally remains one Enclosure. A numerical split does not create independent evolution branches. Recombining may operate both on patches inside one Enclosure and on multiple independent Enclosures, regardless of common ancestry, when the result is a sound representation of their union for subsequent evolution. Its purpose in either case is numerical simplification, not a change to the system's branching semantics.

- Keep Enclosure as the externally visible set abstraction. Do not introduce a separate orbit element or use tree ancestry to recover the bundle.
- Keep the pieces in lockstep at the external evolution-step boundary. Start with a common numerical step; local substeps are a possible later optimization, not a requirement.
- Preserve the distinction between numerical partitioning and genuine hybrid branching due to guards, events, resets and locations. Independent Enclosures may be recombined when compatible with the intended continuation (including location, time/event context, physical parameters and other required metadata); independence or different provenance alone is not a reason to prohibit recombination. Preserve any provenance required by the external history contract.
- Use the same numerical propagation and representation policy for UPPER and LOWER where supported. Remove the UPPER-only restriction on numerical splitting once it is implemented as an internal covering partition of a single Enclosure: LOWER may split initially and during evolution, without requiring individual witnesses for each patch. Semantic acceptance, witness obligations and event handling remain independent of that policy.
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

Ariadne LOWER requires E ∩ R ≠ ∅ for an actually reachable set R at the relevant joint state/time/parameter and hybrid continuation context. It does not claim E ⊆ R. A conservative representation change preserves an existing existential witness at the union level; it need not preserve a witness in each new patch. Recombining compatible independent Enclosures preserves a witness if at least one source is witness-bearing and the output covers that source. The existing UPPER-only frontier recombination is a baseline implementation restriction, not a mathematical prohibition. Do not mix incompatible continuation contexts or infer existence from a numerical outer certificate.

#### LOWER numerical splitting is a required capability

Remove the current prohibition on LOWER subdivision when the new bundled representation is available. Internal splitting is a representation operation, not a publication of separate LOWER sets. Given an existing bundle witness and a covering refinement of the complete joint set, the witness remains in the union even if no individual child can be certified. Per-patch evidence is therefore not a prerequisite for LOWER numerical splitting. This applies both to initial admission and to runtime numerical difficulty, in all validated temporal families where the bundled operation is supported. Preserve the union and transport its witness through a sound compatible continuation; do not silently drop unknown children or publish them as independently witness-bearing. A numerical failure on one patch must not invalidate or bypass the aggregate coverage/witness contract: retry, use a certified covering fallback, or report failure according to the existing semantic rules.

Keep numerical subdivision decisions separate from LOWER quality/publication decisions. In the absence of stronger evidence, the existing global LOWER quality bound still applies. Per-patch or group certificates may later justify sharper bounds without being needed for the initial enabling of internal LOWER subdivision. The old UPPER-only split branches and LOWER stop paths are baseline behaviour to migrate, not permanent design constraints. Do not remove the old restriction on independent LOWER publication without a corresponding witness proof.

#### Patch-level reachability evidence

Track evidence independently of the requested UPPER/LOWER semantics. A patch is not necessarily a nonempty portion of the exact reachable set merely because its outer representation is nonempty. Use a staged evidence model (names and implementation provisional):

- UNKNOWN: no reachability existence proof for this patch. This does not mean unreachable or empty.
- EXISTENTIAL: at least one exact reachable joint point belongs to the patch. This alone does not localize a witness in its parameter chart.
- PARAMETRIC: for every parameter in an explicitly certified nonempty region W of the chart, the corresponding represented fibre contains a compatible exact reachable joint point. In particular W may be the entire parameter domain for an exact initial box with identity parametrization. The certified region must be distinguished from the outer active/reduced domain and must satisfy feasibility; an empty region certifies nothing. In a constrained exact initial set, the analogous statement is conditional on actual feasibility, and each child requires a proof of nonempty feasible parameter region.
- A localized witness is a useful specialization: a certified reachable point has a compatible lift in a known parameter subregion B (possibly a singleton), without asserting every parameter in B is realizable. A witness enclosure must be linked to the represented chart, not merely intersect its state bounding box. Store a chart identity or equivalent validity association, physical/time/event context and the minimal evidence needed to transfer it. Prefer reusing existing certificates rather than launching a separate full evolution.

For a partition D = union D_i, a PARAMETRIC certificate transfers to each child with certified nonempty W ∩ D_i, provided restriction encloses the same fibres. A localized witness transfers to a child if its lift is proved to lie in that child's domain (e.g. B subset D_i). Merely intersecting B is insufficient. If the witness cannot be localized, preserve the disjunction that at least one member of the covering family contains it. A bundle-level witness must not be erased just because all child flags are UNKNOWN. Optionally keep witness groups (subsets of patch IDs) for stronger disjunctive evidence; this is independent of historical tree genealogy. No need for persistent split ancestry.

#### Transfer and loss of evidence

- Exact initial boxes and exact nonempty feasible initial subregions: initialize parametric or localized evidence from the source definition. An arbitrary outer enclosure, or inability to prove emptiness, is not a certificate. Preserve the current caller/model feasibility assumption for legacy LOWER admission separately from independently verified per-patch evidence; do not silently strengthen admission or mark all arbitrary constrained inputs as certified.
- Deterministic discrete images and continuous validated flows: transport existence if a compatible exact continuation exists up to the accepted time and is enclosed. Retain the parametric region and localized lift when the map preserves their chart and all covered fibres. Reach tubes must cover the relevant time interval; endpoint certificates require existence at the endpoint. Differential/algebraic and inclusion systems require admissible solution/selection existence, not just interval evaluation. New independent input/noise/error axes do not automatically become realizable parameters: retain evidence on a known lift, or weaken it to existence.
- Restriction or added constraints: retain parametric evidence on a certified nonempty retained subregion; retain a localized witness when its lift satisfies the restriction; retain existential evidence when all possible witnesses are preserved. Sound contraction removing only infeasible points preserves existing witnesses, but a new guard/filter is not such a contraction. A uniform widening on the same chart preserves its earlier valid fibres; replacing or extending the chart requires separate transfer justification.
- Reconditioning, parameter elimination, fresh error variables and approximate recombination: a validated covering transformation preserves existential evidence. Parametric or localized evidence can be retained only through a certified chart correspondence/lift or a new proof of realizability. Otherwise downgrade it; never declare all fresh error-coordinate values reachable. Exact coalescing of compatible charts preserves the union of their certified regions; it does not fill gaps in evidence. Inter-Enclosure recombination uses the same rules without requiring common ancestry. If the recombiner generates multiple outputs, transfer evidence according to certified coverage of the source witness, not merely source-index metadata.
- Guard/invariant/event handling: a guard known active at an admissible witness, or a certified event crossing along it with the required prior invariants and event priority, allows a sound reset to preserve existence. A merely possible guard or crossing does not. Certification of a fully enabled source can transfer the witness when the transition is admissible. Certify the continuation with no transition separately. For hybrid timing and horizon clipping, verify that the exact witness has a valid lift into the retained state/time region; a time range overlapping the horizon is not sufficient. For a permissive event an admissible choice is enough for existential evidence; for urgent events respect required event timing and priority.
- Numerical failure or uncertain transfer: do not infer nonexistence. Keep evidence at the smallest certified union, try a cheap constructive localization or validated trajectory from a certified initial point when justified, or retain UNKNOWN. Never certify a child from mere physical-box overlap or a nominal approximate trajectory.

Implementation should start with cheap evidence that is sound for the operation (parametric initialization, existential propagation, disjunction through covering splits), then add localized witness transport where the chart permits it. Avoid duplicating full models or running a separate validated solve per patch by default. Witness flags must be derived from certificates, not arbitrary writable booleans. Expose read-only status and, where useful, a certified region via the patch API. The exact storage design and cost need evaluation. Do not count provenance or directional bounds alone as existence proofs.

#### Consequences for LOWER accuracy

For any bounded E_i with a reachable witness r_i, dist(x,R) ≤ diam(E_i) for x ∈ E_i. If every nonempty patch has its own certified witness, the maximum patch diameter bounds the directed distance of the entire union to R, even if its global diameter is large. More generally, each certified witness group G bounds the distance for points in union(G) by diam(union(G)). Uncertified patches may be bounded using a certified witness in another patch if a valid cross-patch distance bound is available. If only a bundle witness is known, the global diameter remains the available generic bound. Empty patches contribute nothing. A local radius is not literally a diameter; account for the existing norm/radius convention. Distances must use the appropriate physical projection and compatible reachability context.

Internal LOWER splitting must be enabled as soon as the covering bundle operation and coordinated continuation are implemented for the relevant evolver, independently of these sharper quality bounds. Initially retain the existing global quality/publication criterion; replace it only when the sharper certified bounds are implemented and covered by tests. A LOWER result may select certified subsets as a separate semantic operation only when their witness contract is satisfied; never silently drop unknown patches in a representation-only split/recombine or UPPER exploration. Do not weaken existing LOWER event rules.

## 4. Representation and API

Proposed implementation, subject to profiling and API audit:

1. Introduce a private patch representation containing an active parameter domain, a reduced domain, and references to validated state/time/dwell/constraint/parameter models and local certificates.
2. Allow several patches to share immutable functional models on a common chart. Restrict lazily where the existing function-patch interfaces permit it. Use value semantics and copy-on-write or equivalent safe ownership; mutable contractor state must remain local.
3. Materialize local models only when required for validity or when it improves numerical quality. Allow chart-changing reconditioning locally, preserving protected axes and physical-parameter bindings.
4. Share functions selectively when only some maps diverge. Do not equate errors or input coordinates of distinct patches merely because they have common ancestry.
5. The single-patch case must retain current semantics and avoid material overhead.

Maintain global geometric queries as conservative union queries. Bounding boxes are hulls of patch bounds; emptiness and separation require all relevant pieces to be certified empty/separated; indeterminate results must remain indeterminate. Evaluate directional observables with local certificates and combine conservatively. Distinguish global radius from maximum local patch radius.

### Public patch access and compatibility

Enclosure remains one externally visible set and evolution unit, but explicitly exposes the list of its current representation patches. A single-patch Enclosure returns a singleton list. The patch list represents a disjunctive union, not a list of independent Enclosures or semantic successors; its membership and order are representation details and must not imply genealogy or a witness per patch.

Prefer one coherent, read-only patch accessor (tentative spelling `patches()`) or equivalent immutable views. Each patch must expose its own mutually compatible parameter domain, reduced domain, state/time/dwell and constraint maps, physical parameter binding, applicable numerical certificates and explicit reachability evidence. Avoid separate unassociated lists of maps which could be incorrectly paired across charts. Preserve lifetime and value semantics; inspection must not require deep cloning or eager restriction of every model. Exact public type, lifetime contract and Python binding are to be determined during S1; do not expose mutable internals.

For consumers that only need geometry, keep the existing set-level signatures and contracts, with multipatch traversal inside Enclosure. For consumers that genuinely need parameterized representations, provide patch-wise projections (e.g. `state_sets()`, `state_auxiliary_sets()` and `state_time_auxiliary_sets()`, provisional names) where useful, preserving the union and the joint state/time/parameter correlations of each patch. Existing singular accessors may be retained for single-patch compatibility where meaningful, but must not silently return the first patch, fabricate a hull, or recombine on access. Decide and document the migration of singular APIs before enabling multipatch for their callers.

This is a deliberate, narrow public API extension, not a new public evolver/orbit abstraction. Existing callers of singular representation accessors may need targeted changes; preserve unaffected consumers and avoid changing dependencies merely to accommodate the new list. If necessary, migrate Reasoning's paving and STL consumers and verify downstream builds, separately from the numerical implementation. Keep the work in Evolution wherever possible; do not change another repository without a concrete compatibility or numerical requirement.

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

S0 is in progress; S1–S7 are pending. SPRE22 is the primary end-to-end hybrid reference benchmark; retain its original numerical and safety configuration across the campaign. Each stage must preserve existing supported numerical and semantic behavior unless an explicitly documented contract change is accepted.

| Stage | Deliverable and gate |
| --- | --- |
| S0 — baseline | Audit callers, record CI and benchmark baseline, measure sibling accepted/proposed steps, restrictions, compositions and recombination costs. No policy change. |
| S1 — representation | Patch representation, explicit public read-only patch list and single-patch compatibility; shared model and local domain ownership; tests for joint-set coverage, public access, witness-evidence representation and value semantics. |
| S2 — internal partitioning | Implement conservative partitioning, local contraction, union queries, witness-evidence transfer and lazy restriction/materialization; allow internal partitioning for both semantics, including unlocalized LOWER witnesses; no new orbit branches. |
| S3 — deterministic discrete | First end-to-end migration; common tick, shared map when valid, enable internal initial/runtime splitting for LOWER; preserve aggregate witness and existing global quality rules until stronger bounds are qualified. |
| S4 — continuous equations | Common-duration integration; enable internal initial/runtime splitting for LOWER; atomic reach/endpoint publication; compare shared and local integration; carry chart metadata safely. |
| S5 — recombining and policy | Internal exact coalescing and validated recombination across patches and independent Enclosures; adapt thresholds from benchmarks; retain frontier recombination capability and determine shared implementation boundaries and semantic eligibility. |
| S6 — remaining families | Continuous inclusions, discrete inclusions and hybrid consumers; preserve physical parameters, input semantics, time/dwell, event certificates and genuine branching. |
| S7 — completion | API/binding/tutorial parity where affected, targeted downstream migration of singular representation consumers and full regression; document measured results, remaining limits and merge readiness. |

Ordering may be revised based on evidence. Record any deviation in the journal before or with its implementation.

## 7. Verification and benchmark protocol

- Unit tests: exact parameter coverage including boundaries; constrained or empty patches; repeated splitting/coalescing; physical parameter, time/dwell and state correlations; directional slabs; copy/mutation isolation; singleton and multipatch list access, lifetime and singular-accessor behavior; union of patch-wise projections.
- Semantic tests: analytic affine and nonlinear trajectories; witness in only one patch; conservative recombination within a bundle and across independent sources without common ancestry; incompatible continuation contexts rejected; global LOWER radius failure despite small uncertified local patches; local LOWER diameter bound when all patches carry witnesses; exact initial splitting; witness localized to one child; unlocalized witness retained as a disjunction; initial and runtime LOWER subdivision with one external bundle even when no child has individual evidence; sound coordinated continuation and numerical failure handling; loss of parametric evidence under reconditioning/error extension; guard filtering and admissible resets; unknown emptiness; no additional numerical successor or orbit element; genuine hybrid branches still distinct.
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

Work on `splitting`, not main.

**GitHub publication protocol (maintainer's playbook, 2026-12-13).** Snapshot the current branch HEAD and its tree, and record the intended changes. Prepare and verify the new tree against the base; create the commit in a separate call, record its full SHA, then publish in another call with `expected_sha` equal to the parent and `force: false`. Re-read the remote branch, verify its HEAD, tree and scoped diff before declaring publication complete. Persist the full parent, base tree, changed blob SHAs, new tree and commit SHA as checkpoints. After an ambiguous response, inspect the remote state before retrying; resume from the last confirmed object rather than repeating the entire publication. If the branch has advanced unexpectedly, preserve concurrent changes and re-plan from its new HEAD. Report build/test evidence separately from Git publication. For multiple repositories, parallelize independent reads/tree preparation in groups of at most eight, and publish one repository at a time in dependency order. This protocol improves recoverability; it does not guarantee fewer connector interruptions.
 Before each change, read this journal and inspect the current branch head. Keep commits scoped, with source, targeted tests and journal changes in the same commit. For every activity commit append a dated entry with:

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

### 2026-12-16 — S0: explicit patch-list API and dependency audit

- Parent: d0d9b2185ef5540a58f58ab47ca09de54eafb1a4.
- Maintainer decision: Enclosure must expose the list of its produced/current patches instead of assuming a single patch. This is compatible with a single external evolution unit. Updated section 4, S1/S7 and verification requirements; exact public accessor names/types are provisional.
- Baseline functional CI at 2951ce8: Ubuntu, macOS, Windows, Coverage and Sanitizers all completed successfully (runs 49812377078, 49812377165, 49812377099, 49812377121, 49812377115). These are baseline results, not qualification of this commit.
- Pinned Integration b94b486fbcc4562f99109104ad63de3aaa4f4c43 already supports prescribed/adaptive durations, independent endpoint/reach certificates, continuation and copyable controllers. Pinned Function f7b0d66e0db0ee9154df53a884b7fbbc32ba6e38 clones FunctionPatch on copy and implements scaled restrictions by composition with a subdomain identity. Sharing immutable models in Evolution is a promising first approach without dependency changes.
- Targeted downstream audit at Reasoning 9dcb19cc6f191f6faa2742def732da4236b9a31d: src/enclosure_augmented_paving.cpp:52,70,78 passes state_set() to the Paver; src/stl_orbit.cpp:182,327 reads time_function().range(), and :253 reads state_auxiliary_set().bounding_box(). The patch-list API enables a narrow migration for consumers needing exact patch-wise projections; set-level range/geometry queries should remain transparent. Full caller/binding audit remains pending.
- DiscreteTimeInclusionEvolver also emits separate UPPER subdivision successors; include it in family migration. No production code, test, workflow or dependency changes in this commit. No benchmark or new test execution. A previous diagnostic draft was not committed; S0 measurements remain pending.
- Next: finish audit and establish sibling-duration baseline; implement the patch-list interface first in the existing single-patch case, then move toward shared multipatch storage without altering set-level semantics.

### 2026-12-16 — Enable functional CI on the splitting branch

- Parent: 29dee0c2894026bb644f38630de845bbde6f46ce.
- Added `splitting` to the push branch filters of Ubuntu, macOS, Windows, Coverage and Sanitizers. Existing main and pull-request triggers are unchanged. Format is deliberately unchanged, as requested.
- No production code, tests or dependency gitlinks changed. CI outcomes are not yet available; this commit enables qualification of subsequent branch commits.
- Next: introduce the read-only patch-list interface for the single-patch representation and verify it using the functional workflows.

### 2026-12-16 — S0: port ARCH SPRE22 as reference benchmark

- Parent: f35b043368132ea0bdda6b0caa154224048e279e.
- Maintainer requested SPRE as the campaign reference. Inspected ARCH main 0b6fcf333ef4018bbca0092dea8e3a6abe0263f1, suite/nln/SPRE22.hpp. Its input is one initial box; UPPER numerical splitting produces independent checkpoints, followed by periodic proximity-based frontier recombination. Preserve its model, initial bounds, guards, resets, invariants, safety predicates, integrator settings and full 200/3 horizon.
- Added benchmarks/benchmark_spre22.cpp, standalone CMake target and reproducible commands in benchmarks/README.md. No dependency on ARCH, Reasoning or plotting. Default backend/policies match ARCH; optional no-recombination control uses the same tree and admission with only grouping disabled. Timing separates orbit creation, lazy projection, safety and genealogy, with CSV per measured run. Optional safety and recombination gates prevent vacuous reference runs. Existing genealogy is only diagnostic; add direct internal split/merge and composition/integration counters when the new representation is introduced.
- No production code, existing tests, workflows, dependency gitlinks or other repositories changed. Static comparison against ARCH and current Evolution APIs performed; compilation, smoke run and full benchmark timings are not yet verified. Branch CI builds the benchmark target but does not execute it.
- Next: qualify build, run smoke and full multithreaded reference (optional short-horizon control), retain CSV with build/hardware/concurrency metadata, then implement the patch-list interface. Full-horizon SPRE with recombination enabled and multithreading is the required comparison. No-recombination is only an optional bounded-horizon diagnostic. Default to hardware concurrency in the executable and use the same worker count for controlled comparisons. Check that the full reference actually performs recombination and certifies the original safety predicates; report any incomplete/failed runs rather than changing tolerances or model.

#### Empirical reference and timing boundary

- Maintainer-reported original ARCH SPRE22 run: 136 s with recombination enabled and maximum concurrency (24 threads), including property verification. Plotting is outside the ARCH timer. This is a preliminary external observation, not an execution of the new benchmark; build details and per-phase measurements have not been independently recorded.
- Preserve the original property checks. The original benchmark primary metric was `verification_total_ns` (now `verification_total_ms`), covering orbit computation, lazy projection and safety checking, excluding genealogy diagnostics and plotting. Retain separate phase timings to attribute performance changes. Establish the exact new-executable baseline before claiming speedups against 136 s.
- Enable maximum hardware concurrency by default. Keep recombination enabled in the full-horizon baseline and subsequent comparisons; no full run without recombination is required.

### 2026-12-16 — Fix SPRE22 GCC warning-as-error

- Parent: 7b549eab0cbf2c33d7600e89253d4f56bdc3bc2f.
- Ubuntu GCC 13 Release build failed at benchmark_spre22.cpp:326 because -Wswitch-default is promoted to an error. The genealogy checkpoint status switch already handled all currently declared enumerators, but lacked an explicit default.
- Added a default that throws std::logic_error for an unknown checkpoint status, preserving all valid-status counters and failing explicitly for unexpected values. No changes to the numerical model, timing, verification, workflow flags or dependencies.
- Validation: inspected the switch and confirmed the reported missing default is addressed. Build and runtime verification of this commit remain pending; no local compilation performed.

### 2026-12-16 — Record SPRE baseline and report milliseconds

- Parent: bbfe5a4b15d031df94b518410b4ef37f2afbd960.
- Maintainer supplied spre-baseline.csv: one full run, duration 200, event limit 3, 24 threads, recombination enabled. Original CSV preserved unchanged in benchmarks/baselines/spre-baseline.csv (nanosecond schema). Total verification 135932560875 ns (135933 ms rounded); evolution 121146 ms, projection 792 ms, safety 13995 ms, genealogy 13 ms (outside the verification total). Zero possible violations, 43527 reach enclosures, 43435 intermediate, 60 final, 66 subdivision edges, 42 recombinations, 19650 recombination source edges, zero pending checkpoints. Exact executable build revision and hardware/compiler details were not supplied; one sample does not establish variance.
- Changed the SPRE benchmark timing fields and primary report to milliseconds. CSV durations are rounded independently to whole milliseconds; the summary retains unrounded millisecond samples for statistics. Original timing boundaries and property checks are unchanged. Other benchmarks retain their existing formats.
- No production code, dependency or workflow changes. New unit conversion reviewed statically; compilation of this commit remains pending.

#### Publication strategy

- Adopted the maintainer's GitHub publication playbook (2026-12-13), including separate tree creation, commit creation and ref update, SHA checkpoints, remote verification, and recovery after ambiguous responses. Applied it to recover the already prepared millisecond conversion and baseline blobs instead of recreating them.

### 2026-12-16 — Specify per-patch reachable-witness evidence

- Parent: 5fd0145c1368cd4d6c85413e49b8d4abbee6c0c8.
- Maintainer requested distinguishing patches certified to contain an exact reachable point from those not certified, with initial exact splitting as a motivating case.
- Added reachability evidence and transfer rules to section 3, patch API, S1/S2 and verification plan. Distinguish universal fibre evidence on a certified region, localized/existential witnesses, and UNKNOWN. Preserve disjunctive bundle evidence when splitting cannot localize a witness. State proof obligations for restrictions, integration, new axes, chart changes, recombination and hybrid events. Establish sufficient per-patch/group LOWER distance bounds; do not change stopping behaviour until implemented and tested.
- Reviewed the existing LOWER audit, including withdrawal of the stronger discrete-only admission search. No change to source code, dependencies, benchmark or CI. The previous patch-view implementation attempt has not been published; next implementation must incorporate this evidence model incrementally. Exact evidence storage/API and validation remain open.

### 2026-12-16 — Require internal splitting under LOWER semantics

- Parent: 967843ea86dd6476cd40539e1ead51f883a8d9f2.
- Maintainer clarified that bundling removes the reason for the current LOWER non-splitting restriction. Made initial and runtime internal subdivision under LOWER an explicit implementation requirement, independent of individual patch certificates, provided the full joint set is covered and aggregate witness evidence survives.
- Updated objectives, witness contract, stage plan and semantic tests. Distinguish enabling numerical partitioning from relaxing quality limits or publishing independent LOWER successors. No code, tests, dependencies or benchmark changed; no build or runtime verification needed for this documentation-only decision. Next implementation must remove the old UPPER-only split condition as each evolver gains safe bundled continuation.
