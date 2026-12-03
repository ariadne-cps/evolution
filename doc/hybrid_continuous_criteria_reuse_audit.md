# Audit of continuous-hybrid mathematical criteria and implementation reuse

**Audited repository:** `ariadne-cps/evolution`, `newevolution` at `0bd88f3ab6898c99cbd9bf5022e8b776dd64219c` (30 November 2026).  
**Mathematical specification:** [validated evolution situation matrix](validated_evolution_situation_matrix.md), especially K02–K09 and HC01–HC26; the [canonical UPPER/LOWER contract](system_families_design.md#non-negotiable-contract--validated-upper--lower-semantics) takes precedence.  
**Scope:** validated hybrid **continuous** evolution for ordinary differential algebraic equations (ODAE), with or without explicit time and trajectory-constant parameters, and bounded-input differential algebraic inclusions (ODAI). It compares existing implementations and **does not propose a new physical semantics or event engine**. Purely discrete tick logic is governed by HD01–HD23 in the situation matrix, not by real-time crossing geometry.

**Evidence grades in this audit:**
- **Verified code fact**: a direct property of the specified source snapshot, with file and line.
- **Mathematical equivalence**: same admissibility proposition over original trajectories; different numeric evidence may suffice to establish it.
- **Potential mismatch / requires proof**: a code path lacks an obvious certificate matching another path. This is **not** a demonstrated correctness bug without a counterexample or a proof of failure.
- **Documented gap**: the existing tests/journal explicitly do not claim the general capability.

**Binding scope limit — original numerical capability (user reaffirmed 3 December 2026).** Functional closure means parity with the cases actually handled by the original algorithms on `main`, generalized only as required for the declared time, constant-parameter and input representations. It does NOT mean solving every mathematical situation in this checklist. Before any production change or new capability regression, identify the exact original implementation path and the case it actually certifies under the relevant semantics. If the original method abstains for insufficient evidence, preserve that legitimate abstention; do not develop a stronger solver, new certificate, or additional case coverage to eliminate it. The situation matrix is a correctness checklist, not a feature-expansion backlog. If no corresponding original capability exists, stop work on that case unless the user explicitly expands scope. A demonstrated violation of the agreed mathematical contract (including possible masking of a LOWER transition; exact ties remain legal) may be corrected, but is not authorization to increase numerical power. Close families once parity, correctness and required CI are established; do not prolong the audit to pursue optional precision improvements.

**Current acceptance (3 December 2026):** Approximate 8/8; validated UPPER 8/8; validated LOWER 8/8 (all eight native families accepted within the binding original-capability scope), total 24/24. Functional baseline `3ce99917b9a344d208aa34d6110d6e0e4d0ffa91` passed 18/18 functional jobs. External Codecov patch/project checks failed separately. The user subsequently ran apply-format (`3a855f6`); post-format CI is pending. Earlier counts and implementation tasks below are historical. The remaining project work is Python binding/tutorial parity and final formatting/integration, not additional numerical capabilities.

## 1. Executive conclusion

**Audit result: one event semantics, two partially overlapping engines.** The current dispatcher sends event-bearing autonomous, unparameterized equation modes to the geometric local-flow path, and clocked/parameterized equation or inclusion modes to a validated reach/endpoint bridge. This is an **implementation fork**, not a mathematical division between event criteria. Continuous event admissibility is independent of whether the right-hand side is written `f(x)`, `f(x,t,p)` or `f(x,t,p,u(t))`.

The repository already shares important **correct** primitives: `transition_policy`, `classify_initial_guard`, `permits_initial_reset`, `restrict_reach_jump_candidate`, `apply_transition_reset` and target parameter setup. **Keep and generalize those primitives; do not introduce substitutes.** What remains split is the construction and certification of an admissible source prefix, first contact, competing blocker, optional reset-time family, horizon, and in some paths the evidence that a target-invariant restriction preserves an actual LOWER witness.

**Main decision:** preserve the **pre-existing algorithm in `main` as the behavioral implementation reference**, even when its classes/functions/files have been renamed or divided. For the same mathematical criterion, generalize that algorithm into **one shared policy/certifier** accepting evidence from several integrators. Different evidence representations call for adapters, **not** a parallel event policy. Do not copy native `CrossingData` assumptions into a box/input-history representation where they cannot be proved; do not create an alternate `URGENT`/`PERMISSIVE` handler in `hybrid_outer_flow.cpp`.

**Functional baseline caution:** v7.55 (`01585f7`) had all five functional workflows successful when inspected. v7.56 (`6094d15`) had failures in Ubuntu Debug tests, macOS Debug tests and both observed Coverage jobs; the Release jobs inspected had succeeded, while some jobs were still running. The present documentation-only HEAD is **not** functional acceptance of v7.56. Failure specifics beyond the failing CI steps were not established in this audit. Preserve all v7.56 mathematical claims as **candidate** until failures are triaged independently.

### 1.1 Algorithm preservation and baseline provenance — binding implementation rule

**The preference is for the original algorithm, not for original source names or class boundaries.** The reference is the code **already in \`main\`**, not a particular file layout in \`newevolution\`: \`ariadne-cps/evolution/main\` at commit \`a32d9be77cafe5c7564999de52010f69cddca274\` (inspected on 30 November 2026). Its central original hybrid continuous algorithm lives in [\`src/hybrid_evolver.cpp\` on main](https://github.com/ariadne-cps/evolution/blob/a32d9be77cafe5c7564999de52010f69cddca274/src/hybrid_evolver.cpp). The original \`HybridEvolverBase\` was split and renamed on \`newevolution\`, so a missing old filename **is not evidence that the underlying algorithm disappeared**.

For a matching mathematical situation, **preserve its existing numerical/semantic algorithm** (case distinctions, proof conditions, crossing-time computations, refinement/branch construction, event timing, reset handling, UPPER coverage and LOWER conservative rejection). Renaming, moving into helpers, changing the class or reorganizing interfaces is allowed. Generalize the *existing algorithm* to the \`t,p,u\` dimensions when the mathematics permits it, and adapt its evidence representation rather than developing a competing event procedure. A change to mathematical conditions, case coverage or the numerical certificate is an **algorithmic change**, even when called a refactor; it requires explicit proof and comparison tests. This baseline does not imply that original code is infallible: a proven unsoundness or missing capability may justify a carefully isolated correction.

#### Verified algorithm-lineage map (original \`main\` → \`newevolution\`)

| Original algorithm in \`main\` | Corresponding \`newevolution\` structure | Mathematical/numerical essence to preserve | Audit status |
| --- | --- | --- | --- |
| \`HybridEvolverBase::_extract_transitions\` (old L476–512) | \`HybridContinuousTimeEvolverBase<ValidatedTag>::_extract_transitions\`, \`outer_flow_transitions\`, \`configure_transition_target\` | Read original event kind, guard/invariant, reset, target and aux mapping; Lie derivative is additional available analytic evidence | **Lineage verified**, changes in parameter/time arguments require comparison |
| \`_apply_invariants\`, \`_process_starting_events\` (old L514–593) | Same conceptual member functions; \`apply_state_invariants\`, \`transition_policy\`, \`classify_initial_guard\` | Initial invariant restriction, initial event activation, allowed flow and jump alternatives; do not silently create LOWER witness by restricting an OUTER set | **Lineage verified**; additional LOWER safety gates are algorithmic differences requiring proof |
| \`_compute_active_events\`, \`_compute_crossings\` (old L628–~800) | \`_compute_crossings\`, \`hybrid_crossing_analysis.cpp::analyze_crossings\` | Classify possible guard encounters via validated flow, Lie derivatives, transverse implicit crossing time, convexity/concavity and grazing/maximum certificates; preserve safe solver fallbacks | **Lineage verified**; **not** a byte-equivalence claim |
| \`_estimate_timing\` / local timing decisions (old L1592 onward and event timing logic) | \`hybrid_timing.cpp::estimate_hybrid_timing\` and helpers | Physical step-time, correlated event-time/horizon bounds, creep and clock unwinding where supported | **Lineage verified**; exact proof-equivalence to be regression-tested |
| \`_apply_guard_step\` (old L893–1001) | \`hybrid_transition_handlers.cpp::make_jump_candidate\` and dispatch handlers | \`PERMISSIVE\` tube activation; \`URGENT/IMPACT\` first-entry/boundary; contact direction and unresolved-case behavior | **Lineage verified**; event-case table must not be weakened |
| \`_apply_guard\` (old L1008–1155) | \`hybrid_transition_handlers.cpp::apply_flow_guard\`, capability-selected flow handlers | Flow restriction for transverse/increasing/convex/grazing/degenerate geometry, correlated critical times, admissible alternatives and distinct UPPER/LOWER conservative behavior | **Lineage verified**; compare each geometric case |
| \`_apply_evolution_step\` (old L1363–~1590), \`_evolution_step\` | \`hybrid_continuous_time_validated_evolver.cpp::_apply_evolution_step\`, \`_evolution_step\`, \`publish_step_contributions\` | Original flow, guard-constrained reach/endpoint, competing restrictions, permitted jump sets, event/horizon records and backend publication | **Lineage verified**; do not replace rich native event algorithm with a single coarse tube condition |
| \`HybridEnclosure::apply_reset\` and original jumped-set processing | \`HybridEnclosure::apply_reset\`, \`apply_transition_reset\`, current jumped-set phase | Original reset/target/aux mapping and event provenance | **Lineage verified**, full LOWER target-witness soundness still needs independent verification |

**Test continuity check:** at the inspected snapshots, the **32 named \`Void test_...\` methods** of [\`tests/test_hybrid_evolver.cpp\` on \`main\`](https://github.com/ariadne-cps/evolution/blob/a32d9be77cafe5c7564999de52010f69cddca274/tests/test_hybrid_evolver.cpp) all occur in [\`tests/test_hybrid_continuous_time_evolver.cpp\` on \`newevolution\`](../tests/test_hybrid_continuous_time_evolver.cpp). This proves name/coverage lineage, **not** identical assertions, results or semantics; differential regression remains mandatory.

**What is genuinely additional:** \`hybrid_outer_flow.cpp\` introduces a different numerical-evidence pathway for clocked/parameterized ODAE and ODAI. It may add necessary correlated input/time/parameter evidence that the original autonomous code could not express. It must **not** independently redefine source-prefix, first-contact, competing-event, source-invariant, \`IMPACT\`, \`PERMISSIVE\`, reset or horizon rules. Evaluate the code for *algorithmic duplication* against the original \`main\` method above, even when class/file/function names differ.

**Priority decision for A01–A12:** (1) prove the original algorithm's contract and keep it as behavioral reference; (2) map its steps to renamed/split code; (3) identify which extra mathematical/numerical evidence is strictly required for \`t,p,u\`; (4) generalize the original cases without losing strong first-entry/grazing/creep handling; (5) remove redundant new decision logic **only after** side-by-side mathematical regressions (including negative cases and uncertainty behavior). No wholesale rollback to old filenames, no unproved assertion that existing \`main\` is sound for every LOWER case, and no new bridge-only rule merely to make CI green.

## 2. First state the mathematics; no dispatch conditions appear here

Let `q` be the current mode; `t_0` the true arrival time; `p` any constant trajectory parameter; and `u(·)` an admissible input history, absent for an equation. The original source trajectory satisfies

`dx/dt=f_q(x(t),t,p,u(t))`

on a real interval until a legal exit, with the original constraints. A hybrid event `e` uses its declared guard `g_e` and original reset `r_e`; a source invariant `i` is of the form `g_i≤0`.

| Criterion | Common mathematical question | UPPER obligation | LOWER obligation |
| --- | --- | --- | --- |
| **C0 – source admission** | Is the source a real admissible initial mode/time/state? | Do not lose possibly admissible sources | Carry an actual nonempty reached source subset; a necessary outer restriction alone is not existence |
| **C1 – legal no-jump prefix** | Does the real source history satisfy invariants and avoid all mandatory blockers until exit/horizon? | Cover every admissible prefix | Prove at least one nonempty reached prefix; entire-tube universal checks are **sufficient**, not the definition |
| **C2 – first forced contact** | Is `τ_e` a genuine first eligible contact of an URGENT/IMPACT event, with no earlier blocker? | Include every possibly real contact | Prove a real contacted subset, source-prefix legality, relevant direction, target and horizon |
| **C3 – competing blockers** | Does another invariant/PROGRESS/URGENT/IMPACT invalidate that prefix or compete for exit? | Retain all legal alternatives without arbitrary priority | Prove the selected history has no earlier invalidating blocker; ties require independent proof for each claimed branch |
| **C4 – closed source invariant** | Does `g_i(x(s),s,p)≤0` hold for every real source time `s≤τ_e`? | Include valid boundary histories | Equality at contact is allowed; the invariant need not hold on fictional post-exit source flow |
| **C5 – optional PERMISSIVE event** | May a real history jump at some `τ∈[t_0,T]` while no-jump continuation is also legal? | Cover **all** permissible switching times plus legal no-jump flow | Each published optional jump must correspond to a real reached subset/time; no arbitrary time or input selection |
| **C6 – original reset and target** | Does `r_e(x(τ),τ,p)` arrive in the declared target and satisfy target invariants? | Include every target-valid reset image | Certify **nonempty actually reached** target subset; a necessary intersection with an OUTER target box is insufficient |
| **C7 – horizon / termination** | Does the real event/flow take place by the requested absolute horizon, respecting jump/terminal budgets? | Cover all allowed terminal/horizon histories | Only publish histories for which the real time/event count is certified |
| **C8 – IMPACT direction / tangency** | Is the model's declared directional-contact predicate satisfied by the actual source history? | Keep possible contacts, including uncertain tangencies | Require independent actual contact and directional evidence; possible boundary intersection is not proof |

**Same predicate, different numerical evidence:** For C2 a complete validated initial guard `g_e<0` and complete endpoint guard `g_e≥0`, together with continuity, can prove existence of a first zero *for every original trajectory*; the legality of its prefix/target/horizon remains separate. Alternatively, a validated first-entry time function may prove the same event directly. Neither numerical method redefines C2.

For C3, one sufficient whole-tube order certificate is `inf(g_a-g_b)>0`, excluding an earlier competing blocker `b` up to the first zero of `a`. For a **closed source invariant** `i`, the weaker `inf(g_a-g_i)≥0` suffices, because `g_i≤0` at contact is legal. These are **sufficient proofs of C3/C4**, not new types of events. No ordering is inferred from an unproved bound. A continuous ODAI with arbitrary measurable inputs may need evidence that is uniform over all admitted histories or otherwise explicitly corresponds to a real reached subset; choosing one numerical input sample is not a valid replacement.

**Critical IMPACT qualifier:** the implementation distinguishes directional and boundary contacts using autonomous Lie-derivative information. An ODAI may have nondifferentiable switching inputs and a set of possible velocities. Before claiming that a sign change, tangency or a boundary bound proves IMPACT in *all* F7/F8 cases, confirm the precise directional-contact definition in System and the quantifiers required by C8. The mathematical event meaning must be the same; proof strength need not be.

## 3. Verified call graph and existing reuse (descriptive, subordinate to `2)

The following arrows refer to **actual current code**, not desirable semantic partitions.

| Stage | Native local-flow execution | Clocked/parameterized ODAE or ODAI execution | Shared today? |
| --- | --- | --- | --- |
| Path selection | [`_evolution_step`](../src/hybrid_continuous_time_validated_evolver.cpp#L802-L952) chooses native geometry for autonomous equation | Same dispatcher chooses [`_evolve_outer_equation`](../src/hybrid_continuous_time_validated_evolver.cpp#L1011-L1033) when `t` or `p` declared and [`_evolve_inclusion`](../src/hybrid_continuous_time_validated_evolver.cpp#L955-L1009) for ODAI | **No; technical dispatch, not separate semantics** |
| Extract transitions | [`_extract_transitions`](../src/hybrid_continuous_time_validated_evolver.cpp#L447-L493) constructs transition metadata and Lie derivative | [`outer_flow_transitions`](../src/hybrid_outer_flow.cpp#L230-L256) constructs the same base transition metadata without Lie derivative | **Partial:** common `TransitionData` and target setup, duplicated extraction |
| Start events | [`_process_starting_events`](../src/hybrid_continuous_time_validated_evolver.cpp#L504-L592) | Same function with extra `guarded_clocked_lower` conditions; ODAI also has `validate_lower_inclusion_initial_continuation` | **Partial:** shared routine, different LOWER admissibility gates |
| Integrate original dynamics | `_compute_integration_step` → `FlowFunctionModel` → `analyze_crossings`, `estimate_hybrid_timing` | `compute_clocked_equation_step` or `compute_inclusion_step` → `apply_integration_step` | **Different numerical evidence; valid reason for separate adapters** |
| Continuous UPPER flow | [`apply_flow_guard`](../src/hybrid_transition_handlers.cpp#L411-L436) using `CrossingData` | [`apply_outer_flow_blockers`](../src/hybrid_outer_flow.cpp#L270-L285) on reach and endpoint | **No:** similar mathematical condition, distinct restriction algorithms |
| Continuous UPPER jump candidates | `make_jump_candidate` chooses source/tube/first-entry/boundary | `publish_outer_jump_candidates` restricts reach/tube for every possible event | **Partial:** shared guard restriction and reset, duplicated candidate orchestration |
| Continuous LOWER flow | Native `apply_flow_guard` and candidate/constraint publication | `lower_flow_step_certified` proves every blocker safe over reach tube, except earlier certified contact | **No:** distinct **sufficient** witness evidence; no common result type |
| Continuous LOWER first contact | `CrossingData` + `make_jump_candidate` + other blocker `apply_flow_guard` | `try_publish_lower_certified_crossings` sign/whole-tube/ordering proof and candidate construction | **No:** C2/C3 identical, implementation repeated |
| PERMISSIVE switching time | `jump_guard_capability` → `TUBE_ACTIVATION` → `activate_tube` | UPPER tube candidates; LOWER `publish_lower_permissive_endpoint_resets` after whole-prefix proof | **Partial:** policy/guard/reset shared; LOWER time-family coverage differs |
| Source and target invariants | Native initial restrictions, flow handlers, target-source phase restriction | Explicit `lower_target_invariants_certified` before LOWER jump publication | **Partial:** C4/C6 are the same, verification path differs |
| Result publication | `publish_step_contributions`, `result.transition_to` | `publish_outer_step` or `publish_lower_certified_step`, `result.transition_to` | **Partial:** common result/backends, divergent branch assembly |
| Termination | Native timing and step/terminal handling | Bridge absolute-horizon clips, same hybrid work-item phases | **Partial:** same time criterion C7, different numerical timing precision |

**Already shared and not to be reimplemented:** [`transition_policy` / `classify_initial_guard` / `permits_initial_reset` / `restrict_reach_jump_candidate`](../src/hybrid_transition_handlers.cpp#L284-L408), [`apply_transition_reset` and parameter/target setup](../src/hybrid_parameters.cpp#L77-L97), the common `TransitionData`, `HybridEvolutionStepResult` and backend infrastructure. V7.50 already unified non-IMPACT guard-active and IMPACT-boundary restrictions. V7.51 already unified the *two outer-flow* LOWER callers (clocked ODAE and ODAI), but **not** the native local-flow route. V7.48's separate `publish_lower_permissive_reach_resets` was correctly **withdrawn** in v7.49 and must not be recreated.

## 4. Findings: duplicate criterion, different evidence, or unverified soundness

| Finding | Criterion | Code evidence | Audit conclusion | Priority |
| --- | --- | --- | --- | --- |
| **A01** | C0/C2/C6 | `_extract_transitions` vs `outer_flow_transitions` | Same event kind, guard, reset, target and source-argument description is assembled twice. Lie derivative is an **optional proof attachment**, not a different kind of transition. Share **one base extraction**, augment with analytic geometry where possible. | P1 |
| **A02** | C1/C3/C4 | `apply_flow_guard` vs `apply_outer_flow_blockers` and `lower_flow_step_certified` | Same legal-prefix proposition, but native flow uses crossing/maximum/timing constraints and bridge uses whole-tube bounds. **No common prefix-admissibility certificate.** Do not replace native richer evidence with an all-tube test, or accept necessary UPPER restrictions as LOWER proof. | **P0** |
| **A03** | C2/C3/C7 | `make_jump_candidate`/`estimate_hybrid_timing` vs `try_publish_lower_certified_crossings` | Two independent routines decide when a first forced contact is admissible. Sign-change, strict blocker separation, first-entry time and maximum geometry are **evidence providers** for C2/C3, not separate semantic rules. | **P0** |
| **A04** | C5 | Native `TUBE_ACTIVATION` for `PERMISSIVE` under both semantics; bridge UPPER tube and LOWER endpoint-only | **Confirmed capability asymmetry** on the LOWER branch. The native candidate generator does not itself document an independent reached-subset existence check, so do **not** infer universal LOWER soundness or copy it blindly. Need one proof/branch policy for all numeric producers. | **P0** |
| **A05** | C6 | Both paths share `apply_transition_reset`; bridge calls `lower_target_invariants_certified` before publishing a LOWER reset, native jump construction later applies target restrictions at a subsequent source/termination phase | **Potential proof mismatch, not a confirmed bug.** Necessary filtering of an OUTER image is not, alone, proof that the original reached subset survives. Establish a common target-validity result for each LOWER reset, or prove that native provenance already provides it. | **P0** |
| **A06** | C0/C4 | `_process_starting_events` checks `guarded_clocked_lower` only for inclusion/clock/physical parameters; native initial path uses invariant-restricted source | A shared function still applies **different sufficient LOWER source certificates** according to representation. Check that the native constraints preserve a real subset before treating the paths as equivalent. | **P0** |
| **A07** | C8 | `apply_impact_direction` uses a local Lie derivative; bridge `publish_outer_jump_candidates` retains all possible UPPER impacts, and `try_publish_lower_certified_crossings` infers contact from signs | The original IMPACT admissibility criterion needs one explicit mathematical definition/quantifier; numerical derivatives and sign changes may be different sufficient evidence, not automatically interchangeable. General uncertain-direction/tangency LOWER is still partial. | **P0** |
| **A08** | C7 | Native `estimate_hybrid_timing` and `FIRST_ENTRY`; bridge `final_time` checks and `bound_time` | Same real-time horizon contract, different correlated time evidence. Need one **admission decision** on certified event time, keeping first-entry maps where available. | P1 |
| **A09** | C1/C2 | Clocked ODAE and ODAI already both call `publish_lower_certified_step` | **Correct prior reuse** within the outer-flow family. Do not create a third clocked/inclusion policy. Instead generalize *this* decision and existing native handlers toward one criterion. | Preserve |
| **A10** | C1/C3 | v7.54–v7.56 added whole-tube `g_a-g_b` proofs (strict blocker, nonstrict closed invariant) | Mathematically legitimate **sufficient evidence**, but not evidence of a new event type. These tests belong to a generalized source-prefix/first-contact certifier. V7.56 is not functionally accepted; do not normalize its implementation before CI triage. | P1 / CI gate |
| **A11** | C6/C7 | ODAI currently throws `std::invalid_argument` on uncertified LOWER integrated step; clocked ODAE returns `NO_CONTINUATION` for the same underlying absence of certificate | Distinct **external failure presentation**, not distinct reachability semantics. A common internal `UNCERTIFIED`/not-proven result should be translated to established caller API behavior at the boundary; no behavior change without tests. | P2 |
| **A12** | UPPER coverage | Native event-aware timing and flow guards vs bridge whole-tube possible contacts | Both must cover **all** admissible continuous histories, but different necessary restrictions can lose a real contact if used incorrectly. Cross-producer UPPER parity proofs are needed for first contact, tangency, competing guards, and horizon; current separate test suites do not prove global equivalence. | P1 |

### Detailed caution on A04/A05/A06

- `jump_guard_capability` selects `TUBE_ACTIVATION` for a nonblocking PERMISSIVE event **before** checking the requested semantics ([handlers L335–L345](../src/hybrid_transition_handlers.cpp#L335-L345)); `activate_tube` restricts the numerical candidate to the guard-active side. For UPPER, possible intersection is enough. For LOWER, **it is not** sufficient merely to show the outer tube intersects the guard. Search the native caller's full provenance and test fixtures for the additional reached-subset certificate before claiming correctness.
- The outer-flow implementation calls [`lower_target_invariants_certified`](../src/hybrid_outer_flow.cpp#L70-L85) on the **whole reset image** before publishing a LOWER branch (first contact [L193–L209](../src/hybrid_outer_flow.cpp#L193-L209), optional endpoint [L99–L115](../src/hybrid_outer_flow.cpp#L99-L115)). Native `_apply_evolution_step` calls `apply_transition_reset` then `transition_to` without the same explicit whole-reset test at that point ([L1173–L1184](../src/hybrid_continuous_time_validated_evolver.cpp#L1173-L1184)). Later `_process_jumped_set` applies target invariants as **restrictions** ([L726–L759](../src/hybrid_continuous_time_validated_evolver.cpp#L726-L759)). This is **a proof obligation to reconcile**, not yet a demonstrated counterexample.
- Native initial-event handling applies invariants to an **outer** source, while the clocked/ODAI branch has an additional `safely_flowable` gate ([L510–L590](../src/hybrid_continuous_time_validated_evolver.cpp#L510-L590)). The extra gate may be conservatively sufficient; the native branch may have richer geometric proof. Neither conclusion can be asserted solely from a branch on the type of the numeric producer. Need explicit actual-source witness provenance in both.

## 5. Mathematical coverage matrix: what is shared, what is unresolved

**F7 = hybrid continuous ODAE (any declared t,p). F8 = hybrid continuous ODAI (any admitted u(t), possibly t,p).** \`Y\` below means the source contains an execution path; it does **not** mean all combinations are CI-proven or every subcase complete.

| Situations from master | Shared mathematical predicate | Current state and audit action |
| --- | --- | --- |
| HC01, HC02, HC05 | Legal flow, inactive blockers | Both paths compute validated reach; C1 certificate not unified (A02). |
| HC03, HC04 | Invariants possibly violated at source | UPPER necessary filtering exists; LOWER witness-preservation proof needs A06 review. |
| HC06–HC09 | Immediate URGENT, first URGENT/IMPACT contact | Shared initial activation classifier, but distinct first-contact certification and event candidate construction (A03). |
| HC10–HC11 | Tangencies and uncertain direction | Native analytic maximum/geometry code exists; bridge conservative UPPER and limited LOWER contact. Investigate C8—not all native geometry transfers to ODAI. |
| HC12–HC14 | Competing or simultaneous events, strict order | v7.54 strict sufficient proof in bridge; native has event-aware restriction. Equivalent C3, different evidence; need parity and no-priority checks. |
| HC15–HC17 | Expiring invariant and coincident closed boundary | v7.55/v7.56 bridge certificates are C4 evidence; native is not a separate mathematical definition. V7.56 CI **failed** at audited point. |
| HC18–HC21 | PERMISSIVE initial/interior/endpoint | Initial classifier shared; interior-time candidates native versus endpoint-only LOWER bridge. A04 is a genuine generality gap, not reason to clone routines. |
| HC22 | Closed horizon / uncertain arrival | C7 shared criterion; local-event time maps vs whole-tube interval/absolute clock need generalized horizon proof. |
| HC23 | Reset target and target invariant | Reset itself shared; C6 LOWER source/target proof mismatch A05. |
| HC24 | Multiple jumps/stop conditions | Work-item/backend/common termination partly shared; test timing and no-unrequested-flow invariants. |
| HC25 | UNKNOWN/incomplete certificates | UNKNOWN must remain not-proven LOWER; UPPER must not silently drop possibilities. Standardize internal outcome (A11). |
| HC26 | Autonomous/t,p/ODAI difference | **No change to C0–C8.** Differences are in numerical proof representation and admissible input histories, not policy. |

## 6. Existing tests: what they prove and what they do NOT

| Test suite / case | Existing meaningful coverage | Explicit unverified comparison |
| --- | --- | --- |
| [`test_hybrid_continuous_time_evolver.cpp`](../tests/test_hybrid_continuous_time_evolver.cpp) | Native autonomous crossings, grazing, curvature, simultaneous events, impact, timing, start events | Not a direct comparison with timed/p/ODAI for the exact same event proposition |
| [`test_hybrid_step_contracts.cpp`](../tests/test_hybrid_step_contracts.cpp) | Native `CrossingData` capability/handlers, distinct time maps, IMPACT direction and guard restrictions | Does not itself prove a candidate from `hybrid_outer_flow.cpp` carries a LOWER reached subset |
| [`test_clocked_odae_odai_certified_event_policy_parity`](../tests/test_hybrid_inclusions.cpp#L1693-L1774) | Clocked equation vs structured/box inclusion, both semantics for some event cases | It explicitly **skips UPPER crossing cases** and does not include autonomous native ODAE |
| [`test_native_odae_and_odai_share_permissive_reach_activation`](../tests/test_hybrid_inclusions.cpp#L1846-L1927) | Autonomous/timed equation and inclusion; no-jump and optional endpoint; UPPER also demands interior optional witness | LOWER demands only endpoint witness; **does not establish interior-time LOWER parity** |
| [`test_lower_certified_contact_requires_whole_reset_target_invariant`](../tests/test_hybrid_inclusions.cpp#L1776-L1845) | Clocked ODAE and ODAI target whole-reset invariant proof | Does not directly test native autonomous route's C6 behavior |
| [`test_hybrid_constant_parameters.cpp`](../tests/test_hybrid_constant_parameters.cpp) | Time/parameter correlations, guard order, reset/time witnesses | Does not prove a reusable certifier shared with autonomous native geometry |
| [`test_hybrid_inclusion_impacts.cpp`](../tests/test_hybrid_inclusion_impacts.cpp) | UPPER tangent contact, direction/impact model scenarios, horizon and arrival | General LOWER grazing/direction for arbitrary ODAI not closed |
| V7.55/v7.56 new invariant regressions | Positive/negative invariant-expiry and exact closed-boundary conditions | Current v7.56 failure means new tests/capability cannot be counted as accepted until triage |

A test passing in one path is **not** mathematical evidence of parity. In particular, treating an unsolved native LOWER target-invariant case as equivalent to a bridge-certified whole-reset check would be circular.

## Functional closure priority (binding)

The implementation objective is **LOWER completeness in F5, F6, F7 and F8**, thereby bringing the eight-family matrix to 8/8. This goal takes precedence over micro-optimizations of validated predicates, symbolic equality special cases, speculative architecture rewrites and proliferation of stronger but isolated certificates. The v7.56 symbolic-identity fallback was removed; effective-expression equality is not a general numerical decision procedure. The original `main/src/hybrid_evolver.cpp` uses no such fallback.

The reference for an equivalent event case is the **original numerical/event algorithm on `main`**, irrespective of changed file, function or class names on `newevolution`. Generalization for explicit time, constant parameters and bounded input histories should preserve its case coverage and mathematical mechanism. A refactor is justified **when required to achieve functional parity or soundness**, not for aesthetic consolidation before full LOWER. Exact-SHA CI regressions remain blockers.

For continuous hybrids, use HC01–HC26 as a complete closure checklist, then for discrete hybrids HD01–HD23. Mark each unresolved case as *missing proof*, *missing numerical evidence*, *implementation bug*, *model genuinely unsupported*, or *not applicable*. Never present an isolated positive example as a full family closure. The target architecture in the section below is subordinate to this functional acceptance test.

## 7. Recommended target architecture — no implementation yet

The smallest useful refactoring is a **common continuous-hybrid event admissibility decision**, with several numerical *proof providers* but **one set of semantic rules**. This is an interface/design requirement, not a proposal to invent an extra event engine.

### 7.1 Conceptual common certificate

A common decision needs to know:

1. **Model context:** source mode, original event kind/guard, actual target/reset, declared clock and constant parameters, required source/target invariants.
2. **Provenance:** the incoming genuinely reached nonempty subset (or proof obligation stating why the branch is reached), correlated state/time/parameter and full input histories.
3. **Continuous evidence:** an enclosure of the original source tube and endpoint, and *optionally* a first-entry time map, guard maximum, Lie-derivative interval or whole-tube sign/separation bound.
4. **Admissibility proofs:** initial event activity, source-prefix invariants, competitor order/blocker exclusion, permitted IMPACT direction, event-time horizon, target-reset invariants.
5. **Result:** for UPPER, possibility/necessary constraints and complete alternative coverage; for LOWER, **PROVED_REACHED** only with an actual reached-subset certificate, otherwise **UNDECIDED** or **PROVED_IMPOSSIBLE** where evidence justifies it.

A mathematical criterion should be implemented **once**, e.g. one rule for "a closed source invariant is valid at first contact." A numerical provider is responsible only for furnishing a proof of its assumptions. The runtime may still have different integrators or optimize using stronger autonomous evidence; it must not have different event admissibility **policies**.

**Important distinction:** `CrossingData` is not the common event semantics. It is an autonomous numerical/analytic **evidence format**. The common abstraction may accept its proof, a validated full-tube sign certificate, an interval-valued derivative certificate, or another rigorously justified provider. It must not pretend that every ODAI has a single differentiable flow patch.

### 7.2 Minimal migration sequence (do this order, not case-by-case)

| Step | Work | Mandatory proof/check | Affected findings |
| --- | --- | --- | --- |
| **-1 — original-algorithm baseline** | Map each affected algorithm back to `main` `src/hybrid_evolver.cpp` (regardless of renamed helpers) and preserve its case distinctions, numerical proofs and original test semantics; record every intentional change | Compare original/main test behavior and negative geometry/horizon cases first; no algorithm replacement justified by file layout | All A01–A12 |
| **0 — gate** | Triage v7.56 Debug/Coverage CI regressions on its exact SHA; classify test vs production vs mathematical assumption | Preserve closed-invariant and simultaneous-blocker negative cases; don't mark v7.56 accepted on a failed job | A10 |
| **1 — semantics** | State the exact System `IMPACT` directional predicate under nonsmooth ODAI and target-invariant acceptance on real reached subsets | A mathematical definition and counterexamples for insufficient boundary-only evidence | A05, A07 |
| **2 — consolidate model descriptions** | Make one base transition extraction with optional analytic Lie-derivative data | Bit-for-bit same original guard/reset/target/argument binding for all producers | A01 |
| **3 — common admissibility outcome** | Share source admission, prefix validity, competing blocker and real contact decisions, taking stronger/weaker **proof evidence** via adapters | UPPER alternative union preserved; LOWER per-branch reached-subset certificate; UNKNOWN never turned into TRUE | A02, A03, A06, A09 |
| **4 — target/horizon** | Move whole-reset target-invariant and real-horizon validation into the common certified branch decision, leaving numeric time estimation in adapters | Native and bridge cannot publish a LOWER reset merely because an outer target intersection is nonempty | A05, A08 |
| **5 — PERMISSIVE** | Reuse existing `TUBE_ACTIVATION` *semantics* with the common certifier for full legal activation-time families; add any missing reached-subset proof for numeric representations | Retain legal no-jump branch; cover UPPER switch times; prove actual LOWER interior-time subset without sampling | A04 |
| **6 — remove redundant orchestration** | Only after parity is demonstrated, simplify old code paths; retain separate numerical integrations where mathematically necessary | Same tests and declared provenance; no implementation fork for a mathematically identical event rule | A02–A12 |

Do not start step 5 by resurrecting the v7.48 `publish_lower_permissive_reach_resets` implementation. Do not start step 3 by transplanting all of `apply_flow_guard` to ODAI; the evidence it assumes may not exist. Reuse **existing** transition policy, source guard, reset and branch/result infrastructure as migration anchors.

## 8. Required cross-producer architectural regressions

Run each situation on the **same mathematical model**, changing the declaration/numerical representation only when its admitted behaviors remain mathematically identical. Use bounded-input inclusions with a **singleton input domain** when testing strict equivalence to ODAE, and separate nondegenerate full-input tests for actual inclusion guarantees. Compare correctness/coverage of actual reachable witnesses and event histories—not exact widths of differing validated outer enclosures.

| Test ID | Mathematical situation | Requested producers / semantics | Required positive and negative checks |
| --- | --- | --- | --- |
| **R01** | Event-free `x'=1` | Autonomous ODAE; explicit-time ODAE with unused clock; fixed singleton-p ODAE; ODAI with singleton input, structured and box; both semantics | Equal physical reachable witness/time and complete provenance, irrespective of representation |
| **R02** | URGENT first contact `x=1/64` | Same producer matrix; UPPER/LOWER; flat/tree | Both guarantee legal first reached reset and time; negative initially inactive/late horizon |
| **R03** | Two blockers ordered/tied | Same producers, nondegenerate ODAI separately | Strict earlier event selected only if proved for LOWER; tie not prioritized; UPPER retains all legal alternatives |
| **R04** | First contact at closed source invariant, or after earlier invariant violation | Same producers; both semantics | Nonstrict invariant equality accepted; earlier violation blocks claimed LOWER jump |
| **R05** | PERMISSIVE guard over an interior time interval, reset `x↦x+2` | Same producer matrix; flat/tree; both semantics | UPPER covers no-jump and all legal interior reset times. LOWER must have an explicitly proved interior-time witness if claimed; do **not** silently promote existing endpoint-only bridge |
| **R06** | Valid target invariant vs invariant excluding the actual reset | Same producers, URGENT and PERMISSIVE, UPPER/LOWER | No invalid LOWER reset; target-binding and real reached-subset proof, not mere outer-set filtering |
| **R07** | IMPACT crossing versus tangency/ambiguous direction | Autonomous ODAE and equivalent singleton-input ODAI first; then nondegenerate inclusion | Same System event definition; UPPER retains possible contacts, LOWER only directional contact proved from valid histories |
| **R08** | Uncertain arrival clock and exact final horizon | Clocked/parameterized ODAE, ODAI; native ODAE on equivalent fixed-time model | No post-horizon branch; no selection of favorable outer arrival time |
| **R09** | Initial guard full/partial/unknown, zero horizon, terminal after reset | All feasible producers/semantics | No false LOWER witness after invariant restriction; terminal result needs no unrelated following-flow certificate |
| **R10** | Resource cap / uncertain numeric certificate | All producer/backends | Hard failure for incomplete UPPER; LOWER unproved or terminated without fabricated final; no false capability promotion |

**Existing test limitations are actionable:** R01/R02/R06/R07 are particularly important because the current clocked-vs-inclusion parity test excludes native ODAE or UPPER crossings, and the target-invariant suite does not test native autonomous C6 directly. R05 is an explicit known asymmetric obligation, not a reason to duplicate the optional-event implementation.

## 9. Validation state and audit boundary

- **Code verified at** `0bd88f3ab6898c99cbd9bf5022e8b776dd64219c`. This audit is documentation-only; no production files, tests, gitlinks, formatting or CI configuration have been modified.
- **v7.55** `01585f7`: all five functional workflows reported success in the inspected action runs.
- **v7.56** `6094d15`: Ubuntu Debug and macOS Debug **test** steps failed; Ubuntu Release and macOS Release inspected succeeded; both observed Coverage jobs failed. More logs are needed to identify the failing test cases. Do **not** claim v7.56 functional acceptance.
- **Documentation commit CI** may still be running. Its result cannot retroactively validate the mathematical change on a different commit.
- **Format** remains deferred as agreed. Existing independent Format workflow failures do not turn mathematical regressions into acceptable behavior.
- **Family accounting unchanged:** 8/8 native validated UPPER complete; 4 ordinary LOWER complete, 4 hybrid LOWER partial. No row promoted by this audit.

### Decision

**Proceed with proof reconciliation and shared implementation of C0–C8**, starting with native source/target LOWER witness soundness and the definition of IMPACT. Do not add further `URGENT`, `IMPACT`, invariant or `PERMISSIVE` special cases to the bridge until the corresponding mathematical proposition, existing native implementation, and transferable evidence have been compared. A separate numerical integrator is allowed; **a separate mathematical event policy is not**.


### v7.56 follow-up — numerical-only proof discipline (30 November 2026)

The symbolic identity certificate introduced by `5fcdf847` has been removed in
`5d037aa`. Effective expressions denote exact functions but general equality
or zero testing is undecidable. `make_formula`/`simplify`/`identical` must
not be treated as a general numerical evolution decision procedure. The
validated first-contact test in `src/hybrid_outer_flow.cpp` once again uses
only enclosures: for a closed source invariant require a certified
`inf(g_event - g_invariant) >= 0`, and for competing flow-blocking
events a certified strict `inf(g_event - g_competitor) > 0`. Failure to
certify either inequality is UNKNOWN, not a proof of impossible contact.
The continuous first-contact mechanism on `main` remains the reference.

**Open regression:** the positive coincident-boundary inclusion case
`lower_first_contact_at_closed_source_invariant_boundary` previously
failed. Removal of symbolic equality does not resolve that numerical
dependency or prove the witness. The correct next step is to audit the
original first-contact/boundary algorithm against the bridge's validated
enclosure evidence and construct a numerical certificate of the *actual
source prefix and reached boundary* without artificially strengthening
tests, choosing a convenient outer subbox, or deciding symbolic equality.
Where the current enclosure cannot prove the property, report
uncertified; never publish an unsound LOWER transition.

**Scope and gate:** symbolic fallback removal is verified by GitHub commit
and source read; no local C++ compilation or exact-SHA functional CI pass
has been established. F5–F8 LOWER remain partial, and the five
functional CI workflows are mandatory before any promotion.


### LOWER uncertified continuation: accepted early stop (30 November 2026)

The inability to prove a flow, first contact, guard or target admissibility
is a valid endpoint of a LOWER computation, not a model exception. Skip only
the unproved step and retain all already reached subsets. Do not equate
`NO_CONTINUATION` / `UNCERTIFIED` with an unreachable state or publish an
unproved final-at-horizon enclosure. UPPER has the different obligation to
cover all legal alternatives. On this branch, the continuous inclusion
initial-guard precheck and post-integration publisher stop instead of
throwing; the discrete hybrid `orbit(LOWER)` no longer requires at least one
horizon terminal. Prior exception-based negative regressions are rewritten
to require an empty `final()` so they continue to reject invented steps.


### Regression triage: tangency and coincident closed invariant (30 November 2026)

* `test_hybrid_inclusion_impacts::tangency_with_structured_and_box_methods_and_both_backends` still expected `std::invalid_argument` after LOWER's conservative early-stop correction. The regression now checks that no horizon-final state is published and that the original source/history is retained, instead of demanding a fatal exception. This does **not** make a tangent impact a certified LOWER reset.
* `test_hybrid_inclusions::lower_first_contact_at_closed_source_invariant_boundary` previously required a LOWER reset for **every** representation, including input-history inclusions with outward enclosures that do not certify nonstrict guard/invariant separation. Keep the positive equation witness and all certificates for any published inclusion resets. For the coincident-boundary test, an uncertified early stop with empty `final()` is allowed in any numerical representation, including clocked/parameterized ODAE; this proves neither that the boundary cannot be reached nor that an arbitrary reset is safe. Strict positive witness regressions with separate numerical certificates remain unchanged. The simultaneous competing-event negative tests remain unchanged.

These are expectation corrections following the LOWER mathematical contract, not evidence that the underlying inclusion algorithms are complete. Preserve a strict distinction between actual reached subsets, numerical inconclusiveness and invalid models. Compile and run the exact-SHA functional regression before acceptance.


### Correction of test targeting: exact closed-boundary section (1 December 2026)

The earlier regression edit in `45069f2` inadvertently relaxed a positive
assertion in `test_lower_certified_first_contact_precedes_later_blockers`,
not the intended `test_lower_first_contact_at_closed_source_invariant_boundary`.
The former strong numerical first-contact witness assertion is restored.
The latter tests a mathematically legal but not always numerically provable
coincident closed invariant/guard: a numerical failure to certify must
produce a normal early-stop LOWER orbit with no `final()` claim. If a
jump **is** published, all its original event, target, time and physical
parameter assertions are retained. The separate positive tests with strictly
ordered blockers and later source invariants remain strict. No symbolic
identity test, altered model, or fictitious LOWER jump is introduced.

### Retraction of premature shared closed-guard activation change (1 December 2026)

The `806e16e` edit from `inf(g)>0` to `inf(g)>=0` in the
shared `classify_source_guard` was **not a behavior-preserving refactor**.
It changed both continuous-hybrid source activation and discrete tick
predicates. The exact-SHA functional regressions include unexpected
LOWER terminal branches and loss of previously required source constraints
in `test_hybrid_constant_parameters`, `test_hybrid_discrete_time_evolver`,
`test_hybrid_discrete_time_predicate_evaluator` and
`test_hybrid_inclusions`. Restoring this classifier and the modified
regressions to the last five-workflow-green `2930d7c` version is mandatory.

**Algorithm / implementation distinction:** A closed constraint
`g>=0` can include a zero boundary mathematically, but this alone
does not justify changing a generic `FULL_SOURCE` *branch-admission*
certificate. In particular, URGENT blocking/progression complements,
LOWER witness provenance, source constraints, invariant-valid source
restriction, competing events and horizon acceptance must be considered
together. The existing strict interval positivity test is a deliberately
conservative sufficient condition for the current shared classifier.
An UNKNOWN result at the boundary is permitted in LOWER and must not
be promoted to a branch merely because interval arithmetic bounds
one indicator nonnegatively. No general effective-expression identity
or zero decision is available.

**Next proof obligation:** If a stronger nonstrict boundary certificate
is needed, specify first exactly which mathematical predicate and source
history it proves, compare with the numerical algorithm on `main`, and
share only the resulting valid *evidence* and condition across equivalent
consumers. A local improvement to one guard must not weaken an unrelated
discrete complement, permitted progression, or source witness. Keep the
original positive and negative tests; do not make a regression pass by
editing its physical model or expectations. Five functional CI workflows
must pass on the final exact SHA before acceptance.


### A01 extraction deduplication: shared event model / native evidence adapter (1 December 2026)

**Mathematical criterion:** An event's kind, original guard/invariant,
source argument order, reset, target and constant-parameter binding come
from the declared hybrid automaton. They do not depend on the ODAE/ODAI
integration representation. A Lie derivative is *additional numerical
geometry evidence* available for autonomous single-valued ODAE, not a
second interpretation of the model.

**Implementation:** `_extract_transitions` now calls the existing
`outer_flow_transitions` for the one common source/target description.
It attaches the original `lie_derivative` evidence only for autonomous
ODAE. It preserves the pre-existing native `PROGRESS`
`invariant_function` adapter verbatim rather than silently switching
to the clocked `guard_function` convention. This difference is **open**
for A01/A02; it requires dedicated original-system/trajectory tests and
must not be treated as demonstrated semantic equivalence.

**Regression:** The new
`test_native_event_description_reuses_shared_extraction` compares
INVARIANT, URGENT, PERMISSIVE and IMPACT event metadata against the
common extractor, including active-side numerical ranges, target
and physical-parameter bindings, and checks that native analytic
derivative evidence remains present. Existing original-main geometry,
LOWER uncertainty, UPPER coverage and the native/clocked/ODAI tests
remain unweakened. This is a *source-extraction refactor only*;
first-contact, timing, event order and reset publication algorithms
are unchanged. Run all five functional CI workflows at exact commit
SHA before declaring acceptance or marking A01 fully closed.


### A01 regression: PROGRESS predicate must be selected before lookup (1 December 2026)

The A01 event-description refactor initially selected `guard_function` for
a PROGRESS event in `outer_flow_transitions` and only later replaced it
with `invariant_function` in the autonomous ODAE adapter. This does **not**
preserve the original algorithm: the established `ProgressAutomaton`
adapter in `test_hybrid_continuous_time_evolver::invariants_and_curvature`
exposes a declared invariant as PROGRESS, and has **no guard function**
for that event. Reading it before replacement triggers a container
assertion and runtime exception.

The shared extractor now takes an explicit numerical-provider adapter
`HybridProgressIndicatorSource`. The original autonomous geometric
algorithm uses `INVARIANT` and the other outer-flow producers use `GUARD`
for PROGRESS. The chosen source is fetched exactly once. No logical
predicate, event priority, reset or numerical crossing criterion was changed.

**Warnings at final time:** The former `ARIADNE_WARN` in the continuous
step triggered even when `starting_set.time_range().lower_bound() >=
final_time` held by equality (a valid closed-horizon stop). The jumped-set
case already used strict `>` but can occur for a fully pruned, past-horizon
branch. Both now retain `PAST_HORIZON` without unqualified warnings;
verbose logging still distinguishes an already-past jumped state from an
ordinary horizon stop. Unexpected model/time errors must continue to be
diagnosed elsewhere and must not silently become UPPER omissions.

**Regression:** The new `test_native_progress_invariant_adapter_preserves_main`
reproduces the invariant-backed PROGRESS adapter. The original
`invariants_and_curvature` positive/negative tests and all other original
tests remain unchanged; no diagnostic test is weakened. Exact-SHA functional
CI is required before accepting this repair.


### R01/R02: native/clocked equivalence test before certifier consolidation (1 December 2026)

Exact-SHA baseline `c1790b6` passes Ubuntu, macOS, Windows, Coverage and Sanitizers.
Added `test_native_and_clocked_first_contact_prefix_parity` to hold fixed the
**same mathematical model** `x'=1` across native autonomous ODAE and an ODAE
that declares but does not use a time argument. With both flat/tree backends
and both UPPER/LOWER semantics, it demands a positive reached state at the
closed horizon under an inactive source invariant, and a positive first
URGENT contact `x=1/64` with reset `x'=x+2` and real time `t=1/64`.
Every published LOWER forced-jump branch must have the recorded event and
correct reset/time witness. An extra spurious UPPER alternative is permitted.

This test is **not** an implementation of the common A02/A03 certifier and
must not be mistaken for proof of equivalence of arbitrary enclosures or
integrator capabilities. Existing clocked ODAE/ODAI parity, nonsingleton-input
cases, strict competitor tests, invariant-boundary cases and original-main
geometric tests remain unchanged. The singleton-input ODAI and parameterized
cases requested by R01/R02 remain to be added after this simplest exact-model
comparison passes CI. Do not weaken existing positive requirements to make
this regression pass: isolate numerical capability differences explicitly.


### R01/R02: input-singleton parity extension (1 December 2026)

The native/clocked R01/R02 positive regression now runs four equivalent
physical producers for `x'=1`: autonomous and clocked ODAE; autonomous
and clocked ODAI with `x'=1+u` and the complete singleton input domain
`0<=u<=0`. It retains both UPPER/LOWER semantics, flat/tree backends,
invariant-valid continuous prefix, URGENT first contact, physical state,
absolute contact time and recorded event. No sampled input, symbolic
equality test, or outer-set restriction is promoted into a LOWER proof.

This is a numerical cross-producer regression, **not** a new first-contact
certifier, not proof that all enclosures have identical widths and not
closure of A02/A03. The nondegenerate-input scenarios remain in the
original inclusion tests. Validate the exact SHA on all functional CI
workflows before calling this parity case accepted.


### A02/A03 — shared sufficient invariant and inactive-blocker evidence (2 December 2026)

**Baseline:** exact SHA `7dc9945` is green on Ubuntu, macOS, Windows,
Coverage and Sanitizers. The new
`test_explicit_time_dynamics_against_autonomous_clock_state` compares
`x'=1+t` with `x'=1+z, z'=1`, including both singleton-input ODAI
variants, both semantics and backends. It checks the analytic prefix
`x(1/32)=65/2048` and the time-triggered reset `x=2+129/8192`
at `t=1/64`. The older unused-clock test checks routing rather
than nonautonomous dynamics.

**Mathematical criterion / numerical implementation:** an invariant on an
entire reached enclosure is sufficiently certified by a validated
nonpositive upper bound, whether at source admission, over a continuous
prefix, at a competitor exclusion check or after a reset. A mandatory
flow blocker uses the existing strict negative bound, and PERMISSIVE
does not block flow. These are sufficient tests, not complete decision
procedures, and do not replace first-entry or geometric maximum evidence.

**Code:** move the existing `lower_flow_predicate_certified` implementation
unchanged to `hybrid_transition_handlers`. Reuse it for whole-tube
competitor exclusion, with the original strict/nonstrict separation
fallback unchanged. Share the invariant conjunction through
`lower_location_invariants_certified` at guarded clocked/inclusion
source admission and outer-flow reset-target validation. The native
main-derived first-entry, curvature, guard-restriction and timing
algorithms are unchanged; the native path's distinct source admission
and target witness proof obligations remain open. No broader promotion
of LOWER or change to UPPER is intended.

**Tests:** `test_shared_lower_invariant_and_blocker_certificates` checks
strict versus closed numerical boundary certificates, valid, violated and
inconclusive invariant ranges, conjunctions, and that non-invariant guards
do not enter the location-invariant conjunction. Existing positive and
negative tests remain unchanged. No general effective-expression identity
decision is introduced. This is a limited consolidation of equivalent
sufficient evidence, not closure of A02/A03/A05, or of any hybrid LOWER
family. Exact-SHA functional CI is required.


### A05/R06 — target validity before LOWER reset publication (2 December 2026)

Baseline `1444d14` passed Ubuntu, macOS, Windows, Coverage and Sanitizers.
Original `main/src/hybrid_evolver.cpp::_apply_evolution_step` applied a
geometric event restriction and reset, then published a successor. It did
not independently prove target invariant validity before publication;
the later starting-event phase applies necessary invariant intersections.
For LOWER a nonempty outward intersection does not establish survival
of the reached subset. The outer-flow certified-crossing and permissive
endpoint paths already use a sufficient whole-reset image test.

Reuse that same `lower_target_invariants_certified` test before publishing
native geometric resets and immediate resets in every continuous-hybrid
producer. It is still the identical sufficient closed invariant proof
from `lower_location_invariants_certified`, not a new event algorithm.
The target helper now extracts only INVARIANT predicates, sharing source
event description and argument-layout extraction with the existing
transition extractor, avoiding unrelated target guard/PROGRESS lookups.
No change to the original crossing geometry, blocker ordering, integrators
or UPPER candidate publication. An uncertified target simply prevents
that LOWER reset; mandatory source guards retain their blocking policy.
This does not certify the source candidate's actual reachability,
horizon or invariant-valid prefix by itself.

The new R06 regression `test_lower_reset_target_invariant_across_producers`
uses genuine nonautonomous x'=1+t and its autonomous clock-state
realization, with singleton ODAI variants, flat/tree, initial URGENT and
PERMISSIVE resets, and a delayed URGENT contact. The reset x=2 is valid
under x<=3+t and impossible under x<=1+t within the horizon. Positive
cases require the actual event/time/state witness, and negative cases
reject all target reach/intermediate/final publications. Existing tests
remain unchanged. This advances A05; A02/A03 source-prefix and geometric
witness admission, nontrivial partial source restrictions, horizon and
full-family LOWER closure remain separate open proof obligations.
Exact-SHA functional CI is required.


### A06/C0 — common initial-mode admission before LOWER publication (2 December 2026)

Baseline `83371f4` passed Ubuntu, macOS, Windows, Coverage and Sanitizers.
Original `main/src/hybrid_evolver.cpp::_process_starting_events` restricts
the source by invariants before examining immediate transitions. A
nonempty outward restriction is not, in general, a proof that a known
actually reached subset survives. The later clocked/inclusion
`safely_flowable` gate certified invariants only for uninterrupted flow;
it did not govern immediate clocked equation resets or terminal source
publication. Inclusion had a further precheck, duplicating the invariant
obligation.

Move the already established sufficient whole-location invariant proof
to `_process_jumped_set`, after empty/past-horizon rejection and before
zero-time, event-count, terminating-event or immediate-reset publication,
for all continuous LOWER producers. An uncertified invariant causes
`NO_CONTINUATION`, not an exception or an impossible-source verdict.
Remove the duplicated invariant check from the inclusion continuation
precheck and clocked flow gate; keep all existing initial blocker,
activation, IMPACT, reset, geometric crossing and UPPER rules. In
particular, termination needs no extra continuation proof, but does need
a legal source state. The original source certificate is a sufficient
numerical witness-preservation condition, not a general necessary
condition: a partially admissible exact initial set can have a real
legal subset even when the whole-source test fails. Recovering such
cases requires a separate actual-subset existence/provenance proof,
not intersection of an arbitrary outward approximation. The new
gate deliberately does not claim that recovery or general A06 closure.

The regression `test_lower_initial_invariant_admission_across_producers`
uses x'=1+t and its autonomous clock realization, including singleton
ODAI, both backends, legal and certainly illegal point sources, zero
horizon, zero jump budget, immediate URGENT reset and uninterrupted
positive-time flow. Invalid sources must not publish reached, intermediate
or final states; positive cases retain exact analytic state/time and
event history checks. No previous test expectation is relaxed. Exact-SHA
functional CI is required; native source-prefix and first-contact
existence, actual-subset feasibility and horizon correlation remain
separate open obligations.


### Cross-family correctness and reuse audit checkpoint (2 December 2026)

**Binding clarification (2 December 2026):** LOWER completion requires
correctness of published witness-bearing results, safe abstention when
evidence is insufficient, preservation of the original continuous hybrid
ODAE capabilities except for proved correctness fixes, and reuse of the
existing algorithms for mathematically equivalent obligations. Stronger
certification methods in general are deferred. A safe uncertified stop
does not by itself constitute missing LOWER support. In particular no
requirement to resolve every tangent/partial guard or reach every horizon
is introduced. Keep the original positive/negative tests and UPPER coverage.

Baseline `62b6eaf` passed Ubuntu, macOS, Windows, Coverage and Sanitizers.
This checkpoint supersedes obsolete candidate-status descriptions above;
it does not assert closure of an unaudited family.

| Obligation | Existing implementation / lineage | Finding and disposition |
| --- | --- | --- |
| M02/K01: ordinary numerical images | Continuous integration adapters and discrete `Enclosure::apply_discrete_time_map_step`; hybrid map/reset reuses Enclosure operations | Preserve: distinct real-time integration and integer maps are necessary; no LOWER-specific image kernel. |
| M07: no arbitrary LOWER subdivision | Native continuous main size-limit policy, ordinary continuous initial dispatch, ordinary discrete radius policy | Preserve: LOWER retains unsplit source or stops. |
| K02/K03: source predicate classification/restriction | `classify_source_guard`, `restrict_source_guard`, original main initial-event phase | Already shared across hybrid time domains. Do not duplicate or change strict positivity/closed restriction. |
| K02/K06: source predicate admission | Continuous `permits_initial_reset`; discrete planner previously enumerated possible branches then LOWER filtered | Consolidate the existing continuous decision in `permits_source_guard`. Explicit semantics in the existing tick planner; no UPPER plan or fan-out in LOWER. |
| K03/K05: selected branch image | Discrete executor restricted every UPPER alternative; LOWER `restricted_lower_image` executed full fan-out again | Move existing restriction into `HybridDiscreteTimeStepImage::apply_restricted`; both consumers apply the same selected-branch operation, no duplicate execution. |
| K10: integer progression | URGENT complement and conjunction of discrete progression invariants | Preserve: unlike a real-time first-contact problem, predicates hold at the pre-tick state and reset consumes one tick. |
| K04/K11: discrete physical-fiber fallback | `certified_lower_branches`, `full_input_witness_fiber` | Existing discrete-specific method, not present as such in original continuous initial-reset policy. Still requires induction connecting the selected physical coordinates and full input fiber to actual earlier legal histories, not just feasibility in an outer restriction. Do not add a new witness method or declare this proved by green tests. |
| K05/K08: continuous source/target invariants | `lower_location_invariants_certified`, `lower_target_invariants_certified` | A05/A06 now CI-green; sufficient whole-source/image checks shared. Stronger subset existence tests deferred. |
| K07/K08/K09: native vs clocked/inclusion legal prefix/contact | `apply_flow_guard`, `make_jump_candidate`, `publish_lower_certified_step` | A02/A03/A04 still open: native necessary restrictions and nonempty-possible candidates alone are not a proof of actual activation. Compare original geometry and its evidence against actual publication points, do not replace with a weaker tube test merely for uniformity. |
| K12: terminal provenance | Continuous work-item phases and time maps; discrete index and terminal kind | Integer index versus correlated absolute real time genuinely differ. Retain safe UNCERTIFIED stop and do not label it HORIZON. Check native time clipping of jump candidates and ordinary empty symbolic-source convention before closure. |

The discrete correction is an adaptation of the current continuous
initial-event algorithm, not another event policy. The existing
`classify_source_guard` already supplies common numerical evidence.
Move the admission condition from `permits_initial_reset` into that
module and reuse it for both branches and the discrete progression
conjunction. LOWER calls the planner with LOWER directly, including its
pre-existing fiber fallback. The latter is retained pending its
provenance audit; the additional compatibility check preserves the
original rule that a selected fiber branch cannot contradict a
whole-source predicate. No new witness construction is introduced.

The existing planner regressions now test direct LOWER admission of
URGENT complements, PERMISSIVE alternatives and uncertain progression.
The correlated-auxiliary executor regression checks the same selected
restricted image used by UPPER fan-out and LOWER. All previous positive
and negative tests remain unchanged. Exact-SHA functional CI is required.
The ordinary-source nonemptiness precondition and treatment of empty
symbolic enclosures must remain consistent across families; no extra
general feasibility oracle is required. Do not upgrade the family counts
until the remaining publication/provenance checks are resolved.


### Discrete hybrid common worklist and publication (2 December 2026)

The post-admission audit found that the UPPER scheduler and LOWER
`explore_lower` duplicated initial equation/inclusion binding, auxiliary
checks, exact index admission, breadth-first parent-index worklist,
node budget and reach/intermediate/final projection. These are identical
structural obligations, just as the continuous hybrid work-item/backend
machinery is shared by both semantics. Extract the existing discrete
traversal and projection into the private
`hybrid_discrete_time_traversal.hpp`, retaining both public typed
exploration interfaces. UPPER uses its existing certified step executor;
LOWER passes only independently certified alternatives and applies the
same map/reset kernels. No LOWER call to the UPPER scheduler or executor
is introduced. BLOCKED and UNCERTIFIED remain distinct leaf outcomes;
neither is a horizon result. Keep the existing initial-source admission
convention and original numerical branch policy unchanged. The integer
worklist has one index increment per successor, unlike the continuous
starting-event and real-time integration phases; no new numerical
algorithm or alternative witness policy is needed.

Extend the existing resumed-index and node-budget regression to compare
both typed trees' indices, parent references, state images and orbit
counts for the same event-free equation. Both semantics must reject an
exhausted hard node budget. Keep all existing tests.

The v7.40 physical-fiber fallback is not a counterpart of a new required
continuous numerical method. Its original journal explicitly makes the
induction conditional on a faithful parameterization of actual source
histories. Parameter coordinate kinds, a feasible outer midpoint and
constraint satisfaction alone do not prove this correspondence for an
arbitrary witness-bearing outer enclosure. That provenance obligation
remains open; this structural refactor neither strengthens nor validates
the fallback. Stronger general LOWER certification is deferred under the
binding 2 December priority. Exact-SHA CI is required; the preceding
`8ca42da` was green on Ubuntu and macOS with three workflows still running.


### Physical-fiber provenance: preserve the existing witness (2 December 2026)

**Baseline:** `4c74146` passed Ubuntu, macOS, Windows, Coverage and
Sanitizers. This correction does not introduce another certification
algorithm, dynamics, subdivision, feasibility oracle, or event policy.

The original continuous hybrid ODAE implementation on main
(`a32d9be`, `src/hybrid_evolver.cpp`) propagates correlated enclosure maps,
classifies flow crossings and attaches parameter constraints; it has no
repeated midpoint-based branch admission. The current common whole-source
admission preserves any reachable witness without selecting parameter
coordinates. A physical-fiber fallback is not required by the canonical
LOWER contract. Its additional positive discrete regressions are justified
only when the physical chart faithfully represents actual histories.

The v7.39/v7.40 proof says the physical point is carried unchanged.
However, `full_input_witness_fiber` used the midpoint of
`reduced_domain()` at each call and also used its contracted INPUT
intervals. Discrete map and reset composition preserve the original
parameter domain; constraint reduction changes only the reduced hull.
In the usual uninterrupted traversal, classification works on copies
and reduction of the published enclosure is not systematic. A caller
can explicitly reduce a returned enclosure before resuming, so the
reduced midpoint cannot serve as a persistent witness identity.

Consider the exact initial box x in [-4,4], identity tick map, urgent
guard g=(x-1)^2*(x-4)^2*(x-1/2)>=0, and a permissive guard x>=3/4
with progression invariant x>=-2. At x=0 the progression is strictly
certified. The legal progression histories satisfy -2<=x<1/2.
The existing closed pre-state restriction also retains x=1 and x=4,
where the urgent guard is zero. Its exact interval hull is [-2,4].
Recentring on x=1 could admit the permissive reset after an illegal
progression history, despite the closed constraints being satisfied.
Even if numerical evidence at the isolated boundary is indeterminate,
the original x=0 witness is still available and should not be lost
merely because the outer hull was contracted.

**Small correction to the existing mechanism:** define the candidate
fiber from the unchanged `parameter_domain()`, not the reduced hull.
The same physical midpoint is therefore used in successive maps and
resets, including after a reduction of the same chart. Each INPUT
coordinate retains its original interval, not a contracted substitute.
Keep the existing nonempty fiber, reduced-domain containment, complete
constraint and shared predicate checks. If the original fiber no longer
passes them, abstain; do not choose a different point or input subbox.
Keep the existing whole-source admission, unrestricted certain images,
closed restricted images, UPPER behavior and common traversal.

For a faithfully parameterized initial source, consider the fixed
physical p0 with all original input coordinates. The existing constraint
check proves feasibility of this fiber at the initial chart; a whole-source
branch is legal for every represented reachable history; a fiber branch
uses strictly certified predicates on the same p0 and complete input
history. The existing map/reset transports those histories pointwise and
appends fresh independent full input boxes when required. Inductively,
the published outer image contains the legal p0 continuation, and
contraction cannot replace that p0 by an unrelated point. The same
argument applies to a resumed enclosure from that chart under this
invariant. This is a repair to the stated induction, not a proof that
arbitrary input enclosures or charts from other producers have that
provenance. Coordinate-kind tags alone do not prove the initial
correspondence; the remaining arbitrary-source/resume obligation must
still be audited. Do not mark K04/K11 or F5/F6 complete on this basis.

Add `test_lower_resume_preserves_physical_witness` with the above exact
model, explicit contraction, uninterrupted versus resumed positive
progression, exclusion of the impossible late reset, and retention of
the possible UPPER reset. All original tests and dynamics are unchanged.
No local compilation or execution is available in this connector-only
checkpoint. Acceptance requires the five functional workflows on the
exact new SHA; the LOWER matrix is unchanged.


### Withdraw the discrete physical-fiber fallback: arbitrary-source provenance (2 December 2026)

**Baseline:** `b077998` passed all five functional workflows. Its
stable-domain midpoint repair is correct for a faithfully transported
physical chart but does not establish that premise at the public API.

The public initial type is `HybridEnclosure`, not a certified
parameterization of actual histories. Its generic `Enclosure(domain,
state_function, ...)` constructor marks all coordinates INITIAL even
for an arbitrary validated map. The same object type is returned by
UPPER and LOWER and may be reduced, restricted, composed, or supplied
to a later call. Neither coordinate kind nor satisfied constraints
prove that any particular physical fiber corresponds to an actual
reachable history. The caller's nonempty-source assumption supplies a
witness somewhere in the outer enclosure, not at every parameter.

The preceding isolated-boundary example gives a concrete API
counterexample even without midpoint recentering. Start an exact
UPPER run with x in [-2,4], the identity tick, urgent
g=(x-1)^2*(x-4)^2*(x-1/2)>=0 and permissive x>=3/4 with progression
invariant x>=-2. At index one the legal progression histories are
[-2,1/2), but the closed UPPER progression candidate also retains
isolated x=1 and x=4. Its original domain midpoint is x=1 and all
closed constraints can hold there. Certifying the optional reset on
that fiber would publish an impossible second-tick event, although
the supplied enclosure contains real legal progression histories.
The same reasoning applies to arbitrary witness-bearing outer charts;
this is not an empty-source issue. A particular numeric contractor
may abstain, but the stated general induction is invalid.

**Decision:** remove the discrete-only physical-fiber fallback rather
than add a provenance flag, new witness checker, selection policy,
or stronger initial admission contract. No such mechanism is required
by the original continuous hybrid ODAE algorithm or the binding
LOWER definition. Retain the already shared guard classifier and tick
planner with LOWER semantics, unchanged map/reset kernels, full input
boxes and the shared traversal/publication. A branch certified on the
entire source is legal for every actual witness represented there.
For a nonempty reached subset S_L of the source, the original
deterministic map/reset (or its full admissible input relation) has a
nonempty legal image S'_L; the validated image E'_L contains S'_L.
Induction establishes the same contract at each published successor,
without independently selecting a child. If no branch is certified,
return UNCERTIFIED, never a horizon result.

This is a soundness correction, not an expectation adjustment to make
CI pass. The former v7.39/v7.40 fiber-only positive LOWER expectations
are intentionally withdrawn under the 2 December binding priority:
safe uncertified stops are allowed and stronger witness methods are
deferred. Preserve all original models and their analytic positive
candidate checks under UPPER, plus explicit LOWER abstention and
whole-source positive LOWER controls with the same original physical
witness and full input boxes (supplied by the test caller, never
chosen by the evolver). Keep the previously accepted whole-source
positive/negative cases, UPPER branch coverage and all continuous
tests. Extend the contraction/resume regression to cover both the
old [-4,4] and the stable-midpoint [-2,4] chart, including the
impossible late reset and the genuine whole-source x=0 continuation.
The source-prefix and target-image algorithms are unchanged.

K04/K11's discrete-specific fiber obligation is disposed of by
withdrawal, not by claiming that the discarded method was proved.
The remaining discrete audit must still check initial-source/empty
symbolic convention, all applicable tick situations, full input
binding and terminal provenance before F5/F6 promotion. The matrix
remains unchanged pending that audit and exact-SHA functional CI.
No local compilation, test execution or formatting was available
for this connector-only change.


### HD01–HD23 audit: shared integer clocks and remaining input-entry obligation (2 December 2026)

**Baseline:** `d15ad52` passed Ubuntu, macOS, Windows, Coverage and
Sanitizers on its exact SHA. The unsupported physical-fiber fallback
is withdrawn; no new witness mechanism is proposed.

**Proved defect (HD01, HD13, HD17, HD19, HD20; M02, M08, M12, K12).**
An equation progression called `Enclosure::apply_discrete_time_map_step`,
which called the reset-oriented `apply_map` and then increased absolute
time only. `apply_map` zeroes the dwell clock. Inclusion progression
already uses `apply_parameterised_fixed_evolve_step`, increasing both
clocks. The mathematical integer step for either progression is
(x,t,d) -> (f(x,u),t+1,d+1), with u absent in an equation. A reset is
(x,t,d) -> (r_e(x,u),t+1,0). In both semantics, the validated state
composition must enclose the image of the same original reached subset
(or all actual states in UPPER); the clock maps must enclose the same
absolute tick and elapsed time since the last reset.

Reuse the inclusion's existing parameterized image kernel for equation
progression after the same validated state composition and original
argument/auxiliary preconditions. Do not change the generic reset
operation, any guard or any model dynamics. The common kernel now
advances both clocks; the original reset path still zeroes dwell time.
This also fixes F1's ordinary discrete clock without a separate method.

Add `test_mixed_mode_dwell_time_and_prestate_index` in the public hybrid
suite: equation -> auxiliary-bearing inclusion -> equation, seven ticks,
urgent decisions at pre-state indices two and five, arrival at three
and six. Check both endpoints of global and dwell time at every tick,
mode, event history, full original input axes, analytic state extremes,
and resume at index four with nonzero dwell. Extend the existing F1
ordinary equation regression to check elapsed time at two ticks.
The old equation kernel necessarily fails the first positive dwell
assertion; the inclusion and reset paths are controls. No previous
architectural expectation is weakened.

**Per-situation ledger.** Status below is source/proof and regression
audit, not a promotion or a claim that the new candidate has passed CI.
Public methods named below belong to
`tests/test_hybrid_discrete_time_evolver.cpp`; direct component suites
are `test_hybrid_discrete_time_step_planner.cpp`,
`test_hybrid_discrete_time_step_image.cpp`,
`test_hybrid_discrete_time_predicate_evaluator.cpp`, and
`test_hybrid_discrete_time_upper_scheduler.cpp`.

| ID | Audited proof, evidence and remaining work |
| --- | --- |
| HD01 | Original equation map on the whole reached subset; event-free equation witness and ordinary discrete regression. Dwell defect corrected, candidate CI pending. |
| HD02 | Original inclusion map with fresh full input domain; event-free inclusion and full-input progression tests. Root-input binding caveat below. |
| HD03 | Existing correlated STATE_INPUTS auxiliary map and shared guard predicate classifier; event-free auxiliary orbit and uniform/uncertain auxiliary-guard tests. Entry independence remains open. |
| HD04 | Shared classifier excludes a guard only after validated emptiness of the closed candidate; negative urgent guard and disabled progression tests. |
| HD05 | Strict whole-source positive guard implies legal reset for any actual witness; forced urgent and permissive tests. |
| HD06 | Shared three-valued admission permits UNKNOWN only in UPPER; LOWER exploration and unproved-branch regressions. |
| HD07 | Planner derives URGENT progression from the guard's complement; direct complement and boundary tests, forced/disabled/unknown urgent public tests. |
| HD08 | Separate PERMISSIVE guard and invariant decisions; optional, forced, blocked and dual alternatives in the public suite. |
| HD09 | Independent enumeration, no priority; competing-event and full-tree regressions. |
| HD10 | Closed pre-state restrictions remain UPPER only; independent fiber/subregion selection withdrawn from LOWER; arbitrary-chart resume counterexample. |
| HD11 | The optional stronger sufficient fiber certificate is intentionally withdrawn for lack of provenance. Whole-source positive controls and negative abstention remain; not a missing correctness case. |
| HD12 | v7.41 caller nonempty-reached-source convention matches F1-F4. The constrained-source test preserves the impossible constraints and checks that symbolic zero/one-tick images are empty; these are not positive witness claims. Document this premise in the public evolver API; no new eager feasibility gate. |
| HD13 | Original reset is applied to the certified pre-state, with destination canonical variable order and supported target binding; direct reset-order, immediate event and mixed-mode public tests. |
| HD14 | Destination input allocated independently after the source reset, only when auxiliary evaluation needs it; direct fresh-arrival input and public inclusion-target tests. |
| HD15 | Original inputs appended at each new tick, older axes retained; fresh-input, carried-history and mixed-mode tests. Entry independence remains open. |
| HD16 | Shared image layout adapters, canonical reset order, source/target auxiliary binding; direct image tests and full competing-auxiliary tree; malformed source/target binding is explicitly rejected. Entry validation caveat below. |
| HD17 | Shared exact absolute index check, zero horizon, restart and node-budget tests. The new mixed-mode regression adds exact dwell-clock continuity after restart. |
| HD18 | Shared traversal distinguishes BLOCKED and UNCERTIFIED from HORIZON; typed exploration and orbit projection tests. |
| HD19 | Shared traversal keeps immutable parent/event/index relations, all certified alternatives and original source; multistep branching and tree/projection tests. New cross-family clock regression pending. |
| HD20 | Tick planner evaluates only the pre-state, not any continuous crossing. New mixed-mode test distinguishes guard becoming true at k from actual reset arrival k+1. |
| HD21 | Not applicable: native discrete model has no between-tick first contact or IMPACT. |
| HD22 | Not applicable: no real-time creep/unwind or interior-time permissive jump in native discrete model. |
| HD23 | Hard node-budget rejection and explicit unsupported representation checks; public budget, rejection and direct component tests. No incomplete UPPER result is labelled complete after budget failure. |

**Remaining entry-contract issue (HD03/HD14/HD15/HD16, K11).**
Both ordinary and hybrid inclusion entry preparation currently check
that an already-bound current INPUT axis is a subset of its declared
box, rather than proving that the current box is the full independent
model input. A native unmodified successor has the required fresh
independent coordinates by construction. A caller-supplied restricted
or correlated auxiliary-bearing enclosure may not; a narrowed axis
can pass the existing check. Determine the intended resume contract
relative to the ordinary F2 entry path, distinguishing a valid UPPER
partition/caller-restricted initial representation from an unproved
LOWER input selection. Do not silently widen the source (which could
change its history/constraints), impose a new feasibility gate, or
introduce another event policy. This is the remaining cross-family
representation audit, not a justification to strengthen guard solvers.
The normative capability counts remain unchanged. No local build,
test run or formatting was performed in this connector-only session;
the new candidate needs all five functional workflows on its exact SHA.


### HD03/HD14/HD15/HD16: distinguish supplied joint sources from new inputs (2 December 2026)

**Baseline:** `9a1690f` is the current branch head; no functional
workflow runs were returned for that SHA during this audit. Its dwell
clock correction is not yet CI-qualified.

The existing F2/F6 current-input checks accept declared-box subdomains.
This is intentional for an already-bound joint state/input source:
UPPER may continue a supplied partition of the joint set, and LOWER
may continue a supplied nonempty reached subset of that same set.
Neither semantics is licensed to manufacture that subset by selecting
a coordinate of an arbitrary outer enclosure. A caller that wants
all model inputs from a state-only seed must supply an unbound seed;
the native preparation code then introduces the full declared box.
An already-bound source's current INPUT axes, state map and constraints
are part of its supplied joint initial condition. Completeness is
relative to that initial condition. The general nonempty reached-subset
premise for positive LOWER statements applies to the joint condition,
not merely its projection onto the state axes. A previous UPPER
candidate is not automatically a valid LOWER source.

For the supplied joint set J_k subset of X_k times U_k, the progression
image is {(f(x,u), k+1): (x,u) in J_k}, using the same original map.
UPPER encloses its full image, and LOWER preserves any actual
nonempty reached subset of J_k. The arrival auxiliary is evaluated
with a new independent full U_(k+1), never by reusing the consumed
input or dropping its correlations. For any native fresh input
allocation, J is constructed as the product with the complete model
box by the existing adjoin_parameters kernel. UPPER subdivisions and
caller constraints may subsequently represent a smaller joint set;
this is not evolver-selected LOWER input sampling. Reset images
likewise bind the destination's new input only after the reset.

An equality check against the declared box would reject legitimate
joint-source partitions and would not by itself prove independence
of arbitrary state/constraint maps. Widening would change the caller's
joint set and its semantics. Keep the existing subset/layout check,
move its duplicate implementation to the private common
`discrete_time_input_binding.hpp`, and document the actual API
contract in both ordinary and hybrid inclusion evolvers. The helper
checks representation compatibility, not reachability provenance.
No model, guard rule, reset, numerical image or new-input allocation
is changed. No new witness selection or feasibility gate is added.

Add `test_ordinary_and_hybrid_joint_input_resume`: same equation
x'=2x+u and auxiliary a=x+u in F2 and event-free F6. Supply the joint
domain x in [0,1], u in [1/4,1/2], with constraint u<=x. Both
semantics must preserve its domain and constraint, the consumed
input correlation and exact analytic witness x'=5/4, and append a
new full independent [-1,1] arrival axis for the auxiliary. The
state and auxiliary function residuals verify the correlation
directly. A malformed prebound [-2,1] input is rejected even at
zero horizon by both families, without silent clipping. Existing
whole-input, reset, subdivision, guard and provenance regressions
are unchanged.

This resolves the representation-policy question in the HD ledger
under the existing caller-supplied joint-source convention. It does
not certify arbitrary caller provenance or introduce stronger
certificates. F5/F6 are candidates for closure after exact-SHA
functional CI and final verification of the full discrete ledger.
Do not promote the normative capability counts yet. No local
compilation, execution or formatting was performed.


### Main-first cleanup: independent initial resets (2 December 2026)

The user clarified that autonomous continuous hybrid ODE/ODAE already
supports both semantics on main. That implementation is the starting
point for all extensions. The task is syntactic adaptation, reuse and
necessary generalization, not designing LOWER anew or making its
certificates more powerful. Retain proved correctness fixes. Require
a mathematical necessity for every added producer-specific algorithm.
F7's autonomous capabilities are inherited, not a feature to implement
from scratch. F8 must reuse the original event algorithm where its
evidence permits it.

**Baseline:** exact SHA `9a1690f` has 18/18 successful functional
GitHub Actions jobs. `478301d` is the published F2/F6 joint-input
refactor; no check runs returned for its exact SHA at the initial
inspection. No family promotion is made yet.

**A01 correction to the historical audit:** current `_extract_transitions`
already delegates the base event/guard/reset extraction to
`outer_flow_transitions` and only attaches the native autonomous
Lie derivative. The PROGRESS indicator source adapter preserves the
original invariant-backed main API. Do not duplicate this extraction
again. Optional geometric evidence is not a new event semantics.

**A06 / HC07, HC08, HC14, HC19, HC25, HC26: demonstrated excess
restriction.** On main at `a32d9be`, `_process_starting_events`
examines each immediate event on the invariant-valid source and
adds blocking conditions only to the flowable set. The current
common per-event guard classifier and reset-target certificate are
the justified LOWER soundness adaptations. The additional ODAI-only
`validate_lower_inclusion_initial_continuation` scanned *all*
events before entering that original loop. In particular a different
unresolved URGENT guard rejected even a whole-source certified
URGENT or PERMISSIVE reset. This veto does not follow from the
original independent immediate-event enumeration.

For a nonempty actual reached subset S of a legal initial source,
if guard e is certified on the entire source, the original
instantaneous reset r_e maps S to nonempty r_e(S), provided the
target invariant is certified. No positive-time flow prefix is
claimed. The original main event enumeration has no priority among
simultaneously available initial URGENT/PERMISSIVE alternatives.
Uncertainty about another guard is not evidence that e is forbidden;
it cannot certify that other reset either. PROGRESS and URGENT
continue to block any uncertified uninterrupted flow. For the exact
regression initial box [-1/8,1/8], even if a model imposed urgent
preemption, the optional reset has the explicit legal witness
x=-1/8 with competing URGENT and PROGRESS inactive. The native
main behavior is the reference here, not a new priority rule.

Delete the whole initial-continuation preflight and retain the
existing whole-source inactivity certificate only for inclusion
flow in the original per-event phase. Preserve the existing
conservative inclusion-only rejection of unresolved initial IMPACT
as an explicit direction-evidence limitation; main does not
process immediate IMPACT, and this patch does not generalize
direction or alter native geometry. The initial-impact check is
still before any result is published. Keep the existing
guarded_clocked_lower flow restriction and invariant/target proofs.
No integration, crossing, timing or reset kernels are changed.

Preserve the exact four negative-test models, both backends and
their guard expressions. For the uncertain URGENT competitor case,
correct the unjustified blanket negative expectation: require
the one independently certified PERMISSIVE reset at time zero
with full image [15/8,17/8], no unresolved urgent reset or flow,
and both possible UPPER resets. Retain all other negative
assertions (uncertain optional guard, uncertified source invariant,
unresolved initial IMPACT). Add cross-producer initial-reset parity
for autonomous equation, explicitly timed equation and singleton
input inclusion, both reset kinds, both backends and both
semantics. No previous model dynamics are changed. This is a
main-lineage correction rather than additional crossing power.

Remaining: the native crossing/timing/guard handlers remain the
reference for structured continuous evidence. Compare their input
contracts with clocked equation and inclusion representations,
preserving rich native geometric cases; do not create an alternate
event engine or replace the original geometry by a universal tube
test. Defer stronger numerical certificates. Functional validation
of the new SHA is mandatory; no local build, tests or formatting
were executed. Keep capability counts unchanged until CI and the
remaining lineage audit are complete.


### Main-first crossing cleanup: keep evidence separate from reset admission (2 December 2026)

Reference main is `a32d9be`: its original `_compute_crossings` obtains
first and second Lie derivatives, implicit crossing/critical times and
maximum geometry on a structured state-only autonomous flow. The
current `analyze_crossings` preserves that algorithm. Clocked equation
integration instead supplies [state, source-clock, physical parameter]
arguments and local duration, and selected inclusion maps may carry
fresh input axes; a box-only inclusion has no differentiable local
flow patch at all. Applying the autonomous implicit solver to those
objects without adapting their argument map would not be a refactor.
Keep the original geometric algorithm unchanged; no new numerical
certificate is introduced, and no existing certificate is strengthened.

The existing whole-tube sign and competing-guard separation check was
embedded in `try_publish_lower_certified_crossings`. Move the exact
predicate to the existing crossing-analysis module as
`certify_tube_first_contact`. It returns evidence only, not a jump or
an event-priority decision. The caller retains the original event-kind
and horizon checks, boundary candidate and publication. This separates
the genuinely different numerical evidence from the original hybrid
reset operation. It does not prove a general IMPACT direction from a
tube or resolve arbitrary inclusion tangencies; the existing behavior
is retained, not broadened.

Move the already-shared transition description, predicate extraction,
invariant filtering and target certificate out of `hybrid_outer_flow`
into the existing `hybrid_transition_handlers` module, where the original
main event handlers live. Keep the existing PROGRESS source adapter and
function names to avoid unrelated churn. Share the actual admitted
reset operation (original reset, followed by the existing LOWER target
certificate) across the native initial and geometric jump paths and
the bridge contact and optional endpoint paths. Preserve each caller's
existing reach/intermediate/transition record timing and metadata.
The endpoint uses the same `permits_initial_reset` classifier/admission
as the original initial-event phase. The UPPER bridge retains its
original possible-candidate reset with no target certificate.
No model, guard expression, numerical map, crossing-time formula,
or acceptance criterion is changed. No new method to select witnesses
or recover UNKNOWN is added.

Regression coverage remains the existing native geometric tests,
cross-producer first-contact and endpoint tests, target-invariant
positive/negative controls and initial-event parity tests. This is
a behavior-preserving refactor; no test expectation is changed.
The original native analysis must still be generalized to clocked
and parameterized structured maps with the correct coordinate and
time bindings before replacing their weaker bridge evidence. ODAI
and box evidence cannot simply be interpreted as unique ODE flow.
The bridge is not yet eliminated. Exact-SHA functional CI is required;
no local compilation, test execution or formatting was available.
No capability promotion is made.


### Generalize the original local flow application before crossing dispatch (2 December 2026)

The original main geometry consumes a state-only local flow with the
last coordinate representing elapsed time. The existing clocked
integration produces a structured local flow with conditioning
coordinates [state, source absolute time, physical parameters] and
elapsed time, but the original reach/evolve handlers take only the
state map. Direct substitution is not dimensionally or semantically
correct. In particular a source clock is not the local duration and
a constant parameter is not a new independent physical state.

Generalize the existing Enclosure bounded reach, elapsed endpoint
and absolute finishing endpoint primitives to accept an explicit
initial numerical argument map over the same original parameter
domain. Keep the two-argument API, implemented with the original
state map. The new overloads do the same validated flow composition
and retain the original parameter domain and clocks. The finishing
time remains the supplied absolute clock, not a local duration.
The existing structured integration adapter already uses
apply_parameterised_full_reach_step for full reach patches, including
inclusion input axes. Reuse that same kernel for the native bounded
reach and preserve its original elapsed-time inequality. The
generalized bounded reach is specifically for local flows starting
at elapsed time zero; nonzero-start subpatches remain handled by
the existing full-reach adapter.

This also fixes a demonstrated bug inherited from main: the
original apply_parameter_reach_step appended a temporal variable
and called apply_map(phi). That reset-oriented primitive explicitly
zeroes the dwell clock. The resulting tube had d'=r instead of
d'=d+r, whereas its endpoint correctly retained the previous dwell.
The shared parameterised full-reach kernel preserves both clocks
and the original constraints. No reset or event decision is
changed.

Add an exact component regression with a nonzero initial dwell
and absolute clock, first on the unchanged autonomous flow and then
on an explicit numerical chart for x'=t+p, y'=0 with a carried
physical parameter. Check state, time, dwell, temporal axis,
parameter binding, rejection by the original duration constraint,
and parity of elapsed and absolute finishing endpoint maps.
The native dwell witness fails under the original reset-based
reach construction. No existing test expectation is relaxed.

This is the first coordinate-level prerequisite for generalizing
main's geometric crossing and timing algorithms, not a replacement
for them. The dispatcher, implicit solver, crossing cases, creep
and clock unwinding have not yet been changed. Next, adapt those
existing consumers of the local state chart to the explicit
numerical argument map, with the original physical guard and reset
layouts. Do not treat arbitrary input-history tubes as unique
ODE flow maps. No capability promotion. No local compile, test or
format run was available; exact-SHA functional CI remains mandatory.


### Main-first equation crossing chart (2 December 2026)

The native autonomous geometry in main computes Lie derivatives,
implicit first-entry times, second derivatives, convex/concave
classification and critical maxima. It must not be replaced by the
tube sign criterion for equations. A clocked numerical equation
already supplies the original physical flow with initial arguments
(x0,t0,p), plus elapsed duration r. Lift that *existing* validated
map algebraically to the numerical chart (x,t,p):
Phi_chart(x0,t0,p,r) = (Phi_x(x0,t0,p,r), t0+r, p).
The corresponding chart field is (f(x,t,p),1,0). Autonomous
parameterized equations and guards ignore the inserted numerical
clock. Thus the original Lie derivative computes
Dg = grad_x(g) f + partial_t(g), with no derivative of a constant
physical parameter. The second derivative uses the same operation.
This is a numerical chart, not a synthetic physical mode or a new
integration; no clock/parameter axis is installed as physical state.

Generalize the existing analyze_crossings routine to accept the
initial numerical argument map over the original enclosure domain.
Keep its original autonomous entry point as delegation with x(s).
The critical-time query composes the chart at the same certified
elapsed time, retaining the original constraints in the constrained
image bound and original reduced domain in the correlated guard
range. Critical/entry times are functions of the initial chart, not
of a resampled source. The original solver, sign/convexity tests,
15/16 reduction factor and certificate types remain. No new crossing
strategy, tolerances or event-priority rule is introduced.

Add an exact component regression with x'=t+p, y'=0, explicit
absolute t0=2 and p in [1/4,1/2]. Check the lifted physical flow,
clock, constant p, first and second Lie derivatives and the
ignored-clock parameter-only guard. Use the original implicit
solver to compute r=p for g=t-2-p, and exclude a concave guard
whose certified maximum is strictly negative. The physical
enclosure state dimension is unchanged.

This is the next shared-algorithm prerequisite, not a dispatcher
change. The normalized physical local flow from the integration
adapter still needs wiring to this chart, then the original
timing (including creep and unwind) and guard/jump consumers
must use the same chart for evidence and the physical projection
for published state/reset images. Do not send the lifted chart as
a physical reset state or interpret arbitrary inclusion maps as a
unique equation flow. The clocked equation bridge remains until
those consumers are adapted and tested.

CI at this checkpoint: de591d7 had 15/18 successful individual
functional jobs and three in progress. The connector returned
no check runs for 478301d, 76da5ab or 0b3c4a4 in this inspection.
No local compilation, test execution or formatting was performed.
Do not promote capability counts until exact-SHA functional CI.


### Main-first timing on the equation numerical chart (2 December 2026)

The native timing algorithm already selects the temporal horizon,
guard-dependent creep, and clock unwinding. Generalize its
representation, not its policy. The original autonomous entry point
delegates with its state chart, original field, and guards. The new
entry point receives the lifted chart flow/field/guards from the
preceding crossing refactor, the original physical flow, and the
correlated initial numerical argument map. The original partial
crossing query uses the physical endpoint and the original transition
argument layout; the implicit creep equation and its Lie derivative
use the lifted chart. No synthetic physical state, extra integration,
or new event admission is introduced.

The spatial timing factor uses the certified full initial chart domain
(the same domain already used by the creep solver). The original
separate scheduling-clock argument in the spacetime timing formula
is retained, and composed with the actual source clock map. In a
clocked chart this is a repeated numerical argument, not an
independent enclosure variable: both refer to the same t(s). The
duration and finishing maps retain their original parameter domain.
Preserve the original step kinds, finishing kinds, creep alpha,
15/16 maximum, crossing retirement on successful solve only, and
clock-unwind formula. Remove the unused endpoint computation in
apply_guard_creep; the actual endpoint test remains in needs_guard_creep.

Extend the component suite with an analytic clocked physical flow
x'=t+p, y'=0, correlated t0=2+x0, p in [1/4,1/2]. Verify the exact
horizon duration/finishing maps, original no-crossing unwinding to
min(t0)+h, and the original creep decision on a partial URGENT crossing
g=t-p-2.625. Check that the duration is positive and shorter than h,
the absolute clock is the source clock plus duration, and the physical
state space and source parameter domain are not modified. No existing
test expectation or solver setting is changed.

The clocked equation dispatcher is not switched yet: native flow
guard and jump candidate handlers must consume the same chart
certificates and physical projection before end-to-end migration.
No capability promotion. The de591d7 functional check list now
reports 18/18 successful jobs; no check runs were returned for
478301d, 76da5ab, 0b3c4a4 or 6a10c1a on this inspection. The
candidate is not locally compiled, tested or formatted.


### Main-first transition handlers on the equation numerical chart (2 December 2026)

The native handlers use the same flow and guard maps for geometric
evidence and physical state images only because the original chart
has no clock or constant-parameter coordinates. Retain the original
HybridGuardContext and handler selection. An optional borrowed
HybridEquationGuardChart carries the physical flow projection and
the correlated initial numerical arguments. The ordinary null chart
retains the original autonomous state-only inputs. This is data for
the existing handlers, not an independent event engine.

First-entry bounds, two-sample constraints and concave-maximum
restrictions compose crossing times and lifted guards with the
actual numerical chart. Guard-side, source activation and boundary
restrictions use the original transition and its physical argument
layout. The original tube/first-entry candidate construction applies
the physical flow through the generalized enclosure primitives, so
clock and parameter chart components never become physical state.
Directed entry and IMPACT evaluate the original Lie derivative on the
lifted chart, with the matching STATE_TIME[_PARAMETERS] binding on
the actual candidate. Preserve the autonomous impact range query;
the clocked query uses the existing correlated range_of operation.
No new crossing geometry, solver, event admission or reset policy
is introduced.

Extend the existing analytic clocked crossing regression: use the
same computed first-entry certificate for URGENT, PERMISSIVE and
IMPACT under both semantics. Check the physical state and absolute
time at entry, first-contact flow bounds on pre/post-contact
witnesses, optional activation after entry, and the negative
direction control. The explicitly timed guard has zero state
gradient but total derivative +1; the reversed guard has total
derivative -1. No previous test expectation changes.

This completes the component-level chart adaptation, but the
dispatcher and _apply_evolution_step still need integration:
normalize the local physical patch, compute active events with its
actual guard layouts, and pass the same chart to native timing,
endpoint handling and publication. Preserve the separate full
endpoint certificate when appropriate. Keep the inclusion bridge
until its genuinely different numerical evidence is accounted for.
No capability promotion.

Validation blocker: at this checkpoint, GitHub returns the five
successful functional workflows for de591d7 but no runs/checks for
the current head 32f0a38 or its later unvalidated ancestors. No
local compilation, test execution or formatting was possible.
Exact-SHA validation is mandatory before considering this
migration complete. Do not interpret absence of checks as success.


### First dispatcher migration: structured equation geometry (2 December 2026)

At `4f7e327` the exact-SHA functional check list finally returned
18 jobs: 7 successful, 11 still running, no failures observed.
Do not promote families before the final head is fully validated.

Connect the previously generalized crossing, timing and transition
handlers to the original equation dispatch. Normalize the existing
integrator's reach axis with the same local_reach adapter used by
ordinary integration; reject incompatible chart dimensions, missing
independent endpoints and incomplete local intervals. Retain the
stronger original autonomous integration-domain and layout checks.
Both equation producers use one active-event iteration, one
crossing algorithm, one timing algorithm, and one publication
implementation. Physical reach and endpoint images use the
original model state projection, the same initial argument map
and the existing independent full endpoint certificate in UPPER.
The original native virtual entry points remain available.

Remove the separate _evolve_outer_equation function. Migrate
clocked/parameterized UPPER and event-free exact-time LOWER to
the common geometry. **Do not yet switch eventful or uncertain-time
clocked LOWER.** The previous tube bridge deliberately abstains
for simultaneous mandatory contact and some uncertain arrival
horizons, whereas the original geometry admits constrained
candidates using different evidence. Existing explicit negative
tests document that difference. Reuse the current lower bridge
temporarily at the shared numerical dispatch, with unchanged
integration limit and admission. No new witness method or
producer-specific crossing rule is added. Reconcile those
remaining LOWER obligations with main before withdrawing the
compatibility gate; do not make a blanket expectation change.
Inclusions remain unchanged.

Add an end-to-end UPPER regression for the autonomous parameterized
and explicitly timed parameterized equation, both backends. For
x'=1, p in [1/64,3/128], first entry x=p or t=p, and reset x+2,
require the correlated implicit first-entry map t=p and x=p+2
on the original parameter domain, without an extra temporal
axis. The old outer guard intersection does not establish that
map. All existing test models and expectations remain intact.
No local build, formatting or test execution was available.


Candidate review before publication: the exact-SHA check list of
4f7e327 now reports 15/18 successes and three in progress, no
observed failures. The new active-event adapter originally chose
STATE_TIME[_PARAMETERS] from the enclosure's persistent named
parameter binding. That is incorrect when a timed parameter-free
mode preserves an unused binding from an earlier mode. The current
chart dimension determines whether its guard has parameter arguments;
the physical binding must nevertheless survive the mode change.
Correct the adapter and add an end-to-end three-mode UPPER regression
with the same parameter carried through a timed parameter-free
mode, then used again in a parameterized target. Require the exact
two-event history and correlated final state x=p+6 at t=1/16, for
both flat and tree backends. No existing expectations are relaxed.
The lower-bridge compatibility gate remains temporarily unchanged.


### Exact-time LOWER with inactive events (2 December 2026)

The first safe reduction of the clocked LOWER bridge is an exact-time
source whose complete numerical step has no possible active events.
Reuse main's active-event analysis on the normalized equation chart:
the empty active set excludes every guard activation on the actual
source tube. In addition, keep the existing bridge's whole-tube
`lower_flow_step_certified` test (including closed invariants).
Consequently every actual incoming witness has an uninterrupted legal
continuation; no guard or time restriction selects a favourable
subset. An excluded PERMISSIVE guard has no optional reset to publish.

Use the original timing and publication in this case, retaining the
bridge's step-size limit and the independent full-step endpoint
certificate for clocked LOWER when there are no crossings. The
event-free exact-time path can use the same endpoint. An active or
unresolved event, even PERMISSIVE, still uses the existing bridge.
Uncertain source time still enters the bridge before geometry;
simultaneous events, first-contact admission, optional reset times,
and uncertain-horizon obligations are not resolved by this change.
Inclusions and all existing test expectations remain unchanged.

Add an analytic correlated-flow regression for parameterized and
explicitly timed parameterized ODAE, with strictly inactive
INVARIANT, PROGRESS, URGENT, IMPACT and PERMISSIVE conditions.
Verify both semantics and backends, short and full-step horizons,
the original physical parameter, exact solution x=p*t or
x=p*t+t^2/2, final absolute clock, dwell clock and empty event
history. No capability promotion.

The integration dependency now points to merged main 4a94a62
(commit 976467d in evolution); its Git tree is identical to 406a50d.
At this inspection 1738d41 had successful Ubuntu and macOS workflows,
with the remaining workflows pending. No local build, test execution
or formatting was performed; exact-SHA functional CI is required.


### Remove the equation LOWER compatibility dispatcher (2 December 2026)

The binding reference is main's existing geometric algorithm, not the
temporary whole-tube bridge. Remove the equation-only LOWER step limit,
bridge callback and event/uncertain-time dispatch. All equation variants
now use the original active-event, crossing, timing, guard, reset and
publication sequence in both semantics; the numerical chart is the
only distinction between autonomous and clocked/parameterized equations.
The initial-event whole-tube flow veto is retained only for inclusions,
not for clocked/parameterized equations. Existing shared source/target
admission corrections and independent endpoint certificates are retained.
No new crossing, timing, first-contact or reset algorithm is introduced.

Extend the existing analytic first-entry regression to LOWER as well as
UPPER, with identical original parameter-domain, clock and state residual
checks for both backends and both guard layouts. Do not weaken existing
tests preemptively. If a bridge-specific abstention expectation fails,
compare the mathematical situation with main and the actual legal
history before correcting it; a green regression is not itself proof.
Inclusions still use their numerical tube path and require a separate
evidence-reuse audit, not a second equation algorithm.

This is a candidate, not a family capability promotion. No local
build, test execution or formatting was performed. Exact-SHA CI is
required before concluding F7 closure.


### Equation bridge removal: regression triage and validation (2 December 2026)

**Functional candidate:** evolution `26ff9de98fa91befa199ba8b22952135d2dae589`.
The original geometric equation path is now used for both semantics and
all equation argument layouts. The earlier `f12b7d2` Debug regressions
were addressed in `26ff9de`; the user reports passing tests and the
exact-SHA GitHub inspection records 12/18 successful functional jobs,
0 unsuccessful completed jobs and 6 pending jobs. External Codecov status
is not part of this functional count.

- HC09/HC22: the closed-step URGENT test checks all returned contacts
  for the expected reset, history and time, without imposing uniqueness
  of numerical representations. Nonempty output remains mandatory.
- HC12/HC14/HC16: simultaneous URGENT events at the same guard admit
  both real reset alternatives, including a coincident closed source
  invariant. Equation tests require both target modes and the analytic
  contact/reset values; inclusion strict-order tests are unchanged.
- HC20/HC21: the geometric PERMISSIVE reset candidate has its own elapsed
  time coordinate. Compare its state to the original analytic flow at
  its own time and physical parameter, rather than subtracting the
  no-jump endpoint patch on an incompatible domain. The optional
  uncertain-arrival example admits a jump for every incoming time
  because the first activation is within the closed horizon.
- HC22: the mandatory uncertain-arrival counterexample has two distinct
  possible terminal modes, with no established witness in either
  outer-clock slice individually. The common equation path now compares
  the native implicit first-entry elapsed map with the final elapsed
  map at AT_FINAL_TIME, requiring whole-source temporal evidence for
  the corresponding endpoint or jump. The regression includes exact
  early and late arrivals and the autonomous equivalent. This is a
  local horizon-admission correction, not a proof of general LOWER
  provenance for all geometries, nor a replacement event algorithm.

**Acceptance boundary:** do not restore the equation bridge, invent a
parallel first-contact engine or treat its former sufficient tests as
necessary mathematical conditions. The remaining F7 activity is review
of the native algorithm and its evidence against the normative HC
ledger, including unresolved/grazing geometry and witness preservation
where a restriction is inconclusive, followed by exact-SHA functional
acceptance. F8 must reuse the original event policy with its distinct
numerical evidence, not force arbitrary inclusion trajectories into an
equation implicit-root representation. Capability counts are not
promoted in this documentation-only checkpoint.


### HC14/HC16: simultaneous URGENT inclusion contacts (3 December 2026)

Exact functional baseline `26ff9de`: 18/18 successful jobs in all
five workflows (Ubuntu, macOS, Windows, Coverage, Sanitizers).
The equation dispatcher remains unified; F7 production code is unchanged.

**Original algorithm and proof.** Main's geometric first-entry handler
bounds a candidate by each competing event's closed crossing-time
constraint and iterates all activating events; it does not demand
strict precedence between simultaneous URGENT alternatives. For the
same criterion, the inclusion producer supplies a validated tube
covering every trajectory of the original x'=f(x,t,p,u(t)). Retain the
existing negative source / nonnegative endpoint continuity proof for
the selected guard g_a. If the tube certifies g_a-g_b>=0 for another
URGENT guard g_b, then g_b<=g_a<0 throughout the prefix strictly
before its first zero; at the first contact g_b<=0. The selected
reset is admissible, including when both guards equal zero, without
selecting any source subbox, time or input. Each admitted reset image
encloses a nonempty continuation of the incoming reached subset.
Apply the existing target invariant/reset checks independently.
Enumerate every such certified contact, credit the numerical step once.
Do not require an artificial total order or introduce a different
event engine. The same validated difference expression is used as
for closed invariant contact; no symbolic equality shortcut.

Extend both existing simultaneous-event regressions (with and without
a coincident invariant) to demand both legal resets also for structured
and box inclusion evidence, in both backends. Preserve exact analytic
reset values, event histories, contact-time enclosure and step horizon;
the zero input trajectory supplies the known analytic contact time.
Keep the earlier-blocker, unknown-order and uncertain-crossing tests
unchanged. This does not resolve every IMPACT/PROGRESS equality or
grazing case; those retain their current certificates. No new family
promotion; exact-SHA functional CI required. No local build or format.


### HC12/HC14: LOWER non-masking clarification (3 December 2026)

The user explicitly confirms that a LOWER transition must not be taken
if a competing event could mask it; exact simultaneous contacts are
admissible alternatives. No priority is assigned. For implicit URGENT
first-entry maps gamma_a, gamma_b, the original main restriction is
gamma_a <= gamma_b. UPPER keeps the candidate with that constraint.
LOWER must establish it for the incoming reached subset, not merely
intersect the outer enclosure and assume a witness in the intersection.

For the original equation flow (unchanged x'=f(x,t,p)), compose the
existing first-entry maps on the same initial arguments and evaluate
their difference on the original reduced parameter domain. A certified
upper bound <= 0 suffices to transport every incoming witness through
the ordering condition, including equality. An inconclusive or
positive bound cannot authorize that reset. The original candidate,
other blocking restrictions, horizon, reset and target checks remain;
no new crossing solver or time-selection algorithm is introduced.
This is the implicit URGENT-vs-URGENT case, not a general proof for
non-implicit, grazing or other blocking geometry. Those cases retain
their existing handling pending audit; do not promote F7 or F8 yet.

Add a regression with x'=1, first contact 1/64 and second contact p:
p spanning both orders, strictly earlier/later intervals and exact
equality, with state and time guard layouts, both backends and both
semantics. The UPPER result must retain both possible orders, the
LOWER result must abstain for reversible order and retain the
certified alternatives otherwise. Check event history, physical
parameter binding, reset-state/time correlation and dwell clock.
Existing tests are not modified. No local build or formatting.


### HC20: optional contact before a blocking event (3 December 2026)

Functional baseline `a0c849eb4cce21f6400fa33dc4bd936f9d71ee73`: all 18
functional jobs passed, including the implicit URGENT non-masking
regression after the two shadowing fixes. The two external Codecov
checks failed; both Coverage jobs passed.

Main builds PERMISSIVE candidates on the original reach tube, and
applies every competing blocking condition before reset. The full
continuous endpoint is not a prerequisite for such a candidate.
The inclusion route instead considered only endpoint optional resets
after proving the whole uninterrupted step. This omitted the legal
interior reset when a later mandatory event or invariant blocks flow.

**Reuse and proof:** keep the original x'=f(x,t,p,u(t)) and the complete
validated tube. If the existing whole-source first-contact certificate
holds for an optional guard, continuity proves a genuine activation on
every incoming trajectory, with no earlier competing blocker and with
the complete step inside the horizon. Restrict the existing tube to
the first-contact guard boundary and use the original reset and target
admission. The image contains a nonempty reached subset of the legal
optional-switch histories; it is not an inner image or a selected
input. No new crossing algorithm, event priority, or sampled input is
introduced. A PERMISSIVE guard does not block the mandatory candidate.
If the full step is admissible, retain its existing no-jump/endpoint
publication without adding redundant contact branches. Otherwise
enumerate all independently certified reset contacts using the same
certificate and shared transition policy. An earlier blocker still
prevents an uncertified optional transition, even when its guard is
certainly active at the hypothetical endpoint.

Replace the old endpoint-only abstention expectation with positive
and negative analytic order controls (PROGRESS, INVARIANT, URGENT;
both orders, structured and box evidence, flat and tree backends).
The later-blocker cases require the actual earlier optional reset;
the earlier-blocker cases forbid it; URGENT retains its own legal
alternative. Check event history, target, analytic zero-input contact
state/time enclosure, and horizon. Existing uncertain-arrival and
uninterrupted endpoint regressions are retained. The change does not
claim a general interior activation family or solve every unknown
ordering/target-invariant case; no F7 code was changed. No local
build, formatting or tests were executed. Exact-SHA CI is required,
and capability counts remain unchanged.


### Functional closure of F5 and F6 (3 December 2026)

**Accepted functional baseline:** `d84ce19b570f3e559341ad03062311d3af84c8d6`.
All 18 functional jobs passed in the five required workflows, including
both Coverage jobs and both sanitizers. The external Codecov patch/project
checks failed and are recorded separately. Comparison with `d8696c3`
shows only documentation changes; no production or regression source
differs from that tested baseline.

Re-read the HD01–HD23 ledger, the existing planner, predicate evaluator,
step image, traversal and public API contracts. The remaining entry-contract
question in the earlier ledger was resolved by the subsequent
HD03/HD14/HD15/HD16 joint-source audit and is implemented in
`discrete_time_input_binding.hpp` and both public inclusion entry paths.
The current public regression registers both
`test_ordinary_and_hybrid_joint_input_resume` and
`test_mixed_mode_dwell_time_and_prestate_index`; the functional baseline
includes them and the earlier full-input, competing-branch, provenance,
budget and malformed-model regressions.

Final disposition of the earlier ledger:

- HD01–HD08: original progression/reset images and shared three-valued
  guard admission; UNKNOWN does not authorize a LOWER branch.
- HD09–HD12: no event priority or independent outer-fiber selection.
  At a discrete tick all independently certified resets occur at the
  same sample; an uncertain guard is not a certified reset, and an
  uncertain mandatory guard prevents certifying uninterrupted progression.
  The caller's nonempty reached-subset premise is explicit in the API.
- HD13–HD16: original pre-state reset, canonical destination order,
  preserved current joint state/input condition and full independent
  newly allocated inputs. No arbitrary source widening or resampling.
- HD17–HD20: shared integer index, dwell/absolute-clock regressions,
  parent/branch provenance, horizon-only final projection and explicit
  UNCERTIFIED diagnostics. A stopped branch is not a horizon result.
- HD21–HD22: not applicable to native discrete time; no real-time
  crossing/impact algorithms or additional between-tick cases are needed.
- HD23: original node budget and explicit invalid-model/representation
  rejection. No new method to resolve an uncertified predicate is needed.

This closes F5 (hybrid discrete equation) and F6 (hybrid discrete
inclusion) for the existing declared numerical contracts. It does not
claim a decision procedure for arbitrary predicates, an independently
selected input witness, or an inner approximation. No code or test
change is required for this acceptance. The F7/F8 continuous audit is
still open; do not extend original numerical capability to close it.

**Current accepted capability accounting:** Approximate 8/8,
Validated UPPER 8/8, Validated LOWER 6/8 (F1–F6 complete; F7–F8 partial),
total 22/24. Earlier capability counts in this journal are historical.
The new documentation-only revision records acceptance of the exact
tested functional baseline, not a new untested implementation.


### HC12/HC14/HC15/HC16: apply the existing implicit non-masking check to all blockers (3 December 2026)

The binding scope is original numerical capability, not a feature-expansion
backlog. Main at a32d9be uses _apply_guard for **every** other member of
blocking_events before each reset (hybrid_evolver.cpp:1552–1566). Its
TRANSVERSE handler uses the closed elapsed <= crossing_time constraint
(1008–1042) independently of the blocking event kind. The LOWER
non-masking correction in 201c254 instead checked only URGENT against
URGENT, leaving the same source-selection defect for other implicit
blocking predicates. In x'=1 with first contact 1/64 and competing
threshold p straddling 1/64, an earlier PROGRESS, INVARIANT boundary or
IMPACT may prevent the selected first reset on the actual incoming
subset just as an earlier URGENT can. Restricting the outer candidate
does not certify a witness.

Generalize only the existing correlated implicit time difference check:
for a mandatory reset with an existing first-entry map, require its
elapsed map <= every competing blocking first-entry map on the unchanged
reduced source domain. This preserves the original closed contact
criterion (exact equality is permitted), and prevents the same
non-masking defect independently of event kind. An IMPACT still uses
the original direction handler. PERMISSIVE tube construction, other
geometry, numerical solvers, time propagation and UPPER are unchanged.
No new certificate or stronger numerical method is introduced. An
unavailable implicit map remains an existing geometry case, not a
requirement to compute one.

Extend the existing analytic implicit-order regression to the original
four blocking event kinds, preserving every old URGENT case, both
semantics, clock layouts and backends. PROGRESS and INVARIANT block
without providing a reset; URGENT and IMPACT can provide their own
certified reset. The original reversible-order, strict-order and
exact-tie controls use the same maps and reset/history checks.
F5/F6 remain accepted. F7/F8 acceptance is pending this correction's
functional CI; no local build or formatting was executed.


### HC06/HC25: preserve the LOWER witness at initial flow admission (3 December 2026)

This is a demonstrated correctness correction, not an extension of
original numerical capability. Main's _process_starting_events
constructs the continuous source by restricting each initially possible
URGENT/PROGRESS guard to g<=0. The current native equation path retains
that restriction and a not-definitely-empty test; the inclusion path
already checks whole-source inactivity.

Counterexample with the original dynamics x'=0 and the outer source
x in [-1/8,1/8], URGENT x>=0: the actual incoming reached subset may
consist only of x=1/8. The closed flowable slice x<=0 can be nonempty
but cannot contain that witness. The source-wide initial reset test
also cannot establish the uncertain guard. Publishing the flowable
slice as a LOWER continuation would therefore violate provenance.
An independently certain initial reset remains legal at time zero.

Preserve the original closed restriction, and before admitting the
continuous successor require its existing inequality g<=0 to hold
on the invariant-valid unchanged source. When the activation is
excluded the original loop does not restrict anything. For an
uncertain restriction abstain; do not infer existence from a child
of the outer source. This does not impose a new strict interior
requirement on equation boundary contacts: g=0 still passes the
closed check and is handed to the native crossing geometry. The
existing stricter inclusion initial certificate and initial IMPACT
policy are unchanged. UPPER keeps its original cuts and alternatives.
The correction does not change physical flow, event rules, resets,
solver, or numerical power.

Strengthen the already registered initial-reset parity regression:
the certainly enabled immediate reset survives beside a partially
active URGENT, but LOWER must not also publish the uncertain reset
or the independently sliced continuous alternative. Preserve the
original positive control and both backends and all three producer
layouts. This tests the same initial-event rule, not a new event
case. Exact-SHA functional CI pending; no local build or formatting.
No family promotion yet.


### Initial activation backend regression triage (3 December 2026)

The user supplied the failing check in test_hybrid_evolution_backend:
lower_initial_activation_requires_the_whole_source, line 555,
unconditionally expecting a nonempty LOWER successor list for a
partially active guard. This expectation predates 2f72d9e and is
inconsistent with its documented source-witness correction for URGENT.
For x'=0 and a source enclosing [-1/4,1/4], the actual represented
reachable subset could be the singleton {1/4}; the inactive slice
cannot certify its uninterrupted evolution, while the partially
active guard cannot certify its reset on the whole source. Neither
alternative is certified. For PERMISSIVE the uninterrupted full
source is still legal. This is a stale test expectation, not a
production regression.

Keep the existing fully active reset and unresolved UPPER reset
checks. Assert no LOWER successor and NO_CONTINUATION for partial
URGENT, but exactly one unsliced continuous successor for partial
PERMISSIVE, preserving the parameter domain and constraint count.
Add the existing entirely inactive guard case as a positive LOWER
flow control for both kinds, and explicitly require UPPER's flow
alternative as well as its possible reset. No production code,
solver, or numerical capability changes. Functional acceptance
requires the new exact-SHA CI; no local build or formatting.


### HC22: remove the exact-arrival exception from the existing horizon proof (3 December 2026)

Functional baseline a882bd117847808b4b3720f999a1599c4ba07562:
18/18 successful functional jobs in all five workflows; external
Codecov patch/project checks failed separately. The backend
initial-activation expectation correction is therefore CI-qualified.

Main's original _apply_guard_step bounds implicit first contact by
the elapsed step, and _apply_guard bounds the continuous endpoint
by the same crossing map. The LOWER horizon correction in 26ff9de
already certifies both inequalities on the unchanged reduced source,
but only when the source's absolute arrival time has nonzero width.
There is no mathematical basis for this extra condition: the
crossing map can vary with initial state or fixed physical parameters
even when absolute arrival time is exact.

Counterexample: x'=1, x0 in [-1/64,1/64], exact t0=0, URGENT guard
x>=1/32 and horizon T=1/32. The original implicit contact map is
gamma=1/32-x0. The singleton x0=1/64 reaches the reset before T,
whereas x0=-1/64 reaches the uninterrupted horizon endpoint.
An arbitrary incoming outer enclosure may contain either reached
subset without containing the other. Slicing by the two original
inequalities does not establish either individual terminal witness.

Remove only the exact-source-time exception. Keep the existing
correlated map difference, closed inequalities, same implicit
solver, same flow, and UPPER publication. This is correction of
the existing horizon condition, not an added numerical capability.
Extend the existing HC22 regression with the exact-time state
counterexample, its two exact-state positive controls and UPPER
coverage of both alternatives, for autonomous and clocked equations
and both backends. Preserve every uncertain-arrival and inclusion
case. Do not require resolving non-implicit geometries or extend
the solver. No local build or formatting; exact-SHA functional CI
pending. F1–F6 remain accepted, F7/F8 not promoted here.


### Functional closure of F7 and F8 (3 December 2026)

**Accepted functional baseline:** `3ce99917b9a344d208aa34d6110d6e0e4d0ffa91`.
The user confirmed the correction is in order. All 18 functional jobs
passed on that exact SHA, across the five workflows (Ubuntu, macOS,
Windows, sanitizers and coverage). Both external Codecov checks failed;
both Coverage jobs themselves passed. The preceding failure in
db195d0 was a test compilation error: ListSet<HybridEnclosure> did
not expose empty(); the size()==0 assertion in 3ce9991 retains the
same mathematical expectation.

Acceptance is relative to the binding original numerical capability
scope, not an assertion of a complete decision procedure for all hybrid
reachability problems. The original reference a32d9be contains 32
named test methods in test_hybrid_evolver.cpp; all 32 are retained in
test_hybrid_continuous_time_evolver.cpp, including its five LOWER
uses. The earlier algorithm-lineage map, the recovery of the original
equation route for both semantics, and the subsequent analytic positive
and negative regressions are the acceptance evidence. The test-name
comparison alone is not a proof of assertion equivalence.

Final disposition of the continuous ledger under the agreed scope:

| Cases | Accepted existing behavior and scope |
| --- | --- |
| HC01–HC05 | Existing validated flow, inactive blockers, source invariant admission. Full-tube evidence for inclusions; no independent arbitrary input or source selection. |
| HC06–HC09 | Shared initial reset admission and original equation first-entry/contact handlers; inclusion first contact when its existing evidence suffices. Initial IMPACT limitations retained; no new solver. |
| HC10–HC11 | Native equation curvature, maximum and grazing handlers retained. Unresolved geometry retains conservative fallback/abstention. No demand to solve arbitrary inclusion tangency or transfer equation-only analytic certificates without evidence. |
| HC12–HC14 | Existing implicit order check on correlated source maps for all blocking kinds; exact ties allowed. Inclusion whole-tube first-contact ordering evidence retained. Numerically unproved order does not itself justify extending numerical capability. |
| HC15–HC17 | Existing invariant and prefix restrictions, including certified closed source boundary contact; unresolved prefixes need not be solved. |
| HC18–HC21 | Original equation PERMISSIVE tube activation and existing inclusion endpoint/earlier optional contact certificates; independent admissible alternatives retained. No requirement to enumerate every optional switching time under LOWER. |
| HC22 | Existing correlated horizon check applies irrespective of source arrival-time width; exact-state/uncertain-state and uncertain-arrival controls, with UPPER alternatives retained. |
| HC23 | Original reset and target layout; whole-image target invariant admission in LOWER; no new reset solver. |
| HC24–HC26 | Existing termination, backend/provenance, unresolved fallbacks and numerical adapters for time, parameters and inputs; no new physical event policy. |

The initial flow admission, implicit non-masking and horizon corrections
are CI-qualified at this baseline. Existing non-implicit geometry
handlers and their numerical limitations are retained, not an outstanding
feature-expansion task. Acceptance is an engineering decision based on
the audited original case coverage and regression evidence; it does not
constitute an exhaustive mathematical proof of every conceivable
constrained source or every arbitrary measurable-input event problem.
Any subsequently demonstrated correctness defect or regression remains
eligible for a targeted fix, but a speculative stronger certificate,
arbitrary tangency resolution, or optional precision improvement does
not reopen the families.

**Accepted capability accounting:** Approximate 8/8, Validated UPPER 8/8,
Validated LOWER 8/8, total 24/24. F1–F6 remain accepted. F7 and F8
are closed within the declared supported numerical contracts on the
accepted functional baseline.

The user then ran apply-format and pushed `3a855f6606d8e650d1bb23c5049cac7721b635e7`,
a direct child of the accepted baseline; the comparison reports 34
modified C++ files. All 18 post-format functional jobs were queued or
running when inspected. This documentation revision preserves that
commit and does not change any code or tests. It records acceptance
of the pre-format tested baseline, not a claim that the formatted
revision has already passed CI. No local build or formatting performed.
The next project phase is Python binding and tutorial parity, followed
by final formatting as needed (performed by the user), validation and
integration. Do not start new numerical feature work as a prerequisite.
