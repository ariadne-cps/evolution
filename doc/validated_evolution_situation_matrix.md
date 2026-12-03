# Mathematical situation matrix for validated evolution

**Detailed implementation audit:** [Continuous-hybrid mathematical criteria, duplication and reuse audit](hybrid_continuous_criteria_reuse_audit.md). Mathematical criteria in this document remain normative; code-path differences and outstanding proof/CI risks are tracked in the audit.

**Status:** normative working checklist for the eight native ordinary/hybrid, continuous/discrete, equation/inclusion families. **Baseline:** `ariadne-cps/evolution` `newevolution`, 30 November 2026, v7.56 candidate. The canonical [UPPER/LOWER contract](system_families_design.md#non-negotiable-contract--validated-upper--lower-semantics) takes precedence. This document states mathematical obligations **first**; implementation ownership and test coverage are a separate audit at the end.

**Primary design rule:** **same mathematical predicate and same proof obligations must have one shared implementation of the certificate**, regardless of whether the equation is autonomous, explicitly time-dependent, parameterized, or has bounded inputs. **Algorithm preservation is prior to code-layout preservation:** use the original algorithms already present on `main` as the behavioral implementation reference; names of files/classes/functions may change on `newevolution`, but changed mathematical tests, case distinctions or numerical proofs require an explicit justification and regressions. Numerical methods may deliver different *evidence representations*; adapt them to a common certificate. Implement a distinct algorithm only when there is a genuinely distinct mathematical criterion, not merely a different system class or integrator. Never duplicate a mathematical event rule because a new numerical producer is introduced.

**Binding scope limit — original numerical capability (user reaffirmed 3 December 2026).** Functional closure means parity with the cases actually handled by the original algorithms on `main`, generalized only as required for the declared time, constant-parameter and input representations. It does NOT mean solving every mathematical situation in this checklist. Before any production change or new capability regression, identify the exact original implementation path and the case it actually certifies under the relevant semantics. If the original method abstains for insufficient evidence, preserve that legitimate abstention; do not develop a stronger solver, new certificate, or additional case coverage to eliminate it. The situation matrix is a correctness checklist, not a feature-expansion backlog. If no corresponding original capability exists, stop work on that case unless the user explicitly expands scope. A demonstrated violation of the agreed mathematical contract (including possible masking of a LOWER transition; exact ties remain legal) may be corrected, but is not authorization to increase numerical power. Close families once parity, correctness and required CI are established; do not prolong the audit to pursue optional precision improvements.

**Current acceptance (3 December 2026):** Approximate 8/8; validated UPPER 8/8; validated LOWER 8/8 (all eight native families accepted within the binding original-capability scope), total 24/24. Functional baseline `3ce99917b9a344d208aa34d6110d6e0e4d0ffa91` passed 18/18 functional jobs. External Codecov patch/project checks failed separately. The user subsequently ran apply-format (`3a855f6`); post-format CI is pending. Earlier counts and implementation tasks below are historical. The remaining project work is Python binding/tutorial parity and final formatting/integration, not additional numerical capabilities.

## 1. Common mathematical contract

Let `R(T)` be the states reached at the requested time/index, and `R(≤T)` all states reached along admissible histories up to that horizon. We distinguish a computed **outer enclosure** `E` from the true set it contains.

| Semantics | Obligation | Meaning |
| --- | --- | --- |
| **UPPER** | `R(T) ⊆ S_U(T) ⊆ E_U(T)` | Include *all* legal behaviors and hybrid alternatives, possibly plus spurious states. A collection of branches is complete only if their union covers the intended reachability. |
| **LOWER** | For each published enclosure `E_i` there is a nonempty actually reached subset `S_i ⊆ R(≤T)` with `S_i ⊆ E_i` | The enclosure itself need not be contained in the reachable set. Partial evolution may end before `T`; no unproved step or horizon-final state is published. |
| **Both** | Same physical dynamics, admissible inputs, guards, invariants, resets and termination | A different numerical method is legitimate. A different physical model or fabricated event priority is not. |

**Two logically different questions:** (i) *What set is computed by the original flow/map?* (ii) *Is a particular hybrid continuation/transition actually legal?* The event-free LOWER argument needs a genuinely reached initial subset and a validated image containing its continuation; it does not demand another flow/map or an INNER computation. Hybrid LOWER must **add** a proof of the particular legal branch, while UPPER must cover **every** possible legal branch.

**Necessity versus sufficient evidence:** the mathematical LOWER definition is existential (a nonempty reached subset). A uniformly true guard on the entire source, or a full-input-fiber witness, is a **sufficient computable certificate**, not a new definition of LOWER and not necessarily a logically necessary condition. Likewise, a failed sufficient certificate means **not proved**, not **unreachable**. All numerical constraints/provenance needed to connect a proposed subset with original trajectories must be retained. Do not select arbitrary children of an outer LOWER enclosure, nor sample admissible inclusion inputs, to create that correspondence.

## 2. First choose the mathematical dynamics: eight families

The dimensions below are orthogonal: **time domain** (`t∈ℝ` / `k∈ℤ`), **hybrid mode changes** (none / present), and **evolution law** (single-valued equation / bounded-input inclusion).

| ID | Family | Original mathematical law | Additional choices to account for | UPPER versus LOWER |
| --- | --- | --- | --- | --- |
| F1 | Ordinary, discrete, equation | `x[k+1]=f(x[k])` | Initial set; possible auxiliary output | UPPER covers image; LOWER encloses a nonempty reached image |
| F2 | Ordinary, discrete, inclusion | `x[k+1]=f(x[k],u[k]), u[k]∈U[k]` | Every *independent full* input at each tick | Same original update; no LOWER input sample |
| F3 | Ordinary, continuous, ODAE | `x'(t)=f(x(t),t,p)` | Explicit clock `t`; constant physical `p∈P` if declared | Same original flow with complete time/parameter binding |
| F4 | Ordinary, continuous, ODAI | `x'(t)=f(x(t),t,p,u(t))` | Every admissible input history `u(·)` and fixed `p` | Full-history validated enclosure; no LOWER chosen input |
| F5 | Hybrid, discrete, equation | At tick `k`: progression `f_q(x[k])` or reset `r_{q,e}` | Pre-state branch predicates, target mode, index `k+1` | UPPER all legal branches; LOWER only reached, certified branches |
| F6 | Hybrid, discrete, inclusion | At tick `k`: progression `f_q(x[k],u[k])` or reset `r_{q,e}` | Full current/past inputs, outputs, branch predicates | Same branch criterion as F5, with complete input quantification |
| F7 | Hybrid, continuous, ODAE | In mode `q`, `x'=f_q(x,t,p)`; guard-controlled reset `r_{q,e}` | Entire real-time source prefix and event time | UPPER all legal flow/jump histories; LOWER proved legal histories/subsets |
| F8 | Hybrid, continuous, ODAI | In mode `q`, `x'=f_q(x,t,p,u(t))`; guard-controlled reset | Every admissible input history, real-time source prefix | **Same event criteria as F7**, but numerical evidence must cover full input behavior |

**No artificial family split:** `f(x)`, `f(x,t)`, `f(x,p)` and `f(x,t,p)` are variations of the **same continuous ODAE mathematical evolution and hybrid admissibility criteria**. Adding bounded `u(t)` changes the set of trajectories and the strength of the required numerical enclosure, **not the definitions** of an invariant, legal jump, first contact, or reset. A method specialized to autonomous equations is merely one *way to prove* a criterion. It must not silently become the criterion's definition.

## 3. Shared mathematical obligations to check in every family

| Criterion | Precise question | UPPER obligation | LOWER obligation |
| --- | --- | --- | --- |
| M01 — Initial admission | Is the starting state/mode/time binding compatible with the original model? | Retain all possibly feasible sources, or explicitly fail on invalid representation | Carry a genuinely reached nonempty subset for any published result; UNKNOWN feasibility is not a fabricated proof |
| M02 — Validated numerical image | Does the produced set enclose the original update/flow for the relevant state/input/parameter domain? | Enclose **all** real updates or flows | Enclose continuation of the reached subset, using the **same** update/flow |
| M03 — Source constraints | Does the proposed history satisfy original source constraints? | Necessary outer restrictions must not exclude real histories | Actual reached subset must satisfy the constraints; an outer intersection alone is insufficient |
| M04 — Inputs | Are admissible input choices and their correlations retained? | Include every input choice/history | Preserve a nonempty reached continuation **without** an artificial input selection; sufficient certificates may quantify over full histories |
| M05 — Constant physical parameters | Is the parameter consistent along the same trajectory and across transitions? | Preserve every allowed parameter tuple and correlations | Preserve actual parameter provenance; cannot replace `P` by a favorable unproved child |
| M06 — Auxiliary outputs | Do outputs use the correct state, time and input context? | Include complete declared output image | Retain the output binding of the reached subset |
| M07 — Subdivision | Does the output cover the source or identify a reached part? | Union of children must cover all actual possibilities | Independently published child needs its own reached-subset/provenance proof; otherwise do not split |
| M08 — Horizon | Is the reached time or discrete index within the requested termination condition? | Cover the complete legal horizon and all allowed stopping branches | Only publish actual admissible histories ending at permitted horizon/terminal event |
| M09 — Failure/uncertainty | Is the result mathematically certified? | Incomplete exploration must fail rather than claim global coverage | Unproved branch is UNCERTIFIED, not necessarily impossible or empty |
| M10 — Hybrid branch | Is a particular flow/progression or jump allowed under the native automaton semantics? | Retain every possibly legal alternative | Prove nonempty actual continuation for **each** published alternative |
| M11 — Reset/target | Is the original reset applied to a legal source and is the target admissible? | Include every legal target image and restriction | Prove actual reached reset subset and target feasibility; an outer target intersection alone is insufficient |
| M12 — Iteration | Does the proof survive several steps and branches? | Coverage by induction/union with provenance | Carry reached-subset witnesses by induction; never lose source/input/time correspondence |

These criteria are intentionally **system-independent**. What changes is the native evolution law and, in the hybrid case, the precise **time-domain definition** of a legal branch.

## 4. Ordinary systems: mathematical situations without events

No guard, event priority, first-contact or reset test is needed in this section. The distinction between UPPER and LOWER is **coverage** versus **reached-subset persistence**, not a different field.

| ID | Situation | UPPER must establish | LOWER must establish |
| --- | --- | --- | --- |
| O01 | Continuous autonomous equation | Validated complete real-time reach tube and endpoint | A nonempty reached flow continuation lies in the same validated tube/endpoint |
| O02 | Continuous equation explicitly depending on `t` | Original time-dependent field is enclosed for the true absolute clock | Same clock/initial-time correlation for reached subset; no chosen fictitious time |
| O03 | Continuous equation with physical `p∈P` | All original trajectories over `P` are enclosed | The reached subset retains an original constant parameter binding |
| O04 | Continuous inclusion `u(·)` | Every admissible time-varying input history is covered | A nonempty reached continuation is retained; **not** by sampling a preferred input |
| O05 | Continuous structured or box validated representation | Representation encloses all actual flow states/time pairs | Regardless of representation, its outer set encloses an actual nonempty continuation |
| O06 | Continuous multiple steps / uncertain initial time | All correlations and full continuation histories survive | No witness lost by reconditioning or by discarding/independently splitting the source |
| O07 | Discrete single-valued map | Whole set image under original `f` | Nonempty reached subset propagated by the same `f` |
| O08 | Discrete input-dependent map | Full `x[k]×U[k]` image with any declared auxiliary `a[k]` | Same original image with complete `U[k]`, no sampled midpoint |
| O09 | Discrete multiple ticks | Fresh independent `U[k]` at each step; older choices remain correlated | Full admissible history is carried; no equality imposed between different `u[k]` |
| O10 | Initial constrained/possibly empty source | Preserve constraints; never claim coverage after silently dropping feasible states | Do not infer a witness from an outer box known only to be *possibly* feasible |
| O11 | Zero horizon | Correct original source/time/index and auxiliary bindings, with no fabricated step | Only the genuine initial reached subset is asserted |
| O12 | Oversize enclosure or numerical failure | Any subdivision covers all possibilities; incomplete work is not a complete UPPER | Stop/uncertified if the reached subset cannot safely be carried, rather than invent a child |

**Difference that matters:** ordinary continuous evolves a real-time **tube and endpoint**; ordinary discrete applies a **map at integers**. Both satisfy M01–M09/M12. A continuous first-entry certificate has no role in ordinary discrete evolution.

## 5. Continuous hybrid systems: mathematical event situations (F7 and F8)

Use a mode `q`, its source trajectory `x(t)`, a possible reset event `e` with activation `g_e(x,t,p)≥0`, source invariant `g_i(x,t,p)≤0`, and original reset `r_e(x,t,p)`. If an ODAI is considered, `x(t)` ranges over trajectories generated by **all admissible `u(·)`**. Predicates may also depend on declared auxiliary variables where the model supports them.

**One criterion across continuous families:** the proposition "*this is an admissible first contact of event `e` after a legal source prefix and before all competing mandatory blockers*" is identical for autonomous ODAE, clocked/parameterized ODAE and ODAI. Only the available *proof evidence* (for example certified event time, guard range over a correlated tube, interval field) may differ. A single reusable certifier should accept whichever evidence proves the same proposition.

### 5.1 Native event meanings

| Event | Mathematical effect | Key distinction |
| --- | --- | --- |
| **INVARIANT** | The source history must satisfy a closed constraint, including any last point still in that mode | It is **not** a reset; equality on its boundary is admissible |
| **PROGRESS** | May prevent continued flow once its blocking condition is reached | It is **not** a reset; don't manufacture a successor mode |
| **URGENT** | Guard activation forces exit according to the automaton's transition semantics | Requires valid source history, legal contact and target |
| **IMPACT** | Boundary/direction-sensitive contact may cause a reset | Unproved contact or direction is not an actual LOWER witness; UPPER must retain possible ones |
| **PERMISSIVE** | An optional jump at any legal activation time | No-jump flow and possibly many jump times are distinct legal alternatives |

### 5.2 Complete situation checklist

In the LOWER column, "**prove**" always means original reachable trajectories or a genuine reached subset, not a favorable point extracted from an outer approximation.

| ID | Continuous hybrid situation | UPPER: cover all allowed behaviors | LOWER: prove for each published behavior |
| --- | --- | --- | --- |
| HC01 | No active/possible events on a step | Full uninterrupted reach and endpoint | Real nonempty uninterrupted continuation |
| HC02 | Source invariant true for entire step | Keep all invariant-valid histories | Invariant holds on the actual source history |
| HC03 | Invariant undecidable/possibly violated | Preserve all still-legal prefixes and stops | Do not promote an outer invariant intersection into a reached subset |
| HC04 | Source invariant already violated | Exclude invalid source behaviors without discarding potentially valid ones elsewhere | No continuation unless an actual admissible subset is proved |
| HC05 | PROGRESS blocker certainly inactive | No-jump flow possible | Continuation is legal through requested prefix |
| HC06 | PROGRESS blocker active/uncertain | Include appropriate blocked prefixes; no reset | Certify uninterrupted prefix or abstain; no invented event |
| HC07 | URGENT initially active on whole reached source | Immediate reset(s), original target constraints | Actual immediate branch with preserved source provenance |
| HC08 | URGENT initially active on only a possible part | All legal activation and nonactivation alternatives | No branch based solely on a possibly active outer subbox |
| HC09 | URGENT crossing at interior step time | Retain every legal first contact and successor | Actual first contact after legal source prefix, before earlier mandatory blockers |
| HC10 | IMPACT crossing/directed boundary | Retain every possible admissible contact/direction | Real boundary contact and required direction along reached history |
| HC11 | Grazing/tangency, returning contact | Possible contacts retained, even if numerically unresolved | Separate contact proof; a tangent outer tube intersection does not prove a real hit |
| HC12 | Two mandatory events on different thresholds | Keep all legal possible orders and respective branches | Prove claimed event occurs before relevant competitors |
| HC13 | Strictly ordered events inside one numerical step | Include genuine earlier event without losing other actual alternatives | A sufficient certificate is whole-tube `inf(g_a-g_b)>0` for selected first event `a`: `g_b<g_a<0` before first contact, hence no earlier `b` |
| HC14 | Two simultaneous/unordered blocking events | Preserve model-permitted alternatives, **no invented priority** | Do not assert unique first event without evidence. If model allows multiple real branches, they require independent reached-subset certificates |
| HC15 | Invariant boundary reached *after* a prior valid jump | Include source prefix, jump, and target continuation | Invariant need only hold while in source mode, not on fictional post-jump source flow |
| HC16 | First jump exactly at closed invariant boundary | Keep equality boundary | A sufficient certificate is `inf(g_a-g_i)≥0`, with valid first contact: before contact `g_i<0`, at contact `g_i≤0` |
| HC17 | Invariant becomes invalid before attempted jump | Preserve any admissible earlier stop/jump | Cannot claim the later jump from an invalid source prefix |
| HC18 | PERMISSIVE guard inactive | No-jump flow | No jumped branch without actual activation |
| HC19 | PERMISSIVE initially active | No-jump and every allowed reset | Each reset needs an actual reached source and legal target; retain no-jump when legal |
| HC20 | PERMISSIVE becomes active at an intermediate real time | All legal switching times and uninterrupted continuation | Prove actual reached switching-time subset and correlate source state/time, no arbitrary selected time |
| HC21 | PERMISSIVE certainly active at validated endpoint | Keep optional endpoint reset and original flow | Legal full prefix, actually reached endpoint guard, target-valid original reset |
| HC22 | Closed time horizon, uncertain arrival time | All legal contacts up to horizon, no post-horizon transitions | Prove the actual jump/endpoint occurred by the horizon; do not choose a favorable outer clock value |
| HC23 | Reset into another equation/inclusion mode | All compatible target states/auxiliary values and legal follow-on histories | Real reset subset satisfies target invariants and retains time/parameter/input provenance |
| HC24 | Multiple jumps, zero-time/initial events, termination by event count | All legal finite event histories within stopping rule | Each published history individually reached; a terminal jump needs no unrequested next flow |
| HC25 | UNKNOWN guard or insufficient numerical evidence | Retain possibly legal alternatives | **Uncertified**, not necessarily impossible; do not turn numerical precision failure into changed event semantics |
| HC26 | Continuous equation with `t,p`, versus bounded-input inclusion | All declared states/times/parameters and input histories | **Exactly the same HC01–HC25 propositions** for each original trajectory; proof representations may vary |

**Mathematical sufficiency, not separate semantics:** for a candidate event `a`, uniform `g_a(start)<0` and `g_a(endpoint)≥0` plus continuity imply some first zero on each covered trajectory. Legal source prefix, competitors, reset, target and horizon are **additional obligations**, not consequences of the sign-change test. A validated strict separation `g_a-g_b>0` is one sufficient way to exclude competing blocking `b`; a nonstrict comparison with a **closed source invariant** is sufficient for its boundary. These formulas are the same for F7 and F8. Other mathematical proofs may legitimately satisfy the same conditions; they should feed the same result/certificate type, not a parallel event policy.

**Open questions are mathematically explicit:** general LOWER tangency/direction, optional reset at interior switching times, ambiguous first contact, and complete handling of all legal alternatives require targeted proof/coverage audits. The latest strict/nonstrict guard-difference additions are *sufficient partial certificates*, not a claim that HC07–HC26 are universally solved.

## 6. Discrete hybrid systems: mathematical tick situations (F5 and F6)

**Native model:** at integer index `k`, inspect the **pre-state** `(q[k],x[k],a[k],u[k])`, choose an allowed **progression** or **transition** using the declared discrete predicates, apply the *original* update/reset, and produce a state at `k+1`. There is **no** underlying continuous trajectory between the indices in the native discrete model.

Only two native discrete transition kinds are relevant here: **URGENT** and **PERMISSIVE**. For URGENT the progression condition is the logical complement of its guard; for PERMISSIVE there is a separately declared progression invariant. Their names do not import real-time impact/contact semantics.

| ID | Discrete hybrid situation at `k` | UPPER: cover all legal alternatives | LOWER: prove each published alternative |
| --- | --- | --- | --- |
| HD01 | No event, equation progression | Full original map image at `k+1` | Nonempty reached image under same map |
| HD02 | No event, bounded-input progression | Full `U[k]` and source/output correlations | Nonempty reached image with all relevant input-history axes |
| HD03 | Current input-dependent auxiliary | Correct `a[k]=g(x[k],u[k])` before predicates | Same full current input binding; no sample |
| HD04 | Pre-state guard definitely FALSE | Exclude impossible transition; evaluate progression | No reset claim |
| HD05 | Pre-state guard definitely TRUE | Include enabled transition and any *separately* legal progression | A certified actually reachable branch |
| HD06 | Guard UNKNOWN on outer set | Retain every *possibly* legal branch | UNKNOWN alone proves no branch; an independent reached-subset certificate can |
| HD07 | URGENT guard and progression complement | Respect exact complement at **same tick** | Prove actual guard or actual complement for chosen branch |
| HD08 | PERMISSIVE guard and separate progression invariant | Independently enumerate reset and progression where legal | Independently prove each published branch; no automatic suppression of flow |
| HD09 | Several enabled competing transitions | Enumerate all permitted alternatives; no priority | Publish each separately certified actually reached branch |
| HD10 | Guard holds only on a subregion of an outer set | Necessary closed pre-state restriction may cover legal branch | Outer subregion intersection alone is not a nonempty reached witness |
| HD11 | Certifiable physical parameter point/full-input fiber | Preserve all input-history alternatives in image | A sufficient reached-fiber proof may fix physical coordinates **but keeps all declared INPUT boxes**; no input sample |
| HD12 | Source constraint undecidable/empty | Preserve potentially valid histories, or fail explicitly | Do not invent feasibility or reached subset from UNKNOWN |
| HD13 | Transition reset | Apply declared pre-state reset; successor index `k+1` | Actual reached source satisfies guard; original reset reaches a target-valid subset |
| HD14 | Transition into an inclusion mode | No fictitious current input selected on reset; fresh target input when next progression needs it | Same original reset and later independent complete input box |
| HD15 | Progression in an inclusion for multiple ticks | Fresh `U[k+1]` only when new tick's inputs are required | Preserve previous independent full input histories |
| HD16 | Multiple output/state layouts and target auxiliary | Maintain correct pre-state/current input and target-output binding | Same; reject unsupported representation instead of fabricating data |
| HD17 | Index, restart and zero horizon | Whole clock enclosure matches exact integer `k`; no omitted horizon leaves | Preserve exact tick and reached-root convention |
| HD18 | Blocked/uncertified branch before requested horizon | Distinguish blocked leaves from complete horizon result | Stop the uncertified LOWER branch normally, retaining reached states; do not claim a horizon-final state without its certificate |
| HD19 | Several ticks / full branch tree | Cover all possible histories with parent/event/index provenance | Every published child has its own reached-subset proof; no independently arbitrary split |
| HD20 | Condition becomes true only at `k+1` | Evaluate it according to next *pre-state* decision, not an imaginary between-tick hit | Same pre-state rule; no continuous crossing proof |
| HD21 | Tangency, impact normal, time of first zero inside tick | **Not applicable** to this native time model | **Not applicable** |
| HD22 | Real-time invariant expiration, creep/unwind, intermediate-time permissive jump | **Not applicable** absent a new explicit model | **Not applicable** |
| HD23 | Exploration budget/unsupported mode | Fail explicitly rather than drop possible UPPER branches | No false horizon final; uncertified diagnostic allowed |

**The discrete distinction:** the universal criteria M01–M12 still apply, but the **branch admissibility proposition differs** from continuous first contact: it is a predicate on the source at integer `k` and a legal map/reset to `k+1`. Therefore the implementation of a *predicate classifier, set constraint, original reset and reached-subset check* should be reusable; a *continuous first-entry solver, Lie derivative, grazing calculation or time-of-contact proof* has no discrete analogue to reuse.

## 7. Criterion equivalence classes and mandatory code-sharing policy

This table is the **architectural decision**, not a description of today's file layout. Each row says when implementation must be **one shared mathematical check** and where a different proof is legitimate.

| Mathematical proposition | Applies to | Required implementation relationship |
| --- | --- | --- |
| K01 — Validated image contains original reachable image | F1–F8 | One contract/test principle; distinct discrete map versus continuous integration kernels are mathematically necessary |
| K02 — Predicate known TRUE/FALSE/UNKNOWN over a correlated source set | Hybrid F5–F8 | **Share the semantic classifier** and its certificates whenever predicate interpretation is the same; adapt argument domains, not rules |
| K03 — Necessary closed source restriction | Hybrid F5–F8 | **Share constraint/restriction semantics**. Whether that restriction suffices for LOWER is decided separately |
| K04 — Certified nonempty reached subset for a published branch | All LOWER F1–F8, especially hybrid | **One witness/provenance contract and checker** parameterized by discrete/continuous evidence; never a new midpoint/split policy per family |
| K05 — Original reset image and target admissibility | Hybrid F5–F8 | **Share the model-level reset/target obligation** and reusable binding checks; numeric composition may differ |
| K06 — Complete alternative enumeration | All UPPER hybrid; all certified LOWER branches | **Share no-priority/fan-out policy**; a different time scheduler may be required, not different admissibility rules |
| K07 — Continuous legal source prefix and first contact | F7, F8; autonomous, clocked, parameterized | **Exactly one mathematical criterion and certifier interface**. Geometry/interval evidence are adapters/providers. No parallel event policy for ODAI |
| K08 — Continuous invariant validity at contact | F7, F8, all numeric representations | **One criterion** `g_i≤0` along actual source prefix; closed boundary allowed. Strict/nonstrict guard-difference tests are sufficient evidence providers |
| K09 — Continuous optional jump over real activation time | F7, F8 | **One permissive event/branch policy**, regardless of numerical producer. Do not duplicate the real-time event engine; extend evidence input if needed |
| K10 — Discrete pre-state branch predicate | F5, F6 | **One tick planner/classification** for equation and inclusion. It is not K07 and must not call a continuous first-entry solver |
| K11 — Full input handling | F2, F4, F6, F8 | **One non-sampling principle**, with intentionally distinct discrete fresh-index inputs and continuous input histories; domain/provenance adapters required |
| K12 — Horizon and terminal provenance | F1–F8 | One result contract; exact integer index versus real-time/hybrid stopping are genuinely distinct checks |

**Implementation rule for reviews:**

1. State the **mathematical proposition** and quantify over source states, constant parameters, input histories, times and model-permitted event choices. Mark assumptions.
2. Check if the proposition already exists under another family; compare proof preconditions, not filenames. If equivalent, **reuse/refactor/generalize its implementation** and introduce only an *evidence adapter* for the different numerical representation.
3. If not equivalent (notably continuous first contact versus discrete pre-state choice), state the exact mathematical difference and keep a separate criterion.
4. Distinguish *a sufficient numerical test* from *the semantics*: failure of one certificate is UNKNOWN, not a new event rule.
5. Give one positive and one negative test of the **same proposition** across every family/representation claiming parity. Cross-family equality in admissible cases must be checked; coverage is not justified by a separate internal success in each.
6. Only after this audit modify the owning code. No new standalone handler may reimplement K02–K10 without a written proof that its criterion is different. Update this document and the cumulative journal in the same commit.

### Known duplication risks to investigate before further development

| Mathematical topic | Existing risk and required investigation |
| --- | --- |
| Continuous first contact (K07) | Autonomous equation code uses detailed crossing-time/geometry evidence; clocked/parameterized equations and inclusions use validated tube/endpoint evidence. **This is not a difference in the definition of first contact.** Determine how both establish the *same* first-contact claim via a generalized certifier instead of accumulating special cases in parallel code. |
| Continuous invariants (K08) | Distinguish the invariant's *actual prefix obligation* from checking a large numerical tube. Share the result of the same proof across autonomous, clocked and inclusion paths. |
| Continuous PERMISSIVE (K09) | A previous duplicate implementation was withdrawn (v7.48–v7.49). Inspect the already existing optional-jump policy before attempting any new real-time tube reset implementation. |
| Hybrid source guards and resets (K02, K03, K05) | A shared restriction/result contract is legitimate across continuous and discrete **only for the identical mathematical predicate**. Different temporal meanings of URGENT are not interchangeable. |
| Lower input witness (K04, K11) | Ordinary event-free propagation does not need a hybrid branch witness. A physical-parameter witness with full input history is not permission for an independent numerical child or sampled input. |

## 8. Proof-and-test coverage inventory (status, not semantics)

### 8.1 Exact current implementation scope

At the original audit snapshot the historical accounting was **validated UPPER 8/8 complete**, **validated LOWER 4 ordinary families complete + 4 hybrid families partial**. The current accepted status is stated at the top of this document and in the latest closure entry. This describes the native declared models and valid configured numerical methods; it does **not** mean every arbitrary implicit DAE/DAI or every event geometry is supported. Recent continuous hybrid source-prefix/closed-invariant extensions v7.55–v7.56 remain **candidate** unless all five functional CI workflows pass for their exact commits. Never promote a family just because one extra sufficient certificate was added.

| Mathematical group | Existing source and tests to audit **after** the criteria above |
| --- | --- |
| Ordinary continuous (F3/F4) | `src/continuous_time_validated_evolver.cpp`; `tests/test_continuous_time_evolver.cpp`, `tests/test_continuous_inclusions.cpp` |
| Ordinary discrete (F1/F2) | `src/discrete_time_evolver.cpp`, `src/discrete_time_inclusion_evolver.cpp`; similarly named test suites |
| Hybrid continuous native first-contact evidence | `src/hybrid_crossing_analysis.cpp`, `src/hybrid_timing.cpp`, `src/hybrid_transition_handlers.cpp`; `tests/test_hybrid_continuous_time_evolver.cpp` and `tests/test_hybrid_step_contracts.cpp` |
| Hybrid continuous clock/parameter/inclusion evidence | `src/hybrid_outer_flow.cpp`, `src/hybrid_continuous_time_validated_evolver.cpp`; `tests/test_hybrid_inclusions.cpp`, `tests/test_hybrid_constant_parameters.cpp`, `tests/test_hybrid_inclusion_impacts.cpp` |
| Hybrid discrete (F5/F6) | `src/hybrid_discrete_time_predicate_evaluator.cpp`, `src/hybrid_discrete_time_step_planner.cpp`, `src/hybrid_discrete_time_step_executor.cpp`, `src/hybrid_discrete_time_evolver.cpp`; `tests/test_hybrid_discrete_time_evolver.cpp` |

### 8.2 Mandatory priority: complete LOWER in all eight native families

**Binding clarification (2 December 2026):** LOWER completion requires
correctness of published witness-bearing results, safe abstention when
evidence is insufficient, preservation of the original continuous hybrid
ODAE capabilities except for proved correctness fixes, and reuse of the
existing algorithms for mathematically equivalent obligations. Stronger
certification methods in general are deferred. A safe uncertified stop
does not by itself constitute missing LOWER support. In particular no
requirement to resolve every tangent/partial guard or reach every horizon
is introduced. Keep the original positive/negative tests and UPPER coverage.

The four ordinary families F1–F4 remain the accepted baseline; F5–F8 require final correctness and reuse audits, not more powerful numerical certificates.

| Order | Functional closure target | Completion evidence |
| --- | --- | --- |
| **P0.0** | Triage any failing v7.56 CI against the original mathematical semantics. | Exact-SHA functional tests pass without changing model dynamics, relaxing architectural negative tests or disguising an unsupported case as success. |
| **P0.1** | F7 — Hybrid continuous ODAE, autonomous/time/parameter forms: all relevant HC01–HC26 events and transitions. | Preserve/generalize the existing `main` hybrid event algorithms, with complete UPPER coverage, LOWER nonempty reached-subset proofs, original resets, horizon and provenance. |
| **P0.2** | F8 — Hybrid continuous ODAI: all applicable HC01–HC26 events for full input histories and supported integrators. | **Reuse F7's original mathematical algorithms** with necessary validated evidence generalizations; no separate event policy, no sample input, no special-case-driven substitutes. |
| **P0.3** | F5 — Hybrid discrete equation: all applicable HD01–HD23 tick choices and guards. | Complete certified LOWER branch/horizon semantics on the original integer update; preserve the pre-existing planner/step algorithms. Continuous first contact is not applicable. |
| **P0.4** | F6 — Hybrid discrete inclusion: all applicable HD01–HD23 with full fresh per-tick inputs and history. | Generalize F5's discrete branch proofs for complete original input fibers and source/target relations, rather than installing a second planner. |
| **P0.5** | Prove closure of each family in both flat/tree backends and every declared supported numerical configuration. | Per-situation ledger: mathematical case, original algorithm reused, positive/negative reachable analytic witness, unsupported model explicitly excluded by API contract, exact-SHA five-functional-workflow success. Only then change that family from partial to complete. |
| **After LOWER 8/8** | Optional symbolic-shortcut optimization, performance, deduplication not required for functionality, Python/tutorial parity and Format. | Separate acceptance and explicit user prioritization. |

**Non-goal until functional closure:** adding bespoke symbolic identity checks, case-specific rounding workarounds, alternative event engines, optional refactors, or optimizing sufficient predicates simply to pass an isolated test. The v7.56 symbolic identity fallback has been removed; it cannot be used as a general decision procedure for effective expressions. When the original `main` method is inadequate for a supported model, generalize its algorithm and proof, not another disconnected condition.

**Completion invariant:** no family earns “complete LOWER” merely because event-free flow, one URGENT crossing, a few PERMISSIVE endpoints, or a zero-time reset works. The situation ledger must distinguish universal coverage, sufficient but partial certificates, true mathematical impossibility, unknown feasibility, and genuinely unsupported model declarations.

**Required update discipline:** when changing functionality, mark which IDs and K-criteria changed, give the proof and both semantics' expected behavior, identify the implementation to **reuse**, list positive/negative regressions and record exact-SHA CI. Historical sections in [system_families_design.md](system_families_design.md) describe development history, not alternative current semantics.


## LOWER early-stop semantics (30 November 2026)

When a continuous flow step or a discrete transition/progression cannot be
certified, LOWER simply does not take that step. If no certified successors
remain, evolution terminates normally, including before the requested horizon.
Published enclosures must still contain actually reached nonempty subsets at
their actual time/index. A failed sufficient certificate is UNKNOWN, not
unreachability or a fatal exception. `orbit.final()` retains its requested
horizon/explicit termination meaning; an uncertified leaf cannot masquerade
as a state at the horizon. Existing `initial()` and `reach()` results remain
valid, including a one-node zero-progress result. Invalid model declaration,
input mismatch, missing required integrators and resource exhaustion remain
real API errors. UPPER still requires full coverage. LOWER 8/8 completion
means all supported families implement this sound contract, not that every
possible continuous/discrete successor is provable.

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


### R01/R02 differential gate (1 December 2026)

Before consolidating K07/K08, compare the **same** autonomous physical ODAE
`x'=1` to its clocked declaration with unused time input: a nonblocking
source invariant and a forced URGENT first contact at `x=1/64` must
preserve event history, exact physical witness and validated event time.
The new test `test_native_and_clocked_first_contact_prefix_parity` covers
both UPPER/LOWER and flat/tree execution. This is the first two-producer
part of R01/R02, not closure of A02/A03 or parity with arbitrary bounded
inputs. A failed LOWER certificate remains UNKNOWN, but a positive comparison
test already supported by the native/main algorithm cannot be weakened merely
to obtain green CI. Preserve different numerical evidence methods.


### R01/R02 gate: singleton-input ODAI (1 December 2026)

The differential regression now covers physically identical `x'=1` in
four declarations: autonomous and timed ODAE, autonomous and timed ODAI
with the full singleton history domain `u(t) in [0,0]`. It checks positive
continuous-prefix and URGENT contact witnesses in both semantics and both
backends. These are provider-specific numerical certificates for the same
K07 mathematical proposition, not a basis for a second event algorithm.
The more general case of nonsingleton inputs remains independently tested.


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
