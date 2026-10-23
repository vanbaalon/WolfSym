# WolfSymb neural module implementation plan

Historical document: superseded by NS-2 v2.1 and NS-AUDIT-1. Statements below
describe the original checkout; see `../reports/STATUS.md` for execution status.

**Document:** NN-EXEC-1 · **Date:** 22 October 2026 · **Status:** Proposed implementation plan; no implementation or training has started.

**Working directory:** `/Users/k0959535/Dropbox/Programming/2026 WolfSymb/wolf_neural_module`

Build an independently installable Python package that learns to rank legal symbolic transformations. Start with exact scalar algebra, deterministic search, and locally generated data; then train a small MLX policy and measure whether it improves complete symbolic searches. Add Clifford and graded examples after the scalar pipeline works. Connect to WolfSymb through a versioned, read-only ranking interface, with execution and mathematical authority retained by the symbolic engine.

This plan makes N-1 operational for the actual checkout. It preserves the existing `WolfSymb_Neural_Module_Development_Plan.md` and resolves its assumptions about upstream functionality without enlarging the parent project's release scope.

## 1. Current state and governing documents

The inspection found the following state. Code presence is not a claim that the current build or tests pass.

| Area | Observed state | Consequence |
|---|---|---|
| Neural module | N-1 design document only | Implement packaging, contracts, algebra, search, data and models from scratch |
| Scalar kernel | C++20/FLINT, nanobind, Python expressions, exact arithmetic, explicit polynomial/rational operations, structural access and CBOR | A restricted scalar adapter is plausible later |
| Series | Source, bindings and Python entry points exist although the README still says “not yet” | Treat availability as capability-tested; do not infer support from the README alone |
| Matching and strategies | `replace` is structural substitution; the inspected public API does not expose the proposed full transformation system | Do not implement against imaginary `wolfsymb.transform` imports |
| TL-1 | Local document is a placeholder, including a missing normative T-series table | Full transformation integration has an external dependency |
| Trust | `equivalent(..., evidence=True)` reports `exact`; the independent checker is deferred by V1 | Never relabel existing exact results as independently certified |
| Main application | ETA-1 prioritises deterministic η-word algorithms and QSC workflows | Neural training must not delay or replace those algorithms |
| Repository | Parent has an unborn branch; existing source appears untracked. Its `docs/` ignore rule also matches module docs | Do not stage parent files, create a nested repository, or change parent ignore rules during this work |

Use the local document index's precedence: **V1 controls current product scope; ETA-1 controls η details; PLAN-V4 and TL-1 describe later capabilities.** N-1 governs this independent experiment. Its references to “v5/v6” and an existing TL-1 implementation cannot be treated as available dependencies.

Source map, relative to the module directory:

| Reference | Source | Use |
|---|---|---|
| N-1 | `docs/WolfSymb_Neural_Module_Development_Plan.md` | Neural requirements, experiments and acceptance gates |
| Document index | `../docs/docs/README.md` | Scope precedence |
| V1 §§3–5 and §11 | `../docs/docs/v1-plan.md` | Current architecture and deferred features |
| ETA-1 §§0–3 | `../docs/docs/eta-module.md` | Application boundary |
| PLAN-V4 §§3–4, §8, §10 | `../docs/docs/plan-v4.md` | Future normalisation, trust, APIs and tests |
| TL-1 | `../docs/docs/tl-1.md` | Missing integration specification |
| Scalar contract | `../docs_external/semantics.md` | Current exactness, context and L0 semantics |
| Current API | `../python/wolfsymb/api.py`, `../bindings/module.cpp` | Actual integration surface |

At implementation milestones, record hashes of these sources and the upstream revision when available. Reconcile changes before widening the adapter's supported fragment.

## 2. Scope and ownership

All module implementation belongs under the working directory. The package name will be `wolfsymb_neural`, the distribution `wolfsymb-neural`, and the CLI `wsn`, following N-1. A nested directory can be an independently installable package without a nested `.git` repository.

| This module owns | Parent system owns |
|---|---|
| Versioned ranking protocol and compatibility validation | Public mathematical semantics and expression identity |
| Small reference algebra and its local checker | Production matching, L0/L1/L2 algorithms and algebra declarations |
| Deterministic and learned research search strategies | Production action execution, assumptions and conventions |
| Synthetic generation, teachers, splits and training | Production certificates, checker and trust vocabulary |
| CPU inference, optional MLX backend and model manifests | Public transformation API, cancellation and job integration |
| Adapter code and conformance fixtures inside this module | Changes to the parent package or its build |

**Initial scope:** rational coefficients, commutative polynomials, a restricted guarded rational-function extension, explicit output goals, greedy/beam search, small action ranker, local training and evaluation.

**Subsequent scope:** finite Clifford words, Grassmann/CAR/Weyl examples, then narrowly scoped symbolic-dimension contractions. These are separate capability flags and benchmark families.

**Deferred:** general tensor graphs, Schouten/Bianchi engines, gamma-five, arbitrary user code as rules, generic language-model fine-tuning, reinforcement learning, ONNX/C++ deployment, automatic neural dispatch, η identities, MCP/Wolfbook integration and production checker implementation. Optional e-graphs remain an extension rather than a prerequisite.

The module never changes a context, assumption, rule set or target because the network prefers a different answer. Training and inference remain local; research calculations are not collected into datasets automatically.

## 3. Architecture and package layout

```text
typed expression + context + goal + allowed rules + budget
                         |
              deterministic candidate enumerator
                         |
                 validated Problem snapshot
                         |
        deterministic policy / NumPy policy / MLX policy
                         |
                validated ranked action IDs
                         |
           executor rechecks source, rule and guards
                         |
                  independent step checker
                         |
           search state + trace + measured goal status
```

The public scoring API is `rank(problem)` and `rank_batch(problems)`. Search uses an adapter protocol with `enumerate`, `apply_verified`, `check_step`, `measure_goal`, and `state_key`. The ranker cannot call `apply_verified` or access a live kernel handle.

```text
wolf_neural_module/
  pyproject.toml                 README.md
  docs/                         # N-1, this plan, protocol, semantics, decisions
  schemas/                      # problem, decision, dataset, checkpoint, trace
  configs/                      # smoke, ring, rational, Clifford, training
  src/wolfsymb_neural/
    contracts.py                errors.py
    serialization.py            normalize.py
    toy_kernel/                 # AST, contexts, L0, exact evaluators
    rules/                      # quoted patterns, guards, legal applications
    checking/                   # independent replay and mathematical checks
    goals/                      # hard predicates and ordered costs
    search/                     # budgets, greedy, beam, best-first later
    data/                       # generation, splits, teachers, manifests
    encoding/                   # token tables, sites, masks, feature versions
    models/                     # feature ranker, transformer and scoring head
    backends/                   # NumPy reference, optional MLX
    inference/                  # loading, compatibility, ranking, fallback
    training/                   # losses, curriculum, validation, resume
    adapters/                   # toy adapter and optional WolfSymb adapter
    cli.py                      diagnostics.py
  tests/                        # unit, property, adversarial, integration, Mac
  benchmarks/                   # fixed families, split definitions, reports
  scripts/                      # smoke workflow and resource check
  data/                         models/              runs/
  reports/                      # status and benchmark decisions
```

Use Python 3.12 as the first development target, subject to backend installation checks. Keep contracts, exact toy algebra and deterministic search free of MLX imports. NumPy and a safe tensor loader support portable inference; MLX and training dependencies live in an optional extra. Choose and pin exact dependency versions at the first runnable milestone, with dependency provenance. Use Apache-2.0 for original module code, consistent with the parent project, subject to dependency compatibility review.

Generated corpora, model weights and run checkpoints are excluded from normal source tracking. Keep configuration, manifests, small golden fixtures and summary reports trackable. Resolve the inherited `docs/` ignore behaviour explicitly when the owner establishes repository tracking; do not assume a saved document is committed.

## 4. Contract decisions to implement first

### 4.1 Wire objects and validation

Start with N-1 §4 and add the fields necessary to prevent stale or ambiguous actions. Publish these additions as an experimental schema before declaring v1 stable.

| Object | Required contents |
|---|---|
| `Problem` | Schema, typed AST/DAG, source-state digest, explicit context descriptor and digest, ruleset digest, hard goal and preferences, goal digest, candidates, enumeration status, remaining budget |
| `CandidateAction` | Action digest, source-state digest, rule digest, explicit orientation, matching theory, occurrence path, typed bindings, guard evidence, phase/sign, optional features |
| `PolicyDecision` | Problem digest, model digest, ranked IDs, finite scores, scoring version, optional bounded value, fallback reason, timing and scoring completeness |
| `CheckedStep` | Before/after digests, complete rule instance, assumptions, checker version, proof payload and check outcome |
| `SearchResult` | Best checked expression, best goal-satisfying expression if any, replay path, goal status, stop reason, completeness, trust provenance and resource statistics |

The context descriptor is essential: a digest alone cannot tell the model the field, dimension or Clifford sign. The digest binds the descriptor; it does not replace it.

Use canonical UTF-8 JSON with sorted keys and a specified encoding version. Exact integers use decimal strings; rationals use reduced numerator/positive-denominator pairs. Exclude timing and optional heuristic estimates from semantic action identity. Validate byte, depth, node, integer-size and candidate-count bounds. Reject duplicate IDs, unknown required fields, malformed references, non-finite scores and inconsistent digests.

An action ID binds **source state + context + ruleset + rule orientation + occurrence + typed substitution + guard evidence**. Applying an action requires exact snapshot agreement and a fresh guard check. Hash lookup is followed by structural equality where identity matters. A shared DAG node can occur in several places: v0 actions address one occurrence path, with copy-on-write rebuilding, not every reference to that node.

### 4.2 Separate three identities

1. **Execution identity:** exact L0 structure and context, retaining declared scalar names and free labels. Used for source validation and search cycles.
2. **Model encoding:** canonical local symbol/binder IDs with a reversible action-site map. Used for features and invariance evaluation.
3. **Dataset family identity:** provenance plus conservative structure/equivalence grouping. Used to keep related examples in the same split.

Do not use polynomial normal form as the search visited key: it would collapse a factored expression and its expanded equivalent into one state, eliminating the representation-choice problem. Algebraic normal forms are appropriate for checking equality and some leakage audits.

### 4.3 Ranking and fallback

For a complete score request, return every supplied action exactly once. Chunked scoring must equal unchunked scoring within the published tolerance. Explicitly report partial scoring when a deadline interrupts it; the configured deterministic policy can order the remaining candidates only within the same remaining budget.

Use stable score quantisation with a fixed, versioned bin width, then action-ID ordering within bins. Avoid pairwise “within epsilon” comparators, which can be non-transitive. Record raw logits too. Cross-hardware decisions are measured, not promised.

Unknown guards never enter the actionable candidate set. Record excluded or unresolved matches separately. A schema mismatch, unsupported context, excessive input, bad checkpoint or invalid score causes a named fallback. Strict mode may return `PolicyUnavailable`; fallback cannot silently restart the time allowance.

## 5. Exact algebra, rules and evidence

### 5.1 Scalar reference fragment

Use immutable nodes for rational numbers, symbols, sums, commutative products and nonnegative integer powers. Contexts declare characteristic zero and assumptions. Constructors implement a documented subset of WolfSymb L0: exact folding, flattening, deterministic ordering and like-term combination, without eager distribution or factoring.

Keep quoted rule patterns separate from evaluated expressions so L0 does not erase a pattern before matching. Start with an explicit finite rule registry: distribute a product over a sum, extract a common factor, expand selected powers, and factor selected binomial patterns. Do not implement unrestricted AC matching: implement deterministic bounded subset matching for these specific schemas and report truncation.

The independent polynomial checker evaluates both sides into sparse monomial-to-`Fraction` maps and compares them exactly. It must not call the rewrite function to decide whether the rewrite was correct. It also checks the claimed rule, occurrence, substitution and untouched expression context, so a mathematically equal endpoint is not enough to validate a fabricated trace.

### 5.2 Rational extension

Add rational tasks only after polynomial correctness passes. Track original denominator-definedness as explicit problem conditions before any normalisation can erase it. Start with syntactically witnessed nonzero assumptions and exact nonzero constants; no inference from numerical samples.

For example, reducing `(x**2 - 1)/(x - 1)` to `x + 1` retains the condition `x != 1` for partial-function semantics. Equality by cross-multiplication is necessary but does not by itself prove identical domains. Record whether a task uses rational-function field equality or equality of functions on a declared domain. Keep those modes distinct, and initially leave domain-sensitive rational tasks out of the parent adapter until its semantics are agreed.

### 5.3 Trust terminology

Standalone outputs use explicit fields such as `checker="toy-polynomial-v1"` and `verification="accepted"`. They are checked within a limited reference implementation, not labelled as WolfSymb production certificates. The future adapter preserves the parent's trust vocabulary and never promotes `exact` to `certified`.

Every admitted training trajectory and every returned search path must pass checking. A checker resource limit yields incomplete/unchecked status and prevents admission. Mutation tests alter signs, coefficients, source digests, occurrences, guards and rule IDs; all invalid mutations must be rejected.

### 5.4 Clifford and graded extension

Implement in increasing semantic complexity:

1. Finite, fixed-dimension Clifford generators with explicit diagonal metric and relation `gamma_i gamma_j + gamma_j gamma_i = 2 sigma g_ij`. An independent bitset/blade-product evaluator supplies exact endpoint checks.
2. Grassmann and bounded CAR/Weyl words, with separate algebra tags, parities and relation registries. Use exterior/Jordan–Wigner reference evaluators where appropriate; do not claim a finite matrix representation proves general Weyl identities.
3. Selected symbolic-dimension contractions, including the gamma sandwich, through explicit typed binders, metric contraction rules and checked local derivations. Fixed-dimension matrix examples alone do not prove a symbolic-D identity.

Full indexed Clifford integration waits for the upstream index and convention contracts. A free-label change, variance change or noncommuting factor swap must remain distinguishable even when dummy names are normalised for model input.

## 6. Goals, budgets and search

Define machine-checkable goals before collecting data. Initial goals are expanded-polynomial form, selected pattern-factored form, collected-in-designated-variable form when its checker is implemented, and declared word order for later domains. “Pattern-factored” means the explicitly supported factorisation class; it must not claim irreducible factorisation over an arbitrary field.

Preferences are lexicographic tuples such as term count, DAG nodes and depth. Weighted preferences require an explicit versioned configuration. Maintain a hard-goal predicate independently from cost; intermediate states that fail the final form remain legal search states. Model value estimates never establish that a goal holds.

Implement these baselines before training:

| Policy | Purpose |
|---|---|
| L0/no-op | Measures already-solved tasks and normalisation-only benefit |
| First legal, with cycle detection | Basic rule-order reference |
| Immediate cost greedy | Strong local preference reference |
| Deterministic beam | Main multistep comparison using the same action space |
| Specialised exact algorithm where available | Detects tasks better served by direct algebra than neural search |

Research search starts with greedy and beam. Best-first and a value head are later additions. Store predecessor links and checked steps, returning a replay path for the selected result rather than every explored proof. Keep `best_checked` and `best_goal_satisfying` separately.

Budgets cover enumeration, encoding, scoring, application, checking and orchestration. Use a monotonic shared deadline plus caps for depth, states, candidates, AST nodes, coefficient bits and temporary growth. Enumerators stream results with cancellation checks. Bound checker expansion separately. Cooperative checks cannot preempt an arbitrary native operation; where a hard deadline is required, isolate that operation in a worker process and discard unfinished output.

Stop reasons include `goal_reached`, `frontier_exhausted`, `budget_exhausted`, `cancelled`, `unsupported` and `policy_unavailable`. Beam pruning, top-k expansion and incomplete enumeration imply incomplete search even when the frontier becomes empty. Report goal attainment, search completeness and optimality separately; never infer global optimality from beam exhaustion.

The transposition table includes representation, context, goal and strategy phase when phase affects available actions. Retain nondominated arrivals when remaining depth/cost differs; a boolean visited flag must not discard a later, cheaper path. Temporary expression growth is permitted within explicit limits.

## 7. Data and teacher design

### 7.1 Generation pipeline

1. Define family IDs, domains, goals, held-out compositions and size ranges before generation.
2. Allocate seed templates to train/validation/test before producing descendants.
3. Generate exact, well-typed seeds and legal scramble paths with seeded local RNGs.
4. Apply L0 after every step; reject no-ops, cycles and uncheckable or undefined states.
5. Re-enumerate and verify an actual recovery action after normalisation. A reverse rule need not survive as a one-step inverse; run a bounded teacher or reject that example if recovery is unavailable.
6. Save complete protocol objects, trajectory evidence, teacher coverage, costs and versions.
7. Independently replay all paths before admission.
8. Audit exact duplicates, consistent variable renamings, template ancestry and shared polynomial endpoints. Group related goals and scrambles to avoid leakage.
9. Write compressed JSONL shards and a manifest with content hashes and counts.

Use a 1,000-state smoke corpus first, followed by about 20,000 scalar states. Grow toward the N-1 ranges only after throughput, replay and validation benefit are measured. Reserve a fixed 2,000-plus-task evaluation suite across IID, compositional, length/depth and curated families; report each stratum separately.

Initial data comes from independently implemented rules. Existing parent Mathematica differential fixtures are excluded from training, teacher labels and model selection. Any future external corpus gets a recorded provenance and permissions decision.

### 7.2 Teachers and labels

Distinguish `verified_trajectory`, `bounded_search`, and `exhaustive_finite_graph` labels. Exhaustive labels require a declared finite graph, complete enumeration and a stopping proof within that graph. A failed bounded search does not prove an action is bad or a problem unsolvable.

N-1's multi-positive softmax loss needs a concrete treatment of partial labels. Use two explicit modes:

- For complete finite-teacher coverage, apply the multi-positive listwise objective over the evaluated legal set.
- For partial coverage, compare actions only where the teacher supplies comparable quality evidence; mask unknown actions out of negative terms. If only a single positive trajectory action is available, optional behavioural cloning is a separately labelled imitation objective. Its competition against other actions must not be described as proof that those actions are inferior.

States with no positive label or no legal action are not fed into an undefined policy loss. Keep them as stop/fallback evaluation cases. Do not regress “infinite” hard-goal costs; introduce a value head only with a finite, budget-conditioned target and explicit censoring of unsuccessful teacher searches.

## 8. Models and local training

### 8.1 Model sequence

First train a small linear/MLP feature ranker to test whether the data contains useful strategy signal. Then implement N-1's tiny transformer: three layers, width 64, four attention heads, feed-forward width 128–256 and an initial 128-token limit. These are initial settings; calculate the actual parameter count.

Encode the state and goal once. Encode each candidate using rule/orientation, occurrence, matched local structure, context and inexpensive cost estimates. A shared scoring head produces one logit per candidate, allowing chunking without candidate-to-candidate attention. Attention/padding masks, normalisation epsilon, activation, tensor layout and output scaling must match in NumPy and MLX.

Tokenise structure rather than pretty-printed mathematics. Preserve arbitrary exact-number content with bounded digit tokens and features; exceeding supported token or coefficient limits triggers explicit fallback. Canonical renaming must preserve assumptions, equality relations and goal-designated variables. Test the mapping and action correspondence before testing learned invariance.

After the tiny model is useful, consider width 128/four layers and a value head. Graph models, mixed precision and larger models need an identified failure that they address.

### 8.2 Training workflow

Start in float32, batch size 64 and four generation workers, subject to a local health check. The M5 Max/128 GB machine description is inherited from N-1 and must be checked locally before resource tuning. Use a conservative 16–24 GB working-set target, not an assumed reservation.

Implement AdamW, gradient clipping, configurable schedule, reproducible data order, validation rollouts, early stopping and time/step limits. Choose checkpoints using validation task performance under a fixed budget, not test results or training loss alone. Compare three independent seeds for release evidence.

Materialise lazy MLX computations before reporting timing; otherwise measurements can omit GPU work. See the official [MLX lazy evaluation documentation](https://ml-explore.github.io/mlx/build/html/usage/lazy_evaluation.html).

### 8.3 Checkpoint and resume contract

Use safetensors weights and JSON manifests, supported by [MLX saving and loading](https://ml-explore.github.io/mlx/build/html/usage/saving_and_loading.html). Manifests bind architecture, tensor names/shapes/dtypes, tokenizer, features, protocol, rules, supported contexts, goal/cost versions, dataset/config hashes and dependency versions.

Training resume additionally saves optimiser tensors, step/schedule state, RNG state, sampler position and validation history in non-executable formats. Write checkpoints atomically; reject partial or mismatched files. Test interrupted/resumed training against an uninterrupted small CPU-controlled run, and assess GPU quality reproducibility within measured tolerance rather than promising identical weights.

Inference validates files before allocation and rejects executable serialisation, unexpected tensor shapes, excessive sizes or non-finite parameters. A machine without MLX must load the CPU model or run deterministic search successfully.

## 9. Milestones and implementation tickets

Advance by exit evidence rather than calendar promises. Each milestone produces working commands, a support matrix, exact test results and a smallest runnable next task. These ticket numbers extend N-1 without pretending its proposed APIs already exist.

| Milestone | Tickets and deliverables | Dependencies | Exit evidence |
|---|---|---|---|
| M0 Contract | NN-000 packaging/healthcheck; NN-001 protocol, canonical encoding, limits, schemas, compatibility and goal vocabulary | This plan | Core imports without WolfSymb/MLX; malformed payload and stale-action fixtures rejected; golden hashes stable |
| M1 Checked deterministic scalar system | NN-002 AST/L0 and polynomial checker; NN-003 finite rule matcher/guards; NN-004 greedy/beam and shared budget accounting | M0 | Factor/expand examples solved; all returned paths replay; mutation, cycle, goal and budget tests pass |
| M2 Reproducible data | NN-005 scramble/recovery generator; NN-006 family splitting, manifests, bounded teachers and dataset audit | M1 | 1K then 20K corpus; every admitted trajectory checked; no detected cross-split leakage; generation reproducible |
| M3 Local learning | NN-007 feature ranker, tiny transformer, NumPy/MLX parity; NN-008 train/resume/checkpoint CLI | M2 | Smoke training, interrupted resume and portable reload succeed; finite logits and masked-loss checks pass; resource measurements recorded |
| M4 Search evidence | NN-009 learned greedy/beam, fallback and diagnostics; NN-010 frozen evaluation/report harness | M3 | End-to-end comparisons across three seeds; S0/S1 decision; failure analysis and ablations published |
| M5 Operator domains | NN-011 fixed Clifford/graded types and checker; NN-012 typed rules, datasets and non-greedy tasks; NN-013 symbolic-D subset and optional value search | M1–M4, with domain schemas revised explicitly | Convention/sign tests pass; checked operator rollouts; held-out domain evidence reported separately |
| M6 Read-only integration | NN-014 upstream capability contract; NN-015 scalar encoding and action correspondence; NN-016 candidate-ranking adapter/conformance | M4 and actual upstream candidate contract | Module scores parent-provided snapshots; selected IDs map back exactly; stale/mismatched requests fail safely |
| M7 Controlled product integration | NN-017 production strategy, trace and checker hook proposal; NN-018 packaging/docs/regression gates | M6, demonstrated value, parent transformation and checker availability | I1 gates satisfied, explicit opt-in, parent no-neural suite passes, parent-owned changes reviewed separately |

**First implementation increment:** NN-000–NN-001 only. Create package layout, versioned dataclasses/schema fixtures, canonical hashing, budget/result enums and `wsn system check`. Then NN-002–NN-004 produce the first useful non-neural vertical slice. Avoid building the transformer before the deterministic task is runnable.

A research failure at M4 does not invalidate the engineering deliverable. Keep deterministic search, the verified corpus and honest benchmark report; identify whether failures come from easy tasks, weak labels, encoding, or inference overhead before spending on a larger model.

## 10. Validation and experimental gates

### 10.1 Tests

| Layer | Required checks |
|---|---|
| Contracts | Round-trip and golden hashes; input bounds; duplicate/forged IDs; wrong context/rule versions; malformed AST references |
| Algebra | L0 idempotence; exact coefficient handling; no illegal commutation; domain-preserving rational rules; unsupported fragment rejection |
| Checker | Independent endpoint evaluation; exact local rule replay; wrong source/occurrence/bindings/sign/guard rejection |
| Search | Zero/tiny budgets; useful temporary growth; incomplete enumeration; phase-sensitive cycles; cheaper revisits; correct best result and replay path |
| Data | Seed replay; worker-count independence; inverse-step availability; split leakage; corrupted shards; partial-label handling |
| Model | Candidate permutation correspondence; masking; no-candidate cases; finite gradients; chunked scoring parity; CPU/MLX golden logits |
| Integration | Import without MLX; no-model fallback; context/assumption round-trip; unsupported types; stale actions; parent trust preserved |

Run fast CPU tests routinely and an explicit optional Mac training smoke suite at model milestones. Report skipped backend tests. Use property tests and mutation tests where they test mathematical invariants, not merely implementation structure.

### 10.2 Fair comparisons

Freeze task families, rules, goals, budgets and tuning ranges before the held-out experiment. Compare learned and deterministic beam at equal end-to-end wall time and separately at equal expanded-state counts. Include enumeration, feature extraction, inference, execution, verification and dispatch; report loading/warm-up separately and cold/warm latency.

Use the same action space and candidate-generation limits for search-policy comparisons. Specialised algorithms are a separate direct-solver reference, since they do not share a rewrite action space. For supported scalar tasks, compare against the parent's direct `expand`/`factor`/`cancel` operations once the read-only experimental harness can run them. Do not advertise neural benefit on a task where direct algebra is faster and equally successful.

Report goal attainment, objective tuple, expansions, candidate counts, total and component timings, p50/p95 latency, memory, fallback fraction, checked-step fraction and unsupported/time-out counts. Include family-level results and paired uncertainty estimates clustered by seed family, alongside variation across training seeds.

### 10.3 Release decisions

Retain N-1 §11's proposed gates and make their interpretation explicit:

- **S0 engineering:** schema-valid data; 100% admitted paths checked; runnable deterministic baseline; local train/save/reload; reproducible manifests and documented tolerances.
- **S1 useful learning:** on a preregistered hard family, at least 10 percentage points better solve rate than greedy at fixed budget, or 20% fewer expansions at matched solve rate; also a measurable Pareto gain versus deterministic beam. Expansion savings alone are not a speed claim.
- **Regression limit, proposed for preregistration:** no supported evaluation stratum more than 2 percentage points below the strongest matched beam in goal attainment; on easy goal-matched tasks, p95 latency at most 1.25 times that baseline. Evaluate dispatch separately if bypass is used to meet the easy-task limit. Amend thresholds only before examining the frozen test set.
- **Soundness:** zero invalid accepted steps or false certification claims. Any such failure blocks integration regardless of quality metrics.
- **I1 integration:** no change to core semantics; capability-gated round trips; source-bound action replay; truthful trust/completeness; all parent no-model/no-MLX regression checks pass; neural mode remains opt-in.

Store all outcomes, including negative results. Small sample counts or wide intervals mean insufficient evidence, not an automatic pass.

## 11. Interface handoff to the main-system agent

Deliver `docs/INTEGRATION_CONTRACT.md`, JSON schemas and golden fixtures after M0, then update them at M6. These are handoff artifacts; no change to the other agent's files is required to develop M0–M5.

The parent side eventually needs to provide:

1. A capability descriptor for AST/domain/context encoding and supported schema versions.
2. Stable rule IDs, orientations, matching-theory declarations and legal candidate enumeration with completeness and cost.
3. Source-bound action application that revalidates guards, scopes and types.
4. Authoritative goal/cost definitions and a result envelope preserving trust and incompleteness.
5. A checker/proof interface for any integration advertised as certified.
6. Shared budget/cancellation semantics, including limits of native-call interruption.

Until then, a scalar adapter can inspect expressions and exercise explicitly supported operations in isolated experiments, preserving current `exact` evidence. It cannot claim TL-1 compatibility or certified strategy integration. Production integration waits for real contracts; standalone work continues.

Keep module-local `GoalSpec`/`PreferenceSpec` names until the parent API is settled. Future mappings to `Form`, `Prefer`, `Strategy` and `TransformResult` are adapter responsibilities, not reasons to implement missing parent classes here.

For η/QSC, the first possible future role is ranking validated multi-operation plans or representation choices. Deterministic shifts, quasi-shuffle products, inverse-difference recursions and modular solving remain the engine's responsibility. Add η experiments only after conventions and the real legal-action source exist.

## 12. Commands and completion artifacts

The following are commands to implement, not commands available today:

```bash
wsn system check --json
wsn baseline --config configs/smoke.yaml --report reports/smoke_baseline.json
wsn generate --config configs/scalar_v0.yaml --examples 1000 --seed 1729 --output data/smoke
wsn validate-data data/smoke --check-proofs --check-splits
wsn train --config configs/tiny_mlx.yaml --data data/smoke --output runs/smoke --device gpu
wsn inspect-checkpoint runs/smoke/best.safetensors --json
wsn evaluate --checkpoint runs/smoke/best.safetensors --suite benchmarks/smoke.yaml --compare greedy,beam --report reports/smoke_eval.json
```

Add `wsn distill` when bounded-search teachers are implemented, plus `--resume` for training and structured `--json` errors for automation. Keep a single smoke script that performs generation, validation, training, reload and evaluation within configured limits.

Each milestone updates `reports/status.json` with implemented/partial/unsupported capabilities, source hashes, dependency versions, test commands/results, experiment digests, actual resource measurements, failures, gate status and the next runnable task. No run is reported successful solely because training loss decreased.

The first complete standalone release consists of a clean install, deterministic exact reference workflow, replayable split corpus, small locally trained checkpoint, CPU inference, measured learned-search comparison, documented limitations and an integration contract. Product integration is a distinct later deliverable and depends on both demonstrated value and upstream readiness.
