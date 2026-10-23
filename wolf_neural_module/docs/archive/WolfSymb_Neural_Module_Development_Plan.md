# WolfSymb Neural Strategy Module — Development Plan (N-1)

> **A locally trainable, proof-guided neural planner for symbolic transformations**  
> **Project:** WolfSymb (formerly IndexCAS)  
> **Status:** Implementation specification and separate-agent work order — **not existing software**  
> **Revision:** N-1 · 22 October 2026  
> **Development mode:** Independent agent/repository initially; optional WolfSymb module after integration gates  
> **Primary training machine:** 16-inch MacBook Pro, **Apple M5 Max, 128 GB unified memory**, macOS Tahoe 26.6.2 (as reported by the user)  
> **Required upstream contracts:** WolfSymb v5/v6 semantics; Transformation Language TL-1; the 100-function mathematics API and T-series transformation interface remain authoritative.

---

## 0. Executive decision

**Build a small model which ranks *legal symbolic actions*, not a language model which predicts answers.** The deterministic engine enumerates candidate applications of verified rules; the neural module predicts which one is useful for the requested final representation. The engine executes each selected step and checks its mathematical validity.

The module must support four separable modes:

1. **Deterministic baseline** (`greedy`, `beam`, and optionally `egraph`) with no neural weights.
2. **One-step learned policy** (`NeuralPolicy`) for ranking the candidate set.
3. **Neural-guided search** (`beam`/best-first with a value head) to permit temporarily larger expressions.
4. **Offline local training** (`train`, `generate`, `evaluate`, `distill`) on the user's Mac, without a cloud service.

**Primary framework:** Apple's **MLX** for training on Apple silicon. **Reference/evaluation backend:** NumPy/CPU, with PyTorch/MPS as an optional comparison and future export path. The public policy protocol is independent of MLX. The first model should be small (roughly 0.15–1 million parameters), not a fine-tuned generic language model. Expand toward 3–5 million parameters only if benchmarks justify it.

**First mathematical targets:** (A) scalar polynomial/rational expression *form choice*, and (B) Clifford/graded operator simplification, with the index engine attached later. Tensor-graph/Schouten/Bianchi training is a research extension, not a prerequisite for running the first experiment.

**First deliverable:** a fully standalone repository with a typed toy algebra, candidate enumerator, certified local test steps, synthetic datasets, a Mac training command, policy inference and a comparative benchmark. It must not require the WolfSymb kernel to compile.

### 0.1 What is — and is not — learned

| Deterministic, trusted | Learned, heuristic |
|---|---|
| Parsing and typing; index scopes; coefficient arithmetic | Candidate-rule ranking |
| Verifying rule conditions and validity | Predicting which form is likely most useful |
| Enumerating legal matches and substitutions | Predicting whether a larger intermediate step helps |
| Applying a rewrite and producing a proof/checkable step | Choosing search branch and phase/macro-strategy |
| Canonical L0/L1/L2 algorithms when available | Cost-to-go and stopping recommendations |
| Enforcing `Form` and `Prefer` semantics | Selecting among *already legal* representations |

An ML prediction is **never** an axiom, a proof, an implicit matching rule, or a reason to return `equivalent(...) == True`.

### 0.2 Success criteria

- The user's M5 Max Mac trains and evaluates a model using documented local commands and saves a reloadable checkpoint.
- Every accepted rewrite can be replayed by the standalone rule executor; after integration, by WolfSymb's independent checker.
- At fixed *end-to-end* compute budgets, neural guidance beats a strong deterministic baseline on at least **one preregistered difficult held-out family** without unacceptable degradation elsewhere (exact thresholds in §11).
- Agent can develop and test the entire module without changing WolfSymb source until the integration gate.
- WolfSymb works correctly when no model, no MLX, or no GPU is installed.

---

## 1. Scientific question and evaluation philosophy

Simplification is **goal conditioned**. There is no universally optimal form for an expression.

\[
\pi_\theta\bigl(a\mid E,\mathcal C,\mathcal R,G,B\bigr),
\quad a\in\operatorname{LegalActions}(E,\mathcal C,\mathcal R,B),
\]

where:

- \(E\) is the current expression, including index binders and algebra types;
- \(\mathcal C\) is the algebraic context: field, characteristic, dimensions, assumptions, grading, metric, and conventions;
- \(\mathcal R\) is a **versioned verified** rule set;
- \(G\) combines a **required** `Form` with **soft** `Prefer` objectives;
- \(B\) is the compute/search budget;
- \(a=(\mathrm{rule\_id},\mathrm{occurrence},\mathrm{bindings},\mathrm{direction},\mathrm{phase})\) is a fully specified legal action.

The neural model returns an **ordering** over legal actions and optionally a value estimate \(V_\theta(E,G)\). It does not manufacture an identity, substitution, or final answer.

A simple objective combines hard constraints with a soft candidate cost:

\[
C_G(E)=\begin{cases}
+\infty & \text{if the required output `Form` is not satisfied},\\
\big(C_1(E),C_2(E),\ldots\big) & \text{if the user specifies lexicographic `Prefer`},
\end{cases}
\]

or a **versioned** scalar cost when weighted preferences are explicitly selected. Hard-form satisfaction and equivalence trust are evaluated by the symbolic engine, **not** by the network.

A one-step policy must be allowed to choose \(C_G(E_{t+1})>C_G(E_t)\) when it predicts that the next steps will improve the final result. Thus it must be compared with both greedy rewriting and bounded multistep search.

### 1.1 Example: Clifford contraction

\[
\gamma^a\gamma^b\gamma_a
\;\longrightarrow\;2\gamma^b-\gamma^b\gamma^a\gamma_a
\;\longrightarrow\;(2-D)\gamma^b.
\]

The first step may increase complexity. A locally decreasing `leaf_count` rule might never find it, while a trained policy could learn the useful two-step plan. The Clifford sign convention and the meaning of \(D\) are explicit in the context.

### 1.2 Examples of different goals

```python
# Proposed future WolfSymb API; illustrative, not presently executable.
from wolfsymb import symbols
from wolfsymb.transform import Form, Prefer, transform
from wolfsymb.neural import NeuralPolicy

x, y = symbols("x y")
policy = NeuralPolicy.load("models/policy-v0.safetensors")

factored = transform(
    x*x - y*y, rules="ring-v1",
    strategy="neural_beam", policy=policy,
    target=Form.factored(),
    prefer=Prefer.lexicographic(Prefer.fewer_terms(), Prefer.smaller_dag()),
    certify=True,
)

expanded = transform(
    (x-y)*(x+y), rules="ring-v1",
    strategy="neural_beam", policy=policy,
    target=Form.expanded(in_=(x, y)),
    certify=True,
)
```

**Rule availability is independent of the goal.** If no verified transformation produces the requested form, `goal.met` is `False`; the policy must not silently expand its rule set or claim optimality.

---

## 2. Relation to WolfSymb TL-1 and mathematical semantics

The existing Transformation Language specification (TL-1) remains normative. The neural layer is an **optional strategy plug-in**, not a rival rule engine.

| Existing concept | Neural integration |
|---|---|
| `P.*` quoted patterns; `W.*` typed wildcards | Still parsed and matched **only** by the deterministic matcher |
| `Equation`, `Rule`, `RuleSet` | Source of legal candidate rewrites; digests stored with data and models |
| `match_all`, matching theory | Enumerates matches, including signs, binder maps, graph boundary ports |
| `Strategy` | Gains learned candidate ordering, learned phase advice, bounded best-first search |
| `Form` | Hard output constraint; never softened by a prediction |
| `Prefer` | Target information and measured costs; lexicographic semantics preserved |
| `TransformResult` | Adds policy provenance and search diagnostics, *not* a new trust level |
| `verify` / proof DAG | Certifies selected deterministic steps; independent of model |
| `Budget` and G-series jobs | Apply to enumeration, inference, search, data generation and training |

### 2.1 Invariants

1. **Soundness:** each accepted action is a complete deterministic rule instance with a verifiable proof step, including conditions, scopes, algebra context and signs.
2. **No implicit matching semantics:** syntactic, AC, alpha-equivalence, ordered word, trace-cyclic and tensor-subgraph matches are explicit; neural scores cannot change the matching theory.
3. **No invented matches:** the policy only ranks the engine's *actual* candidates. If enumeration is truncated, mark it `incomplete`; never claim global optimality.
4. **No binder capture:** index names are canonicalised for model input, but output actions carry binder/port IDs that must be revalidated by the kernel.
5. **No sign guessing:** the rewrite executor computes Koszul and signed-symmetry phases. The policy consumes them as features but cannot change them.
6. **No hidden equivalence claims:** `heuristic` search status never promotes transformation trust to `certified`.
7. **Stable semantics:** rule/context/form/schema/model digests are recorded on every dataset row and in every checkpoint.
8. **Fallback:** if the model is incompatible, uncertain, missing or too slow, use the configured deterministic strategy.
9. **Explicit incompleteness:** `simplify_one_step` can return `NoAction` or `SearchIncomplete`; this is distinct from `equivalent == False`.
10. **Independence:** the C++ core and trusted checker never import or depend on an ML runtime.

### 2.2 Avoid an easy but serious mistake

**Reversing a transformation does not necessarily produce a distinct state.** WolfSymb L0 eagerly folds constants, flattens associative nodes and sorts commutative products. The generator must never create a training sample whose scrambled state disappears under L0 (for example, using `u + 0` as if it were observable). Quoted `P` ASTs may preserve such rules for pattern design, but ordinary expressions do not preserve the erased structure.

---

## 3. Separate-agent development and repository boundary

### 3.1 Repository and package

Develop in an **independent repository**, provisionally `wolfsymb-neural`, with the following package:

```text
wolfsymb-neural/
  README.md
  AGENT_TASK.md
  LICENSE                   # choose Apache-2.0 after dependency review
  pyproject.toml
  configs/
    baseline.yaml
    tiny_mlx.yaml
    small_mlx.yaml
    scalar_v0.yaml
    clifford_v0.yaml
  schemas/
    protocol_v1.schema.json
    dataset_v1.schema.json
    model_manifest_v1.schema.json
  src/wolfsymb_neural/
    __init__.py
    contracts.py            # dataclasses/JSON schema, no WolfSymb imports
    normalize.py            # stable AST serialization/alpha IDs
    toy_kernel/             # minimal independent, testable deterministic reference
      types.py  ast.py  ring.py  clifford.py  rules.py  proofs.py
    candidates/             # enumeration, identity and contextual features
    generators/             # seeded scrambling, deduplication, splits
    teachers/               # inverse trajectories, beam, bounded search
    models/
      tiny_transformer.py
      ranker.py
      value.py
    backends/
      mlx_train.py
      cpu_reference.py
      torch_mps_optional.py
    search/
      greedy.py  beam.py  best_first.py
    inference/
      policy.py  model_registry.py  fallback.py
    cli.py
    diagnostics.py
  adapters/
    wolfsymb/               # protocol adapter, isolated until integration
  tests/
    unit/  property/  integration/  adversarial/  mac_smoke/
  benchmarks/
    tasks/  splits/  report.py
  scripts/
    mac_healthcheck.sh
    smoke_train.sh
  data/README.md            # generated files ignored by git
  models/README.md          # weight files ignored unless explicitly published
  reports/README.md
```

**Separation policy:** the agent may freely evolve this repository and schemas on a versioned experimental branch. The agent **must not** edit WolfSymb kernel code, change its mathematical semantics, or add MLX as a core dependency. Integration is a later PR with a reviewed adapter and conformance tests. No automatic submodule dependence on the agent repository.

### 3.2 Two adapters, one contract

- `ToyKernelAdapter` runs locally and is the initial source of examples, actions and validation. It supports only well-defined small subsets of scalar and operator algebra.
- `WolfSymbAdapter` later converts WolfSymb's typed AST and matcher output to exactly the same `Problem` and `CandidateAction` protocol. It submits selected actions back for revalidation and checking.

Neither adapter is allowed to give a policy arbitrary execution authority or access to arbitrary Python code. Data and candidates must be declarative and JSON-serialisable.

### 3.3 Merge policy

**Gate 1 — standalone research:** independent training and offline benchmarks completed; no WolfSymb dependency.

**Gate 2 — read-only integration:** neural module accepts candidate lists from WolfSymb and returns scores; cannot execute a rewrite itself.

**Gate 3 — controlled strategy:** WolfSymb core uses ranking in an explicitly requested `Strategy.neural(...)`; every applied action is checked.

**Gate 4 — optional package:** merge under `python/wolfsymb/neural/` *or* publish an optional `wolfsymb-neural` extension, after benchmarks decide. If Apple-only MLX is required for training, keep it in an optional extra even when the policy becomes officially supported.

Keep training scripts/data-generators independently maintainable after any merge. The policy protocol should remain small enough to reimplement in C++ if portable inference becomes desirable.

---

## 4. Versioned interface contract: what the agent implements first

This **is the most important shared artefact**. The main WolfSymb agent can implement the adapter without knowing anything about neural-network internals.

### 4.1 `Problem` and `CandidateAction`

```python
@dataclass(frozen=True)
class Problem:
    schema: str                   # "wolfsymb.neural.problem.v1"
    expression_ast: dict         # typed, canonical, bounded symbolic AST
    expression_digest: str
    context_digest: str          # index spaces, assumptions, conventions, domains
    ruleset_digest: str
    goal: dict                   # Form (hard) + Prefer (soft) + priorities
    candidate_set: tuple["CandidateAction", ...]
    enumeration_complete: bool   # whether all legal candidates were listed
    budget: dict

@dataclass(frozen=True)
class CandidateAction:
    action_id: str               # content-addressed, collision-checked
    rule_digest: str             # rule and orientation
    occurrence_key: str          # stable path or typed tensor-graph site key
    bindings: dict               # typed substitution map; binder-safe
    phase: str                   # ring, Clifford, tensor, etc.
    verified_guard: dict         # proof reference or explicit unknown status
    signed_phase: int            # usually +1/-1; from kernel, not model
    local_features: dict         # node/term delta estimates, positions, etc.
```

`enumeration_complete=False` says the model saw only a truncated candidate set. Its choice can still be a sound step, but cannot establish that it is best across unseen matches.

A `Problem` may contain up to thousands of candidates. The **kernel** enforces a candidate-generation budget and reports `candidates_generated`, `truncated` and `generation_cost_ms`. The initial model can score candidates in chunks, without silently ignoring candidates beyond a batch cap. If the policy intentionally prefilters to a smaller pool, the filter must be explicit and separately benchmarked.

### 4.2 Policy output

```python
@dataclass(frozen=True)
class PolicyDecision:
    model_digest: str
    ranked_action_ids: tuple[str, ...]
    scores: tuple[float, ...]     # diagnostic logits, not probabilities of truth
    predicted_value: float | None
    fallback_used: bool
    inference_ms: float
    score_semantics: str         # "relative-ranking-v1"
```

The adapter translates action IDs back to the live kernel, rechecks guards and typing, executes, then records a normal TL-1 `StepCertificate`. The model never sends a replacement expression as an authoritative result.

### 4.3 Example JSON (illustrative, intentionally compact)

```json
{
  "schema": "wolfsymb.neural.problem.v1",
  "expression_digest": "sha256:state001",
  "context_digest": "sha256:context001",
  "ruleset_digest": "sha256:rules001",
  "expression_ast": {
    "kind": "OrderedMul",
    "children": ["gamma[a^]", "gamma[b^]", "gamma[a_]"]
  },
  "goal": {
    "required": {"form": "clifford_antisymmetric"},
    "prefer": ["fewer_terms", "smaller_dag"]
  },
  "enumeration_complete": true,
  "budget": {"steps": 12, "milliseconds": 200},
  "candidate_set": [
    {
      "action_id": "sha256:action001",
      "rule_digest": "sha256:clifford_anticommute",
      "occurrence_key": "word:0:1",
      "bindings": {"i": "a^", "j": "b^"},
      "phase": "clifford",
      "verified_guard": {"status": "true", "certificate": "cert:guard001"},
      "signed_phase": 1,
      "local_features": {"delta_nodes_est": 3, "position": 0}
    }
  ]
}
```

These are **illustrative digest strings, not cryptographically valid sample hashes**. The actual wire format must carry structured typed index/binder information; compact strings above are only for readability.

### 4.4 Wire/protocol requirements

- JSON schema generated and validated on both sides; UTF-8, bounded nested depth, no pickle or code evaluation.
- Expression encoding is a typed AST, not unparsed TeX or a natural-language prompt.
- Binder IDs are local to the expression; model input uses deterministic alpha-normalisation, not human-chosen dummy labels.
- Each action includes a stable rule **orientation**; identity and direction must not be conflated.
- Context/ruleset digests included in cache keys and model compatibility checks.
- Version mismatch produces `PolicyUnavailable` and a deterministic fallback; it must not corrupt an expression.
- Stable action tie-breaking uses canonical IDs. Floating-point scores that differ by a declared tolerance are treated as ties.

### 4.5 Adapter functions (proposed)

```python
# Implement in standalone repo. No WolfSymb installed for first sprint.
problems = adapter.enumerate_legal_actions(expr, goal, rules, budget=...)
ranked = policy.rank(problems)
step = adapter.apply_verified(problems, ranked.ranked_action_ids[0])
assert step.certificate is not None

# Integration-facing functions; pure scoring, no application or proofs.
policy.rank(problem: Problem) -> PolicyDecision
policy.rank_batch(problems: list[Problem]) -> list[PolicyDecision]
policy.compatible(schema, ruleset_digest, context_features) -> bool
```

---

## 5. Tokenisation, invariance and features

**Do not start by training on pretty-printed strings or LaTeX.** The policy sees a normalised typed AST plus candidate-site information. A text/prefix representation is acceptable for the first transformer if it is lossless for the relevant typed fragment.

### 5.1 Input encoding v0

Use pre-order AST tokens with explicit structural delimiters, node types and symbol tables:

```text
ADD[ MUL[ SYM:x SYM:y ] POW[ SYM:x INT:2 ] ]
ORDERED_MUL[ GAMMA[SPACE:L, BINDER:0, UP] GAMMA[SPACE:L, FREE:b, UP]
             GAMMA[SPACE:L, BINDER:0, DOWN] ]
```

- Symbol names are replaced by **canonical local IDs** with properties and equality relations preserved. Fixed mathematical constants/operators retain meaningful vocabulary IDs.
- Dummy/bound indices use canonical binder IDs and variance tokens; free labels are distinguished.
- Algebra kind and parity tokens are mandatory: `CommutativeMul` and `OrderedMul` are not interchangeable.
- Include dimension, metric/Clifford sign, coefficient characteristic, rule set version and `Form`/`Prefer` goal tokens.
- Candidate features include rule ID, orientation, occurrence path/graph locality, matched subtree, sign, size change estimate and verified guard state.
- For tensor graphs (later), add port graph edges, slot symmetry and local boundary metadata. Do **not** pretend arbitrary tensor graphs are faithfully represented by a naive sorted token list.

### 5.2 Generalisation tests baked into encoding

A well-trained policy should be insensitive to:

- Renaming dummy indices.
- Renaming unimportant scalar variables consistently.
- Reordering genuinely commuting factors.
- Reordering declarations whose identity does not affect the expression.

It **must remain sensitive** to:

- Changing a free index or its variance.
- Noncommutative factor order.
- Parity/sign conventions.
- Different algebraic spaces, dimensions, assumptions, coefficient characteristic and target forms.

These requirements are **evaluation properties**. Do not assume a transformer is exactly equivariant simply because the data is canonicalised. Include augmentation and invariance tests, and investigate a graph-equivariant architecture only if the flat encoding fails.

### 5.3 Multiple representation sizes

Start with padded/bucketed lengths of **64, 128 and 256 tokens**, and separate candidate counts. Record the fraction of tasks exceeding the model limit; longer expressions use local-site embeddings, graph summarisation or deterministic fallback rather than unsafe silent truncation.

---

## 6. Models: deliberately small first

### 6.1 Mandatory baselines, before any training

1. `B0`: no-op + L0/L1 deterministic normalisation.
2. `B1`: deterministic first-legal-action and cycle detector.
3. `B2`: best immediate reduction in declared `Prefer` cost.
4. `B3`: beam search with identical candidate generation, budgets and a hand-coded heuristic.
5. `B4` (where applicable): bounded equality-saturation / domain-specific algebra algorithm.

No claim of neural improvement is meaningful without these comparisons, **including the cost of candidate generation and inference**.

### 6.2 Model N0 — tiny baseline

A small transformer with approximately:

| Parameter | Initial proposal |
|---|---|
| Encoder layers | 3 |
| Hidden dimension | 64 |
| Attention heads | 4 |
| Feed-forward width | 128–256 |
| Parameter count | Roughly 0.15–0.35M, to be counted by the code |
| Input | Typed AST + goal; candidate features and local subtree summary |
| Output | One logit per *legal candidate*, optional value head |
| Max input length | 128 tokens initially |

The parameter range is a **configuration hypothesis**, not a validated size or performance claim. Print the exact count at startup and record it in checkpoints.

### 6.3 Model N1 — small ranker

Try a 4-layer, 128-dimensional transformer (roughly 1–2M parameters, exact count implementation-dependent), with:

1. A **shared state encoder** computed once per expression.
2. A small candidate-action encoder using rule/orientation, path/slot features, and a local matched-subexpression window.
3. A learned `score(state, goal, candidate)` for listwise ranking.
4. Optionally a value head `V(state, goal)` predicting best attainable final cost under an explicitly bounded search budget.

The ranker does not autoregressively emit tokens and never predicts raw replacement text.

### 6.4 Why candidate ranking rather than full sequence generation

- Mathematical correctness is deterministic by construction.
- Candidate masking handles variable numbers of applicable rules.
- It requires far less data than predicting complete algebraic derivations.
- It supports multiple equally good actions in a state.
- It can be trained offline from a mixture of reverse trajectories and stronger search teachers.
- It can be benchmarked directly against deterministic rule ordering with identical match enumeration.

### 6.5 Losses

For state \(s\) with legal candidate set \(A_s\), let \(A_s^+\) be **all** acceptable teacher actions, not only one arbitrary reverse step:

\[
\mathcal L_{\mathrm{policy}}
=-\log\left(\sum_{a\in A_s^+}\operatorname{softmax}_{b\in A_s}
\bigl(f_\theta(s,b)\bigr)_a\right).
\]

Add, only after the policy baseline works:

\[
\mathcal L=\mathcal L_{\mathrm{policy}}
+\lambda_v\,\mathrm{Huber}\bigl(V_\theta(s,G),\widehat C_{\mathrm{best}}(s,G)\bigr)
+\lambda_r\mathcal L_{\mathrm{ranking}}.
\]

The value target is tied to an explicit finite search budget and cost definition; it is **not** a theorem about the global minimum.

If the teacher knows only one valid trajectory, record `label_type="trajectory"`; do not assert it is exhaustive or globally optimal. Where candidate enumeration or teacher search was truncated, missing actions are **unlabelled**, not negative examples by definition.

### 6.6 Inference hardware plan

- Training: **MLX on the Mac's GPU**.
- Reference evaluation: CPU NumPy implementation of the small architecture, compared numerically with MLX output on golden inputs.
- Optional research backend: PyTorch MPS for cross-checking and easier compatibility with broader ML tooling.
- Portable deployment: investigate a CPU/C++ or ONNX Runtime implementation **after** freezing the model architecture. MLX checkpoints do not automatically imply a validated ONNX export; build and test conversion explicitly if selected.

The main WolfSymb C++ kernel stays independent from MLX, Torch and ONNX.

---

## 7. Data generation — how to train without Mathematica

The strongest starting method is **self-supervised unscrambling**: take a compact known expression, apply validity-preserving transformations that make it more complex, then record reversed action sequences as training hints. This has direct research precedent in D. Shih (2026), cited in §17.

### 7.1 Five data sources, with provenance

| Source | Role | Trust and limitations |
|---|---|---|
| D1. Certified inverse scramble trajectories | Large cheap supervised signal | Every move replayed; one path need not be shortest |
| D2. Deterministic search from scrambled states | Discover better/multiple valid actions | Search-budget relative, not globally optimal |
| D3. Exhaustive tiny-instance search | True optimal labels **within a finite explicitly enumerated state space** | Small instances only; valuable for calibration |
| D4. SymPy/open-source CAS endpoints | Optional additional output targets or regression tasks | Licence checked; verify independently; endpoint does not reveal strategy |
| D5. Curated real WolfSymb research tasks | In-distribution usefulness and transfer | Keep structurally separate from generated tasks |

### 7.2 Data generation pipeline

1. Choose domain (`ring`, `clifford`, `graded`, later `tensor`), context and requested goal.
2. Generate a well-typed compact seed from a grammar; optionally choose a benchmarked named target form.
3. Apply 1–12 **certified reverse transformations** with controlled branching and allowed temporary growth.
4. After each move, run L0; reject no-op, trivial cycle, capture, invalid guard, dimensional mismatch or uncheckable identity.
5. Enumerate legal actions at each scrambled state under the **same rules and matcher** used for inference.
6. Record all known valid actions on recorded oracle paths; optionally run bounded beam/exhaustive search to identify alternatives.
7. Save the state, candidate set, goal, proof references, teacher trajectory, quality labels, enumeration-completeness flags and provenance.
8. Replay the full trajectory with the reference checker **before** admission to the dataset.
9. Deduplicate by canonical **structural problem signature**, not raw pretty-printing or a random seed.
10. Split by seed family/template, grammar production, identity family and expression complexity **before** generating related scrambles into train/validation/test.

### 7.3 Scope of the initial synthetic grammar

**Ring fragment:** exact rational coefficients; sums, products, powers of nonnegative integer degree; named variables; selected rational functions whose denominators are constrained and tracked. Rules: distributivity, collecting, binomial identities, common denominator, cancellation with explicit nonzero assumptions, polynomial factor patterns.

**Clifford/graded fragment:** finite-length ordered words, contracted and free Lorentz indices, explicit Clifford sign and dimension, CAR/CCR or Grassmann generators. Rules: anticommutator expansion, contraction, normal-ordering, signed permutations, explicitly checked trace rules. Keep gamma-five **out** of v0.

**Later tensor fragment:** permutations and Bianchi/Schouten generators with valid sector/convention metadata, plus contraction graphs generated from typed spaces; use WolfSymb's real canonicaliser, not ad-hoc invented symmetries.

### 7.4 Important anti-leakage split

Never use an ordinary random split of heavily scrambled copies. Introduce at least four evaluation splits:

- **IID held-out:** same grammar families, new seeds.
- **Compositional:** combinations of rule families absent as combinations in training.
- **Length/complexity extrapolation:** scramble depth and AST size outside training range.
- **Real problems:** hand-curated research calculations unrelated to the generator templates.

Additionally, hold out selected **seed normal forms, algebraic relations and goal recipes**. Report the overlap detector results. If a task is a simple alpha-renaming of a training task, it is not a genuinely novel test.

### 7.5 Dataset format

Use compressed JSON Lines for the reference corpus; Arrow/Parquet can be added for throughput. **Do not deserialize pickle from external datasets.** Every record includes:

```json
{
  "schema": "wolfsymb.neural.dataset.v1",
  "domain": "clifford",
  "problem_id": "sha256:...",
  "source_family": "gamma_sandwich",
  "split": "train",
  "scramble_depth": 5,
  "rule_set_digest": "sha256:...",
  "context_digest": "sha256:...",
  "goal_digest": "sha256:...",
  "state_ast": {"kind": "..."},
  "candidates": [{"action_id": "sha256:...", "rule_digest": "sha256:..."}],
  "teacher": {
    "label_type": "verified_trajectory",
    "good_action_ids": ["sha256:..."],
    "exhaustive": false,
    "remaining_steps_on_path": 3,
    "best_observed_cost": 8.0
  },
  "replay_proof_digest": "sha256:...",
  "generator_commit": "...",
  "seed": 1729
}
```

Actual generation emits complete typed candidates conforming to §4; this shortened example illustrates the provenance fields.

### 7.6 Start with modest datasets

| Dataset | Purpose | Proposed initial size |
|---|---|---:|
| `smoke` | End-to-end proof that training works | 1,000 states |
| `ring-v0` | First controlled comparison | 20,000–100,000 states |
| `clifford-v0` | Test non-greedy mathematical strategies | 50,000–200,000 states |
| `mixed-v1` | Generalisation and goal conditioning | 200,000–1,000,000 states |

These are **planning ranges, not requirements or validated sample-complexity estimates**. Monitor additional validation benefit per 10,000 states. Stop expanding the corpus if generalisation does not improve. Keep a separate fixed 2,000+ task held-out benchmark, with difficulty strata.

### 7.7 Rules for using Mathematica and `FullSimplify`

**Do not build a Mathematica-output training dataset without express licensing permission.** Wolfram's published service terms prohibit using Wolfram Services data to train or generate AI training datasets; the applicable Mathematica agreement and contractual context must be reviewed as well. A general Mathematica licence is **not** assumed to authorise this workflow. See §17.

Allowed initial approach:

- Train on the independently implemented ring, Clifford and tensor rule libraries and their synthetic trajectories.
- Use published identities and permissively licensed implementation references with provenance.
- Use SymPy as an optional **correctness/comparison oracle** and source of independently checked targets, respecting its licence.
- Keep any Mathematica comparisons separate from the training corpus unless written permission and legal review establish the intended use.

SymPy/Mathematica `simplify` endpoints do not expose the intermediate action sequence, so even with permission they are *weak endpoint teachers*. The main training signal should be generated trajectories and search.

---

## 8. Local Mac setup and training workflow

### 8.1 Why MLX first

Apple's MLX provides GPU-accelerated tensor operations, automatic differentiation, `mlx.nn` and optimisers on Apple silicon. Your M5 Max with **128 GB unified memory** is ample for experimenting with models in the proposed size range. However, **unified memory is shared by the operating system, symbolic data generation and the GPU**, so 128 GB does **not** mean 128 GB should be reserved for the model.

MLX requires a **native Apple-silicon Python**, not a Rosetta x86_64 interpreter. Current official MLX installation guidance lists macOS 14+ and Python 3.10+; the specified Tahoe version meets the macOS requirement. See §17.

**Recommended initial environment:** native arm64 Python 3.12 or 3.13 in a dedicated venv, MLX and NumPy, plus pytest, hypothesis and data/telemetry libraries. Avoid installing heavyweight LLM stacks for a 200K-parameter model.

### 8.2 One-time setup (commands for the future repository)

```bash
# Terminal on the M5 Max — commands apply once the standalone repo exists.
# System prerequisites: Xcode Command Line Tools and native arm64 Python.
xcode-select --install  # Skip if already installed
uname -m                # Expect: arm64
python3 --version
python3 -c 'import platform; print(platform.machine())'  # Expect: arm64

# Clone your private or public standalone module repo here.
cd wolfsymb-neural
python3 -m venv .venv
source .venv/bin/activate
python -m pip install --upgrade pip
python -m pip install -e '.[train-mlx,dev]'

# Minimal hardware and MLX sanity checks.
python -c 'import mlx.core as mx; print(mx.array([1,2,3]) * 2)'
python -m wolfsymb_neural.cli system check --json
python -m pytest -q tests/unit
```

The `.[train-mlx,dev]` extras and CLI are **deliverables the agent must implement**; they are not claims that they are already installable. `xcode-select --install` can report that tools are already present, which is fine.

### 8.3 A zero-cloud workflow

```bash
# All commands below are TARGET CLI commands to implement.

# Stage 1: dry-run smoke experiment (small model, short corpus)
wsn generate --config configs/scalar_v0.yaml \
  --examples 1000 --seed 1729 --output data/smoke
wsn validate-data data/smoke --check-proofs --check-splits
wsn train --config configs/tiny_mlx.yaml \
  --data data/smoke --output runs/smoke --device gpu
wsn evaluate --checkpoint runs/smoke/best.safetensors \
  --suite benchmarks/tasks/smoke.yaml --report runs/smoke/report.json

# Stage 2: first real local training experiment
wsn generate --config configs/scalar_v0.yaml \
  --examples 100000 --seed 2026 --output data/ring_v0
wsn train --config configs/tiny_mlx.yaml \
  --data data/ring_v0 --output runs/ring_tiny_v0 --device gpu
wsn evaluate --checkpoint runs/ring_tiny_v0/best.safetensors \
  --suite benchmarks/tasks/ring_holdout.yaml \
  --compare greedy,beam --report runs/ring_tiny_v0/eval.json

# Stage 3: noncommutative/Clifford experiment
wsn generate --config configs/clifford_v0.yaml \
  --examples 100000 --seed 2027 --output data/clifford_v0
wsn train --config configs/small_mlx.yaml \
  --data data/clifford_v0 --output runs/clifford_small_v0 --device gpu
wsn evaluate --checkpoint runs/clifford_small_v0/best.safetensors \
  --suite benchmarks/tasks/clifford_holdout.yaml \
  --compare greedy,beam --report runs/clifford_small_v0/eval.json
```

`wsn` is a proposed console entry point. Agent must ensure the smoke command runs end-to-end and that `--help` describes each command correctly.

### 8.4 Resource defaults for this Mac

| Setting | Proposed starting value | Reason |
|---|---|---|
| Architecture | tiny ~0.2M params | Establish pipeline first |
| Sequence length | 128 | Cheap initial attention |
| Batch size | 64 (then benchmark 128/256) | Avoid confusing large batches with progress |
| Candidate set | Variable; rank in chunks of 32–64 | Avoid dropping legal candidates |
| Numeric precision | float32 first; bfloat16 mixed later if supported | Simplify debugging |
| Data-generator workers | 4 initial CPU workers, tune empirically | Keep interactive macOS responsive |
| Experiment working-set target | **< 16–24 GB** initially | Conservative, not a hardware limit |
| Larger experiments | Profile before increasing toward 32–48 GB | Leave substantial OS/headroom |
| Checkpoint frequency | Every 500–2,000 optimiser steps and each validation | Recover from interruptions |
| Validation | At least once per epoch / scheduled steps | Watch overfitting and solve rate |
| Training budgets | Time-, step- and memory-limited; user configurable | No unbounded jobs |

The exact feasible batch sizes, speed and memory use **must be measured** on the user's M5 Max; do not invent tokens/s, training hours or GPU utilisation figures. Report `mx.get_active_memory()`, `mx.get_peak_memory()`, RSS and system memory pressure. Pause or decrease batch size if macOS starts swapping heavily.

### 8.5 macOS health checks and common failures

```bash
system_profiler SPHardwareDataType  # Confirm chip and memory; do not publish serial number
sysctl -n hw.memsize               # Total system RAM in bytes
memory_pressure                   # OS-wide pressure; run when diagnosing swapping
```

- **MLX installation fails:** check `uname -m` and `platform.machine() == 'arm64'`; reinstall native Python if running under Rosetta.
- **Too much memory or large kernel-compilation overhead:** reduce batch/sequence buckets; inspect MLX active/peak/cache memory and system pressure.
- **Unsupported operation / training inconsistency:** first reduce to a CPU reference test, then compare MLX outputs; use PyTorch MPS only as a **separate diagnostic/alternative**, not an implicit fallback inside a benchmark.
- **Thermal throttling:** log sustained throughput, temperature/power diagnostics where accessible and cooling conditions; do not infer model-quality problems from training speed.
- **Nonrepeatable GPU training:** persist seeds, data order, code and library versions; require statistically reproducible quality, not unpromised bit-identical GPU weight files.

### 8.6 Checkpoint format

Save weights as **`.safetensors`** (supported by MLX) plus an adjacent JSON manifest:

```json
{
  "schema": "wolfsymb.neural.model-manifest.v1",
  "model_arch": "tiny-transformer-action-ranker-v0",
  "parameter_count": 235000,
  "training_backend": "mlx",
  "weights": "best.safetensors",
  "weights_sha256": "computed-at-export",
  "tokenizer_digest": "...",
  "ruleset_digests": ["..."],
  "supported_domains": ["commutative_ring"],
  "protocol_schema": "wolfsymb.neural.problem.v1",
  "training_data_digest": "...",
  "training_config_digest": "...",
  "git_commit": "...",
  "evaluation_report": "eval.json",
  "known_limits": ["max_tokens=128", "no_tensor_graphs"]
}
```

The numeric parameter count above is a **placeholder example**; the real exporter must compute and verify it. Export also the label maps and exact goal/cost-function versions. Do not put arbitrary Python pickles into a model checkpoint or allow checkpoint loading to execute code.

---

## 9. Inference and neural-guided search

### 9.1 Target `simplify_one_step`

```python
from wolfsymb.neural import NeuralPolicy

policy = NeuralPolicy.load("models/clifford-v0.safetensors")
step = simplify_one_step(
    expr,
    rules=my_ruleset,
    target=Form.clifford_antisymmetric(),
    prefer=Prefer.lexicographic(
        Prefer.fewer_terms(), Prefer.smaller_dag()
    ),
    policy=policy,
    on_no_action="return",
    certify=True,
    budget=budget(milliseconds=250, candidates=4096),
)

# Returned information:
step.before
step.after
step.action_id
step.rule_digest
step.policy_score
step.certificate
step.goal_met
step.enumeration_complete
step.search_status
```

This API is a **proposed wrapper around** existing TL-1 `transform`. `simplify_one_step` is not a promise to strictly decrease the immediate expression cost. A companion `strategy=Strategy.neural(...)` will execute multiple steps under a budget.

### 9.2 Search algorithm: candidate-scoring beam

```text
function neural_beam(initial, goal, rules, B, beam_width):
    frontier := [initial]
    visited := {canonical_semantic_key(initial)}
    best_valid := initial
    proof := empty_DAG

    while budget_remaining(B) and frontier nonempty:
        successors := []
        for state in frontier:
            candidates, completeness := enumerate_legal_actions(state, rules, B)
            ranked := model.rank(state, goal, candidates)  # heuristic only
            for action in ranked within explicit expansion budget:
                next, certificate := kernel.apply_and_verify(state, action)
                if certificate invalid: record_error; continue
                if next violates type/context constraints: continue
                next_key := canonical_semantic_key(next)
                if next_key in visited: continue
                visited.add(next_key)
                proof.add(certificate)
                successors.add(next)
                if hard_form_met(next, goal) and better_than(next, best_valid, goal):
                    best_valid := next
        frontier := select_beam(successors, learned_rank + objective + exploration)
        if unbudgeted_search_complete: break

    return best_valid, proof, actual_completion_flags, search_stats
```

**Important refinement:** the implementation should maintain **`best_goal_candidate` separately from `best_valid`**. The original input is always a valid equivalent candidate but may fail the hard goal. An unfinished search can return the best proved expression found so far **and explicitly report `goal.met=False`**. It must not pretend a goal was satisfied.

### 9.3 Exploration, stopping and fallbacks

- `beam_width=1` is the greedy learned baseline, but use wider beams for tasks where local enlargement helps.
- Detect cycles by canonical semantic identity; record rule-direction loops and useless no-ops.
- Never drop a valid branch merely because its immediate term count increases; instead impose a bounded temporary-growth allowance.
- Use score fusion with documented coefficients: learned action logit, value estimate, hard-form progress and deterministic cost, not an opaque `if` chain.
- Stop only by named conditions: goal reached, strict improvement no longer observed for N rounds, proven normal form, frontier exhaustion, budget, or user cancellation.
- Report visited nodes, candidates matched and scored, proof steps, total time, infer time, generator time and bytes allocated.
- If policy scores are invalid (`NaN`, incompatible model, unsupported domain), fall back without applying an unverified action.

### 9.4 Where the neural component should **not** run

Do **not** call a neural model for:

- Integer/rational coefficient folding, L0 structural normalisation.
- A deterministic polynomial GCD or a known fast FLINT algorithm.
- Proven efficient and complete L1 mono-term canonicalisation.
- An indexed tensor identity with a known certified unique-sector normal form that is cheap to compute.
- A rule set with exactly one legal step whose application is explicitly requested.

Provide a measured dispatch policy: `auto` compares estimated symbolic search difficulty and inference cost before deciding whether to use the model. The user can force `policy="deterministic"` or `policy="neural"`.

### 9.5 Determinism and trust

1. Proof correctness must be identical with and without neural guidance.
2. Fixed checkpoint + fixed schema + fixed sorted candidates + fixed deterministic CPU inference should give reproducible ranking.
3. GPU floating-point ties can shift near machine precision; use a published score tolerance and canonical-ID tie-break. **Do not promise byte-identical decisions across all hardware without measuring.**
4. Persist model hash and score/fusion version in traces and checkpointed jobs.
5. A heuristic `PolicyDecision` is never labelled `certified`. The **resulting rewrite** may be certified if and only if the trusted checker accepts the underlying rule instance and its assumptions.

---

## 10. Training algorithm and curriculum

### 10.1 First research stages

**Stage A — imitation of reversing a scramble**

- Input: scrambled state, target goal, complete legal candidate set.
- Labels: all recorded successful inverse actions; if only one is known, declare labels partial.
- Objective: masked listwise action ranking.
- Measurements: action accuracy, multi-positive recall, trajectory replay, solve rate and proof acceptance.

**Stage B — train against a search teacher**

- On small states, run exhaustive graph search or finite e-graph saturation and label all best actions **within the declared finite search space**.
- On larger states, use a deterministic wider beam; retain top-k verified trajectories with **teacher budget and status**.
- Distil into smaller policy; compare to Stage A on held-out research tasks.

**Stage C — goal-conditioned multi-domain**

- Train a mixture of scalar factored/expanded, Clifford antisymmetric, graded/normal-order forms.
- Balance domains and goal variants; avoid collapsing to the dominant data source.
- Evaluate transfer to unseen goal combinations and new rules within the same algebra.

**Stage D — value head and iterative self-improvement**

- Use the current policy to propose bounded search trajectories.
- Recheck every candidate and keep only valid ones.
- Produce additional labels when model-guided beam finds a shorter verified solution than the prior teacher.
- Retrain under a frozen evaluation suite. Never relabel a test item into training.

### 10.2 Training loop pseudocode

```python
# Conceptual backend-independent loop; not complete MLX program.
for batch in dataset:
    states = encode_ast(batch.states, batch.contexts, batch.goals)
    candidates, mask = encode_candidates(batch.candidates)
    logits, values = model(states, candidates, mask)

    loss_policy = multi_positive_listwise_loss(
        logits, batch.good_action_masks, mask,
        ignore_unlabelled=True,
    )
    loss_value = bounded_value_loss(
        values, batch.observed_search_costs, batch.value_label_quality,
    )
    loss = loss_policy + lambda_value * loss_value
    backprop_and_update(loss)

    if validation_due:
        report = evaluate_with_full_symbolic_rollouts(model)
        save_best_only_if_predefined_metric_improves(report)
```

**A pure classification score is not the release metric.** The essential validation is a full symbolic rollout under equal end-to-end compute budgets, with proof verification.

### 10.3 Sampling and curriculum

- Begin with shallow scrambles (1–3 steps), then increase to 4–8 and 8–12.
- Use exact rational coefficients and short words first; gradually increase sizes, spaces and symbolic dimension complexity.
- Include *negative* choices that are legal but inefficient and rules that temporarily increase expression size.
- Include undecidable guards and absent conventions as tasks where no action should be applied.
- Train with different hard target forms for the same input; this is essential to learn that simplification is **not a unique canonical output**.
- Check domain and goal balance in every batch; publish frequency histograms.

---

## 11. Benchmarks and precise merge gates

### 11.1 Four kinds of measurements

| Category | Metrics |
|---|---|
| **Mathematical soundness** | Verified-step fraction; invalid-rule attempts; guard errors; convention errors; false certified claims |
| **Outcome quality** | Solve rate; final hard-goal attainment; final terms/DAG nodes; objective cost; improvement over input |
| **Efficiency** | End-to-end time incl. enumeration + ML inference + kernel steps + verification; CPU/GPU memory; number of explored candidates; p50/p95 latency |
| **Generalisation** | IID, new seeds, new identity families, longer ASTs, higher scramble depth, new goal recipes, real research expressions |

Maintain a **Pareto frontier** instead of hiding loss of speed behind gain in solve rate or vice versa. Measure CPU inference separately because an interactive CAS may need the GPU for other workloads.

### 11.2 Baseline protocol

All policies receive the **same**:

- rule sets, algebra contexts, target forms, preference functions and soundness requirements;
- test expressions and random seeds;
- time budget and memory budget;
- candidate generation and proof-checking algorithms;
- maximum expanded states and maximum expression nodes.

Report an additional **equal-number-of-expanded-states** comparison to isolate search intelligence from raw inference overhead. Count candidate generation in wall time. Report unsupported and timed-out tasks, never silently discard them.

### 11.3 Proposed acceptance thresholds (set before hold-out evaluation)

**Standalone Gate S0 (engineering):**

- 100% schema-valid dataset records; 100% admitted training trajectories replay through the toy checker.
- End-to-end local smoke training completes, saves `.safetensors`, reloads, and scores candidates again.
- A deterministic no-neural baseline is fully runnable and reported.
- All generated evaluations reproducible from pinned code/config/seeds within documented numerical tolerances.

**Standalone Gate S1 (evidence of learned value):**

- On a preregistered hard hold-out family, **≥10 percentage-point** solve-rate improvement over greedy at a fixed search budget, **or** ≥20% fewer expansions at matched solve rate.
- Report alongside a stronger **non-neural beam** reference; neural model must at least achieve a **measurable Pareto gain** versus it (not necessarily win every task).
- End-to-end wall time including ML overhead measured and published; *no performance claim* if policy improves expansion count but is slower overall.
- No invalid accepted algebraic step (any would block integration).
- Three independent seeds/models for quality stability, with confidence intervals.

**WolfSymb Gate I1 (integration):**

- No modification to core rules, expression equality, proof checker or assumptions.
- Exact match and action replay round-trips across `ToyKernelAdapter`/`WolfSymbAdapter` on the mutually supported fragment.
- CPU/no-model/no-MLX path passes the full deterministic symbolic test suite.
- All output `TransformResult` fields (trust, form, completeness, optimality, provenance) remain truthful.
- Neural strategy is **opt-in** until a separate project decision enables it by default.

These thresholds are **design proposals**, not claims about expected measured performance. They should be adjusted only by a documented preregistration amendment before examining the hold-out results.

### 11.4 Suggested benchmark task families

| Suite | Example | Primary failure mode |
|---|---|---|
| P01 | Factor vs expand \((x+y)^n\) for varying \(n\) | Model always prefers smaller current expression |
| P02 | Rearrange/cancel rational expression with assumptions | Incorrect cancellation at poles |
| P03 | Factor multivariate sparse polynomials | Neural overhead worse than FLINT |
| C01 | \(\gamma^a\gamma^b\gamma_a\) in symbolic \(D\) | Greedy rejects useful longer step |
| C02 | Even gamma traces in symbolic \(D\) | Context/trace normalisation confusion |
| C03 | Graded products and signs | Incorrect sign or illegal reorder |
| N01 | Weyl \(PQ=QP+1\); different target word orderings | Orientation cycles |
| N02 | CAR normal ordering | Ignores contraction terms |
| T01 (later) | Dummy-index renamings | Overfits printed index names |
| T02 (later) | Bianchi/Schouten identities in integer dimension | Wrong dimension or missing guard |
| A01 | Same input, different target form | Ignores goal conditioning |
| A02 | Tight resource budget; thousands of legal AC matches | Silent truncation, bad overhead |
| A03 | Missing gamma5/conventions | Guesses a convention |
| A04 | New longer expressions and unseen identity compositions | Memorises scramble generator |

**Do not compare a proposed neural simplifier only to SymPy's global `simplify()` and call it superior.** Compare with the best relevant specialised deterministic algorithms and equal-search-budget baselines.

---

## 12. Tests the separate agent must write

All code below is **executable-style target API**, not presently implemented. Each test needs fixtures with explicit algebra contexts and a reference checker.

### 12.1 Correctness and legal-action confinement

```python
def test_policy_cannot_invent_a_rule(toy_clifford_problem, trained_policy):
    legal = {a.action_id for a in toy_clifford_problem.candidate_set}
    decision = trained_policy.rank(toy_clifford_problem)
    assert set(decision.ranked_action_ids) <= legal


def test_every_selected_step_is_verified(adapter, trained_policy, corpus):
    for problem in corpus:
        decision = trained_policy.rank(problem)
        if not decision.ranked_action_ids:
            continue
        step = adapter.apply_verified(problem, decision.ranked_action_ids[0])
        assert adapter.check(step.certificate).accepted


def test_model_absence_does_not_change_core_algebra(adapter, problem):
    assert adapter.simplify(problem, policy=None).trust.is_checkable
```

### 12.2 Goal conditioning

```python
def test_same_expression_can_have_different_goals(adapter, policy, x, y):
    e = x*x - y*y
    r_factor = adapter.transform(e, target="factored", policy=policy)
    r_expand = adapter.transform((x-y)*(x+y), target="expanded", policy=policy)
    assert r_factor.goal.met and r_expand.goal.met
    assert adapter.equivalent(r_factor.value, e)
    assert adapter.equivalent(r_expand.value, e)
```

Do not assert that a specific heuristic model always reaches the goal before it has been trained; keep this as an **acceptance test with a pinned model/fixture**, not a unit test for random initial weights.

### 12.3 Context, hygiene and parity

```python
def test_alpha_renaming_does_not_change_action_ranking(adapter, policy, expr):
    p = adapter.problem(expr)
    renamed = adapter.alpha_rename_dummies(expr, seed=19)
    q = adapter.problem(renamed)
    assert equivalent_action_rankings(policy.rank(p), policy.rank(q),
                                      canonicalize=adapter.action_correspondence)


def test_ordered_words_not_sorted_as_commutative(adapter, policy, P, Q):
    p = adapter.problem(P*Q)
    q = adapter.problem(Q*P)
    assert p.expression_digest != q.expression_digest


def test_unproved_guard_never_applied(adapter, policy, unknown_guard_case):
    p = adapter.problem(unknown_guard_case)
    selected = policy.rank(p)
    for aid in selected.ranked_action_ids:
        assert p.candidate(aid).verified_guard["status"] == "true"
```

### 12.4 Data/train/security tests

```python
def test_dataset_replay(dataset, toy_kernel):
    for item in dataset:
        assert toy_kernel.check_teacher_trajectory(item).accepted


def test_split_by_seed_family_not_random_row(generator):
    ds = generator.build_splits(seed=1729)
    assert not (ds.train.seed_family_hashes & ds.test.seed_family_hashes)


def test_checkpoint_schema_guard(policy_loader, incompatible_checkpoint):
    with pytest.raises(ModelCompatibilityError):
        policy_loader.load(incompatible_checkpoint)


def test_untrusted_checkpoint_never_unpickles(load_model, crafted_file):
    with pytest.raises((InvalidCheckpoint, ModelCompatibilityError)):
        load_model(crafted_file)
```

### 12.5 Model consistency, budgets and fallback

- Same checkpoint and canonical candidate set must yield the same **deterministic CPU ranking**.
- MLX logits agree with CPU reference within stated tolerances on golden fixtures.
- A forced MLX error causes a reported deterministic fallback, not an unverified action.
- A model requested on an unsupported algebra/context returns `PolicyUnavailable`.
- 1, 100 and 10,000 candidate cases respect memory/time budgets and record incomplete enumerations.
- Search with a low step budget reports `budget_exhausted`, best proved expression and truthful goal status.
- Repeated rewrite cycles are detected.
- None of these tests consult the neural logits to decide a mathematical equality.
- Data ingestion bounds depth, decoded bytes, AST nodes and sequence lengths.

---

## 13. Milestones for the independent agent

**These are ordered deliverables, not fixed promises about elapsed time.** Suggested sprint numbers are planning conveniences; advance only when the exit tests pass.

| Milestone | Work | Deliverable / exit gate |
|---|---|---|
| **N0 — Contract & baseline** | Choose licence; build protocol schemas and toy typed AST; greedy and beam baselines; Mac healthcheck | `wsn system check`, `wsn baseline`, proof-checked fixtures |
| **N1 — Data** | Certified scramble generator; replay, dedup and structural splits; 1K/20K datasets | `wsn generate`, `validate-data`, reproducible manifest and leakage tests |
| **N2 — Local MLX** | Tiny candidate ranker, training loop, safetensors checkpoints, validation and resume | `wsn train` on M5 Max; small smoke model saved and reloaded |
| **N3 — Search & benchmark** | Neural greedy/beam; calibrated latency; goal conditioning; multi-seed evaluation | Reproducible report vs B0–B4 and S1 gate decision |
| **N4 — Clifford/graded** | Extend toy kernel, signed typed data, non-greedy trajectories | Clifford suite with exact symbolic convention tests, honest hold-outs |
| **N5 — Read-only WolfSymb adapter** | Import actual candidates, normalise typed AST, return rankings; no algebra mutations | Cross-kernel action-correspondence and protocol conformance |
| **N6 — Optional integration** | TL-1 `Strategy.neural` adapter, trace+proof, optional extra, native runtime policy | PR to main project only after I1; no core ML dependency |

### 13.1 What the agent reports at the end of each milestone

Create `reports/status.json` and a brief Markdown summary with:

- files/modules implemented and precise `implemented` / `partial` / `stub` status;
- test command and pass counts;
- exact software/dependency versions and git commit;
- experiment commands, data/model digests and results;
- CPU/GPU peak memory, wall time, and any Mac-specific problems;
- failure cases (including negative benchmarks);
- unresolved semantic or licensing questions;
- **the smallest runnable next task**.

Do not claim an experimental success based solely on training loss or imitation accuracy.

### 13.2 First ten independent tickets

| Ticket | Task | Done when |
|---|---|---|
| NN-001 | `Problem` / `CandidateAction` / `PolicyDecision` schemas | Structural tests and canonical serialisation pass |
| NN-002 | Typed toy ring AST + L0 | Equality, factor/expand, exact rational and error tests pass |
| NN-003 | Quoted rule patterns + legal-candidate enumerator | Every candidate actually replays; unknown guards excluded |
| NN-004 | Beam/greedy deterministic baselines | Can complete designated golden examples without ML |
| NN-005 | Seeded scramble/unscramble generator | 1K corpus with proof replay, no-op/cycle rejection |
| NN-006 | Dataset splits/dedup and provenance | Leakage tests and manifest validation pass |
| NN-007 | Tiny MLX ranker + CPU reference | Golden logits agree within tolerance |
| NN-008 | M5 Max train/eval CLI + checkpointing | Smoke training, restart and reload work locally |
| NN-009 | Goal-conditioned search + diagnostics | Returns certified steps and honest incomplete status |
| NN-010 | Held-out benchmark harness + report | Baselines and neural compared under matched budgets |

After NN-010: extend to Clifford and graded algebra (NN-011 onward) rather than prematurely implementing a large tensor algebra inside the neural repository.

---

## 14. Separate agent — copy/paste work order

> ### Mission: build `wolfsymb-neural` independently
>
> You are an autonomous software-research agent developing the neural simplification-policy module for **WolfSymb**, a new verifiable symbolic-algebra system. Your output is a standalone Python repository which trains *locally on an Apple M5 Max MacBook Pro with 128 GB unified memory*, uses MLX as the first training backend, and will later integrate via a declarative typed action protocol.
>
> **Do not touch the main WolfSymb repository or change mathematical semantics.** Implement the published `Problem`, `CandidateAction` and `PolicyDecision` contracts; use a small self-contained typed toy kernel for ring and then Clifford/graded algebra. Every generated training trajectory and every selected rewrite must be replayed and checked by the deterministic toy executor. The model ranks legal candidates; it never writes an unchecked answer or invents algebraic rules.
>
> Start with NN-001–NN-004: schemas, toy ring kernel, matcher and deterministic baselines. Then NN-005–NN-008: generator, structural split, MLX tiny ranker, local smoke training and safe checkpoints. Then NN-009–NN-010: search, end-to-end comparisons and reports. Do not attempt WolfSymb integration before those gates pass.
>
> **Required commands to make real:** `wsn system check`, `wsn generate`, `wsn validate-data`, `wsn train`, `wsn evaluate`, `wsn baseline`, `wsn inspect-checkpoint`. Provide reproducible configuration YAMLs and CI/unit/property tests. Model loading must never unpickle untrusted objects.
>
> Preserve `Form` hard constraints and `Prefer` soft ordering. Record all rules/context/model/schema/goal digests. Never use Mathematica/FullSimplify outputs for training without written permission and licence review. Only independent synthetic algebra and appropriately licensed open-source datasets are allowed in the initial implementation.
>
> **How to report:** commit a working, tested increment at each milestone; update `reports/status.json` with factual support/limitations; attach the exact commands, dataset hash, model hash, validation curves, held-out solve rates, total runtime and negative results. A good result is a measured end-to-end gain over matched non-neural baselines with zero unchecked algebraic steps.

**Agent execution rule:** this is a work order for the external coding agent. No background execution, agent delegation or Mac access is implied by this document; a person must initiate the agent and its local commands.

---

## 15. Integrating into the main WolfSymb package

When the actual WolfSymb kernel exists, the planned user-visible interface is:

```python
from wolfsymb import simplify, budget
from wolfsymb.transform import Strategy, Form, Prefer
from wolfsymb.neural import NeuralPolicy

policy = NeuralPolicy.load("~/.wolfsymb/models/clifford-small.safetensors")

result = simplify(
    expression,
    strategy=Strategy.neural(
        policy=policy,
        search="beam",
        beam_width=8,
        max_depth=12,
        fallback="deterministic",
    ),
    target=Form.clifford_antisymmetric(),
    prefer=Prefer.lexicographic(
        Prefer.fewer_terms(),
        Prefer.smaller_dag(),
    ),
    certify=True,
    budget=budget(seconds=3, nodes=50000),
)

print(result.value)
print(result.goal.met)
print(result.trust)
print(result.policy_provenance)
print(result.stats)
```

`Strategy.neural` is added **without breaking** TL-1's `Strategy.once`, `.repeat`, `.pipeline`, `.focus`, `.branch` and existing forms. The model may suggest phase ordering but the selected phase must be within the declared rule set and authorised strategy.

### 15.1 Dependency packaging

```text
wolfsymb                 # C++/Python engine, always runs without neural package
wolfsymb[neural-cpu]     # portable small inference, when implemented
wolfsymb[neural-mlx]     # Mac inference and possibly training extras
wolfsymb-neural          # standalone trainer/research project, initially separate
```

Those names/extras are proposals. Resolve actual packaging only after verifying platform support and dependency licences. WolfSymb's symbolic correctness tests must run **without any neural extra**.

### 15.2 Model compatibility gates at load time

Check protocol schema, architecture, tokeniser, feature schema, supported algebra/contexts, intended rule-set family, dimensions/conventions, exported weights checksum, context feature requirements and model capabilities. Rule-version mismatch is a **hard incompatibility by default**; only an explicit compatibility map may relax it.

### 15.3 Agent and Wolfbook interface

Expose `policy.status`, `model.manifest`, `ranked_action_ids`, `policy_score`, `fallback_reason`, `goal_progress`, `time_in_matcher`, `time_in_network`, `time_in_verifier`. MCP and JSON-RPC clients receive **handles and summaries**, not thousands of candidates by default. Wolfbook may display the actual selected step, alternatives, graph location, proof and objective change.

---

## 16. Risk register and open decisions

| Risk | Mitigation / test |
|---|---|
| Neural inference costs more than it saves | End-to-end benchmarks; smart bypass for simple expressions |
| Learns the reverse scramble generator, not real simplification | Structural hold-outs, real tasks and search-teacher relabelling |
| Model chooses too many legal but useless steps | Cycle detection, value head, diversity beam, stop/fallback |
| Rule or convention mismatch at deployment | Versioned manifests and strict compatibility guard |
| Model accidentally influences mathematical truth | Read-only ranker; independent deterministic checker |
| Giant match spaces, especially AC/tensor graphs | Candidate budgets and truthful completeness; chunked scoring |
| Incorrect signs/index capture | Only kernel-created actions and certified step replay |
| Hardware portability | CPU reference; optional Mac MLX; portable runtime benchmark later |
| Mac GPU/Metal operations or precision drift | CPU golden tests, numerical tolerance checks, pinned versions |
| Excessive memory use on 128GB machine | 16–24GB initial target, monitor pressure and real peak |
| Slow data generation dominates GPU training | Cache state/candidates, parallel deterministic workers, profile the generator |
| Synthetic data leaks into hold-out | Family-level split before scrambling; explicit overlap audit |
| Licensing around Mathematica datasets or research code | No such training without permission; record external code provenance |
| Benchmark is unfair | Identical matcher, rules, budget, targets, proof cost and test split |
| Neural module delays WolfSymb kernel | Separate repo/agent, contract-first, integration only when proven useful |

### 16.1 Decisions deferred to evidence

1. **MLX vs PyTorch MPS:** MLX is the default; compare performance only after pipeline correctness is established.
2. **Transformer vs graph ranker:** token sequence first, graph structure later, based on binder/index invariance failures.
3. **Best action vs value head:** start with policy only; add value after measuring non-greedy tasks.
4. **One policy vs expert policies:** initially separate ring/Clifford domain IDs; decide after multi-domain benchmark.
5. **Portability:** no premature ONNX exporter; require a round-trip test and CPU numerical agreement first.
6. **When to enable neural `auto`:** keep opt-in until inference overhead and held-out usefulness warrant dispatch.
7. **Teaching with larger search:** use it only when its additional label quality outweighs teacher-generation cost.
8. **Whether to train on user calculations:** opt-in data collection with provenance and explicit consent; never silently upload notebooks, research files or expressions.

---

## 17. Sources and prior art (checked 22 October 2026)

These references support the feasibility and choice of tools. They do **not** establish that WolfSymb's proposed model, timings or release thresholds have already been demonstrated.

1. **D. Shih (2026)**, *Learning to Unscramble: Simplifying Symbolic Expressions via Self-Supervised Oracle Trajectories*. Introduces self-supervised reverse scrambling and stepwise symbolic policies in dilogarithm and spinor-helicity algebra. https://arxiv.org/abs/2603.11164
2. **Associated public research repository:** https://github.com/davidshih17/RL_dilogs_claude — study the paper and implementation concept; **check source/dataset licence before copying or reusing anything**.
3. **Apple MLX overview and docs:** https://opensource.apple.com/projects/mlx/ ; https://ml-explore.github.io/mlx/ ; https://github.com/ml-explore/mlx
4. **MLX installation requirements:** https://github.com/ml-explore/mlx/blob/main/docs/src/install.rst — native arm64 Python on macOS 14+.
5. **MLX training examples:** https://github.com/ml-explore/mlx-examples (including the minimal MNIST example and transformer training example).
6. **MLX neural modules and optimisers:** https://ml-explore.github.io/mlx/build/html/python/nn.html ; https://ml-explore.github.io/mlx/build/html/python/optimizers/_autosummary/mlx.optimizers.AdamW.html
7. **MLX safe weight serialisation:** https://ml-explore.github.io/mlx/build/html/usage/saving_and_loading.html — `.safetensors` support.
8. **PyTorch MPS notes:** https://docs.pytorch.org/docs/main/notes/mps.html — GPU on Apple hardware, with documented limitations, including lack of MPS `float64`.
9. **Wolfram Terms of Use:** https://www.wolfram.com/legal/terms/wolfram/ — restrictions concerning AI model training and datasets derived from Wolfram Services; assess applicable Mathematica agreement before any such data collection: https://www.wolfram.com/legal/agreements/wolfram-mathematica/ .
10. **WolfSymb's predecessor specifications, locally supplied in the conversation:** IndexCAS Implementation Plan v5/v6, and `IndexCAS Transformation Language — Technical Specification (TL-1)`. These govern mathematical semantics, proof obligations and transformation interfaces. **WolfSymb is the product name for all future documents.**

---

## 18. Immediate launch checklist

- [ ] Create independent `wolfsymb-neural` repo; add this plan as `AGENT_TASK.md`.
- [ ] Choose/pin package licence and dependencies; record source provenance.
- [ ] Make schema and toy kernel tests pass **before** building a neural model.
- [ ] Implement `wsn system check` for native arm64/macOS/MLX; hide device serial number in reports.
- [ ] Verify a 1,000-state seed-controlled synthetic corpus with replayable rule steps.
- [ ] Implement deterministic greedy/beam baselines and a reproducible benchmark report.
- [ ] Implement tiny MLX ranker, `wsn train` and `.safetensors` load/save.
- [ ] Run smoke training and held-out rollout locally; record real memory and wall-time figures.
- [ ] Train scalar and Clifford variants; retain negative results and failure cases.
- [ ] Freeze protocol v1; only then connect WolfSymb's real candidate enumerator.
- [ ] Review integration against TL-1, soundness and no-ML fallback gates.

### Final recommendation

**Build the smallest useful system that learns *strategy*, not symbolic mathematics.** The right first experiment is: a certified toy ring and Clifford executor, reverse-scrambled trajectories, a ~200K-parameter MLX ranker trained locally on the M5 Max, and a fixed evaluation comparing it with deterministic beam search. Only merge into WolfSymb when there is a measured gain and the symbolic engine remains fully in charge of truth.
