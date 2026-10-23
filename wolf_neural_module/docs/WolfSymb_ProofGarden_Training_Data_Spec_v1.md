# WolfSymb — ProofGarden: Creative Training-Data Generation for Neural Simplification

> **Status:** Adopted scalar data-engine specification under NS-2 v2.1/NS-AUDIT-1; storage and graph-label infrastructure implemented, full data gates open (see `../reports/STATUS.md`)  
> **Version:** 1.0 — 23 October 2026  
> **Project:** WolfSymb neural simplification module (developed initially by a separate agent)  
> **Target hardware:** MacBook Pro, Apple M5 Max, 128 GB unified memory  
> **Purpose:** Generate difficult, *verifiably equivalent* expressions and useful action-level training signals so a small neural policy can learn effective, goal-dependent symbolic transformation strategies.

---

## 1. Executive summary

The best training examples for a neural simplifier are **not simply expanded expressions paired with their factored forms**. Such examples often teach the model to reverse an artificial scrambling process rather than to discover the strategic choices needed in realistic algebra.

**ProofGarden** is a standalone training-data subsystem for WolfSymb. It constructs equivalence graphs of symbolic expressions, searches those graphs for successful transformation paths, measures which decisions are genuinely difficult, and uses a progressively stronger simplifier as an adversary to generate more instructive examples.

Its central loop is:

```text
Generate mathematical seeds
        ↓
Apply verified identities to make diverse representations
        ↓
Build bounded equivalence/proof graphs
        ↓
Challenge greedy, beam, and current neural policies
        ↓
Use stronger bounded search to discover successful paths
        ↓
Verify transformations, score alternatives, record failures
        ↓
Train a small goal-conditioned policy + value estimator
        ↓
Repeat with newly discovered weaknesses
```

Each *accepted* edge is an exactly checkable application of a declared identity, with explicit algebraic context and assumptions. The neural network proposes or ranks actions but **never decides their mathematical validity**.

### 1.1 Three deliverables

1. **Independent `proofgarden` data generator:** mathematical seed templates, puzzle factories, proof graphs, bounded teacher search, score computation, difficulty detection, dataset export.
2. **A reproducible training benchmark:** ~5,000 independent seed families as an initial goal, producing an estimated 150,000–400,000 candidate graph states before deduplication/filtering, with carefully separated held-out mathematical structures.
3. **A WolfSymb integration adapter:** a stable typed interface to legal transformations and certificates; data collection and a locally trainable candidate-ranking model for Apple Silicon.

These are experimental targets, **not observed performance or a claim that the software already exists**.

---

## 2. Mathematical formulation

### 2.1 Expressions, goals, and legal actions

A puzzle consists of:

- An expression \(E\) in a typed algebraic context \(\mathcal C\).
- A declared set of mathematical identities and admissible transformations \(\mathcal R\).
- A **goal** \(G\), specifying a required form (if any) and a preference/cost over admissible representations.
- A resource budget \(B\) for search, expression growth, and verification.

A legal action is a tuple

\[
 a=(r,\ell,\sigma,d),
\]

where \(r\) is an identity/rule, \(\ell\) a match location, \(\sigma\) the typed substitution for its wildcards, and \(d\) a permitted direction. The deterministic rewriting engine checks the action and produces a new state:

\[
  E' = T_{\mathcal C}(E,a).
\]

**Important:** many identities are reversible only under stated assumptions. For example, cancelling \(x/x\) in analytic mode requires \(x\neq0\). Dataset generators must not silently use reverse transformations that change the mathematical domain, break index typing, or remove singularities.

### 2.2 Equivalence graph

For each seed, build a bounded graph

\[
 \mathcal G=(V,A),\qquad V=\{E_i\}, \quad
 A=\{(E_i,a,E_j,\mathrm{certificate})\}.
\]

Each vertex is a canonical **structural state**, including the context and domain assumptions; it is not identified solely by its printed text. Two structurally different vertices can represent the same mathematical object.

```text
                      Complicated input
                              E
                         /          \
                      E_a            E_b
                     /   \          /   \
                   E_c   E_d ------ E_e  E_f
                       \     \      /
                        \     E_g  /
                           \  |  /
                         Preferred form
```

Multiple paths may succeed. The generator stores the graph, not merely the inverse of the path used to create the input.

### 2.3 The meaning of “simpler”

Do **not** impose one global scalar notion of simplicity. A goal may demand:

- Fewest indexed tensor contractions.
- Clifford normal form (ordered basis of antisymmetrised gamma products).
- A specified Riemann-invariant or Young-tableau basis.
- Polynomial coefficients collected in \(x\), not expanded.
- Rational factored form, partial fractions, or trigonometric form.
- Minimal arithmetic operation count or minimal generated-code FLOPs.
- A prescribed operator ordering (PBW/normal order).

A goal defines a hard feasibility predicate \(F_G(E)\) and a soft cost \(C_G(E)\). Hard constraints are checked before ranking costs:

\[
\operatorname{best}_G(V') =
\underset{E\in V',\, F_G(E)}{\arg\min} C_G(E).
\]

An infeasible expression is not preferred merely because its printed form is shorter.

### 2.4 Best-known continuation scores

For an action \(a\) from \(E\), define an *empirical*, graph-limited value:

\[
 Q_{\mathcal G}(E,a;G)=\min_{p\in\mathcal P_{\mathcal G}(T(E,a))}
 \left[C_G(E_{\rm end}(p))+\lambda\sum_{e\in p}\operatorname{work}(e)\right],
\]

where only explored, verified continuations count. If none is found, the outcome is **unresolved**, not proof that the action is bad.

Use pairwise ranking targets or soft targets, for example

\[
 p^*(a\mid E,G) \propto
 \exp\!\left[-\frac{Q_{\mathcal G}(E,a;G)-Q_{\min}}{\tau}\right]
\]

on **scored** actions. Track label confidence, search coverage, teacher budget, and whether an outcome is complete or best-known. This is a heuristic search target, not a mathematical certificate of global optimality.

---

## 3. Ten complementary puzzle factories

Each factory should preserve derivation provenance and record its own parameters. Mix them during training, and reserve entire families for testing.

| # | Factory | Construction | Strategic signal |
|---:|---|---|---|
| 1 | **Proof collisions** | Independently sample distinct identity paths to equivalent states, then merge them in a proof graph. | More than one correct next move; avoids single-trajectory imitation. |
| 2 | **Hidden cancellations** | Embed cancelling identities into unrelated expressions, independently transform each term, and disguise dummy labels or factor order. | Discover nonlocal cancellations and expose a hidden common structure. |
| 3 | **Complexity traps** | Search for states where every useful path initially increases the goal cost before eventually decreasing it. | Learn when to expand before contracting or change basis before reducing. |
| 4 | **Adversarial puzzles** | Maximise failure of the current policy subject to an independent stronger teacher succeeding within budget. | Curriculum focused on the model's actual weaknesses. |
| 5 | **Goal reversals** | Supply identical expressions with different goals (factor, expand, collect, normal-order, contract). | Policy conditional on the requested form, not a universal simplification bias. |
| 6 | **Identity transplantation** | Insert verified identities into typed tensor networks, Clifford words, rational expressions, traces or Ore operators. | Transfer local algebraic reasoning across contexts. |
| 7 | **Symmetry disguises** | Rename bound indices, reorder commuting factors, apply signed slot symmetries and parity-respecting permutations. | Alpha/graph invariance, graded sign sensitivity, no index-name memorisation. |
| 8 | **Near-miss negatives** | Deliberately alter a sign, free index, dimension, singularity condition, or operator order. Keep these outside equivalence graphs. | Reject invalid steps and recognise missing assumptions. |
| 9 | **Research-derived puzzles** | Start from independently verified Clifford, curvature, Wick, Baxter and scattering-amplitude identities. | Learn on realistic mathematical structures, not only toy polynomials. |
| 10 | **Strategy competitions** | Run greedy, beam, e-graph, macro search and current learned policy on matched budgets. | Distil strong action preferences and valuable macro-strategies. |

### 3.1 Factory: hidden cancellation

Start with a known identity:

\[
 R_{abcd}+R_{acdb}+R_{adbc}=0.
\]

Multiply by a compatible tensor \(X^{abcd}\), yielding

\[
 \big(R_{abcd}+R_{acdb}+R_{adbc}\big) X^{abcd}=0.
\]

Next, independently manipulate the terms using pair symmetries, index renaming, expansion of factors, or trace identities. Add unrelated typed summands, with matching free-index signatures. The resulting zero is not presented with a visibly adjacent Bianchi triple.

To solve it, the learner may need to:

1. Canonicalise factors and dummy binders.
2. Rediscover a Bianchi-compatible grouping.
3. Apply a multi-term tensor identity.
4. Collect the remaining coefficients.

**Validity condition:** verify each construction step under the declared symmetry and dimension assumptions; maintain typed free-index signatures throughout.

### 3.2 Factory: complexity traps

Example in a Clifford algebra with \(\{\gamma^a,\gamma^b\}=2g^{ab}\):

\[
\gamma^a\gamma^b\gamma_a
 \longrightarrow 2\gamma^b-\gamma^b\gamma^a\gamma_a
 \longrightarrow (2-D)\gamma^b.
\]

The first step may temporarily increase the expression size, but makes the contraction usable.

Generate such puzzles programmatically:

1. Select a state with at least one verified continuation to a strictly lower goal cost.
2. Enumerate legal immediate actions under a fixed action catalogue.
3. Retain cases where no successor improves the cost (or where greedy gets stuck), but bounded beam/search finds a better result.
4. Stratify by the number of initially non-improving moves; do not call the path globally shortest unless an exhaustive search proves it within a finite action space.

A stricter class of difficulty-\(k\) problems requires at least \(k\) non-improving steps along **every solution found in the fully explored finite local graph**; record the search radius and completeness.

### 3.3 Factory: goal reversal

For

\[
 x^2-y^2=(x-y)(x+y),
\]

use goal \(G_1=\) “factored in \(x,y\)” and \(G_2=\) “expanded polynomial in \(x\)”. The correct policy should prefer different actions depending on the goal. Similar pairs apply to ordered operator words, gamma bases and contracted tensor bases.

### 3.4 Factory: near-miss negatives

Generate wrong-looking-but-plausible claims by one controlled mutation:

- \(\gamma^a\gamma_a=D\) → \(D+1\).
- A covariant dummy index becomes a free one.
- Swap two odd generators without a Koszul sign.
- Use a four-dimensional Schouten identity at symbolic \(D\).
- Cancel a factor without recording its possible zeros in analytic mode.

These examples train an **action-validity or abstention head**, or support guardrail tests. **Never add an invalid transition to an equivalence graph.** A false positive must be caught by an exact counterexample or deterministic checker before labelling it invalid.

---

## 4. Source mathematical domains and curriculum

### Stage I — Exact scalar expressions

Implement polynomials, rational functions, distributivity, factor/collect, common denominators and small families of trigonometric identities with explicit domain assumptions.

- Learn equivalence graphs, budgets, deduplication and training labels.
- Compare to a simple inverse-scrambling baseline.
- Avoid turning every dataset into a canonical polynomial normalisation task that a deterministic backend solves instantly.

**Example:**

\[
 x^2+y(x-y)-xy=x^2-y^2=(x-y)(x+y).
\]

The first form is a disguised factored product; the useful move depends on whether the goal is polynomial normalisation or factorisation.

### Stage II — Clifford and noncommutative algebra

Introduce ordered operator words, Clifford anticommutation, symbolic dimension, normal ordering and bounded PBW examples.

This is the **preferred first physics benchmark**, because it has exact rules and many non-greedy opportunities.

### Stage III — Indexed tensors and graded networks

Introduce binder-safe dummy renaming, contraction graph equivalence, signed permutations, Bianchi/Schouten and tensor identities. Canonical index relabelling should be a deterministic preprocessing pass whenever possible, not a neural challenge in itself.

### Stage IV — Research-like held-out problems

Generate independent problems inspired by graded spin chains, Baxter/Ore identities, curvature invariants, Wick expansions, and scattering-amplitude identities. Restrict mathematical assumptions carefully.

These problems should form **separate realism and transfer tests**, not merely additional random scrambles from training templates.

---

## 5. Proof graph builder and data store

### 5.1 Node identity

A proof-graph node key includes:

```text
hash(
  IR_schema_version,
  canonical_structural_IR,
  coefficient_domain,
  index_spaces_and_binders,
  algebraic_context_and_assumptions,
  convention_versions
)
```

Use exact structural comparison after a hash match. Bound-index alpha-equivalent states may be deduplicated using a proven deterministic alpha-normalisation pass, but **free index labels and operator order remain meaningful**.

The goal is attached to a **training query** over a graph, rather than to the mathematical identity of each vertex.

### 5.2 Edges and certificates

Every legal graph edge stores:

- Source and destination state handles.
- Identity ID, direction, match location and typed substitutions.
- Necessary guards/assumptions, verified against the source context.
- Proof certificate or a checkable derivation witness.
- Estimated symbolic computation cost and observed execution time.
- Backend and rule-library versions.

A graph edge may be admitted only after independent replay/checking. Do not confuse “a backend returned the same answer” with a formal certificate.

### 5.3 Storage architecture

Recommended initial implementation:

- **SQLite**: graph metadata, seeds, provenance, identity edges, solved/unsolved labels, split membership and job state.
- **Compressed IR blobs**: immutable expression and certificate bytes keyed by content digest.
- **Parquet or compressed JSONL**: flattened training examples suitable for streaming model training.
- **Manifest**: schema version, generator git commit, random seeds, rule-set hash, policy model version, teacher budgets, splits and checksums.

Persist proof graphs as a reusable research artifact. A sample's training label can be recomputed when a stronger teacher is developed.

### 5.4 A proposed training record

```json
{
  "schema_version": 1,
  "seed_family_id": "clifford-contraction-0042",
  "problem_id": "pg:0192",
  "state_handle": "ex:ab71c3",
  "goal": {
    "required_form": "clifford_normal",
    "cost": "fewest_operator_words"
  },
  "context": {
    "algebra": "clifford",
    "dimension": "D",
    "clifford_sign": 1
  },
  "candidate_actions": [
    {
      "action_id": "a:0",
      "rule": "anticommute",
      "match_site": "word:0-1",
      "successor": "ex:b9e4",
      "verified": true,
      "teacher_cost": 2.0,
      "label_status": "solved_by_teacher"
    },
    {
      "action_id": "a:1",
      "rule": "expand",
      "match_site": "root",
      "successor": "ex:df30",
      "verified": true,
      "teacher_cost": null,
      "label_status": "unresolved"
    }
  ],
  "known_target": "(2-D)*G[b]",
  "difficulty": {
    "greedy_solved": false,
    "beam_solved": true,
    "best_known_steps": 2
  },
  "generator": "complexity_trap",
  "split": "train"
}
```

Scores above are illustrative. Real scores must be reproducible from the recorded graph and goal; unresolved does **not** mean incorrect.

---

## 6. Generating labels with multiple teachers

### 6.1 Teacher portfolio

Run each puzzle through at least three deterministic teachers:

1. **Greedy baseline:** choose the best locally cheaper legal action, terminate at local minimum.
2. **Bounded beam search:** keep \(k\) promising verified states at each depth.
3. **Graph/portfolio search:** optionally use Dijkstra/A* over a finite proof graph, domain-specific macro-strategies, or equality saturation where the rule set makes that practical.

Later, add the neural policy as another teacher. Use the same wall-clock, node/term and memory limits for fair comparisons; record both action quality and search overhead.

### 6.2 Multi-label action supervision

A node may have several good actions. Do not force a single one-hot label simply because the generator knows one reversed construction path.

Train on:

- Relative quality of actions for which a teacher found scored continuations.
- Multiple successful routes, with tie or near-tie tolerance.
- Best-known remaining cost (value target).
- Whether a temporary cost increase is promising.
- Macro-strategy type: e.g. “expose Bianchi”, “anticommute then contract”, “collect then factor”.
- Whether an action is ill-typed or unsupported (a separate supervised guardrail task).

If teachers disagree because one was budget-exhausted, preserve uncertainty; avoid turning unsearched continuations into negative labels.

### 6.3 Adversarial curriculum

Let \(\pi_\theta\) be the current policy. Define a candidate puzzle's training priority using a weighted combination:

\[
 H(E,G) = \alpha\,\mathbf1[\text{student fails}]
 + \beta\,\operatorname{regret}_{\rm student}
 + \gamma\,\operatorname{novelty}(E)
 - \delta\,\operatorname{teacher\_work}(E).
\]

Accept adversarial puzzles only when:

- Mathematical construction and solution are verified.
- A stronger teacher finds a useful solution within an allowed budget.
- Expression size, depth and rule branching are capped.
- The problem is sufficiently novel relative to existing training clusters.
- It is not drawn from a hidden evaluation family.

This prevents the puzzle maker from “winning” by generating unsolvable, ill-typed or arbitrarily huge expressions.

### 6.4 Preventing the generator from gaming itself

Common failure modes:

- **Scrambling fingerprints:** the policy learns to reverse the order of particular generators rather than simplify generally.
- **Text leakage:** index names, AST allocation order or rule IDs reveal the correct action.
- **Near-duplicate leakage:** different states from one equivalence graph appear across train/test.
- **Teacher blind spots:** unresolved actions are treated as bad despite valid unexplored paths.
- **Cheap goals:** all samples have a trivial deterministic normal form.

Mitigations: randomise irrelevant labels; normalise typed graphs; split by independent seed *families* and withheld identity combinations; include genuinely different constructive paths; benchmark transfer to unfamiliar sizes and domains; and keep a stronger reference teacher for assessment.

---

## 7. The model should learn more than one-step imitation

Use a small **goal-conditioned candidate ranker** rather than unrestricted text generation.

### 7.1 Inputs

- A typed, canonicalised expression DAG or contraction graph.
- Algebraic context: spaces, dimensions, parity, assumptions, conventions.
- Goal: required form plus a compact vector of preference weights.
- The verified list of legal actions from deterministic matching.
- Optional local graph features: affected subtree, estimated term growth, contraction change, rule family.

The network's action score is

\[
 s_\theta(E,G,a)
\]

with a value prediction \(V_\theta(E,G)\) for reachable future quality. A separate “stop/abstain” score estimates when further search is not worthwhile.

### 7.2 Outputs

1. **Policy:** rank legal actions, including non-greedy first steps.
2. **Value:** predict remaining search effort or best-known reachable cost.
3. **Macro:** optionally select a high-level transformation programme (canonicalise → Bianchi → collect).
4. **Stop/abstain:** do not hallucinate a successful path when none is found within the budget.

### 7.3 Training objectives

A useful loss mixture:

\[
\mathcal L =
 \lambda_p \mathcal L_{\rm listwise/pairwise}
 +\lambda_v \mathcal L_{\rm value}
 +\lambda_m \mathcal L_{\rm macro}
 +\lambda_s \mathcal L_{\rm stop}.
\]

Use uncertainty masks for unresolved action values and make the weights an experimental variable. Prove mathematical correctness of *executed* steps in WolfSymb, not by training the classifier to be confident.

### 7.4 Model sizes to compare

| Model | Parameter budget | Intended role |
|---|---:|---|
| Tiny candidate ranker | 100K–500K | ProofGarden-1, specific domain |
| Graph/typed-tree ranker | 0.5M–2M | First physics-domain model |
| Shared ranker + specialised heads | 2M–10M | Multi-domain experiments only if justified |

These are **experimental sizes**, not claims about proven capability.

---

## 8. Local execution on Apple M5 Max (128 GB)

The main CPU cost may be **candidate matching, proof-graph exploration and certificate checking**, rather than network training.

### 8.1 Recommended separation

- CPU worker pool: construct seeds, apply rules, verify edges, run search, write compressed datasets.
- Training process: stream examples from disk to a small model using **MLX** where supported, or PyTorch MPS as a fallback.
- Evaluation process: use held-out datasets and measure full system latency, including inference, legal-action enumeration and certificate verification.

Avoid running aggressive CPU graph generation and GPU training at maximum concurrency before measuring system memory pressure and throughput. Unified memory is ample but still shared.

### 8.2 Example developer commands (proposed CLI)

These commands define an intended interface; **they will not work until the module is built**.

```bash
# Create an isolated environment and install the eventual package
python3 -m venv .venv
source .venv/bin/activate
python -m pip install -e '.[dev,train]'

# Generate independently seeded puzzles and their graphs
proofgarden generate \
  --domain scalar \
  --seed-families 5000 \
  --factories proof_collision,hidden_cancel,complexity_trap,goal_reversal \
  --max-states 80 \
  --workers 8 \
  --out data/pg1/

# Label candidate actions using competing bounded teachers
proofgarden label \
  --data data/pg1/ \
  --teachers greedy,beam,graph \
  --beam-width 16 \
  --max-search-nodes 5000

# Prepare leakage-safe train/validation/test splits
proofgarden split --data data/pg1/ --group-by seed_family_id

# Train locally and keep reproducible checkpoints
proofgarden train \
  --data data/pg1/ \
  --backend mlx \
  --model tiny_ranker \
  --params-target 300000 \
  --out runs/pg1_mlx/

# Compare all approaches under matched resource budgets
proofgarden evaluate \
  --data data/pg1/ \
  --split test \
  --methods greedy,beam,neural_greedy,neural_beam \
  --out reports/pg1/
```

Use configurable worker counts, GPU/CPU profiling, checkpoints, random seeds and resource budgets. Do not claim performance without measuring on this particular Mac.

---

## 9. ProofGarden-1: first controlled experiment

### Research question

> Can a 200K–1M-parameter model learn **when making an expression temporarily larger enables a better eventual form**, and beat inverse-scrambling supervision on structurally new problems?

### Dataset

Start with ~5,000 seed families in small scalar algebra, then extend to Clifford algebra. Generate a bounded 30–80-node proof graph per selected seed, yielding ~150K–400K graph states before deduplication.

Hold out:

- Entire seed/template families and identity combinations.
- Larger expression sizes and greater scrambling depths.
- Entire types of complexity trap.
- At least one research-like problem family unseen in training.

### Comparison methods

1. Greedy deterministic simplifier.
2. Deterministic beam search.
3. Same neural architecture trained only on inverse scrambling.
4. Same neural architecture trained on ProofGarden graphs.
5. ProofGarden + adversarial curriculum (ablation of item 4).

### Primary metric

Percentage of held-out problems reaching the required form and a preset cost threshold under the **same total wall-clock and memory budget**, including neural inference and action enumeration.

### Secondary metrics

- Final goal cost and improvement relative to input.
- Time to first useful improvement.
- Number of matched legal actions, executed transformations and proof checks.
- Peak expression size and peak resident memory.
- Number of initially uphill moves used successfully.
- Generalisation to larger tensor rank/word length and unfamiliar rule combinations.
- Wrong-claim rate (target zero for accepted certified results).
- Teacher data-generation time and model training cost.

### Success decision

The ProofGarden complexity is justified if it shows a clear, reproducible advantage over equal-capacity inverse-scrambling training **on held-out structures**, after accounting for generation and inference overhead. If not, simplify the dataset architecture before increasing model size.

---

## 10. Engineering architecture and interface to WolfSymb

### 10.1 Separate-agent repository

Suggested initial layout:

```text
wolfsymb-neural/
  README.md
  pyproject.toml
  proofgarden/
    algebra/            # temporary standalone exact IR/rules for PG-1
    generators/         # ten puzzle factory implementations
    graph/              # states, verified edges, compact storage
    teachers/           # greedy, beam, bounded graph/e-graph search
    labels/             # action Q labels, value targets, difficulty
    curriculum/         # adversarial generation and novelty control
    datasets/           # schemas, manifests, group splits
    training/           # MLX / MPS backends, model definitions
    evaluation/         # baselines, ablations, reports
    integration/        # WolfSymb adapter contracts
    cli.py
  tests/
    unit/
    property/
    integration/
    benchmark/
  configs/
  docs/
```

A small independent algebra kernel is acceptable during the prototype stage, but must be kept behind a narrow adapter. It must not silently become a second incompatible WolfSymb algebra engine.

### 10.2 Stable integration contracts

```python
# Protocol sketch; not implemented code.
class SymbolicAdapter:
    def describe_context(self, expression): ...
    def canonical_state_key(self, expression): ...
    def legal_actions(self, expression, ruleset, budget): ...
    def apply_action(self, expression, action): ...
    def verify_transition(self, before, action, after, certificate): ...
    def describe_goal(self, goal): ...
    def goal_cost(self, expression, goal): ...
    def required_form(self, expression, goal): ...

class CandidatePolicy:
    def score(self, state, goal, legal_actions): ...
    def predict_value(self, state, goal): ...
```

**WolfSymb owns:** algebraic semantics, legal pattern matching, expression IR, assumption contexts, execution, proof checking, and mandatory type validation.

**ProofGarden owns:** puzzle synthesis, graph search, training labels, curricula, evaluation and learned ranking.

On merge, replace the temporary prototype adapter with WolfSymb's official rule engine; retain datasets and golden proof trajectories as conformance fixtures.

### 10.3 No unverifiable shortcuts

- The neural model never outputs an arbitrary expression to be adopted as a proven result.
- A suggested action is revalidated against the actual expression before execution.
- Rules with side conditions carry explicit assumptions/guards.
- The engine must never claim the **globally optimal form** unless completeness can be established for the relevant finite search domain.
- Cross-context equality, free/dummy-index confusion, and graded sign errors are release blockers.
- Not every randomized numerical check is a deterministic proof; label probabilistic evidence accordingly.

---

## 11. Acceptance tests and invariants

The following test contracts are illustrative Python pseudocode for the intended API, not executable tests of a current implementation.

### 11.1 Every stored edge is verified

```python
def test_every_graph_edge_has_valid_proof(graph, adapter):
    for edge in graph.edges():
        assert edge.certificate is not None
        assert adapter.verify_transition(
            graph.expr(edge.src), edge.action,
            graph.expr(edge.dst), edge.certificate
        ).accepted
```

### 11.2 No index capture or context drift

```python
def test_disguised_tensor_identity_preserves_signature(puzzle, adapter):
    assert puzzle.domain == 'tensor'
    assert adapter.describe_context(puzzle.input) == puzzle.context
    assert puzzle.free_signature == adapter.free_indices(puzzle.input)
    for edge in puzzle.graph.edges():
        assert edge.src_context == edge.dst_context
        assert edge.capture_free
```

### 11.3 Near-miss negatives are excluded from equality graphs

```python
def test_near_miss_is_not_equivalence_edge(near_miss_dataset, graph):
    for sample in near_miss_dataset:
        assert sample.label in {'invalid', 'unknown'}
        assert not graph.has_edge(sample.src, sample.dst, sample.mutated_action)
```

### 11.4 Group-disjoint splits

```python
def test_no_seed_family_leakage(dataset):
    train = set(dataset.family_ids('train'))
    valid = set(dataset.family_ids('validation'))
    test = set(dataset.family_ids('test'))
    assert train.isdisjoint(valid)
    assert train.isdisjoint(test)
    assert valid.isdisjoint(test)
```

Also hash/canonicalise problems to detect near-duplicate templates across groups.

### 11.5 A bad immediate cost is allowed when strategically useful

```python
def test_complexity_trap_label(puzzle, teacher):
    assert puzzle.kind == 'complexity_trap'
    assert puzzle.greedy_solves is False
    path = teacher.find_path(puzzle.input, puzzle.goal)
    assert path.is_verified
    assert path.final_cost < puzzle.initial_cost
    assert any(step.after_cost >= step.before_cost for step in path.steps)
```

### 11.6 Deterministic reproducibility and budgets

For fixed generator seed, algebra/rule versions and search budgets:

- Canonicalised proof graphs must serialize identically across repeated runs.
- Changing worker count must not change the mathematical dataset contents (unless a mode explicitly uses timing-dependent best-effort search; that mode must be labelled nondeterministic).
- Graph builders respect node, term, CPU-time and memory ceilings.
- Interrupted runs resume from checkpoints without duplicate sample IDs.
- Failed certificate checking quarantines the affected edge and puzzle.

### 11.7 Evaluation safety

- No train/test contamination through solver caches or graph templates.
- All accepted final expressions are mathematically equivalent to their inputs at the stated trust level.
- Unsolved teacher paths are labelled **unknown**, never false equivalences.
- Network failure, unavailable weights or timeout triggers a deterministic fallback rather than unverified output.

---

## 12. Milestones for the independent agent

| Milestone | Implementation | Exit criterion |
|---|---|---|
| **PG0 — Spec and semantics** | Rule/action representation, certificates, goal costs, schemas, reproducible store. | Negative tests reject invalid identities; graph replay works. |
| **PG1 — Scalar puzzle garden** | Proof collisions, hidden cancellation, complexity traps, goal reversal; greedy/beam teachers. | Verified graphs; leakage-safe dataset; first 100+ hand-inspected examples. |
| **PG2 — Small model training** | Typed candidate features, 200K–1M policy+value model, MLX/MPS training on the Mac. | Training reproducible; complete benchmark vs deterministic and reverse-scrambling baselines. |
| **PG3 — Adversarial curriculum** | Puzzle-maker selecting hard but teacher-solvable examples, novelty/difficulty controls. | Ablation shows whether adversarial puzzles improve held-out performance. |
| **PG4 — First physics extension** | Clifford word algebra, dimensions, gamma traces; then graded signs. | All generated steps proof-checked; non-greedy tasks solved under matched budgets. |
| **PG5 — WolfSymb handoff** | Adapter, API schemas, golden trajectories, integration tests, merge guide. | WolfSymb core accepts actions and verifies all transitions independently. |

Do **not** commit to a merger by calendar date alone. Require evidence that the dataset, learned policy, adapter and benchmarks improve a real WolfSymb use case.

### First ten coding-agent tickets

| Ticket | Concrete deliverable |
|---|---|
| PG-001 | Typed action schema: rule, site, substitution, direction, guards, certificate reference. |
| PG-002 | Content-addressed expression/graph store with versioned metadata and deterministic replay. |
| PG-003 | Seed/template library for exact scalar identities and goal specifications. |
| PG-004 | Four initial factories with parameterised difficulty. |
| PG-005 | Bounded greedy and beam teachers; best-known continuation scoring. |
| PG-006 | Family-disjoint splits, compressed export and data manifest. |
| PG-007 | Evaluation harness: exact equivalence, cost, wall-clock, memory, trace length. |
| PG-008 | Local 200K–1M candidate ranker using MLX/MPS with CPU fallback. |
| PG-009 | Adversarial puzzle generation constrained by stronger-teacher solvability. |
| PG-010 | WolfSymb adapter protocol and golden conformance suite. |

---

## 13. What would count as a scientific contribution?

Beyond building a useful software module, there are several research questions worth isolating:

1. **Algebraic ingenuity at small scale:** can a tiny model recognise strategically useful transformations that temporarily increase expression complexity?
2. **Transfer:** does graph-level supervision transfer across algebraic domains, or do specialist policy heads dominate?
3. **Goal conditioning:** can the *same* model learn to prefer expanded, factored, Clifford-normal and tensor-invariant representations based only on goal input?
4. **Self-improvement:** does adversarial puzzle generation beat static inverse-scramble datasets after controlling for training volume and teacher compute?
5. **Proof-graph efficiency:** how much supervision can one expensive verified graph yield compared with a single successful trajectory?
6. **Symmetry invariance:** how much does a graph-native encoder improve generalisation across dummy-index names, factor permutations and graded signs?
7. **Macro-strategy learning:** is selecting a high-level sequence of deterministic passes more sample-efficient than predicting individual rewrite sites?

All experimental claims must report dataset-generation cost, neural inference overhead, and held-out performance, not just supervised accuracy on next-action prediction.

---

## 14. References and useful starting points

These resources motivate the design; ProofGarden's proposed architecture and results are independent research hypotheses.

- David Shih, *Learning to Unscramble: Simplifying Symbolic Expressions via Self-Supervised Oracle Trajectories* (2026), [arXiv:2603.11164](https://arxiv.org/abs/2603.11164). A particularly relevant demonstration of small, action-selecting neural policies for symbolic simplification.
- [egg](https://github.com/egraphs-good/egg) and [egglog](https://github.com/egraphs-good/egglog): equality saturation and rule-driven equivalence exploration.
- [MatchPy](https://github.com/HPAC/matchpy): associative-commutative and many-to-one pattern matching.
- [SeQuant](https://github.com/ValeevGroup/SeQuant): tensor algebra, Wick methods and tensor canonicalisation reference for future physics-domain generation.
- [SymPy](https://github.com/sympy/sympy): deterministic scalar algebra and oracle for supported fragments.
- [MLX](https://github.com/ml-explore/mlx): Apple Silicon machine-learning framework.
- [PyTorch MPS](https://pytorch.org/docs/stable/notes/mps.html): alternative Apple GPU training backend.

**Data-use caveat:** avoid large-scale Mathematica/FullSimplify-generated supervised training data without reviewing and obtaining appropriate permission under the relevant Wolfram licence terms. ProofGarden's default training corpus should be generated from independently implemented, licensed mathematical rules and openly documented identities.

---

## 15. Immediate recommendation

**Start with ProofGarden-1, not a large transformer.** Build the verified graph generator and a strong deterministic teacher first. Train a 200K–1M-parameter goal-conditioned action ranker on the Mac, and compare it against an identical model trained only on inverse scrambles.

The make-or-break experiment is whether graph supervision produces **more successes on genuinely new complexity traps, at the same end-to-end time budget**. If it does, extend first to Clifford/graded algebra, then to indexed tensor networks and research-specific identities.

> **Operating principle:** *Generate → Challenge → Search → Verify → Learn*. Neural guidance chooses promising actions; WolfSymb independently establishes what is mathematically true.
