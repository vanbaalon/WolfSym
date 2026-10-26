# WolfSymb neural simplifier research

NS-2 v2.1 governs scope and gates; NS-AUDIT-1 supplies the delivery roadmap and
ProofGarden supplies the scalar graph data engine. See
[consolidated status](reports/STATUS.md) for capabilities, limitations and
evidence, and the [active plan](docs/SIMPLIFIER_TRAINING_SPRINT.md) for next
decisions. Checked deterministic search, a full ns-s research prototype and a
separate small native controller exist. The newest controller fits its targeted
examples reliably across three seeds. Its [fresh confirmation after one bounded repair](docs/PERFORMANCE_ROUND_26.md)
does not pass against the strongest cheap controls; expansion of this recipe
is stopped. Complete-solver benefit remains unproved. No model has been promoted. Historical experiments
and commands below are retained with their original receipts.

## Search

Python 3.12+ and WolfSymb 0.1.x are required. From the parent directory:

```sh
uv pip install --python .venv/bin/python --no-deps -e ./wolf_neural_module
# Optional native integration; default parent builds keep it OFF.
uv pip install --python .venv/bin/python --no-deps -e . \
  -C cmake.define.WOLFSYMB_WITH_NEURAL=ON -C build-dir=.build/native/neural-editable
.venv/bin/wsn simplify '(x^2-1)/(x-1)' --backend native --json
.venv/bin/python -m pytest -q wolf_neural_module/tests
```

The verified ON-wheel environment is also available locally at
`wolf_neural_module/local/venv`. Its parent wheel is isolated from concurrent
changes to the main development environment.

```python
from wolfsymb import symbols
from wolfsymb_neural import Budget, Goal, simplify

x, y = symbols('x y')
result = simplify(1/(x+y) + 1/(x-y), backend='auto', strategy='b2',
                  budget=Budget(catalogue='v2', max_actions=2000),
                  goal=Goal(required_form='common_denominator_factored'))
print(result.value, result.goal_satisfied, result.optimality)
```

`backend='auto'` uses native search when present; `python` selects the reference;
`native` fails clearly if unavailable. The Python-free static runtime has a
separate nanobind adapter compiled into `wolfsymb._core.neural`; it does not link
an ML framework. Expression handles retain the existing kernel instance.

B0 preserves input, B1 sweeps root operations, B2 uses best-first search, B3 uses
uniform-prior PUCT, and B4 enumerates the configured finite catalogue/depth.
B4 reports an optimum only when that finite graph was fully explored without
candidate truncation or resource pruning. It does not establish global
mathematical optimality. Existing calls retain catalogue `v1` by default.

Catalogue `v2` (action contract `rational-macros/2.1`) adds content extraction, merging selected complete sum terms,
numerator/denominator operations, collection with rational coefficients, and
bounded partial fractions without algebraic roots. Subsets are deterministically
proposed, deduplicated and capped at 64 per sum. Action IDs bind source, target,
context-bearing structure, recorded domain, operation version and typed arguments.
Replay retains legacy traces. Replacement affects all equal target occurrences.

Opt-in catalogue `v3` (action contract `rational-macros/3`, native runtime
0.2.6+) additionally offers `horner(v)`. It rewrites a polynomial in the selected
variable using sparse Horner form; coefficients may be rational functions in
the other symbols. Negative powers or denominators involving the selected
variable are excluded. `Budget.max_power` also bounds the structural polynomial
degree, and `max_terms` bounds expansion. A bound failure remains unresolved,
not a cached mathematical impossibility. Existing catalogues keep their order;
v3 proposes Horner after the five scalar primitives, ahead of merge subsets.

```python
result = simplify(x**3 + 2*x**2 + 3*x + 4,
                  budget=Budget(catalogue='v3', max_actions=6), backend='auto')
```

Both backends support the new actions and checked replay. Auto falls back to
Python when an older native build lacks v3; explicit native requests fail
clearly. Legacy model heads and feature contracts do not support v3, and
incompatible neural requests report fallback to deterministic search within
the remaining allowance. Runtime 0.3.0 adds an explicit v3 controller contract;
three-seed engineering models are trained, with no production promotion.

The initial domain is scalar rational functions over Q. Goals minimize
LeafCount (other supported measures remain available), optionally subject to a
structural coprime polynomial quotient with Q-factored numerator/denominator.
Hard-form attainment, cost, completeness and optimality are separate fields.
Conditions erased before the input expression was constructed cannot be recovered.

Every admitted changed search state receives exact kernel equality checking;
the returned endpoint also receives independent Fraction checks. Garden
admission independently checks every endpoint and additionally checks a
deterministic 5% edge sample modulo two primes. Sampling is a bug detector.
Search results and garden graphs are not production certificates.

Wall-time budgets are monotonic and cooperative. Individual native FLINT calls
can overrun them; the allowance is never restarted. Native orchestration reserves
25% of the allowance for independent endpoint verification and result construction.
Verification stops before a separate finalization margin; input conditions and
identity metadata are prepared once. This prevents a timed-out verification
from spending the entire allowance before result assembly begins.
An endpoint whose verification times out is discarded in favor of the original
input; this does not launch another search. Statistics expose the native search
allowance, verification failures, elapsed time and overruns. Native runtime 0.1.4
reports `kernel_timing="algebra-boundary/1"`: algebra and rebuilding exclude
metadata/cache work and exact checking. The overlapping `apply_call_seconds`
diagnostic is not another component to add to elapsed time. Mandatory validation runs
also for a zero search budget. Successful operations and immutable properties
have bounded owning caches; failed resource-limited operations are not memoized.
Hard-form checks reject structurally ineligible rational sums before algebra.
Remaining native predicates share the search deadline and memoize completed
checks only within that search. Budget exhaustion leaves attainment unestablished;
it does not prove the requested form impossible. The isolated 0.1.4 wheel is
tested separately; the frozen-corpus research environment retains its pinned
0.1.3 kernel so mathematical re-audits remain reproducible.

## Experimental trained policy

The first `ns-s` engineering model has 462,517 parameters: three width-64
bottom-up layers, two width-128 attention layers with four heads, and policy,
value, operation-cost and stop heads. NumPy supplies inference; MLX supplies
training. `inference` installs NumPy without MLX. Ordinary deterministic search
imports neither learning backend.

The first one-step checkpoints are under `local/neural-ns-s-pilot-v4/seed-{0,1,2}/best`.
These use **catalogue v1 and LeafCount only**, with 96-node / 32-action bounds.
Unsupported inputs/goals, invalid checkpoints and non-finite scores fall back
to B2 within the original remaining allowance. Explicit native neural requests
fail clearly. The policy ranks actions; exact execution, checking and replay
remain in the reference solver. Value/cost/stop-driven search is pending.

```python
from wolfsymb_neural import Budget, kernel, simplify
from wolfsymb_neural.learning.inference import NeuralPolicy

policy = NeuralPolicy('wolf_neural_module/local/neural-ns-s-pilot-v4/seed-0/best')
result = simplify(kernel.parse('(x^2-1)/(x-1)'), strategy='neural',
                  model=policy, backend='python',
                  budget=Budget(seconds=1, max_candidates=8))
print(result.value, result.check, result.stats.network_seconds)
```

The CLI accepts the same explicit selection:

```sh
wolf_neural_module/local/venv/bin/wsn simplify '(x^2-1)/(x-1)' \
  --strategy neural --model wolf_neural_module/local/neural-ns-s-pilot-v4/seed-0/best \
  --max-candidates 8 --json
```

Weights can remain resident; `policy.clear()` resets bounded owning score
caches between measured problems. Checkpoint/backend loading is reported separately
and included in a cold call's total allowance. Checkpoints contain bounded F32
safetensors plus JSON, including optimizer, RNG, sampler and architecture state.
They bind a versioned 0.001 score grid and action-ID tie-breaking.

Reproduce the engineering pilot from the parent directory:

```sh
wolf_neural_module/local/venv/bin/python -m wolfsymb_neural.learning.training prepare \
  wolf_neural_module/local/benchmark-coverage-v2-r2 \
  wolf_neural_module/local/new-neural-teacher \
  --train 96 --validation 32 --seconds 3500 \
  --reservation-manifest wolf_neural_module/local/benchmark-candidate-v3/manifest.json
MLX_ENABLE_TF32=0 wolf_neural_module/local/venv/bin/python \
  -m wolfsymb_neural.learning.training train \
  wolf_neural_module/local/new-neural-teacher \
  wolf_neural_module/local/new-neural-run --seed 0 --epochs 20 --batch-size 8
```

Repeat training with seeds 1 and 2 in separate run directories. The same command
resumes a run with unchanged sources/configuration. AdamW uses `3e-4`, weight
decay `0.01`, epsilon `1e-6`, float32 and validation early stopping after three
unimproved epochs. The MLX working-set cap is 24 GiB; jobs are capped at one hour
and save at epochs and at most four minutes between optimizer steps.
Full float32 requires disabling MLX's default reduced-precision matrix path;
see [MLX numerical precision](https://ml-explore.github.io/mlx/build/html/usage/precision.html).

The [pilot report](reports/neural_pilot.json) records 4,096 freshly checked
teacher operations, three training seeds, backend/ranking parity, resume and
equal-time checked search diagnostics. The pilot uses owned synthetic
train/validation shards, excludes protected older test lineages, and opens no
test shard. Historical reservation conflicts and the earlier data gates remain
unresolved. Authored collections and downloaded notebooks were not used.
All sixteen cold and sixteen resident comparisons tie B2; inference overhead
exceeds the proposed median 25% share in that historical experiment. Its
successor below adds multi-step supervision and catalogue-v2 training.
Subtree embedding caches, polynomial blocks and common-denominator training
remain open. No independent generalization or
stronger-simplification claim is made. Antiderivatives remain a later task;
the encoder already supports a designated variable without name embeddings.

The [graph-supervised pilot](reports/graph_neural_pilot.json) uses
`local/neural-graph-ns-s-v1/seed-{0,1,2}/best`. It trains the same architecture
on 128 train / 32 validation decisions from a newly replayed 50-family garden:
2,960 states, 71,315 edges and 150 separate B2/B3/B4 teacher traces. Seeds span
112–919 leaves. These checkpoints support **catalogue v2 and LeafCount**, with
256-node / 128-action bounds. Only unused node padding is removed from batches.

```python
policy = NeuralPolicy('wolf_neural_module/local/neural-graph-ns-s-v1/seed-0/best')
result = simplify(kernel.parse('(x^2-1)/(x-1)'), strategy='neural',
                  model=policy, backend='python',
                  budget=Budget(seconds=1, catalogue='v2', max_candidates=2,
                                max_subsets=8, max_depth=12))
```

The CLI exposes `--catalogue v2 --max-candidates 2 --max-subsets 8 --max-depth 12`
for this historical configuration. The [archived campaign](docs/archive/SIMPLIFIER_TRAINING_SPRINT_through_round24.md)
contains its regeneration/training commands. The [active plan](docs/SIMPLIFIER_TRAINING_SPRINT.md)
sets the current fresh-ranking and equal-time-search decisions.
The [checkpoint receipt](reports/neural_campaign_checkpoint.json) binds code,
binaries, ON/OFF regressions, sanitizers, resume and source hashes.

All three graph models slightly beat uniform and operation-only validation
predictors. The 72 resident equal-time pairs give **2 wins / 68 ties / 2 losses**
against Python B2 at 0.1, 1 and 10 seconds. The family-clustered interval crosses
zero. Median measured inference share is about 18%, but two of 96 golden
rankings differ between NumPy and MLX despite score parity. **No model is
promoted.** These are engineering validation diagnostics, with shared process/OS
caches; frozen ablations, ranking stability and data-admission gates remain open.

The user-authorized authored multi-step supplement now supplies a derived
engineering dataset at `local/neural-multistep-teacher-v1`: **436 training /
64 validation records**, yielding **2,672 / 315 decisions**. Whole construction
groups, shared motifs and known equivalences stay together; the split is not
paper-disjoint. Original export admission flags remain unchanged. Training
replays every expert edge, independently checks intermediates and executed
counterfactuals, and masks unresolved alternatives. Nine intermediate states
exceed the 512-node feature bound and are recorded as exclusions.

The fine-tunes use the same parameter count, warm-start from the graph models,
and learn from full continuations, including temporary growth. Training defaults
to action ranking. `--search-control value_frontier/1` explicitly opts into the
experimental learned frontier; its initial validation comparison regressed.
Candidate panels reuse one state encoding. Older checkpoints retain
their action-ranking behavior. Any incompatible/non-finite prediction falls
back within the remaining allowance. Native inference for the full ns-s graph
model remains pending; the separate small arithmetic controller has native inference.

```sh
python -m wolfsymb_neural.learning.multistep \
  wolf_neural_module/local/authored-multistep-500-v3 \
  wolf_neural_module/local/neural-multistep-next-teacher --workers 8 --seconds 3500
MLX_ENABLE_TF32=0 python -m wolfsymb_neural.learning.training train \
  wolf_neural_module/local/neural-multistep-next-teacher \
  wolf_neural_module/local/neural-multistep-next/seed-0 \
  --seed 0 --batch-size 8 --seconds 3500 \
  --initial-checkpoint wolf_neural_module/local/neural-graph-ns-s-v1/seed-0/best
```

Use the pinned research environment and isolated native build described above;
repeat training with seeds 1 and 2. Source snapshots and manifests pin resume
identity. Choose fresh output paths for changed sources; the recorded first
fine-tunes used the source snapshot at `local/neural-multistep-teacher-v1/source_snapshot`.
Notebook expressions remain evaluation-only. The new constructions
are original, motif-inspired engineering training data; incomplete renaming
and cross-registry ancestry audits still prevent headline isolation claims.

The [multi-step pilot](reports/multistep_neural_pilot.json) records three seeds,
all 753 golden rankings matching, and all timed selected paths replayed. With
value priorities disabled, the fine-tunes give **4 wins / 41 ties / 0 losses**
against prior networks and **1 / 43 / 1** against Python B2. Median inference
share is about 14%. The value-guided version regressed. Native B2 and B3 remain
stronger on this small sample, and seed 2 regresses on prior graph validation
loss. No checkpoint is promoted. Action-only research checkpoints are at
`local/neural-multistep-ns-s-v1/seed-{0,1,2}/action-only`.

## ProofGarden

A training seed needs an expression, goal and domain conditions. Its reference
endpoint can be discovered by checked search. Label useful states and actions
throughout the resulting graph using best-known continuations and move costs.
Exhaustive finite search can establish a bounded optimum; budget-limited runs
retain uncertainty about unexplored paths.

```sh
wolf_neural_module/local/venv/bin/wsn garden generate wolf_neural_module/local/new-garden \
  --families 100 --workers 8 --states 64 --seconds 300
wolf_neural_module/local/venv/bin/wsn garden audit wolf_neural_module/local/new-garden
wolf_neural_module/local/venv/bin/wsn garden label wolf_neural_module/local/new-garden
wolf_neural_module/local/venv/bin/wsn garden export wolf_neural_module/local/new-garden \
  --output wolf_neural_module/local/train.jsonl.gz
```

SQLite has a single writer; immutable CBOR blobs are content-addressed and
compressed. Ordered worker commits and deterministic action budgets support
resume across worker counts. Configuration changes are rejected on resume.
One FLINT thread per worker and at most eight workers are used. Jobs are capped
at one hour, terminate outstanding work at the boundary, and retain committed
families. Wall-time-truncated graphs are separate observations, excluded from
admitted training graphs. Quarantines block supervision/export. Export audits
replay and regenerates synthetic seeds, preventing evaluation-only expressions
from being relabelled as synthetic training data.

Labels use best-known graph continuations, normalized terminal cost plus 0.01
per action, and soft action probabilities at temperature 0.05. Unresolved
continuations are masked. Unexecuted alternatives have no negative labels.
The 100-family local garden is an engineering fixture. Difficulty factories,
the inverse-scramble control and the full Phase C scale/review gates remain open.

## Benchmarks and real inputs

The owned [search-seed collection](docs/SEARCH_SEEDS_SCHEMA.md) supplies **500
original computation inputs from 51 families**, balanced 150 / 200 / 150 across
the three large leaf strata. Inputs are separate from teacher answers. Their
original export remains unassigned; the derived engineering training adapter
keeps ancestry, shared mechanisms and equivalences together. It excludes whole
components with declared protected-test lineage, even when literal overlap keys
do not collide. See [the seed report](reports/search_seeds_500_v1.json).

`learning.search_seed_teacher` turns these inputs into replay-checked teacher
traces and then trainable continuation targets with executed counterfactuals.
It regenerates each seed from its pinned original constructor and preserves
construction divisors erased by kernel normalization. Unexecuted alternatives
remain masked; missing traces are unresolved, and final teacher frames are
excluded because their stopping optimality is unknown. Exact operations, guarded
eight-point endpoint checks and deterministic 5% modular sampling are distinct.
Original seed admission flags remain unchanged; this is engineering training,
not passage of Phase C's human-review/scale gates.

```sh
export PYTHONPATH="build-neural-wheel-inspect/depth16-on:wolf_neural_module/src"
export MLX_ENABLE_TF32=0
wolf_neural_module/local/venv/bin/python -m wolfsymb_neural.learning.search_seed_teacher \
  wolf_neural_module/local/search-seeds-500-v1 wolf_neural_module/local/new-current-teachers \
  --teach --workers 8 --seconds 3500
wolf_neural_module/local/venv/bin/python -m wolfsymb_neural.learning.search_seed_teacher \
  wolf_neural_module/local/search-seeds-500-v1 wolf_neural_module/local/new-search-training \
  --teachers wolf_neural_module/local/new-current-teachers --workers 8 --seconds 3500
wolf_neural_module/local/venv/bin/python -m wolfsymb_neural.learning.training train \
  wolf_neural_module/local/new-search-training wolf_neural_module/local/new-search-model \
  --seed 0 --epochs 10 --batch-size 8 --seconds 3500
```

Current teachers require native runtime 0.1.6 or later. Source exports built with
an earlier kernel can be used only when current constructors regenerate their
exact CBOR and traces independently replay. Both kernel identities are recorded.
Keep completed source snapshots for older jobs; changed code/configuration needs
a fresh output directory. The source's original 60 diagnostic runs used runtime
0.1.3 and are retained separately from the current-runtime teacher collection.
The [current admission receipt](reports/search_seed_training_admission.json)
records 824 train / 460 validation decisions. Three freshly trained research
models and their [checked B2 comparison](reports/search_seed_neural_pilot.json)
are available at `local/neural-search-seeds-current-v2/seed-{0,1,2}/best`.
They improve some results, but have no positive confidence interval over B2
and remain explicitly selected research checkpoints.

The [corpus acquisition plan](docs/CORPUS_ACQUISITION_PLAN.md) defines a public
source pilot, provenance/eligibility checks, family isolation and separate
external evaluation. Its [source catalogue](docs/CORPUS_SOURCES.json) prioritizes
FUEL, polybench and rational regression fixtures. Public expressions are not
admitted to training. Private extraction remains restricted to the authorized
IntegrabilityProjects directory. No public expression has yet been admitted.

The [book-practice track](docs/CORPUS_ACQUISITION_PLAN.md#books-and-exercise-banks-an-implemented-practice-track)
now has **43 checked static inputs** from ORCCA (36) and Active Calculus (7).
These comprise worked-example statements, exercises and derived rational
integrands, all below 100 leaves. Source revisions, exact statement locations,
attribution and original domain exclusions are retained. Book solutions are
excluded from the practice export; exercise programs are not run. The local collection is
`local/textbook-practice-v1`; [its receipt](reports/textbook_practice_pilot.json)
records full-path replay and independent endpoint checks for all 43 runs.
It is an external diagnostic pool, pending overlap and rights review for any
frozen evaluation, and excluded from current training. Copied book material
retains its source notices rather than the module's software license.

Run from the parent repository with the pinned optional-native runtime:

```sh
export PYTHONPATH="build-neural-wheel-inspect/depth16-on:wolf_neural_module/src"
export MLX_ENABLE_TF32=0
wolf_neural_module/local/venv/bin/python -m wolfsymb_neural.data.textbook_exercises collect \
  wolf_neural_module/local/new-book-practice --seconds 3500
wolf_neural_module/local/venv/bin/python -m wolfsymb_neural.data.textbook_exercises verify \
  wolf_neural_module/local/new-book-practice
wolf_neural_module/local/venv/bin/python -m wolfsymb_neural.data.textbook_exercises practice \
  wolf_neural_module/local/new-book-practice --limit 43 --seconds-per-case 1
```

The commands use only revision/blob-pinned static source files and a restricted
arithmetic reader. Collection resumes from verified cached artifacts; practice
checkpoints after each case. Changed code, configuration or source identities
require a new output directory. Current runs use B2 and separate form attainment
from LeafCount; the examples do not establish neural benefit or long-path skill.

The user-requested [arXiv notebook archive](local/arxiv-hep-th-notebooks/INDEX.md)
contains **100 original `.nb` files from 84 papers** categorized hep-th, including
cross-listed papers. Files are grouped by arXiv ID, with at most two notebooks
per paper. Notebook bytes total 85.05 MiB; every notebook is below 5 MiB.
The [acquisition receipt](reports/arxiv_notebooks.json) records the source,
version, size and SHA-256 checks. No notebooks were evaluated or expressions
extracted. The archive remains outside training and expression admission.

```sh
python3 wolf_neural_module/scripts/collect_arxiv_notebooks.py \
  wolf_neural_module/local/arxiv-hep-th-notebooks --verify
```

The [authored supplement](docs/AUTHORED_500.md) now contains **500 checked
candidates**: 50 individually assistant-authored seeds and 450 disclosed scripted
variants. It meets the planned size counts and retains domain/construction
provenance. Start with the [50-seed review sheet](docs/AUTHORED_SEED_REVIEW.md).
Ancestry and holdout restrictions keep all records unassigned and outside
training; the candidate count is not a count of independent families.
The [garden/partition audit](docs/CORPUS_PARTITIONING.md) now scans all stored
garden states and enforces whole-component reservations in a reproducible draft
manifest. A valid partition proposal remains separate from training admission.

```sh
wolf_neural_module/local/venv/bin/wsn authored status wolf_neural_module/local/authored-500-candidate-v4
wolf_neural_module/local/venv/bin/python wolf_neural_module/scripts/authored_checkpoint.py
```

The old 2,000 G1–G3 tasks and 20-task Mathematica comparison are engineering
fixtures. A separate candidate registry keeps declared related constructions
together. Its 30 templates (18 train, six validation, six test) now supply 2,000
development and 500 frozen test inputs. All inputs regenerated with exact
rational and exhaustive symbol-renaming isolation checks; no cross-partition
equivalence overlap was found. Scaling uses an explicitly recorded polynomial
coordinate map. Held-out category coverage and independent natural-swell
construction review remain open, so Phase B has not passed. See
[template catalogue](docs/TEMPLATE_REGISTRY.md).

```sh
wolf_neural_module/local/venv/bin/wsn bench audit-templates --samples 8
wolf_neural_module/local/venv/bin/wsn bench build-corpus wolf_neural_module/local/new-corpus --seconds 300
wolf_neural_module/local/venv/bin/wsn bench freeze-corpus wolf_neural_module/local/new-corpus --seconds 300
wolf_neural_module/local/venv/bin/wsn bench verify-corpus wolf_neural_module/local/new-corpus
```

Corpus jobs use a single SQLite writer, at most eight workers, a one-hour cap,
and a durable transaction per task. Timeout observations retry the same seed;
they do not select replacement examples. Resume rejects changed sources,
configuration, Python version or kernel. Freeze regenerates all inputs and
writes immutable hashed gzip shards. `audit-corpus` requires that pinned
environment; `verify-corpus` checks frozen bytes and recorded identities.
The local snapshot is `local/benchmark-candidate-v3`; metadata is in
`reports/benchmark_checkpoint.json`. Stratum smoke tables use twelve development
inputs only and do not establish cold-cache performance or generalization.

A separate coverage revision now places propagator, representation, hidden
cancellation and natural-swell constructions in every partition. Its natural
inputs come directly from differentiation, series extraction and elimination;
held-out cancellation families use determinant and interpolation identities.
See [coverage revision](docs/BENCHMARK_COVERAGE_V2.md). It preserves the original
freeze and uses explicit `--registry v2` commands:

```sh
wolf_neural_module/local/venv/bin/wsn bench verify-corpus \
  wolf_neural_module/local/benchmark-coverage-v2-r2 --registry v2
wolf_neural_module/local/venv/bin/python wolf_neural_module/scripts/coverage_checkpoint.py
wolf_neural_module/local/venv/bin/python wolf_neural_module/scripts/coverage_baselines.py
```

The coverage revision has a separate fully regenerated 2,500-input freeze.
Its construction audit covers 270 template/size cases, with no cross-partition
equivalence violations. This is coverage evidence; no learned model is evaluated.

Mathematica preparation defaults to cold-cache observations on
`{0.1,1,10,100,300}` seconds; warm timings are diagnostic only. Run generated
Wolfram scripts through Wolfbook. Answers are evaluation-only.

```sh
wolf_neural_module/local/venv/bin/wsn real inventory \
  --output wolf_neural_module/local/inventory.json
wolf_neural_module/local/venv/bin/wsn real extract-text \
  --output wolf_neural_module/local/text-scan --seconds 30
```

Discovery is restricted to `/Users/k0959535/Dropbox/IntegrabilityProjects`.
Symlinks, online-only files and `.mx` are skipped. Pure-expression files are
parsed in subprocesses with CPU/wall limits; malformed files, crashes and
unsupported fragments are rejected. Expressions remain local and evaluation-only.
The scanner reports shortages. Stored Wolfbook/held notebook output adapters
are pending; notebook content is not read or executed by this scanner.

## Learning gates

MLX remains optional. `wsn system check --mlx --json` performs GPU/gradient/NumPy
and safetensors smoke checks; it is not network validation. Default imports do
not import MLX. oMLX is a separate application with its own bundled environment.

`strategy='neural'` requires a compatible checkpoint. NumPy checkpoint inference,
MLX ns-s training and native small-controller inference are implemented as
research tools. Full ns-s native/Accelerate inference and the frozen
expert-iteration experiments remain pending. Their defaults and
promotion gates remain specified by NS-2 v2.1; there is no automatic learned-policy
dispatch or neural-benefit claim.


## V3 conditional controller pilot

Runtime 0.3.0 supports `arithmetic-relations/5` (413 features) and
`arithmetic-controller/4`, including the eleventh Horner operation. Existing
v2 models retain their original shapes and action identities. Conditional
heads score context × operation, wrapper and coefficient-operation choices;
variable and target features distinguish candidates. NumPy specifies float32
inference, with MLX training and native parity checks.

```python
from wolfsymb_neural.learning.controller import ControllerPolicy
policy = ControllerPolicy(
    "wolf_neural_module/local/round3-controller-student-models-v1/seed-0/best")
result = simplify(expr, strategy="neural", model=policy,
                  budget=Budget(catalogue="v3", seconds=1), backend="native")
```

The v3 controller uses bounded lazy pending-action scheduling, an initial
budgeted consultation and subsequent measured amortization. Legacy v2
scheduling retains its original behavior. Independently verified incumbents
survive a later verification timeout; source sample evaluations are cached
within one search. V3 actions reject newly introduced denominator conditions
unless exact polynomial factor arguments establish implication from the input
domain. Result conditions retain intermediate path guards; old traces replay.

The [round-three record](reports/latest/round3.json) records checked graph
construction, three-seed training, TRAIN-only failure mining and isolated
network/B2 comparisons. References remain best known, not proven optima.
Only two construction mechanisms supply this pilot's validation; no broad
neural-benefit or production-promotion claim is supported.

A checked deterministic parent adapter is available through
`wolfsymb_neural.search.native.search(..., engine="parent")`. It preserves typed
module actions, all-equal targets, explicit empty catalogues, zero budgets,
depth/action/growth bounds and required-form results. It currently supports B2.
Learned lazy-frontier consolidation and moving-parent qualification remain
separate gates; the research reference searches remain available.
