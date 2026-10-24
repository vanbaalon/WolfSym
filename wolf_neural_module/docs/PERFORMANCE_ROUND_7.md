# Next execution plan: measurement repair and useful TRAIN coverage

Staged and implemented 24 October 2026. The scoped P0/P1 pilot and first matched
data experiment have run; broader scale and independent confirmation remain open.
This is the execution decision for the
[literature/code audit](NEURAL_SIMPLIFIER_LITERATURE_AUDIT_AND_PLAN_2026-10-24.md),
not a replacement for its P0–P6 detail or for NS-2 v2.1. The immediate scope is
P0 followed by a bounded P1 pilot. Later interventions require their own evidence.

## Decision and fixed references

Retain checked native action search and the small conditional v3 controller.
The first question is whether better measurement and student-distribution data
improve admitted simplification quality within the existing allowance.

Pin the existing [round-six receipt](../reports/round6_performance.json), source
snapshot `d7a998f`, native runtime 0.3.1, package binary, dataset, checkpoints,
action catalogue, limits and ordering settings in the next manifest. Historical
receipts remain immutable. A changed runtime gets a new binary identity and
fixed-work differential qualification before comparison.

Keep these controls distinct:

| Control | Purpose |
|---|---|
| Legacy, audit-eager and audit-lazy deterministic B2 | Separate proposal/scheduler engineering from learned guidance |
| Round-five floor-cost reference, reserve 0 and reserve 4 | Reproduce the round-six protected-exploration comparison |
| Round-six `ns2-full`, final matched-update checkpoints | Reference for subsequent training changes; not interchangeable with the preceding checkpoints |
| Same-scheduler untrained controller | Attribute a selected improvement to learning |

Reserve four remains opt-in. Terminal-only training already regressed timed
search; lower offline regret does not justify making that arm the default.
The seven reused held ancestry groups remain development/regression data.

## Work order and exit decisions

Original engineering estimates assume one developer and exclude corpus acquisition and
long jobs. A first measurement/data decision should fit roughly two working
weeks; a complete independent confirmation may take longer than four weeks.

| Order | Work and files | Evidence required before advancing |
|---|---|---|
| 1: P0 metrics, 1–2 days | `learning/controller_training.py`, `controller.py`: version objective-specific metrics and checkpoint selection; preserve historical report meanings | Terminal/work disagreement fixture; actual quantized action-ID tie-breaking; unresolved live selections reported unknown; safe resume refuses changed metric/configuration identity |
| 2: P0 telemetry, 1–2 days | `cpp/neural/runtime.cpp`, `learning/performance.py`, `deadline.py`: bounded events and coherent clocks; profile repeated checking | Instrumentation-disabled fixed-work traces unchanged; event truncation explicit; tracing overhead measured; latency accounted through supervisor admission |
| 3: P0 trust handoff, conditional | `search/native.py`, `deadline.py`: reuse internally generated admission evidence if repeated checking materially consumes the pilot allowance | Source/endpoint/domain/checker/resource binding; corrupted/stale records rejected; unchanged late-result/fallback behavior; no caller-controlled verification bypass |
| 4: P1 pilot, 3–5 days plus capped teachers | `data/owned_curriculum.py`, `controller_data.py`, `teacher_continuations.py`, `graph_views.py`: TRAIN student states, candidate coverage, work horizons | Replayed and checked trajectories, inherited partitions, informative labels per CPU-hour, named missing actions versus ranking failures |
| 5: First data-only comparison, 1–2 days plus fits | Existing training/comparison entry points; freeze the runtime and objective during this comparison | Three seeds, equal updates/root sampling, broad-data control versus added-failure-data arm; timed admitted quality, not CE alone |

Extend existing campaign entry points and manifest/resume support. Do not create
another overlapping corpus, garden copy or standalone script for each ablation.
Record one short decision per intervention: hypothesis, changed factor, matched
controls, raw evidence, outcome and next action.

## P0 contracts to settle before new fits

**Training and selection.** Distinguish terminal benefit, work-penalized benefit,
their prediction errors and their ranking regrets. Report known-action ranking
and actual live selection separately; masking unknown alternatives is valid for
training but must not manufacture a resolved deployment outcome. Explicitly name
the objective used for early stopping. Never reinterpret old report fields.

A useful fixture has action A reaching terminal ratio 0.50 in eight actions and
B reaching 0.54 in one action. Terminal quality prefers A; with 0.01 per action,
work-penalized costs are 0.58 and 0.55, so the work objective prefers B.

**Queue semantics.** Specify and test the replacement score before implementing
it, but retain the current score during the first data-only experiment. For a
pending action at state `s`, a candidate contract is:

```text
r = predicted C(endpoint) / C(s)
k = predicted future action count, including the pending action, k >= 1
J = C(s)/C(root) * r + 0.01 * (depth_so_far + k)
    + lambda_time * predicted_incremental_admission_seconds / remaining_seconds
```

Terminal ratio and step count must describe the same feasible witness/horizon;
independently choosing the cheapest endpoint and shortest unrelated path would
invent a continuation. Do not multiply the work penalty by `C(s)/C(root)` or
add the pending action twice. Define clipping, budget exhaustion, unsupported
inputs, quantization and tie-breaking in NumPy/native golden cases. This is a
heuristic, not an admissible bound. Version labels, checkpoint semantics and
runtime capability together; keep old checkpoints on their existing score path.
For P3 labels, choose a witness under the same root-weighted objective, or retain
terminal/work Pareto alternatives until root context is known. A state-local
work-penalized argmin need not remain best after changing its terminal weight.
Root scale, prefix depth and horizon belong to decision context, not mathematical
node identity. Only the later P3 experiment changes this deployed score.

Publish the entry-point behavior matrix during P0: catalogue/domain implication,
accepted goals, progressive admission and budget/fallback behavior for public
`simplify`, native search, the isolated runner and the parent adapter. Current
learned/default-goal restrictions and deterministic-only parent integration must
remain explicit; extending them is a separately tested integration change.

**Timing and evidence.** Start with an opt-in, bounded TRAIN trace pilot: up to
32 roots stratified by input size, with deterministic and learned arms at 0.1
and 1 second. Record proposal, selection, cache/no-op, algebra, exact-check,
queue eviction and independent-admission events. Stable state/action/decision IDs
link events; elapsed and remaining times use a declared clock. Include counters
for omitted events and distinguish nested timers from additive ones. Detailed
traces must have event/byte bounds and cannot grow without limit on timeouts.

Measure duplicate verification rather than assuming its removal is the biggest
gain. A checked handoff must come from the internal verifier and retain its
evidence, including accumulated guards; a serialized `verified=true` flag is
never sufficient. Retain exact edge checks, one independent endpoint admission
and a new endpoint check when the result differs. Supervisor receipt after the
deadline never counts as an improvement.

## P1: acquire decisions rather than inflate expression counts

Use the current owned TRAIN roots and checked garden first. Do not mine the 99
held-development losses into training. Capture states visited by the frozen
student, including detours, and compare with deterministic/teacher alternatives.
This is the transferable motivation of
[DAgger](https://proceedings.mlr.press/v15/ross11a.html); bounded teachers do not
supply its theoretical oracle assumptions.

Start with at most 128 TRAIN roots and eight aggregate teacher CPU-hours, in
resumable jobs of at most one hour. Allocate this pilot's actual teacher CPU
50% to student failures/uncertain decisions, 25% to uniformly sampled roots and
25% to under-covered mechanisms. This pilot allocation supersedes CA-1.4's
broader acquisition mixture only for this tranche. Record overruns, unused
allocation and unresolved work. Do not force a panel target by duplicating ties.

Inventory live candidates before selecting bounded panels across operation,
target, score quantile and proposal stage. Distinguish a missing teacher action,
a deferred available action, an expensive action and a check-limited endpoint.
Derive observed-graph continuation labels at horizons 1/2/4/8 actions using the
same checked edges, with the selected action included. Store horizon, witness,
coverage and censoring; missing paths stay unknown and graph minima are not
global optima. Horizon views share ancestry and are not independent examples.

Keep a broad replay mixture while adding productive student states. Compare
equal-size/equal-update broad and failure-enriched samples so a larger training
budget cannot explain the result; separately report the full-data learning curve.
Begin with a roughly 1,000-informative-panel tranche, then target 5,000 and 10,000
only after useful supervision and timed improvement justify more teacher work.

Fill measured gaps through original calculation generators: partial-fraction
recombination, collection/Horner chains, guarded numerator factoring and nested
cancellation requiring temporary expansion. Review new mechanisms on small
samples and qualify against one-step/greedy controls. Renamings, parameter
changes and mechanism combinations do not automatically create independent
ancestries. Preserve the 2,000 owned-TRAIN-root target and report shortages.

All admitted edges retain exact checks; independently check admitted endpoints
and the deterministic modular sample under the governing trust policy. Any
disagreement quarantines its family. Existing training-admission restrictions
and review/scale gates remain in force.

## Subsequent experiments: choose the diagnosed bottleneck

| Evidence from the pilot | Next isolated experiment | Keep/stop decision |
|---|---|---|
| Label/score inconsistency affects decisions | P3 coherent terminal/work heads and score, frozen time cost first | Keep only if objective fixtures and timed search improve; do not combine with new data or cost learning in the same attribution comparison |
| Operation latency dominates avoidable losses | P3 state × operation cost model against per-operation median and floor-cost controls | Preserve censored lower bounds; separate cold, incremental and admission targets; calibration plus equal-time benefit required |
| Useful actions missing or enumeration dominates | P4 incremental proposal iterator, then target/operation/argument scoring | First compare the identical complete catalogue; retain exploration and measure teacher-path recall; report deterministic proposal gains separately |
| Budget decay changes queue decisions materially | P3 bounded refresh at coarse remaining-budget buckets | Charge refresh cost; refreshing only the heap top does not establish globally correct ordering |
| Several recipes expose verified reverses | P2 inverse-only/graph-only/mixed supervision on the same eligible roots | Credit all actions reaching the same guarded successor; compare equal updates and separately equal teacher CPU; one-mechanism shortcuts remain controls |
| TRAIN near-alias/fit diagnostics implicate representation | P5 targeted feature, width-32/64, then compact typed DAG/set encoder | Preserve form/argument roles and action correspondence; require end-to-end gain after encoding/inference cost before native integration |

The reverse-control idea is motivated by
[Learning to Unscramble](https://arxiv.org/abs/2603.11164v2), whose reported
applications differ from rational macro search. Hierarchical proposal scoring
adapts [NeuRewriter](https://arxiv.org/abs/1810.00337v5); measured cost modeling
draws on [runtime prediction](https://arxiv.org/abs/1211.0906v2). These motivate
experiments, not expected WolfSymb speedups. Defer general RL, e-graph replacement,
LLM expression generation and antiderivatives during this cycle.

## Independent evaluation starts with reservation, not candidate scoring

Reserve new whole mechanism/workflow groups before inspecting their solver
outcomes. Keep the existing seven groups for development. Target at least 30
independently reviewed confirmation groups; report a shortage rather than
declaring independence from recipe counts. This target is not a precision
guarantee. Protected overlap checks include lineage, alpha-renamed structure,
coefficient-abstracted skeleton warnings and exact rational equivalence keys.

Use eligible resolved scalar captures from the converted notebooks and other
registered external artifacts as a separate evaluation-only stratum. Require
converter/source hashes, statement locator, dependency/taint status and retained
guards before admission. No notebook reruns or guard reconstruction from already
normalized expressions are implied by this plan. Aggregate statistics may guide
original generators; external expressions and answers do not enter TRAIN.

After TRAIN screening, run one finalist versus the fixed reference on development
with randomized/interleaved arm order and repeated timing blocks. Use seeds
0/1/2; timing repetitions and repeated seed slots are not independent groups.
Start at 0.1/1 seconds. Include loading regime, IPC, verification, encoding,
inference, worker replacement and all overrun observations; distinguish resident
from public cold-start results. Reset result caches between problems.

Freeze candidate, controls, target-quality references and criteria before
confirmation. Primary evidence is equal-time checked quality and target
attainment; also report admitted anytime area, censored time to B2 quality,
per-group/stratum effects and tail latency. Unresolved choices remain unknown;
timeouts do not receive invented bad endpoints. Keep the NS-2 ablation gate:
at least 10 percentage points greater attainment or 3× lower median time to B2
quality, with no stratum worse by more than two points, soundness and full replay.
Frozen tests stay closed until the governing development gates pass.

Learned parent integration, entry-point goal/domain behavior, fresh pinned-parent
and intended-current-parent regressions, and ON/OFF wheels remain release gates.
A fixed-snapshot receipt does not qualify unrelated current-parent changes.
No default or benefit claim changes on a positive reused-development interval.

Use eight CPU workers with one FLINT thread each, MLX working-set limit 24 GiB,
hour-capped resumable jobs and checkpoints at least every five minutes. Keep
graphs/checkpoints local and build products under `.build/`. Tests protect
semantics, masks, trust, resume and parity; performance decisions use recorded
experiments rather than noisy unit-test speed assertions.

## Implemented pilot and decision

The [configuration](../configs/performance_round7.json) and
[result receipt](../reports/round7_performance.json) pin the actual work. The
[entry-point matrix](SOLVER_ENTRY_POINTS.md) records current goal, domain and
admission behavior.

- New training uses `controller-metrics/3`, with separate terminal/work targets,
  quantized panel decisions, informative metrics and unresolved live-choice
  coverage. Objective-prefixed metrics select new checkpoints; old flat terminal
  diagnostics retain their historical meaning. Resume pins the metric source
  and contract. Benefit-head panel choices are explicitly distinct from full
  dynamic queue choices.
- Runtime 0.3.2 adds disabled-by-default bounded decision events and optional
  expanded-state CBOR. A 512-request TRAIN block covered 32 roots / 12 existing
  components, with two randomized timing blocks and traced/untraced controls.
  Its compressed observations occupy about 31 MB. Many event streams truncate;
  no complete causal attribution is claimed. Repeated callback checks consumed
  4.06 seconds of 96.78 observed seconds, justifying the tested opt-in
  `reuse_admission=True` handoff. Exact operations and independent admission
  remain required; default checking behavior is unchanged.
- Checked student detours and uniform roots produced 48 requested teacher rows,
  38 admitted tensor panels, 36 informative panels and auxiliary 1/2/4/8-action
  horizon labels. Generation used 69.13 teacher CPU-seconds. Five selected detour
  rows temporarily grew, with prefixes reaching five actions. All stay in their
  original partitions/ancestries. Actual CPU shares were approximately 12%
  failure / 51% uniform / 37% other visited states: the proposed 50/25/25 CPU
  allocation was **not attained** by this pilot's row quotas. Other visited
  states are not newly reviewed independent mechanisms.
- The data-only comparison replaces 34 panels from 24 roots / 12 components,
  retaining 1,147 panels in each arm, identical ancestry-sampler positions and
  unchanged validation inputs. Six float32 fits use seeds 0/1/2 and exactly 288
  updates each. Control parameter files are byte-identical to the round-six
  `ns2-full` controls, and sampler RNG states match between arms. NumPy/MLX and
  all six NumPy/native score comparisons pass. The runtime queue score and
  floor-cost inference setting remain fixed.

Each row below represents 100 reused development roots × three training seeds ×
two timing blocks, with seven held ancestry components. All three timed arms use
the same opt-in checked handoff; learned arms use reserve four. Confidence
intervals describe paired normalized LeafCount differences, not independent
confirmation or the NS-2 target-attainment gate.

| Comparison | Allowance | Wins / ties / losses | Paired ancestry interval |
|---|---|---|---|
| Failure-enriched versus matched control | 0.1 s | 102 / 431 / 67 | [0.00034, 0.02068] |
| Failure-enriched versus matched control | 1 s | 70 / 479 / 51 | [-0.00055, 0.00652] |
| Failure-enriched versus fresh B2 | 0.1 s | 187 / 323 / 90 | [0.00390, 0.03711] |
| Failure-enriched versus fresh B2 | 1 s | 125 / 387 / 88 | [-0.00150, 0.01468] |

All 3,600 comparison paths replay. The enriched fits have worse offline objective
regret in every seed despite the short-budget timed improvement. This reinforces
the need for end-to-end evidence when choosing a model. Maximum observed
supervisor overrun in this comparison was about 1.70 ms, not a real-time bound.

Qualification passes 618 module tests ON and 510 / 108 optional skips OFF,
87 CTest cases ON / 74 OFF, and ASan/UBSan and TSan each 450 assertions in 13
cases. Nine old/new default B2 fixed-work traces and counters agree. This remains
fixed-parent qualification; current-parent and fresh-wheel gates remain open.
The expanded shared garden also passes full regeneration and replay: 566
families, 8,995 states and 66,866 edges, with zero quarantined families,
unchecked edges or template overlap. These counts include historical data;
they are not newly acquired independent training families.

**Next decision:** retain the work-penalized small-controller reference and keep
the enriched checkpoint as a research candidate. Expand the TRAIN pilot toward
the first informative-panel tranche using more student roots and independently
reviewed original mechanisms, with measured CPU scheduling and the broad replay
mixture retained. This pilot does not satisfy the 1k/5k/10k scale targets or add
new independent ancestry. P2 inverse mechanisms, P3 consistent queue/cost
experiments, P4 proposals and P5 representation changes retain their separate
controls. Independent confirmation, learned parent integration and production
promotion remain gated; frozen tests remain closed.

## Reproduction and source pins

Implementation checkpoints are `bc05007` (metrics/tracing) and `f0b16f4`
(checked handoff and matched data experiment). The receipt hashes the raw local
observations, models, qualification logs and generation-source archives. Capture
used the first checkpoint; exact teacher-source snapshots are retained under
the pilot's `sources/` directory. Use their pinned versions to reproduce data
generation rather than resuming an old output directory with changed code.

Native qualification uses parent `04c1f1d` and the three-file adapter recoverable
with `git diff 04c1f1d bc05007 -- cpp/tools/simplify.cpp cpp/tools/simplify.hpp
tests/cpp/test_tools.cpp`. Its patch SHA-256 is
`48d1ba517df82a17b0e5e34c5fc4691b6b11b4b6e6bc6815a960ce1a55c90f59`.
Module C++ files come from `bc05007`; the staged package and source manifest
remain under `.build/`. Rebuilding on a different environment requires a new
binary identity and qualification.

With the committed sources and pinned staged package, a fresh repeated
comparison can use the existing models without copying the graph:

```sh
export MLX_ENABLE_TF32=0
export PYTHONPATH=".build/packages/round7/on:wolf_neural_module/src:.build/legacy/build-neural-priorities-dependencies"
wolf_neural_module/local/venv/bin/python wolf_neural_module/scripts/controller_campaign.py compare-pilot --models wolf_neural_module/local/round7-data-controls-v1 --output wolf_neural_module/local/round7-data-comparison-repeat-v1 --blocks 2 --budgets 0.1 1 --seconds 3500
wolf_neural_module/local/venv/bin/python wolf_neural_module/scripts/qualify_round6.py --round 7 --seconds 3500
```

Use a fresh comparison directory for new timing observations. Completed
observations resume by their pinned identity; they do not become fresh timing
repetitions. The existing qualification and receipt writers now accept
`--round 7`; the frozen result receipt must not be overwritten.
