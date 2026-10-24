# Round nine: checked detour supply and consumed teacher CPU

The broader round-eight mixture regressed one-second search. Keep the
round-seven checkpoint as the research reference and preserve that negative
result. This tranche improves acquisition; it does not change the network,
search score, default solver or held evaluation inputs.

## Bounded implementation

Reconstruct candidate states from the archived round-eight TRAIN decisions.
Check dataset identity, original root bytes/provenance, kernel identity and
observation hashes. Replay every retained prefix and independently check its
endpoint. Preserve original and intermediate domain conditions. A missing or
truncated trace supplies no invented states or negative labels.

Maintain three explicit queues: failures, uniform original roots and other
detours. Failure membership uses the untraced TRAIN comparison with B2, averaged
over captured budgets. Failed roots and their checked visited states enter the
failure queue. Other detours require observed temporary growth or at least two
replayed actions. These are acquisition categories; they do not imply new
mechanisms or independent ancestry. Uniform sampling can revisit the same
mathematical root with a different action panel; report jobs and unique states
separately.

Add an opt-in CPU-feedback scheduler with target shares 50% failure, 25% uniform,
25% other detours. This third queue explicitly concerns visited states, rather
than relabeling them as independent under-covered mechanisms. Dispatch at most
eight jobs in a wave. Choose the smallest consumed-plus-reserved CPU progress
divided by target share. Initial reservations use one second; later reservations
use the queue's last eight measured costs. Charge actual completed job CPU,
including unresolved and duplicate jobs, after each wave.

The CPU threshold is **soft**: a dispatched wave may overshoot. Report actual
shares, share error, exhausted supply, stop reason and overshoot. Setup,
single-writer admission, queue reconstruction and audit costs are separate.
Interrupted child work may be unattributed; a durable interruption marker
prevents a resumed report from silently claiming complete CPU accounting.
CPU-based selection is timing-dependent acquisition, not deterministic algebra.

Persist each wave's planned rows before execution. Resume that same wave and
reject changed sources, configuration, queue payloads, plans or frozen case
files. Use the existing checked sibling teacher and single shared garden writer;
wave manifests contain their own cases, and the final view references historical
tensors once. Do not duplicate the expression graph or base dataset per wave.

## Acceptance and follow-up

Run a bounded pilot on existing TRAIN captures. Require exact edge and independent
endpoint admission, deterministic modular sampling, original-source regeneration
and replay of touched families. Test feedback under unequal operation costs,
empty queues, bounded parallel dispatch, interrupted resume, source/plan changes
and cross-partition rejection. Run module ON/OFF checks; no C++ change means no
new native-build or sanitizer claim.

Measure informative panels per completed teacher CPU-hour, actual shares,
growth/depth supply and unique source states. Freeze the resulting acquisition
receipt. Do not train another mixture merely to search these reused validation
groups for a positive interval. A subsequent preregistered data control should
separate high-yield continuation examples from expensive censored roots. The
coherent queue/cost experiment and independent held-group confirmation remain
separate gates.

## Completed pilot

The [acquisition receipt](../reports/round9_acquisition.json) preserves the exact
generation sources and artifact hashes. The implementation is checkpointed in
`1ac17ed`; `d6a48bb` adds scoped acquired-case auditing and further resume
hardening. Generation used the earlier snapshot; completed historical outputs
must not be resumed with the hardened source pins. Cached-root checksums and the
metric-helper source are now pinned for future runs. The original metric helper
is archived separately and its `panel_metrics` function is unchanged.

The 64 captured TRAIN roots supply **142 failure jobs, 64 uniform jobs and 326
other-detour jobs**. Sixteen roots have a measured untraced student loss. Prefix
replay retained 318 visited growth states across these roots. Queue counts are
jobs, rather than independent mathematical examples or newly reviewed mechanisms.

The first allocation uses four workers, a 120-second soft completed-teacher-CPU
threshold, at most 64 jobs and a 900-second wall allowance. It stops after five
waves / **20 jobs**, consuming **120.960321 CPU-seconds**: 0.960321 seconds above
the threshold. There were no interrupted jobs with unattributed CPU.

| Queue | Jobs | CPU seconds | Actual share | Target | Admitted / informative |
|---|---|---|---|---|---|
| Failure | 11 | 51.400491 | 42.49% | 50% | 8 / 8 |
| Uniform | 5 | 38.165230 | 31.55% | 25% | 5 / 4 |
| Other detour | 4 | 31.394600 | 25.95% | 25% | 4 / 4 |

No queue was exhausted. Actual failure allocation is 7.51 percentage points below
its target and uniform allocation is 6.55 points above target. Feedback is now
implemented and measured, but this small pilot does **not** attain the exact
target mix. A dispatched wave can overshoot the threshold and share targets.
Tests with unequal synthetic costs verify feedback convergence under adequate
supply; those tests are not a substitute for the measured pilot shares.

The result is **17 admitted panels, 16 informative**, with three canonical
duplicate jobs and no unresolved jobs. Worker CPU charges include all 20 jobs.
The requests cover 20 distinct structural/domain states from 16 original roots
in existing TRAIN ancestry. Eight admitted panels have observed prefix growth,
and prefixes reach four actions. Sixteen admitted panels have known checked
endpoints; six achieve a smaller endpoint than the original student input.
These are bounded teacher observations, not optimum or new-learning claims.

All 16 touched graph families regenerate, including student prefixes, and
**3,607 edges replay**. That count includes historical edges in touched families;
it is not a count of newly generated edges or a full shared-garden re-audit.
Independent endpoint checking, exact operation checks and modular selection
remain separate. The same 100 development inputs and historical tensor artifacts
are retained; newly acquired data is referenced in one final view.

Tests pass **638 ON** and **524 / 114 optional skips OFF**. New checks cover
unequal costs, queue exhaustion, parallel reservations, soft overshoot,
interrupted resume, corrupted plans/root checkpoints, source changes, actual
growth replay and explicit acquired-case auditing. No C++ changed, and no new
native build, sanitizer, wheel qualification, fit or learning comparison ran.
Execution uses the previously qualified round-seven fixed-parent runtime.

Configuration clarification: the initial configuration's `teacher.max_states`
value of 128 describes the aggregate sibling-panel graph allowance passed as
`maximum=128`. The native `Budget.max_states` is **64**, recorded in every wave's
identity; each sibling graph is additionally capped by the per-panel state
allocation. The frozen configuration and receipt are retained with this
clarification recorded in report history.

## Next decision

Retain the round-seven reference and the round-eight negative mixture result.
The new detour data demonstrates available checked supervision, not an improved
solver. Do not run repeated mixture fits on the same held groups to select a
positive interval. Specify the next matched control before training: preserve
the broad replay mixture and distinguish productive continuation witnesses from
expensive censored states and simple reversals.

Prioritize the separate scoring/cost experiment next. The existing runtime mixes
a work-penalized learned benefit, depth and predicted operation time; additional
data alone cannot repair an inconsistent priority function. Keep architecture,
data, admission behavior and runtime budgets fixed when isolating this change.
Independent held-group confirmation and moving-parent/fresh-wheel checks remain
open.

## Reproduction

Use fresh output paths when source pins change. A future bounded acquisition can
use the same archived TRAIN capture without accessing held expression shards:

```sh
export MLX_ENABLE_TF32=0
export PYTHONPATH=".build/packages/round7/on:wolf_neural_module/src:.build/legacy/build-neural-priorities-dependencies"
wolf_neural_module/local/venv/bin/python wolf_neural_module/scripts/controller_campaign.py queues --dataset wolf_neural_module/local/round8-owned-teachers-v1 --capture wolf_neural_module/local/round8-trace-pilot-v1 --output wolf_neural_module/local/round9-detour-queues-repeat-v1 --maximum 8 --seconds 900
wolf_neural_module/local/venv/bin/python wolf_neural_module/scripts/controller_campaign.py cpu-teachers --dataset wolf_neural_module/local/round8-owned-teachers-v1 --capture wolf_neural_module/local/round9-detour-queues-repeat-v1 --output wolf_neural_module/local/round9-cpu-teachers-repeat-v1 --maximum 64 --cpu-seconds 120 --workers 4 --seconds 900
wolf_neural_module/local/venv/bin/python wolf_neural_module/scripts/owned_curriculum_campaign.py audit-tranche --dataset wolf_neural_module/local/round9-cpu-teachers-repeat-v1 --acquired --constructor-version owned-extensions/1 --output wolf_neural_module/local/round9-audit-repeat-v1.json --seconds 900
```

Repeated acquisition may select different jobs because costs and timing-based
failure observations are not deterministic algebra. Completed frozen outputs
are historical observations, not fresh repeats. `round6_receipt.py --round 9`
collects this pilot's exact paths and refuses to overwrite its frozen receipt.
