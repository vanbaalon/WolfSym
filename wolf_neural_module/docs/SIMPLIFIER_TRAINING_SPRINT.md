# Simplification training campaign: 23 October–20 November 2026

Deliver a measured small learned simplifier first. Preserve symbolic
antiderivatives as a future task, through explicit goals, domain conditions,
designated-variable features and replayable traces. Do not add integration
rules or train on notebook expressions in this campaign.

## Week 1: 23–30 October — search and useful trajectories

Commit the existing module before changes. Archive historical N-1 / NN-EXEC-1
and superseded local collections, preserving frozen reservations and paths
needed by historical reports. Coverage-v2-r2 is the active benchmark.

Check transformations exactly at the changed subtree before caching successful
results. Congruence then establishes equality of rebuilt expressions; full
endpoint verification and independent checks remain separate. Reuse immutable,
owning proposal metadata. Fix stale frontier work and replay's six-step cap.
Preserve existing default B0/B1/B2 calls; explicitly select catalogue v2 here.
A global catalogue-default change is a separate compatibility decision.

Re-measure native B2 at 0.1, 1 and 10 seconds on fixed development inputs.
Report states, actions, reached/expanded depth, selected trace depth, cost,
checker/algebra/orchestration time, full wall time and overruns. Compare old
and new runtimes against the same parent snapshot. Run ON/OFF, replay,
ownership, native-only and sanitizer checks.

Rebuild an engineering garden with owned 100–999-leaf seeds, best-first
interleaving, 64 states per seed, depth 12, 2,048 graph actions and separate
512-action B2/B3/B4 teachers. The initial reduced catalogue uses two selected
targets and eight subset proposals. Record truncation; do not claim complete
enumeration. Keep one FLINT thread per worker, at most eight workers and
one-hour resumable jobs. The 50-family pilot is a throughput and label test,
not Phase C's 5,000-family gate.

## Week 2: 30 October–6 November — multi-step ns-s and comparison

Replay the new graph and teacher paths. Train the existing 462,517-parameter
ns-s model on graph continuation targets with seeds 0/1/2, float32, AdamW,
validation early stopping and safe checkpoint resume. NumPy remains the
inference specification. First use bounded 256-node / 128-action features;
report excluded shapes rather than truncating mathematical inputs.

Use identical configured actions for learned search and B2, counting feature
construction, loading, inference, algebra and verification inside the shared
wall allowance. Report resident and cold loading separately. Clear solver
caches between problems. Include 0.1, 1 and 10 second budgets, three size
strata where supported, checked anytime outputs and complete path replay.
Use validation for development; do not open frozen test shards.

The first engineering model already trained on one-step data and tied B2.
The next comparison must expose whether multi-step targets improve decisions,
whether overhead consumes that benefit, and where feature bounds cause
fallback. Do not scale a model merely because training loss falls.

## Weeks 3–4: 6–20 November — efficiency, controls and decision

Reduce repeated feature/embedding work. Add value/cost-guided frontier control
only with parity and equal-action-budget diagnostics. Compare native search
separately from Python learned search to expose orchestration costs. Native
inference stays optional and follows NumPy/C++ parity before use.

Generate checked gardens from student failures on train partitions only.
Add the inverse-scramble control on the same eligible seeds with verified
reverse paths. Reserve whole construction/equivalence families across splits;
do not count correlated states as independent evaluation samples. Finish
factory review and cross-registry reservations before headline claims.

Freeze architecture, data, budgets and validation-selected checkpoints before
the test run. Report both frozen ablations, three seeds and paired confidence
intervals clustered by template and seed family. Retain negative results.
Apply NS-2's thresholds and pivot rule. Production integration additionally
requires the no-model parent regression gate. This is a dated work plan, not
a scheduled background job.

## Automatic learning from expression and modification graphs

Each admitted edge supplies a source, typed action, target, LeafCount change,
observed operation time and output size. These are generated without a human
writing a preferred rewrite. Exact local checks, independent endpoint checks
and the deterministic 5% modular sample retain their separate statuses.
Modular agreement is a bug detector, not a certificate.

Immediate LeafCount change is useful auxiliary data. Policy supervision uses
the best verified continuation: normalized terminal cost plus 0.01 per action,
including the selected action, with temperature 0.05. An increase can therefore
be preferred if it leads to a sufficiently better endpoint. The cost head
separately uses measured time/output size, with timeout censoring. Unexecuted
actions and continuations without a feasible endpoint remain masked. Cycles
do not create improvement or independent evidence.

This is automatic search-generated supervision and subsequent expert
iteration. It still depends on a designed action catalogue, objective, checker
and validation protocol. It does not establish an unassisted-learning claim,
optimality outside the explored graph, or neural benefit by itself.

## Reproduction entry points

Use a compatible isolated native build on `PYTHONPATH`; preserve the pinned
research venv's installed kernel. Snapshot sources before long jobs.

```sh
python wolf_neural_module/scripts/rebuild_garden.py OUTPUT \
  --reservations wolf_neural_module/local/benchmark-candidate-v3/manifest.json \
    wolf_neural_module/local/benchmark-coverage-v2-r2/manifest.json \
  --families 50 --workers 8 --seconds 3500
python -m wolfsymb_neural.learning.graph_teacher GARDEN DATASET \
  --train 128 --validation 32 --seconds 3500
MLX_ENABLE_TF32=0 python -m wolfsymb_neural.learning.training train \
  --dataset DATASET --output CHECKPOINT --seed 0 --batch-size 8 --seconds 3500
```

Keep completed data/checkpoints local, with source/version hashes in reports.
Checkpoint at least every five minutes and at each bounded job's end. Never
silently resume after source, configuration, kernel or data identity changes.
