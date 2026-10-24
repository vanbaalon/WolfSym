# Round six: protected exploration and matched objective training

Staged and implemented 24 October 2026. This continues P1/P2 in
[round five](PERFORMANCE_ROUND_5.md), under NS-2 v2.1. The
[configuration](../configs/performance_round6.json) pins the input data,
round-five receipt and new native package. Frozen tests remain closed.

## Changes and experiment order

1. **Protect exploration in the existing native queue.**
   `Session.baseline_reserve(4)` selects every fourth attempted operation using
   deterministic B2 ordering over the retained shared frontier. State expansion,
   caches, action limits and the wall allowance remain shared. A second bounded
   ordering index does not execute another search. Cached no-op skips do not
   consume the quota; attempted algebra, including failed operations, does.
   The index is maintained on selection and eviction. This cannot restore
   pruned proposals or guarantee full-budget B2 quality. The default period is
   zero; legacy/eager neural profiles reject a nonzero period.

2. **Train matched objective controls.**
   All variants use the conditional width-zero 413-feature controller, the
   existing 1,147 TRAIN / 100 validation panels, ancestry-balanced sampling,
   AdamW at `3e-4`, weight decay `0.01`, batch 16, seeds 0/1/2 and full float32.
   Four epochs give exactly 288 updates per fit. The existing early stopper
   cannot stop before epoch four: epoch one initializes its best value.
   Export the final matched-update checkpoint, keeping validation-selected
   `best/` checkpoints as separate diagnostics. Optimizer, sampler and RNG state
   remain resumable in the existing safe formats.

   | Arm | Target | Loss components |
   |---|---|---|
   | `ns2-full` | Best-known terminal cost plus action work | Existing full heads |
   | `ns2-policy` | Same work-penalized target | Near-best policy loss only |
   | `terminal-full` | Best-known terminal cost | Existing full heads |

   All exported controls share inference log-cost `-30`, isolating objective
   changes from estimated operation-time penalties. Benefit and stop outputs
   are preserved when freezing cost. Unknown continuations retain their masks.
   No root-factor reference is described as a B2 reference. That advantage arm
   remains deferred until actual checked B2 TRAIN references exist.

3. **Measure before selecting.**
   Run all three trained arms at 0.1 seconds, plus the original floor-cost
   checkpoint with reserve periods zero and four. Use the same new binary for
   every comparison, three seed slots, 100 unchanged development roots,
   interleaved fresh B2/learned requests and resident-v2 accounting. Execute
   experiment jobs sequentially. Each selected path replays and each checkpoint
   passes NumPy/native parity. Check promising candidates separately at one
   second. Report ancestry-clustered intervals by budget; reused development
   groups and sequential cross-arm comparisons do not establish generalization.

4. **Qualify native changes.**
   Use the frozen `04c1f1d` parent plus the previously qualified adapter, with
   all build output outside the source tree in `.build/`. Native tests cover
   quota accounting, all-B2 ordering, bounded queue eviction, disabled/zero
   settings and exact equality. Qualify ON/OFF, standalone ASan/UBSan and TSan,
   plus fixed-work old/new default B2 traces. This is not moving-parent or wheel
   qualification. No model or scheduler becomes the default in this round.

## Reproduction

From the repository root, select the pinned round-six staged package:

```sh
export MLX_ENABLE_TF32=0
export PYTHONPATH=".build/packages/round6/on:wolf_neural_module/src:.build/legacy/build-neural-priorities-dependencies"
wolf_neural_module/local/venv/bin/python wolf_neural_module/scripts/round6_campaign.py train
wolf_neural_module/local/venv/bin/python wolf_neural_module/scripts/round6_campaign.py compare --arm reference --reserve 4 --budgets 0.1
wolf_neural_module/local/venv/bin/python wolf_neural_module/scripts/round6_campaign.py compare --arm terminal-full --budgets 0.1
```

Each job is resumable and capped at 3,500 seconds; no new data graph is copied.
Training exports and comparison records live under `local/round6-objectives-v1`.
Changing a pinned training source or completed artifact requires a new run
directory. Incomplete fits are not compared or counted as successful.

The next data iteration should use TRAIN failures of the selected development
candidate, retain the broad mixture, measure teacher CPU allocation and improve
temporary-growth coverage. Broader independently reviewed ancestry groups,
resolved evaluation-only notebook captures, actual B2-reference labels and the
learned parent adapter remain separate open work. Antiderivatives are deferred.

## Measured outcome

All nine MLX fits completed with 288 updates, matching sampler RNG schedules
by seed and passing NumPy/MLX parity. Every compared checkpoint also passes
NumPy/native parity. Across eight comparisons, the runner replayed 4,800
selected paths; no production model was promoted.

At 0.1 seconds, protected exploration versus fresh B2 scored 91 wins / 171
ties / 38 losses, with a positive descriptive normalized-cost interval.
Against the same model without protection it scored 20 / 255 / 25: larger
improvements outweighed more frequent small regressions under the declared
normalized-cost metric. The paired interval was approximately
`[0.00025, 0.01196]`. At one second the protected/unprotected result was
21 / 272 / 7, with interval `[-0.000061, 0.01934]`, including zero.
This supports an opt-in short-budget research option, not a general B2 win.

Policy-only loss versus the matched full objective scored 53 / 201 / 46,
with an interval including zero. Terminal-cost loss had much lower offline
ranking regret, but scored 41 / 173 / 86 against the matched full objective,
with a negative interval. Retain the work-penalized full objective and require
timed search evidence when selecting future training changes.

Qualification passed 589 module tests ON and 487 / 102 optional skips OFF,
86 CTest cases ON and 74 OFF. Standalone ASan/UBSan and TSan each passed all
218 assertions in 12 native cases without new suppressions. Nine old/new
fixed-work default B2 cases have identical outputs, selected traces and work
counters. Qualification uses the fixed parent, not moving HEAD or new wheels.

See [the result record](../reports/round6_performance.json) for hashes, model
lineage, per-arm observations, overruns and gate decisions.
