# Round eleven: joint-witness scheduling heads

Round ten improved selected-action timing calibration without a clear timed
search gain. Keep the round-seven policy, floor-cost prediction, data mixture,
checked admission, reserve four and public defaults fixed. This round implements
the missing objective decomposition from P3 of the literature/code audit.

## Contract fixed before fitting

For each executed candidate and horizon H in 1..8, choose the best **observed**
checked continuation minimizing terminal LeafCount / source LeafCount plus
0.01 per action. Both targets come from that single witness; the selected action
counts toward H and remaining steps. Missing actions remain unknown. Stopping
after the selected action is feasible, including when it grows the expression.
These targets are feasible observations, never global minima or certificates.

Use the selected 1,147-panel TRAIN view and unchanged 100 development roots.
Pin the read-only garden snapshot's edge identities and costs. Reuse existing
feature artifacts; store only derived labels and witness receipts. Inherit all
ancestry partitions. No new external expressions or frozen tests are opened.

A separately versioned, non-executable scheduler checkpoint is bound to one
frozen parent policy ID. A small conditional linear predictor consumes the
existing 413 arithmetic features and H/8. It predicts terminal ratio and steps/8.
Typed operation, inner-operation and coefficient interactions condition both
outputs. This is an isolated scheduler experiment, not a new policy encoder.

Fit seeds 0, 1, 2 with float32 AdamW (3e-4, weight decay 0.01), batch 256, at
most 20 epochs, early stopping after three unimproved validation epochs.
Sample ancestry components uniformly, then panels and horizons uniformly.
Select on ancestry-balanced joint squared error; report each head separately,
horizon slices and TRAIN-fitted constant/horizon controls. Save optimizer, RNG
and sampler state for exact interrupted resume. MLX working set stays at 24 GiB.

At runtime H = min(8, remaining configured search depth). Do not combine a
terminal prediction for one horizon with steps clipped to a different horizon.
Clip terminal ratio to [0,16] and steps to [1,H] as numerical guards; allow
temporary growth. Reject non-finite predictions. The explicit new queue score is

```text
source_leaf_count / root_leaf_count * predicted_terminal_ratio
+ 0.01 * (prefix_depth + predicted_remaining_steps)
+ 0.1 * predicted_selected_action_seconds / remaining_seconds_at_proposal
```

Quantize queue scores at 1e-6, nearest ties-even, then use action ID ties. This
is a scheduling heuristic, not an admissible bound or reason to prune. Preserve
policy ranking/abstention, bounded queue, baseline reserve and all checks.
Dynamic priority refresh, admission-cost prediction, policy updates and new
corpus mixtures are separate experiments.

## Controls and gates

First verify NumPy labels, witness accounting, feature conditioning, finite
gradients, safe checkpoints and exact resume. Add native inference only after
that contract passes. Require NumPy/native parity, native-only ON/OFF and
sanitizer checks, and unchanged default fixed-work B2 traces.

Compare three arms at equal total request time: selected reference without the
sidecar, compute-matched legacy scoring (evaluate the sidecar but discard its
predictions), and decomposed scoring. Use the same frozen policy seeds, 100
reused development roots, one randomized interleaved timing block and 0.1 / 1 s
allowances. Prewarm separately; include inference, IPC and admission inside each
allowance. Replay every selected path. Report per-seed and ancestry-clustered
paired intervals and retain negative results. Do not change defaults based on
offline regression alone. Independent held-component confirmation, moving-parent
qualification and production promotion remain open.
