# viz.proof_history

> `viz.proof_history(steps, **options)`  
> A scrubbable diagram of recorded steps (at most 64).

*Module:* `wolfsymb.viz`

## Details

- A step is checked only through a core operation: a tensor certificate (`tensor.check_certificate`) or the replay of a native action (`apply_action`); otherwise it is recorded as unverified. No trust flag can be set by hand; `viz.recheck_diagram` re-runs the checks in Python.

## Examples

### Basic examples

```python
s1 = viz.rewrite_step((x + 1)**2, expand((x + 1)**2), action={'op': 'expand', 'path': []})
s2 = viz.rewrite_step(expand((x + 1)**2), (x + 1)**2, rule='factor by hand')
fig = viz.proof_history([s1, s2])
[(s['rule'], s['check']['status']) for s in fig.spec.to_dict()['algebra']['steps']]
```
```text
= [('Recorded transformation', 'replayed'), ('factor by hand', 'unverified')]
```

## Related functions

[`viz.rewrite_diff`](viz.rewrite_diff.md) · [`viz.strategy_trace`](viz.strategy_trace.md) · [`viz.rewrite_step`](viz.rewrite_step.md) · [`viz.diagram_source`](viz.diagram_source.md) · [`viz.tensor_network`](viz.tensor_network.md)

## Guides

[Plotting: scripts and wolfsymb.viz](guide-visualization.md)
