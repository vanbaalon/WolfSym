# viz.DiagramStep

> `viz.DiagramStep(_json: 'str')`  
> One recorded step of a rewrite comparison or proof history; the value of `rewrite_step`.

*Module:* `wolfsymb.viz`

## Details

- A step is checked only through a core operation: a tensor certificate (`tensor.check_certificate`) or the replay of a native action (`apply_action`); otherwise it is recorded as unverified. No trust flag can be set by hand; `viz.recheck_diagram` re-runs the checks in Python.

## Examples

### Basic examples

```python
step = viz.rewrite_step((x + 1)**2, expand((x + 1)**2), action={'op': 'expand', 'path': []})
d = step.to_dict()
d['rule'], d['check']['status'], d['check']['checker']
```
```text
= ('Recorded transformation', 'replayed', 'wolfsymb.apply_action')
```

## Related functions

[`viz.recheck_diagram`](viz.recheck_diagram.md) · [`viz.diagram_source`](viz.diagram_source.md) · [`viz.strategy_trace`](viz.strategy_trace.md) · [`viz.proof_history`](viz.proof_history.md) · [`viz.rewrite_diff`](viz.rewrite_diff.md)

## Guides

[Plotting: scripts and wolfsymb.viz](guide-visualization.md)
