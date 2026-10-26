# viz.recheck_diagram

> `viz.recheck_diagram(figure)`  
> Re-run a diagram's recorded checks in Python (never done by the browser); one boolean per step.

*Module:* `wolfsymb.viz`

## Details

- Re-run recorded checks in Python. This is never performed by the browser.

## Examples

### Basic examples

```python
step = viz.rewrite_step((x + 1)**2, expand((x + 1)**2), action={'op': 'expand', 'path': []})
viz.recheck_diagram(viz.proof_history([step]))
```
```text
= [True]
```

## Related functions

[`viz.diagram_source`](viz.diagram_source.md) · [`viz.DiagramStep`](viz.DiagramStep.md) · [`viz.strategy_trace`](viz.strategy_trace.md) · [`viz.proof_history`](viz.proof_history.md) · [`viz.rewrite_diff`](viz.rewrite_diff.md)

## Guides

[Plotting: scripts and wolfsymb.viz](guide-visualization.md)
