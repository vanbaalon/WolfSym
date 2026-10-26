# viz.strategy_trace

> `viz.strategy_trace(expression, report=None, **options)`  
> Adapt a `simplify(report=True)` trace into a timeline; missing timings stay 'not recorded'.

*Module:* `wolfsymb.viz`

## Details

- Adapt an existing simplify(report=True) trace; never invent elapsed times.

## Examples

### Options

```python
e = (x**2 - 1)/(x - 1)
report = simplify(e, report=True)
fig = viz.strategy_trace(e, report=report)
fig.spec.to_dict()['algebra']['steps'][0]['rule']
```
```text
= together
```

## Options

| Option | Type | Default | Meaning |
|---|---|---|---|
| `report` |  | `None` | Adapt an existing simplify(report=True) trace; never invent elapsed times. |

## Related functions

[`viz.proof_history`](viz.proof_history.md) · [`viz.diagram_source`](viz.diagram_source.md) · [`viz.rewrite_diff`](viz.rewrite_diff.md) · [`viz.recheck_diagram`](viz.recheck_diagram.md) · [`viz.rewrite_step`](viz.rewrite_step.md)

## Guides

[Plotting: scripts and wolfsymb.viz](guide-visualization.md)
