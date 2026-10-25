# viz.strategy_trace

> `viz.strategy_trace(expression, report=None, **options)`  
> Adapt a `simplify(report=True)` trace into a timeline; missing timings stay 'not recorded'.

*Module:* `wolfsymb.viz`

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

## Guides

[Plotting: scripts and wolfsymb.viz](guide-visualization.md)
