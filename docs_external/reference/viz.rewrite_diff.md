# viz.rewrite_diff

> `viz.rewrite_diff(before, after, *, rule='Rewrite comparison', action=None, certificate=None, **options)`  
> A one-step comparison diagram of two expressions.

*Module:* `wolfsymb.viz`

## Details

- A step is checked only through a core operation: a tensor certificate (`tensor.check_certificate`) or the replay of a native action (`apply_action`); otherwise it is recorded as unverified. No trust flag can be set by hand; `viz.recheck_diagram` re-runs the checks in Python.

## Examples

### Options

```python
start = (x + 1)*(x + 2)
fig = viz.rewrite_diff(start, expand(start), rule='expand', action={'op': 'expand', 'path': []})
s = fig.spec.to_dict()['algebra']['steps'][0]
(s['rule'], s['check']['status'])
```
```text
= ('expand', 'replayed')
```

```python
from wolfsymb.tensor import index_space, riemann_tensor, tensor_reduce
L = index_space('L', dim=4)
a, b, c, d = L.indices('a b c d')
R = riemann_tensor(L)
src = R(a, b, c, d) * R(-a, -c, -b, -d)
res = tensor_reduce(src, certify=True)
fig = viz.rewrite_diff(src, res['value'], certificate=res['certificate'])
fig.spec.to_dict()['algebra']['steps'][0]['check']['status']
```
```text
= checked
```

## Options

| Option | Type | Default | Meaning |
|---|---|---|---|
| `rule` |  | `'Rewrite comparison'` | label of the comparison (at most 256 characters) |
| `action` |  | `None` | a native action (as for apply_action) that the core replays to check the pair |
| `certificate` |  | `None` | tensor identity certificate entries; checked by tensor.check_certificate (TensorExpr endpoints) |

## Related functions

[`viz.rewrite_step`](viz.rewrite_step.md) · [`viz.proof_history`](viz.proof_history.md) · [`viz.tensor_network`](viz.tensor_network.md) · [`viz.strategy_trace`](viz.strategy_trace.md) · [`viz.expression_graph`](viz.expression_graph.md)

## Guides

[Plotting: scripts and wolfsymb.viz](guide-visualization.md)
