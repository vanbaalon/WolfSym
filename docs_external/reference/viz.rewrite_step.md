# viz.rewrite_step

> `viz.rewrite_step(before, after, *, rule='Recorded transformation', certificate=None, action=None, elapsed_ms=None, conditions=(), cost_before=None, cost_after=None)`  
> Record a before/after pair; it is checked only through a supported core operation (tensor certificate or native action replay).

*Module:* `wolfsymb.viz`

## Details

- Record a pair and check only through a supported real core operation.
- Tensor certificates are independently checked. Native actions are replayed; absent either, the pair is explicitly unverified. No trust flag is accepted.

## Examples

### Options

```python
start = (x + 1)*(x + 2)
step = viz.rewrite_step(start, expand(start), rule='expand', action={'op': 'expand', 'path': []}, elapsed_ms=1.5, conditions=[x], cost_before=5, cost_after=4)
s = viz.proof_history([step]).spec.to_dict()['algebra']['steps'][0]
(s['rule'], s['check']['status'], s['elapsed_ms'], s['cost_before'], s['cost_after'])
```
```text
= ('expand', 'replayed', 1.5, 5, 4)
```

```python
from wolfsymb.tensor import index_space, riemann_tensor, tensor_reduce
L = index_space('L', dim=4)
a, b, c, d = L.indices('a b c d')
R = riemann_tensor(L)
src = R(a, b, c, d) * R(-a, -c, -b, -d)
res = tensor_reduce(src, certify=True)
step = viz.rewrite_step(src, res['value'], certificate=res['certificate'])
viz.proof_history([step]).spec.to_dict()['algebra']['steps'][0]['check']['status']
```
```text
= checked
```

## Options

| Option | Type | Default | Meaning |
|---|---|---|---|
| `rule` |  | `'Recorded transformation'` | label of the transformation (at most 256 characters) |
| `certificate` |  | `None` | tensor identity certificate entries; checked by tensor.check_certificate (TensorExpr endpoints) |
| `action` |  | `None` | a native action (as for apply_action) that the core replays to check the step |
| `elapsed_ms` |  | `None` | recorded duration of the step in milliseconds (nonnegative) |
| `conditions` |  | `'()'` | side conditions shown with the step (expressions) |
| `cost_before` |  | `None` | recorded cost of the expression before the step (a finite number) |
| `cost_after` |  | `None` | recorded cost of the expression after the step (a finite number) |

## Related functions

[`viz.tensor_network`](viz.tensor_network.md) · [`viz.rewrite_diff`](viz.rewrite_diff.md) · [`viz.expression_graph`](viz.expression_graph.md) · [`viz.proof_history`](viz.proof_history.md) · [`viz.strategy_trace`](viz.strategy_trace.md)

## Guides

[Plotting: scripts and wolfsymb.viz](guide-visualization.md)
