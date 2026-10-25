# viz.rewrite_step

> `viz.rewrite_step(before, after, *, rule='Recorded transformation', certificate=None, action=None, elapsed_ms=None, conditions=(), cost_before=None, cost_after=None)`  
> Record a before/after pair; it is checked only through a supported core operation (tensor certificate or native action replay).

*Module:* `wolfsymb.viz`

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
| `rule` |  | `'Recorded transformation'` |  |
| `certificate` |  | `None` |  |
| `action` |  | `None` |  |
| `elapsed_ms` |  | `None` |  |
| `conditions` |  | `'()'` |  |
| `cost_before` |  | `None` |  |
| `cost_after` |  | `None` |  |

## Guides

[Plotting: scripts and wolfsymb.viz](guide-visualization.md)
