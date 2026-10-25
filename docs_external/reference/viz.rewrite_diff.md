# viz.rewrite_diff

> `viz.rewrite_diff(before, after, *, rule='Rewrite comparison', action=None, certificate=None, **options)`  
> A one-step comparison diagram of two expressions.

*Module:* `wolfsymb.viz`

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
| `rule` |  | `'Rewrite comparison'` |  |
| `action` |  | `None` |  |
| `certificate` |  | `None` |  |

## Guides

[Plotting: scripts and wolfsymb.viz](guide-visualization.md)
