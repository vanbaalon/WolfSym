# viz.tensor_network

> `viz.tensor_network(expr, canonical=False, symmetry=None)`  
> a typed tensor network diagram.
>
> `viz.tensor_network(expr, canonical=True)`  
> with a prepared core canonical form.
>
> `viz.tensor_network(expr, symmetry=(term, factor))`  
> a declared slot permutation, with its sign.

*Module:* `wolfsymb.viz`

## Details

- Each factor keeps its slots, index spaces, variance and contraction binding; edges join specific ports through a term-local binding, never by printed name. Script: `tensorNetwork`. At most 16 displayed terms.

## Examples

### Basic examples

```python
from wolfsymb.tensor import index_space, tensor_head
L = index_space('L', dim=4)
a, b = L.indices('a b')
T = tensor_head('T', [L, L])
V = tensor_head('V', [L])
fig = viz.tensor_network(T(a, -b) * V(b))
fig.spec.to_dict()['schema']
```
```text
= wolfsymb.visual/2
```

### Options

```python
from wolfsymb.tensor import index_space, tensor_head, antisymmetric
L = index_space('L', dim=4)
a, b = L.indices('a b')
A = tensor_head('A', [L, L], antisymmetric(2))
V = tensor_head('V', [L])
W = tensor_head('W', [L])
expr = A(a, b) * V(-a) * W(-b)
fig = viz.tensor_network(expr, canonical=True, symmetry=(0, 0))
c = fig.spec.to_dict()['algebra']
(len(c['frames']), c['frames'][1]['label'])
```
```text
= (3, 'Core canonical indices')
```

## Options

| Option | Type | Default | Meaning |
|---|---|---|---|
| `canonical` |  | `False` | add a frame with the core's canonical index form (canonicalize_indices) |
| `symmetry` |  | `None` | (term, factor): add one frame per slot permutation of that factor's symmetry group (at most 16) |

## Related functions

[`tensorNetwork`](tensorNetwork.md) · [`viz.expression_graph`](viz.expression_graph.md) · [`viz.rewrite_step`](viz.rewrite_step.md)

## Guides

[Plotting: scripts and wolfsymb.viz](guide-visualization.md)
