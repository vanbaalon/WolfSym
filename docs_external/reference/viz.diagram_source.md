# viz.diagram_source

> `viz.diagram_source(figure, graph=0, *, spaces=None, heads=None)`  
> Restore the exact source expression of a portable diagram, with typed slots and binders.

*Module:* `wolfsymb.viz`

## Details

- Restore exact source from a portable diagram, preserving typed slots/binders.

## Examples

### Options

```python
from wolfsymb.tensor import index_space, tensor_head, antisymmetric
L = index_space('L', dim=4)
a, b = L.indices('a b')
A = tensor_head('A', [L, L], antisymmetric(2))
V = tensor_head('V', [L])
W = tensor_head('W', [L])
expr = A(a, b) * V(-a) * W(-b)
fig = viz.tensor_network(expr, symmetry=(0, 0))
viz.diagram_source(fig, graph=1, spaces={'s:0': L}, heads={'h:0': A, 'h:1': V, 'h:2': W}) == expr
```
```text
= True
```

## Options

| Option | Type | Default | Meaning |
|---|---|---|---|
| `graph` |  | `0` | index of the graph in the figure whose source is restored |
| `spaces` |  | `None` | mapping space id -> IndexSpace, to restore tensors over the original index spaces |
| `heads` |  | `None` | mapping head id -> tensor head, to restore tensors with the original heads |

## Related functions

[`viz.strategy_trace`](viz.strategy_trace.md) · [`viz.recheck_diagram`](viz.recheck_diagram.md) · [`viz.proof_history`](viz.proof_history.md) · [`viz.DiagramStep`](viz.DiagramStep.md) · [`viz.rewrite_diff`](viz.rewrite_diff.md)

## Guides

[Plotting: scripts and wolfsymb.viz](guide-visualization.md)
