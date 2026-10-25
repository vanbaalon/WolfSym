# tensorNetwork

> `tensorNetwork(expr)`  
> the tensor expression as a typed port graph.
>
> `tensorNetwork(expr, "title" -> t, ...)`  
> options as string rules.

*Module:* `wolfsymb.script`

## Details

- The argument must be a tensor expression (built from `tensorHead`, `indexSpace`, ...); anything else is an error (`tensor_network needs TensorExpr`). Every factor keeps its slots, index spaces, variance and contraction bindings; free indices have external legs; upper and lower variance are shown by arrows.
- `canonical` and `symmetry` of `viz.tensor_network` are not script options.
- The value is a `Figure`; the echo is `Figure(<schema>, <width>x<height>, <hash>)` (the hash identifies the specification). It is stored in the script's figure list (at most 64 per script, used by `wolfsymb run --figures` and `--md`).

## Examples

### Basic examples

```ws
L := indexSpace("L", 4)
indices(L, a, b)
T := tensorHead("T", {L, L})
V := tensorHead("V", {L})
tensorNetwork(T(a, -b) V(b))
```
```text
Figure(wolfsymb.visual/2, 1100×650, 960de1c55885)
```

## Related functions

[`viz.tensor_network`](viz.tensor_network.md) · [`expressionGraph`](expressionGraph.md)

## Guides

[Plotting: scripts and wolfsymb.viz](guide-visualization.md)
