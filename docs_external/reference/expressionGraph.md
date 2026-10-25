# expressionGraph

> `expressionGraph(expr)`  
> the expression as a shared directed acyclic graph.
>
> `expressionGraph(expr, "title" -> t)`  
> with a title.

*Module:* `wolfsymb.script`

## Details

- Repeated subexpressions are one node. Exact argument slots and source paths are kept, so the diagram can be turned back into the expression (`viz.diagram_source`). Select a node to see its LaTeX and source; subtrees collapse. At most 256 nodes (`max_nodes`), 4096 tree occurrences, argument depth 48. The figure is at least 640 x 420: `"width"` below that is an error.
- The value is a `Figure`; the echo is `Figure(<schema>, <width>x<height>, <hash>)` (the hash identifies the specification). It is stored in the script's figure list (at most 64 per script, used by `wolfsymb run --figures` and `--md`).

## Examples

### Basic examples

```ws
expressionGraph(sin(x)^2 + cos(x))
```
```text
Figure(wolfsymb.visual/2, 1100×650, 071d1863d818)
```

### Scope

```ws
expressionGraph((x + 1)^2 + (x + 1)^3, "title" -> "shared x + 1")
```
```text
Figure(wolfsymb.visual/2, 1100×650, 821eb6296f82)
```

## Related functions

[`viz.expression_graph`](viz.expression_graph.md) · [`tensorNetwork`](tensorNetwork.md) · [`viz.diagram_source`](viz.diagram_source.md)

## Guides

[Plotting: scripts and wolfsymb.viz](guide-visualization.md)
