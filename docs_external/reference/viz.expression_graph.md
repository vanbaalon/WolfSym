# viz.expression_graph

> `viz.expression_graph(expr, max_nodes=256)`  
> the hash-consed expression DAG.

*Module:* `wolfsymb.viz`

## Details

- Script: `expressionGraph`. `viz.diagram_source(fig)` restores the expression.

## Examples

### Basic examples

```python
fig = viz.expression_graph(sin(x)**2 + cos(x))
fig.spec.to_dict()['schema']
```
```text
= wolfsymb.visual/2
```

### Options

```python
fig = viz.expression_graph(sin(x) + x, max_nodes=8)
len(fig.spec.to_dict()['algebra']['graphs'][0]['nodes'])
```
```text
= 3
```

## Options

| Option | Type | Default | Meaning |
|---|---|---|---|
| `max_nodes` |  | `256` | largest number of DAG nodes drawn, 1 to 256 |

## Related functions

[`expressionGraph`](expressionGraph.md) · [`viz.tensor_network`](viz.tensor_network.md) · [`viz.diagram_source`](viz.diagram_source.md)

## Guides

[Plotting: scripts and wolfsymb.viz](guide-visualization.md)
