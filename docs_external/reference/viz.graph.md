# viz.graph

> `viz.graph(nodes, edges, positions=None, layout="circle", directed=False)`  
> a node-link diagram.

*Module:* `wolfsymb.viz`

## Details

- Supplied positions or a stable circle layout. This is an ordinary data graph; expression and tensor diagrams are `viz.expression_graph` and `viz.tensor_network`.

## Examples

### Basic examples

```python
fig = viz.graph(['a', 'b', 'c'], [('a', 'b'), ('b', 'c')])
len(fig.spec.to_dict()['scene'])
```
```text
= 8
```

### Options

```python
fig = viz.graph(['a', 'b'], [('a', 'b')], directed=True, layout='line', positions={'a': (0, 0), 'b': (1, 1)})
d = fig.spec.to_dict()['data_context']
(d['directed'], d['layout'], d['positions'])
```
```text
= (True, 'line', {'a': [0, 0], 'b': [1, 1]})
```

## Options

| Option | Type | Default | Meaning |
|---|---|---|---|
| `positions` |  | `None` | mapping node -> (x, y); required unless layout="circle" |
| `layout` |  | `'circle'` | "circle", the automatic layout used when no positions are given |
| `directed` |  | `False` | draw the edges as arrows |

## Related functions

[`viz.tree`](viz.tree.md) · [`viz.sankey`](viz.sankey.md) · [`viz.chord`](viz.chord.md)

## Guides

[Plotting: scripts and wolfsymb.viz](guide-visualization.md)
