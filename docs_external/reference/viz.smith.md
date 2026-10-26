# viz.smith

> `viz.smith(values, *, reference=1, joined=True, **options)`  
> Smith chart of impedances, Gamma = (z/Z0 - 1)/(z/Z0 + 1) with an explicit positive reference.

*Module:* `wolfsymb.viz`

## Details

- Built on `viz.list_plot`: extra keyword options set the series style (`color`, `label`, `ids`, `marker_size`, ...) and the figure (`title`, `xlabel`, `ylabel`, `width`, `height`, `theme`, scales and ticks).

## Examples

### Basic examples

```python
fig = viz.smith([1 + 1j, 2 - 1j])
len(fig.spec.to_dict()['scene'])
```
```text
= 15
```

### Options

```python
fig = viz.smith([.1 + .2j, .3j], reference=50, joined=False)
d = fig.spec.to_dict()
(d['data_context']['reference'], d['plots'][0]['mode'])
```
```text
= (50, 'scatter')
```

## Options

| Option | Type | Default | Meaning |
|---|---|---|---|
| `reference` |  | `1` | reference impedance Z0 > 0; impedances z are drawn at Gamma = (z/Z0 - 1)/(z/Z0 + 1) |
| `joined` |  | `True` | join the points by a line in input order (False: markers only) |

## Related functions

[`viz.parallel`](viz.parallel.md) · [`viz.graph`](viz.graph.md) · [`viz.radar`](viz.radar.md) · [`viz.tree`](viz.tree.md) · [`viz.ternary`](viz.ternary.md)

## Guides

[Plotting: scripts and wolfsymb.viz](guide-visualization.md)
