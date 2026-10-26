# viz.categorical_heatmap

> `viz.categorical_heatmap(values, *, categories=None, colors=None, **options)`  
> Heatmap of category names with explicit order and palette.

*Module:* `wolfsymb.viz`

## Details

- Cell values are category names; order and palette are retained explicitly.

## Examples

### Basic examples

```python
fig = viz.categorical_heatmap([['a', 'b'], ['b', 'a']])
d = fig.spec.to_dict()
[(p['kind'], p['mode']) for p in d['plots']]
```
```text
= [('field', 'density')]
```

### Options

```python
fig = viz.categorical_heatmap([['a', 'b'], ['b', 'a']], categories=['a', 'b'], colors=['#ff0000', '#0000ff'])
p = fig.spec.to_dict()['plots'][0]
p['color_scale']['colors']
```
```text
= ['#ff0000', '#0000ff']
```

## Options

| Option | Type | Default | Meaning |
|---|---|---|---|
| `categories` |  | `None` | category names in display order, 1 to 32 distinct strings (default: in order of appearance) |
| `colors` |  | `None` | one color per category (default: the categorical palette) |

## Related functions

[`viz.sparsity`](viz.sparsity.md) · [`viz.list_contour`](viz.list_contour.md) · [`viz.matrix_plot`](viz.matrix_plot.md) · [`viz.list_contourf`](viz.list_contourf.md) · [`viz.heatmap`](viz.heatmap.md)

## Guides

[Plotting: scripts and wolfsymb.viz](guide-visualization.md)
