# viz.categorical_heatmap

> `viz.categorical_heatmap(values, *, categories=None, colors=None, **options)`  
> Heatmap of category names with explicit order and palette.

*Module:* `wolfsymb.viz`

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
| `categories` |  | `None` |  |
| `colors` |  | `None` |  |

## Guides

[Plotting: scripts and wolfsymb.viz](guide-visualization.md)
