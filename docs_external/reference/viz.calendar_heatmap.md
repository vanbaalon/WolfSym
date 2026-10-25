# viz.calendar_heatmap

> `viz.calendar_heatmap(values, *, year, colors='viridis', **options)`  
> A year of daily values on a Monday-first Gregorian calendar grid.

*Module:* `wolfsymb.viz`

## Examples

### Basic examples

```python
fig = viz.calendar_heatmap({'2024-01-02': 1}, year=2024)
len(fig.spec.to_dict()['scene'])
```
```text
= 1
```

### Options

```python
fig = viz.calendar_heatmap({'2024-01-01': 1, '2024-01-05': 3}, year=2024, colors='heat')
p = fig.spec.to_dict()['plots'][0]
p['color_scale']['colors'][0]
```
```text
= #180b30
```

## Options

| Option | Type | Default | Meaning |
|---|---|---|---|
| `colors` |  | `'viridis'` |  |

## Guides

[Plotting: scripts and wolfsymb.viz](guide-visualization.md)
