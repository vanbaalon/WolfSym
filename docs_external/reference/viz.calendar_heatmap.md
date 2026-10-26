# viz.calendar_heatmap

> `viz.calendar_heatmap(values, *, year, colors='viridis', **options)`  
> A year of daily values on a Monday-first Gregorian calendar grid.

*Module:* `wolfsymb.viz`

## Details

- Drawn as a scene of primitives derived from the supplied data; extra keyword options are figure options such as `title`, `xlabel`, `ylabel`, `width`, `height` and `theme`. Each primitive carries its source values as metadata (shown on hover).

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
| `colors` |  | `'viridis'` | a palette name ("viridis", "diverging", "gray", "heat", "phase") or a list of colors |

## Related functions

[`viz.ohlc`](viz.ohlc.md) · [`viz.ternary`](viz.ternary.md) · [`viz.timeline`](viz.timeline.md) · [`viz.radar`](viz.radar.md) · [`viz.time_series`](viz.time_series.md)

## Guides

[Plotting: scripts and wolfsymb.viz](guide-visualization.md)
