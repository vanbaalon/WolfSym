# viz.timeline

> `viz.timeline(events, *, timezone='UTC', **options)`  
> Events (label, start, end[, lane]) as bars on a time axis.

*Module:* `wolfsymb.viz`

## Details

- Events are (label,start,end[,lane]); naive dates use the explicit timezone.

## Examples

### Basic examples

```python
fig = viz.timeline([('a', 0, 1), ('b', 1, 3)])
len(fig.spec.to_dict()['scene'])
```
```text
= 4
```

### Options

```python
fig = viz.timeline([('a', '2024-01-01', '2024-01-02')], timezone='Europe/Paris')
fig.spec.to_dict()['scales']['x']['timezone']
```
```text
= Europe/Paris
```

## Options

| Option | Type | Default | Meaning |
|---|---|---|---|
| `timezone` |  | `'UTC'` | IANA time zone (e.g. "Europe/Berlin") in which naive dates and times are read; times are stored as Unix seconds |

## Related functions

[`viz.time_series`](viz.time_series.md) · [`viz.ohlc`](viz.ohlc.md) · [`viz.calendar_heatmap`](viz.calendar_heatmap.md) · [`viz.ternary`](viz.ternary.md) · [`viz.radar`](viz.radar.md)

## Guides

[Plotting: scripts and wolfsymb.viz](guide-visualization.md)
