# viz.time_series

> `viz.time_series(points, *, timezone='UTC', **options)`  
> Values against Unix-second times; naive dates use an explicit timezone (UTC by default).

*Module:* `wolfsymb.viz`

## Details

- Built on `viz.list_plot`: extra keyword options set the series style (`color`, `label`, `ids`, `marker_size`, ...) and the figure (`title`, `xlabel`, `ylabel`, `width`, `height`, `theme`, scales and ticks).

## Examples

### Basic examples

```python
fig = viz.time_series([(1700000000, 1), (1700086400, 2)])
d = fig.spec.to_dict()
[(p['kind'], p['mode']) for p in d['plots']]
```
```text
= [('series', 'line')]
```

### Options

```python
fig = viz.time_series([('2024-01-01', 1)], timezone='Europe/Paris')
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

[`viz.timeline`](viz.timeline.md) · [`viz.ohlc`](viz.ohlc.md) · [`viz.calendar_heatmap`](viz.calendar_heatmap.md) · [`viz.ternary`](viz.ternary.md) · [`viz.radar`](viz.radar.md)

## Guides

[Plotting: scripts and wolfsymb.viz](guide-visualization.md)
