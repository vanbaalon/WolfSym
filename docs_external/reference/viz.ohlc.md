# viz.ohlc

> `viz.ohlc(rows, *, timezone='UTC', candlestick=True, **options)`  
> Open-high-low-close bars or candlesticks (1 to 128 rows (time, open, high, low, close)).

*Module:* `wolfsymb.viz`

## Details

- Drawn as a scene of primitives derived from the supplied data; extra keyword options are figure options such as `title`, `xlabel`, `ylabel`, `width`, `height` and `theme`. Each primitive carries its source values as metadata (shown on hover).

## Examples

### Basic examples

```python
fig = viz.ohlc([(0, 1, 2, 0.5, 1.5), (1, 1.5, 2.5, 1, 2)])
len(fig.spec.to_dict()['scene'])
```
```text
= 4
```

### Options

```python
fig = viz.ohlc([('2024-01-01', 1, 2, 0, 1.5)], timezone='Europe/Paris', candlestick=False)
d = fig.spec.to_dict()['data_context']
(d['kind'], d['timezone'])
```
```text
= ('OHLC', 'Europe/Paris')
```

## Options

| Option | Type | Default | Meaning |
|---|---|---|---|
| `timezone` |  | `'UTC'` | IANA time zone (e.g. "Europe/Berlin") in which naive dates and times are read; times are stored as Unix seconds |
| `candlestick` |  | `True` | draw candle bodies between open and close (False: open and close ticks) |

## Related functions

[`viz.timeline`](viz.timeline.md) · [`viz.calendar_heatmap`](viz.calendar_heatmap.md) · [`viz.time_series`](viz.time_series.md) · [`viz.ternary`](viz.ternary.md) · [`viz.radar`](viz.radar.md)

## Guides

[Plotting: scripts and wolfsymb.viz](guide-visualization.md)
