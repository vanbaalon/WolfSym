# viz.list_polar

> `viz.list_polar(points, *, degrees=False, **options)`  
> Polar plot of supplied (angle, radius) data; `degrees=True` for degrees.

*Module:* `wolfsymb.viz`

## Details

- Built on `viz.list_plot`: extra keyword options set the series style (`color`, `label`, `ids`, `marker_size`, ...) and the figure (`title`, `xlabel`, `ylabel`, `width`, `height`, `theme`, scales and ticks).

## Examples

### Basic examples

```python
fig = viz.list_polar([(0, 1), (1.5, 2)])
d = fig.spec.to_dict()
[(p['kind'], p['mode']) for p in d['plots']]
```
```text
= [('series', 'scatter')]
```

### Options

```python
fig = viz.list_polar([(1, 0), (2, 90)], degrees=True)
fig.spec.to_dict()['data_context']['angular_unit']
```
```text
= degrees
```

## Options

| Option | Type | Default | Meaning |
|---|---|---|---|
| `degrees` |  | `False` | angles are in degrees (default: radians) |

## Related functions

[`viz.errorbar`](viz.errorbar.md) · [`viz.stacked_area`](viz.stacked_area.md) · [`viz.band`](viz.band.md) · [`viz.bubble`](viz.bubble.md) · [`viz.area`](viz.area.md)

## Guides

[Plotting: scripts and wolfsymb.viz](guide-visualization.md)
