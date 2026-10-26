# viz.errorbar

> `viz.errorbar(points, xerr=None, yerr=None)`  
> points with symmetric or asymmetric error bars.

*Module:* `wolfsymb.viz`

## Details

- Errors are supplied or estimated uncertainties, not certified numerical error bounds.

## Examples

### Basic examples

```python
fig = viz.errorbar([(0, 1), (1, 3), (2, 2)], yerr=[.1, .2, .1])
d = fig.spec.to_dict()
[(p['kind'], p['mode']) for p in d['plots']]
```
```text
= [('series', 'scatter')]
```

### Options

```python
fig = viz.errorbar([(0, 1), (1, 2)], yerr=[.1, .2], xerr=[.1, .1])
list(fig.spec.to_dict()['plots'][0]['errors'])
```
```text
= ['x', 'y']
```

## Options

| Option | Type | Default | Meaning |
|---|---|---|---|
| `xerr` |  | `None` | x errors: a number for every point, or per point a value or a (minus, plus) pair |
| `yerr` |  | `None` | y errors: a number for every point, or per point a value or a (minus, plus) pair |

## Related functions

[`viz.list_plot`](viz.list_plot.md) · [`viz.band`](viz.band.md)

## Guides

[Plotting: scripts and wolfsymb.viz](guide-visualization.md)
