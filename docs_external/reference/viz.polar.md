# viz.polar

> `viz.polar(r, theta=(t, lo, hi))`  
> the curve r(t) in polar coordinates.
>
> `viz.polar(r, variable=t)`  
> with the default angle range 0 to 2 pi.

*Module:* `wolfsymb.viz`

## Details

- A negative radius maps through the usual Cartesian convention. For supplied data see `viz.list_polar` (`degrees=True` for degree data).

## Examples

### Basic examples

```python
fig = viz.polar(1 + cos(t), theta=(t, 0, 2*pi))
d = fig.spec.to_dict()
[(p['kind'], p['mode']) for p in d['plots']]
```
```text
= [('parametric', 'polar')]
```

```python
fig = viz.polar(1 + cos(t), variable=t)
d = fig.spec.to_dict()
[(p['kind'], p['mode']) for p in d['plots']]
```
```text
= [('parametric', 'polar')]
```

## Options

| Option | Type | Default | Meaning |
|---|---|---|---|
| `theta` |  | `'(0, 6.283185307179586)'` | angle range in radians: (lo, hi) of the range, or (symbol, lo, hi) when the variable is not the free symbol of that name |
| `variable` |  | `None` | the variable the operation acts in |

## Related functions

[`viz.parametric`](viz.parametric.md) · [`viz.list_polar`](viz.list_polar.md)

## Guides

[Plotting: scripts and wolfsymb.viz](guide-visualization.md)
