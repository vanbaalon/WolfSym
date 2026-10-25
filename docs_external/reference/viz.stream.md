# viz.stream

> `viz.stream([u, v], x=(lo, hi), y=(lo, hi))`  
> streamlines of the planar field (u, v).

*Module:* `wolfsymb.viz`

## Details

- The normalized field is integrated in both directions with adaptive RK4 (step doubling, tolerance 1e-4 of the viewport diagonal, a step budget); each line ends with an explicit reason (boundary, invalid, stagnation). These are sampled trajectories, not validated ODE solutions. `flow_color=True` colors by speed, `arrows=False` hides arrowheads.

## Examples

### Basic examples

```python
fig = viz.stream([-y, x], x=(-2, 2), y=(-2, 2))
d = fig.spec.to_dict()
[(p['kind'], p['mode']) for p in d['plots']]
```
```text
= [('vector', 'stream')]
```

## Related functions

[`viz.vector`](viz.vector.md) · [`viz.stream_density`](viz.stream_density.md) · [`viz.lic`](viz.lic.md) · [`viz.phase_portrait`](viz.phase_portrait.md)

## Guides

[Plotting: scripts and wolfsymb.viz](guide-visualization.md)
