# viz.phase_portrait

> `viz.phase_portrait([dx, dy], x=(lo, hi), y=(lo, hi), initial_conditions=[(x0, y0), ...])`  
> trajectories of the autonomous system x' = dx, y' = dy.

*Module:* `wolfsymb.viz`

## Details

- Integrates in physical time up to `duration` (default 10) with adaptive RK4; initial conditions are marked, and each trajectory records why it stopped. Sampled trajectories, not a closed-orbit certificate.

## Examples

### Basic examples

```python
fig = viz.phase_portrait([y, -x], x=(-2, 2), y=(-2, 2), initial_conditions=[(1, 0)])
d = fig.spec.to_dict()
[(p['kind'], p['mode']) for p in d['plots']]
```
```text
= [('vector', 'phase-portrait')]
```

## Options

| Option | Type | Default | Meaning |
|---|---|---|---|
| `initial_conditions` |  | `'()'` | seed points (x, y) from which trajectories are drawn |

## Related functions

[`viz.stream`](viz.stream.md) · [`viz.vector`](viz.vector.md)

## Guides

[Plotting: scripts and wolfsymb.viz](guide-visualization.md)
