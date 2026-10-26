# viz.vector_data

> `viz.vector_data(x_coordinates, y_coordinates, u, v, *, mode='vector', **options)`  
> Vector or stream view of a supplied field on a rectangular grid with explicit node coordinates (`mode=`).

*Module:* `wolfsymb.viz`

## Details

- Sampled vector grids retain two scalar grids and their explicit node coordinates.

## Examples

### Basic examples

```python
fig = viz.vector_data([0, 1], [0, 1], [[1, 1], [1, 1]], [[0, 0], [1, 1]])
d = fig.spec.to_dict()
[(p['kind'], p['mode']) for p in d['plots']]
```
```text
= [('vector', 'vector')]
```

### Options

```python
fig = viz.vector_data([0, 1], [0, 1], [[1, 1], [1, 1]], [[0, 0], [1, 1]], mode='stream')
fig.spec.to_dict()['plots'][0]['mode']
```
```text
= stream
```

## Options

| Option | Type | Default | Meaning |
|---|---|---|---|
| `mode` |  | `'vector'` | "vector" (arrows, default), "stream", "stream-density" or "lic" (line-integral convolution) |

## Related functions

[`viz.phase_portrait`](viz.phase_portrait.md) · [`viz.lic`](viz.lic.md) · [`viz.stream_density`](viz.stream_density.md) · [`viz.stream`](viz.stream.md) · [`viz.vector`](viz.vector.md)

## Guides

[Plotting: scripts and wolfsymb.viz](guide-visualization.md)
