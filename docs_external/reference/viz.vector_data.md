# viz.vector_data

> `viz.vector_data(x_coordinates, y_coordinates, u, v, *, mode='vector', **options)`  
> Vector or stream view of a supplied field on a rectangular grid with explicit node coordinates (`mode=`).

*Module:* `wolfsymb.viz`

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
| `mode` |  | `'vector'` |  |

## Guides

[Plotting: scripts and wolfsymb.viz](guide-visualization.md)
