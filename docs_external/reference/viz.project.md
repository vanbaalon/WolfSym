# viz.project

> `viz.project(point, projection='identity', *, inverse=False)`  
> Project a point: `identity`, `equirectangular` (degrees) or `mercator` (Web Mercator metres; `inverse=True` reverses).

*Module:* `wolfsymb.viz`

## Examples

### Basic examples

```python
tuple(round(v, 1) for v in viz.project((10, 20), 'mercator')), viz.project((10, 20), 'identity')
```
```text
= ((1113194.9, 2273030.9), (10.0, 20.0))
```

### Options

```python
m = viz.project((10, 20), projection='mercator')
(m, viz.project(m, projection='mercator', inverse=True))
```
```text
= ((1113194.9079327357, 2273030.926987689), (10.0, 20.000000000000004))
```

## Options

| Option | Type | Default | Meaning |
|---|---|---|---|
| `projection` |  | `'identity'` |  |
| `inverse` |  | `False` |  |

## Guides

[Plotting: scripts and wolfsymb.viz](guide-visualization.md)
