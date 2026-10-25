# viz.sphere

> `viz.sphere(center=(0, 0, 0), radius=1, **options)`  
> A tessellated sphere.

*Module:* `wolfsymb.viz`

## Examples

### Basic examples

```python
[n['kind'] for n in viz.graphics3d([viz.sphere((0, 0, 0), 1)]).spec.to_dict()['three']['nodes']]
```
```text
= ['sphere']
```

### Options

```python
n = viz.graphics3d([viz.sphere(center=(1, 2, 3), radius=2)]).spec.to_dict()['three']['nodes'][0]
(n['center'], n['radius'])
```
```text
= ([1.0, 2.0, 3.0], 2.0)
```

## Options

| Option | Type | Default | Meaning |
|---|---|---|---|
| `center` |  | `'(0, 0, 0)'` |  |
| `radius` |  | `1` |  |

## Guides

[Plotting: scripts and wolfsymb.viz](guide-visualization.md)
