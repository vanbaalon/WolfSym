# viz.cuboid

> `viz.cuboid(lower=(0, 0, 0), upper=(1, 1, 1), **options)`  
> A box from two opposite corners.

*Module:* `wolfsymb.viz`

## Examples

### Basic examples

```python
[n['kind'] for n in viz.graphics3d([viz.cuboid()]).spec.to_dict()['three']['nodes']]
```
```text
= ['box']
```

### Options

```python
n = viz.graphics3d([viz.cuboid(lower=(0, 0, 0), upper=(2, 3, 4))]).spec.to_dict()['three']['nodes'][0]
(n['lower'], n['upper'])
```
```text
= ([0.0, 0.0, 0.0], [2.0, 3.0, 4.0])
```

## Options

| Option | Type | Default | Meaning |
|---|---|---|---|
| `lower` |  | `'(0, 0, 0)'` |  |
| `upper` |  | `'(1, 1, 1)'` |  |

## Guides

[Plotting: scripts and wolfsymb.viz](guide-visualization.md)
