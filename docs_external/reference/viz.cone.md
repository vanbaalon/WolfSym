# viz.cone

> `viz.cone(start=(0, 0, -1), end=(0, 0, 1), radius=0.5, **options)`  
> A cone from base to apex.

*Module:* `wolfsymb.viz`

## Examples

### Basic examples

```python
[n['kind'] for n in viz.graphics3d([viz.cone()]).spec.to_dict()['three']['nodes']]
```
```text
= ['cone']
```

### Options

```python
viz.graphics3d([viz.cone(start=(0, 0, 0), end=(0, 0, 2), radius=0.5)]).spec.to_dict()['three']['nodes'][0]['points']
```
```text
= [[0.0, 0.0, 0.0], [0.0, 0.0, 2.0]]
```

## Options

| Option | Type | Default | Meaning |
|---|---|---|---|
| `start` |  | `'(0, 0, -1)'` |  |
| `end` |  | `'(0, 0, 1)'` |  |
| `radius` |  | `0.5` |  |

## Guides

[Plotting: scripts and wolfsymb.viz](guide-visualization.md)
