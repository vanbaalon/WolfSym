# viz.cylinder

> `viz.cylinder(start=(0, 0, -1), end=(0, 0, 1), radius=0.3, **options)`  
> A cylinder between two points.

*Module:* `wolfsymb.viz`

## Examples

### Basic examples

```python
[n['kind'] for n in viz.graphics3d([viz.cylinder()]).spec.to_dict()['three']['nodes']]
```
```text
= ['cylinder']
```

### Options

```python
viz.graphics3d([viz.cylinder(start=(0, 0, 0), end=(0, 0, 2), radius=0.5)]).spec.to_dict()['three']['nodes'][0]['radius']
```
```text
= 0.5
```

## Options

| Option | Type | Default | Meaning |
|---|---|---|---|
| `start` |  | `'(0, 0, -1)'` |  |
| `end` |  | `'(0, 0, 1)'` |  |
| `radius` |  | `0.3` |  |

## Guides

[Plotting: scripts and wolfsymb.viz](guide-visualization.md)
