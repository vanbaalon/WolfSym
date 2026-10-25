# viz.disk

> `viz.disk(center, radius=1, **options)`  
> A filled disk.

*Module:* `wolfsymb.viz`

## Examples

### Basic examples

```python
[s['kind'] for s in viz.graphics([viz.disk((0, 0), 1)], x=(-2, 2), y=(-2, 2)).spec.to_dict()['scene']]
```
```text
= ['disk']
```

### Options

```python
viz.graphics([viz.disk((0, 0), radius=3)]).spec.to_dict()['scene'][0]['radii']
```
```text
= [3, 3]
```

## Options

| Option | Type | Default | Meaning |
|---|---|---|---|
| `radius` |  | `1` |  |

## Guides

[Plotting: scripts and wolfsymb.viz](guide-visualization.md)
