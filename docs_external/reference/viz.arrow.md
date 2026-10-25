# viz.arrow

> `viz.arrow(start, end, *, head_size=10, **options)`  
> A line with a filled arrowhead.

*Module:* `wolfsymb.viz`

## Examples

### Basic examples

```python
[s['kind'] for s in viz.graphics([viz.arrow((0, 0), (1, 1))], x=(-2, 2), y=(-2, 2)).spec.to_dict()['scene']]
```
```text
= ['arrow']
```

### Options

```python
viz.graphics([viz.arrow((0, 0), (1, 1), head_size=20)]).spec.to_dict()['scene'][0]['head_size']
```
```text
= 20
```

## Options

| Option | Type | Default | Meaning |
|---|---|---|---|
| `head_size` |  | `10` |  |

## Guides

[Plotting: scripts and wolfsymb.viz](guide-visualization.md)
