# viz.probe

> `viz.probe(x, y, *, name='Probe')`  
> A pinned data coordinate (x, y); its values are recomputed from the local program.

*Module:* `wolfsymb.viz`

## Examples

### Basic examples

```python
viz.probe(1, 0)
```
```text
= {'id': 'Probe', 'x': 1.0, 'y': 0.0}
```

### Options

```python
viz.probe(1, 0, name='P')
```
```text
= {'id': 'P', 'x': 1.0, 'y': 0.0}
```

## Options

| Option | Type | Default | Meaning |
|---|---|---|---|
| `name` |  | `'Probe'` | the display name of the result |

## Guides

[Plotting: scripts and wolfsymb.viz](guide-visualization.md)
