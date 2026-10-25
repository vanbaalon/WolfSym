# viz.timeline

> `viz.timeline(events, *, timezone='UTC', **options)`  
> Events (label, start, end[, lane]) as bars on a time axis.

*Module:* `wolfsymb.viz`

## Examples

### Basic examples

```python
fig = viz.timeline([('a', 0, 1), ('b', 1, 3)])
len(fig.spec.to_dict()['scene'])
```
```text
= 4
```

### Options

```python
fig = viz.timeline([('a', '2024-01-01', '2024-01-02')], timezone='Europe/Paris')
fig.spec.to_dict()['scales']['x']['timezone']
```
```text
= Europe/Paris
```

## Options

| Option | Type | Default | Meaning |
|---|---|---|---|
| `timezone` |  | `'UTC'` |  |

## Guides

[Plotting: scripts and wolfsymb.viz](guide-visualization.md)
