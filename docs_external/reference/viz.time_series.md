# viz.time_series

> `viz.time_series(points, *, timezone='UTC', **options)`  
> Values against Unix-second times; naive dates use an explicit timezone (UTC by default).

*Module:* `wolfsymb.viz`

## Examples

### Basic examples

```python
fig = viz.time_series([(1700000000, 1), (1700086400, 2)])
d = fig.spec.to_dict()
[(p['kind'], p['mode']) for p in d['plots']]
```
```text
= [('series', 'line')]
```

### Options

```python
fig = viz.time_series([('2024-01-01', 1)], timezone='Europe/Paris')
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
