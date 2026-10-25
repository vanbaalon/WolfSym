# viz.complex_list

> `viz.complex_list(values, *, joined=False, **options)`  
> Supplied complex numbers as points in the plane (`joined=True` connects them).

*Module:* `wolfsymb.viz`

## Examples

### Basic examples

```python
fig = viz.complex_list([1 + 2j, 2 - 1j])
d = fig.spec.to_dict()
[(p['kind'], p['mode']) for p in d['plots']]
```
```text
= [('series', 'scatter')]
```

### Options

```python
fig = viz.complex_list([1 + 1j, 2], joined=True)
fig.spec.to_dict()['plots'][0]['mode']
```
```text
= line
```

## Options

| Option | Type | Default | Meaning |
|---|---|---|---|
| `joined` |  | `False` |  |

## Guides

[Plotting: scripts and wolfsymb.viz](guide-visualization.md)
