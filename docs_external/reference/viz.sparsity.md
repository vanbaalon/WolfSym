# viz.sparsity

> `viz.sparsity(values, **options)`  
> Nonzero pattern of a matrix.

*Module:* `wolfsymb.viz`

## Examples

### Basic examples

```python
fig = viz.sparsity([[1, 0], [0, 1]])
d = fig.spec.to_dict()
[(p['kind'], p['mode']) for p in d['plots']]
```
```text
= [('field', 'density')]
```

## Guides

[Plotting: scripts and wolfsymb.viz](guide-visualization.md)
