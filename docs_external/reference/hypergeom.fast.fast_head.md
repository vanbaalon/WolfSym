# hypergeom.fast.fast_head

> `fast_head(expr)`  
> (kind, p, q, parameters, z, regularized) of a hypergeometric head with numeric parameters, or None.

*Module:* `wolfsymb.hypergeom.fast`

## Details

- Parameters must be numeric (exact or closed numeric expressions); the argument may be symbolic. Parameters are returned as complex doubles.

## Examples

### Basic examples

```python
fast_head(G)
```
```text
= ('2f1', 2, 1, [(0.3333333333333333+0j), (0.5+0j), (1.25+0j)], z, False)
```

```python
fast_head(hypergeometric2F1(a, 1, 2, z)) is None
```
```text
= True
```

## Related functions

[`hypergeom.fast.hyper_fast_eval`](hypergeom.fast.hyper_fast_eval.md)

## Guides

[Hypergeometric functions: fast batches, plots and visual analysis](guide-hypergeometric-visual.md)
