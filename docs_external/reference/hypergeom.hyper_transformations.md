# hypergeom.hyper_transformations

> `hypergeom.hyper_transformations(F)`  
> the edges of the 2F1 graph that apply to F (non-resonant).

*Module:* `wolfsymb.hypergeom`

## Examples

### Basic examples

```python
[t.name for t in hyper_transformations(F)]   # 2F1(1,1;2;z) is resonant at 1 and oo
```
```text
= ['identity', 'euler', 'pfaff']
```

## Related functions

[`hypergeom.hyper_transform`](hypergeom.hyper_transform.md)

## Guides

[Hypergeometric continuation, monodromy and asymptotics](guide-hypergeometric-continuation.md)
