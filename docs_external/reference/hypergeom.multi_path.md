# hypergeom.multi_path

> `hypergeom.multi_path(*points)`  
> an exact polygon (list of points of exact Gaussian rationals).

*Module:* `wolfsymb.hypergeom`

## Details

- Points are tuples with one entry per variable; an entry is a number or an exact (re, im) pair of rationals. Floats are taken at their exact binary values.

## Examples

### Basic examples

```python
multi_path((0, R(1, 2)), ((1, 1), R(1, 3)))
```
```text
= [(0, 1/2), (1+1*I, 1/3)]
```

## Related functions

[`hypergeom.multi_continue`](hypergeom.multi_continue.md)

## Guides

[Multivariate hypergeometric functions (Appell, Lauricella, Horn)](guide-hypergeometric-multivariate.md)
