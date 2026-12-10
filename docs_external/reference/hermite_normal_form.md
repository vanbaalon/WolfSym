# hermite_normal_form

> `hermite_normal_form(A)`  
> the Hermite normal form of an integer matrix, without the transformation.

*Module:* `wolfsymb`

## Details

- The H of hermite_decomposition (FLINT, Pernet-Stein), about twice as fast because U is not formed: 0.1 s for a 390 x 80 matrix.

## Examples

### Basic examples

```python
hermite_normal_form([[2, 4], [1, 2]])
```
```text
= [[1, 2], [0, 0]]
```

## Related functions

[`hermite_decomposition`](hermite_decomposition.md)

## Guides

[Exact matrices and sparse coefficient systems](guide-exact-matrices.md)
