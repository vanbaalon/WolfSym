# matrixRankMod

> `matrixRankMod(m, p)`  
> the rank of the matrix m over GF(p), p a prime < 2^63.

*Module:* `wolfsymb.script`

## Details

- Mathematica: `MatrixRank[m, Modulus -> p]`. m is a list of rows or a SparseArray; entries are rationals (a/b is a b^-1 mod p; a denominator divisible by p is an error). Composite moduli are refused.
- Computed in C++ (FLINT nmod_mat, dense); a 9270 x 1552 system takes about a second.

## Examples

### Basic examples

```ws
matrixRankMod({{1, 2}, {2, 4}}, 7)
matrixRankMod({{1/2, 1}, {1, 3}}, 7)
```
```text
1
2
```

### Scope

```ws
matrixRankMod(sparseArray({{1, 1} -> 1, {2, 2} -> 5}, {3, 3}), 5)
```
```text
1
```

## Related functions

[`nullSpaceMod`](nullSpaceMod.md) · [`rowReduceMod`](rowReduceMod.md) · [`linearSolveMod`](linearSolveMod.md)

## Guides

[Scripts: associations, modular linear algebra, notebook compatibility](guide-script-notebook-compat.md)
