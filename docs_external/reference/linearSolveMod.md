# linearSolveMod

> `linearSolveMod(m, b, p)`  
> a solution x of m.x = b over GF(p) (free unknowns 0).

*Module:* `wolfsymb.script`

## Details

- Mathematica: `LinearSolve[m, b, Modulus -> p]`; b is a vector or a matrix of right-hand sides. An inconsistent system raises E_UNSUPPORTED_DOMAIN.

## Examples

### Basic examples

```ws
linearSolveMod({{1, 2}, {3, 4}}, {1, 1}, 7)
linearSolveMod({{1, 2}, {2, 4}}, {1, 2}, 7)
```
```text
{6, 1}
{1, 0}
```

## Related functions

[`matrixRankMod`](matrixRankMod.md)

## Guides

[Scripts: associations, modular linear algebra, notebook compatibility](guide-script-notebook-compat.md)
