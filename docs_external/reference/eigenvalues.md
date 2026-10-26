# eigenvalues

> `eigenvalues(m)`  
> the eigenvalues of a square matrix, with multiplicity.

*Module:* `wolfsymb.script`

## Details

- Mathematica: `Eigenvalues[m]`. The roots of the characteristic polynomial factored over the rationals (entries may contain parameters); linear and quadratic factors give exact values, repeated factors repeat their roots. An irreducible cubic or higher factor raises E_UNSUPPORTED_DOMAIN and names the factor. Matrix arguments are not retried element by element after that failure.
- Order: factor by factor as the factorisation lists them, not sorted by absolute value as in Mathematica.

## Examples

### Basic examples

```ws
eigenvalues({{2, 1}, {1, 2}})
eigenvalues({{0, 1}, {-1, 0}})
```
```text
{3, 1}
{-I, I}
```

### Scope

```ws
eigenvalues({{1, 1}, {0, 1}})
eigenvalues({{a, b}, {b, a}})
```
```text
{1, 1}
{a - b, a + b}
```

## Errors

- `E_UNSUPPORTED_DOMAIN`: non-square matrix, unsupported coefficient field, or characteristic factor above degree two

## Related functions

[`matrixExp`](matrixExp.md) · [`det`](det.md) · [`null_space`](null_space.md)

## Guides

[Scripts: mathematics, matrices and geometry](guide-script-math.md)
