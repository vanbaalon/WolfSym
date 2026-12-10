# bigO

> `bigO(x, n)`  
> the zero series O(x^n) (Mathematica O[x]^n); adding it truncates a series.
>
> `bigO(x, n, x0)`  
> O((x - x0)^n).

*Module:* `wolfsymb.script`

## Details

- Mathematica: `O[x]^n` and `O[x, x0]^n`. Arithmetic with truncated series follows Mathematica: `(1 + x + O[x]^3)^2`, products with exact factors (keeping the relative precision), and exp, log, sqrt, sin, cos, sinh, cosh of a series without a pole (log and sqrt need a non-zero constant term).

## Examples

### Basic examples

```ws
normal((1 + x + bigO(x, 3))^2)
normal(exp(x + bigO(x, 4)))
normal(log(1 + x + bigO(x, 3)))
```
```text
x^2 + 2 * x + 1
x^3 / 6 + x^2 / 2 + x + 1
x - x^2 / 2
```

## Related functions

[`seriesCoefficientAt`](seriesCoefficientAt.md) · [`normal`](normal.md)

## Guides

[Scripts: associations, modular linear algebra, notebook compatibility](guide-script-notebook-compat.md)
