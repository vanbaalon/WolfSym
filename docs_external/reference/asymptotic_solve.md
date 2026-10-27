# asymptotic_solve

> `asymptotic_solve(F, y, x, n)`  
> the branches y(x) of the polynomial equation F(x, y) = 0 as x → +∞, up to n terms c·x^a each.

*Module:* `wolfsymb`

## Details

- The dominant balances are the edges of the upper convex hull of the exponent set {(j, i)} of the terms x^i y^j; the edge polynomial gives the coefficients c (exact roots, radicals up to degree 4 and `root` objects), and the branch is continued by substituting y = c x^a + u (Newton polygon / Puiseux method, ramified branches included). Coefficients must be rational numbers.
- Mathematica: `AsymptoticSolve[F == 0, y, {x, Infinity, n}]`.

## Examples

### Basic examples

```python
asymptotic_solve(y**2 - x*y - 1, y, x, 2)
```
```text
= [x + 1 / x, 1 / x^3 - 1 / x]
```

```python
asymptotic_solve(y**3 - x*y + 1, y, x, 2)
```
```text
= [-sqrt(x) - 1 / (2 * x), sqrt(x) - 1 / (2 * x), 1 / x + 1 / x^4]
```

### Scope

```python
asymptotic_solve((y - x)**2 - x, y, x, 3)
```
```text
= [x - sqrt(x), x + sqrt(x)]
```

```python
asymptotic_solve(y**3 + x*y + x**3 + 1, y, x, 2)
```
```text
= [1/3 - x, x * (1/2 - 1/2 * I * sqrt(3)) - 1/6 * I * sqrt(3) - 1/6, x * (1/2 * I * sqrt(3) + 1/2) + 1/6 * I * sqrt(3) - 1/6]
```

## Algorithms and credits

- Newton polygon and Puiseux expansions: R. J. Walker, *Algebraic Curves* (Princeton, 1950); A. D. Bruno, *Asymptotic behaviour and expansions
  of solutions of an ordinary differential equation*, Russian Math. Surveys 59 (2004).

## Related functions

[`asymptotic`](asymptotic.md) · [`limit`](limit.md) · [`series`](series.md)

## Guides

[Calculus, series, limits and numerics](guide-calculus.md)
