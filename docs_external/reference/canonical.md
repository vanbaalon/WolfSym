# canonical

> `canonical(e)`  
> the L0 normal form of `e`; the identity on every constructed expression.

*Module:* `wolfsymb`

## Details

- L0 is the cheap, terminating, idempotent normal form applied by every constructor, so `canonical(e) == e` for every `e` built through the API. It is exposed to make that contract testable and for data read from other sources.
- **Add**: flatten nested sums (also numeric multiples of sums: `x + 2(x + y) → 3x + 2y`), fold numbers, combine terms with equal rest, drop zeros.
- **Mul**: flatten, fold numbers into the coefficient, combine equal bases (`x^a x^b → x^(a+b)`, `exp(a) exp(b) → exp(a+b)`); a zero factor gives 0; no distribution.
- **Pow**: `x^0 → 1` (also `0^0`), `x^1 → x`, `1^a → 1`, exact integer powers of numbers, `(x^a)^n → x^(an)` for integer n (or any n when a is a rational in (−1, 1]), `(xy)^n → x^n y^n` for integer n, `(cx)^a → c^a x^a` for positive rational c. Never `(x^2)^(1/2) → x`.
- **Radicals**: a rational base with a rational exponent is split into an exact coefficient times prime powers with exponents in (0, 1): `sqrt(12) → 2 sqrt(3)`, `sqrt(-1) → I`. Integers above 2^128 are not factored.
- **Calls**: arity checks and trivial exact values (`exp(0)`, `log(1)`, `sin(0)`, `Gamma(n)` for 1 ≤ n ≤ 1000, …); odd functions take the sign out and even ones drop it; `log(r) → −log(1/r)` for rational 0 < r < 1. Nothing else is evaluated: `zeta(2)` and `log(6)` stay.
- **Order**: factors by base then exponent; terms graded-lexicographically, highest total degree first. Printers show the constant last and lead with a positive term (`1 - x`).
- Anything stronger is an explicit operation: `expand`, `together`, `factor`, `simplify`.

## Examples

### Basic examples

```python
canonical(x + x)
```
```text
= 2 * x
```

```python
e = (x + y)**2 * 2
canonical(e) == e
```
```text
= True
```

### Scope

```python
x**2 * x**3 / x
```
```text
= x^4
```

```python
(x**Fraction(1, 2))**4, (x**2)**Fraction(1, 2)
```
```text
= (x^2, sqrt(x^2))
```

```python
sqrt(Fraction(8, 9)), (-8)**rational(1, 3)
```
```text
= (2 * sqrt(2) / 3, 2 * (-1)^(1/3))
```

```python
sin(-x) + cos(-x), log(Fraction(1, 3))
```
```text
= (cos(x) - sin(x), -log(3))
```

```python
zeta(2) + gamma(5)
```
```text
= zeta(2) + 24
```

### Properties and relations

The sign convention makes odd functions agree:


```python
atan(1 - x) + atan(x - 1)
```
```text
= 0
```

expand distributes; L0 does not:


```python
2*(x + y), expand(2*(x + y))
```
```text
= (2 * (x + y), 2 * x + 2 * y)
```

### Possible issues

Python's ** on two plain numbers never reaches WolfSymb:


```python
(-8)**Fraction(1, 3)
```
```text
= (1.0000000000000002+1.7320508075688772j)
```

## Algorithms and credits

- The canonical order depends only on node kind, names, numeric values and structure (never on
  addresses, hash values or declaration order). Terms of a sum are sorted graded-lexicographically,
  highest total degree first (the graded orders of D. Cox, J. Little, D. O'Shea, *Ideals, Varieties,
  and Algorithms*, Springer).
- A cheap normal form applied by every constructor is the classical *automatic simplification* of
  computer algebra systems (J. S. Cohen, *Computer Algebra and Symbolic Computation: Elementary
  Algorithms*, A K Peters 2002).
- Exact numbers are pairs of reduced FLINT rationals (`fmpq`): [FLINT](https://flintlib.org),
  W. B. Hart et al.; integer radicands are split with FLINT's `fmpz_factor`.

## Related functions

[`Expr`](Expr.md) · [`expand`](expand.md) · [`together`](together.md) · [`simplify`](simplify.md) · [`equivalent`](equivalent.md)

## Guides

[Expressions, syntax and contexts](guide-core.md)
