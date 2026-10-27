# apart

> `apart(e, v)`  
> the partial-fraction decomposition of e in the variable v over Q; other symbols are coefficients.

*Module:* `wolfsymb`

## Details

- Mathematica: `Apart[e, v]`.
- The denominator is factored over Q; irreducible factors of higher degree (such as x² + 1) stay as they are. Factors free of v are constants.
- Factors are normalised to a positive leading coefficient in v; numerators have their rational content pulled out (as Mathematica writes them). The polynomial part comes first.
- If the denominator does not depend on v the result is `expand(e)`.
- Coefficients may be rational functions of other symbols and Gaussian numbers.
- `budget=Budget(seconds=s)` sets a cooperative time limit.

## Definition

For $N/D$ with $D = c\prod_k q_k^{m_k}$ over $\mathbb{Q}$: $\dfrac{N}{D} = P + \sum_k \sum_{j=1}^{m_k} \dfrac{a_{kj}}{q_k^{\,j}}$ with $\deg_v a_{kj} < \deg_v q_k$.

## Examples

### Basic examples

```python
apart(1/(x**2 - 1), x)
```
```text
= 1 / (2 * (x - 1)) - 1 / (2 * (x + 1))
```

```python
apart((x**3 + 1)/(x**2*(x + 1)**2), x)
```
```text
= 3 / (x + 1) - 2 / x + 1 / x^2
```

### Scope

Parameters are coefficients:


```python
apart(1/((x - a)*(x - b)), x)
```
```text
= 1 / ((x - a) * (a - b)) - 1 / ((a - b) * (x - b))
```

```python
apart(1/(x**2 - a**2), x)
```
```text
= 1 / (2 * a * (x - a)) - 1 / (2 * a * (a + x))
```

Atoms as coefficients:


```python
apart(sin(y)/(x*(x + 1)), x)
```
```text
= sin(y) / x - sin(y) / (x + 1)
```

Polynomial part:


```python
apart(x**3/(x**2 + 1), x)
```
```text
= x - x / (x^2 + 1)
```

### Properties and relations

together undoes apart:


```python
e = (x**2 + 3)/((x - 1)**2*(x + 2))
together(apart(e, x)) == together(e)
```
```text
= True
```

```python
is_apart(apart(e, x), x)
```
```text
= True
```

### Possible issues

Only factors over Q are split (no splitting over Q(i)):


```python
apart(1/(x**2 + 1), x)
```
```text
= 1 / (x^2 + 1)
```

A numerator of lower degree over a power of an irreducible quadratic is already a single term:


```python
apart((2*x + 3)/(x**2 + x + 1)**2, x)
```
```text
= (2 * x + 3) / (x^2 + x + 1)^2
```

### Scripts

```ws
apart(1/(x (x + 1)), x)
```
```text
1 / x - 1 / (x + 1)
```

## Options

| Option | Type | Default | Meaning |
|---|---|---|---|
| `budget` | Budget \| None | `None` | a `Budget` (terms, seconds, nodes) limiting the work; exceeding it raises `BudgetExceeded` with `.partial` |

## Algorithms and credits

- Classical algorithm: the denominator (real, integer, from the canonical form) is factored over Q with
  `factor`; the polynomial part is the quotient of numerator by denominator; for each factor qₖ^mₖ the
  numerator R·M⁻¹ mod qₖ^mₖ is computed with the extended Euclidean algorithm (M the product of the
  other factors) and split into qₖ-adic digits, giving the terms aⱼ/qₖ^(mₖ−j). Coefficient arithmetic
  is in Q(i)(other symbols), kept in canonical rational form. See J. von zur Gathen, J. Gerhard,
  *Modern Computer Algebra*, 3rd ed., Cambridge University Press (2013) (partial fractions via the
  extended Euclidean algorithm).
- Rational coefficients and no other symbols: the same algorithm on FLINT's `fmpq_poly`/`fmpz_poly`
  (`fmpz_poly_factor` per given factor of the denominator, `fmpq_poly_xgcd`, `fmpq_poly_divrem`); the
  result is the same expression.

## Related functions

[`together`](together.md) · [`factor`](factor.md) · [`collect`](collect.md) · [`is_apart`](is_apart.md)

## Guides

[Polynomials, rational functions, linear systems and code generation](guide-polynomials.md)
