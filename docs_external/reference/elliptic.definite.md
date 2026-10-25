# elliptic.definite

> `elliptic.definite(f, x, lo, hi, sample=None, form="auto")`  
> ∫_lo^hi f dx for f = R(x)/√(cubic or quartic), in Carlson or Legendre form, or None.

*Module:* `wolfsymb.elliptic`

## Details

- The integrand is reduced over Q(parameters), without radicals, to d(G√s) plus basic integrals (1, x, x², A_j/q_j over denominator factors prime to s); these are Carlson's formulas (DLMF 19.29.4-19.29.9, 19.29.15; 19.29.24 for complex roots).
- `sample`: parameter values in the region of validity; they orient the factors. The result holds where the factors keep their signs; `conditions=[]` receives that region.
- `form`: "auto" (the shorter of Carlson and Legendre), "legendre" (F, E, Π, Π moved to the characteristic that needs no elementary term), "carlson".
- Even integrands by t = x²; fourth roots of quadratics (G&R 3.18); infinite limits by x = r ± 1/u.

## Examples

### Basic examples

```python
definite(1/sqrt((a - x)*(b - x)*(x - c)), x, c, u, {a: 3, b: 2, c: 1, u: Fraction(3, 2)}, form='legendre')
```
```text
= 2 * ellipticF(asin(sqrt(-(c - u) / (b - c))), (b - c) / (a - c)) / sqrt(a - c)
```

```python
definite(1/sqrt(1 - x**3), x, 0, 1)
```
```text
= 4 * carlsonRF(2 * sqrt(3) + 3, 4 * sqrt(3) + 6, 6)
```

### Scope

```python
definite(1/((5 - x)*sqrt((a - x)*(b - x)*(x - c))), x, c, u, {a: 3, b: 2, c: 1, u: Fraction(3, 2)}, form='legendre')
```
```text
= -2 * ellipticPi(-(b - c) / (c - 5), asin(sqrt(-(c - u) / (b - c))), (b - c) / (a - c)) / (sqrt(a - c) * (c - 5))
```

### Options

```python
definite(1/sqrt(1 - x**3), x, 0, 1, sample=None, form='auto', conditions=None, signed=False)
```
```text
= 4 * carlsonRF(2 * sqrt(3) + 3, 4 * sqrt(3) + 6, 6)
```

## Options

| Option | Type | Default | Meaning |
|---|---|---|---|
| `sample` | dict | `None` | parameter values inside the region of validity |
| `form` | str | `'auto'` | "auto", "legendre" or "carlson" |
| `conditions` |  | `None` |  |
| `signed` |  | `False` |  |

## Algorithms and credits

- B. C. Carlson, "Numerical computation of real or complex elliptic integrals", Numer. Algorithms 10 (1995)
  13-26, [arXiv:math/9409227](https://arxiv.org/abs/math/9409227); reduction formulas: NIST DLMF §19.29
  (the third-kind formula 19.29.8 with S_α5 checked numerically), §19.7 (changes of the characteristic of Π).
- Values: Arb (F. Johansson), `acb_elliptic_*`.

## Related functions

[`integrate`](integrate.md) · [`carlsonRF`](carlsonRF.md) · [`elliptic.to_carlson`](elliptic.to_carlson.md)

## Guides

[Integration and elliptic integrals](guide-integration.md)
