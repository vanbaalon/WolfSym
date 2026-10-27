# mellin_transform

> `mellin_transform(f, x, s, conditions=False)`  
> the integral of x^(s-1) f(x) over (0, oo) (Mathematica's MellinTransform).

*Module:* `wolfsymb`

## Details

- x^a factors shift s, exp(-c x^p), (c1 + c2 x^p)^-b, log(1 + c x), sin, cos, arctan, erfc, Bessel J and theta(1 - x) are table entries; anything else is the Mellin integral by `integrate`.

## Examples

### Basic examples

```python
mellin_transform(exp(-x), x, s)
```
```text
= Gamma(s)
```

```python
mellin_transform(1/(1 + x), x, s, conditions=True)
```
```text
= (pi / sin(pi * s), 0 < re(s) && re(s) < 1)
```

```python
mellin_transform(x**a/(1 + x)**b, x, s)
```
```text
= Gamma(b - a - s) * Gamma(a + s) / Gamma(b)
```

```ws
mellinTransform(exp(-x^2), x, s)
```
```text
Gamma(s / 2) / 2
```

### Scope

```python
mellin_transform(log(1 + x), x, s)
```
```text
= pi / (s * sin(pi * s))
```

```python
mellin_transform(sin(x), x, s)
```
```text
= Gamma(s) * sin(pi * s / 2)
```

```python
mellin_transform(besselJ(0, x), x, s)
```
```text
= 2^(s - 1) * Gamma(s / 2) / Gamma(1 - s / 2)
```

## Options

| Option | Type | Default | Meaning |
|---|---|---|---|
| `conditions` | bool | `False` | The Mellin transform int_0^oo x^(s-1) f(x) dx (Mathematica's MellinTransform); ``conditions=True`` returns ``(M, condition)`` with the strip of convergence. |

## Returns

expression in s; with conditions=True a pair (M, strip of convergence)

## Errors

- `E_UNSUPPORTED_DOMAIN`: no table pair, rule or closed-form integral applies, or a pole lies on the real axis (Fourier)

## Algorithms and credits

- Tables and operational rules (shift, scaling, multiplication by t^n, division by t, derivatives with initial values,
  convolution, delta and theta): A. Erdelyi et al., *Tables of Integral Transforms* I-II (Bateman Manuscript Project, 1954);
  F. Oberhettinger, *Tables of Mellin Transforms* (1974).
- Non-rational inverse Laplace pairs (sqrt(s), logs, exp(c/s), Bessel and erf kernels): the tables of Erdelyi 1954 ch. 5 and Abramowitz-Stegun 29.3, verified by a numeric forward transform in the tests; Mellin table matching by numeric ratio.
- Inverse Laplace transforms of rational functions: the residue theorem / Heaviside expansion. Per irreducible factor
  q^k of the denominator (partial fractions with FLINT) the residue at a root z is the coefficient of u^(k-1) in
  A(z+u) exp(u t) / Q(u)^k with Q(u) = q(z+u)/u; the roots are summed explicitly (degree <= 2, real form through trigonometric
  functions) or as one `rootSum` (degree >= 3, as in `matrixExp`).
- Fourier transforms of rational functions close the contour in the half plane of the sign of the frequency.
- Fallback by the definite integral: the Mellin-Barnes / Meijer G method of A. Adamchik and O. Marichev, *The algorithm
  for calculating integrals of hypergeometric type functions and its realization in REDUCE system*, ISSAC 1990, and
  K. Roach, *Meijer G function representations*, ISSAC 1997, as used by `integrate`.
- Mathematica's `FourierParameters -> {a, b}` convention is reproduced exactly.

## Related functions

[`inverse_mellin_transform`](inverse_mellin_transform.md)

## Guides

[Integral transforms](guide-transforms.md)
