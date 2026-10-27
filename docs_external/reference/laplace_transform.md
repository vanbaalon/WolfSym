# laplace_transform

> `laplace_transform(f, t, s, conditions=False)`  
> the Laplace transform of f(t) (Mathematica's LaplaceTransform).

*Module:* `wolfsymb`

## Details

- Linearity, then rules in this order: `heaviside_theta`/`unitStep` and `dirac_delta` factors (and derivatives of delta), exponential factors (shift in s), t^n times a transform (derivatives in s), division by t (an integral over s), derivatives of an undefined function f with the initial values f(0), f'(0), ... as symbols (the transform of f stays `laplaceTransform(f(t), t, s)`), `convolution(f, g, t)`; table: powers with Gamma, sin, cos, sinh, cosh with phase, Bessel J, I and Y_0, erf, erfc, log, log^2, theta(t - a)/sqrt(t^2 - a^2). Kernels with a power argument w t^m (Bessel, trigonometric, erf of sqrt(t), ...) go term by term through their pFq series, t^g exp(-b/t) through K_nu, erfc(c/sqrt(t)) and erfc(a sqrt(t) + k/(2 sqrt(t))) by A-S 29.3. Products of trigonometric functions go through exponentials. Anything else is the integral of f exp(-s t) over (0, oo) by `integrate`.
- `conditions=True` returns the region of convergence as `re(s) > sigma` (and conditions on parameters), as Mathematica's GenerateConditions -> True.

## Examples

### Basic examples

```python
laplace_transform(t**2*exp(-3*t), t, s)
```
```text
= 2 / (s + 3)^3
```

```python
laplace_transform(sin(3*t), t, s)
```
```text
= 3 / (s^2 + 9)
```

```python
laplace_transform(heaviside_theta(t - 2), t, s)
```
```text
= exp(-2 * s) / s
```

```ws
laplaceTransform(exp(-a t) sin(w t), t, s)
```
```text
w / (w^2 + (a + s)^2)
```

### Scope

```python
laplace_transform(sin(t)*cos(t), t, s)
```
```text
= 1 / (s^2 + 4)
```

```python
laplace_transform(t**2*sin(2*t), t, s)
```
```text
= 2 * (6 * s^2 - 8) / (s^2 + 4)^3
```

```python
laplace_transform(dirac_delta(t - 1), t, s)
```
```text
= exp(-s)
```

```python
laplace_transform(besselJ(0, t), t, s)
```
```text
= 1 / sqrt(s^2 + 1)
```

```python
laplace_transform(sin(t)/t, t, s)
```
```text
= pi / 2 - atan(s)
```

```python
laplace_transform(erf(t), t, s)
```
```text
= erfc(s / 2) * exp(s^2 / 4) / s
```

```python
laplace_transform(diff(f(t), t, 2), t, s)
```
```text
= s^2 * laplaceTransform(f(t), t, s) - s * f(0) - f'(0)
```

```python
laplace_transform(t**a, t, s, conditions=True)
```
```text
= (s^(-(a + 1)) * Gamma(a + 1), -1 < re(a) && 0 < re(s))
```

### Power-law arguments

```python
laplace_transform(besselJ(0, 2*sqrt(a*t)), t, s)
```
```text
= exp(-a / s) / s
```

```python
laplace_transform(erf(sqrt(t)), t, s)
```
```text
= 1 / (s * sqrt(s + 1))
```

```python
laplace_transform(cos(sqrt(t)), t, s)
```
```text
= 1 / s - sqrt(pi) * erfi(1 / (2 * sqrt(s))) * exp(-1 / (4 * s)) / (2 * s^(3/2))
```

```python
laplace_transform(erfc(a/(2*sqrt(t))), t, s)
```
```text
= exp(-a * sqrt(s)) / s
```

```python
laplace_transform(a*exp(-a**2/(4*t))/(2*sqrt(pi)*t**rational(3, 2)), t, s)
```
```text
= exp(-a * sqrt(s))
```

```python
laplace_transform(besselJ(2, 3*sqrt(t)), t, s)
```
```text
= (32 * s - 32 * s * exp(-9 / (4 * s)) - 72 * exp(-9 / (4 * s))) / (72 * s)
```

```python
laplace_transform(besselY(0, t), t, s)
```
```text
= -2 * asinh(s) / (pi * sqrt(s^2 + 1))
```

## Options

| Option | Type | Default | Meaning |
|---|---|---|---|
| `conditions` | bool | `False` | ``conditions=True`` returns ``(F, condition)`` with the region of convergence. |

## Returns

expression in s; with conditions=True a pair (F, region of convergence)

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
- Single-series Meijer-G class (W7-3), after Adamchik-Marichev 1990: a kernel c t^g pFq(A; B; lam t^M) (Bessel J and I,
  sin, cos, sinh, cosh, erf, erfi of w t^m) is transformed term by term to c Gamma(g + 1) s^(-g-1)
  (p+M)Fq(A, (g+1)/M, ..., (g+M)/M; B; lam M^M/s^M) when that series converges (p + M <= q + 1), and the inverse
  s^(-rho) pFq(A; B; lam/s^M) term by term to an entire function of t; closed forms by the hypergeometric special
  cases and Gauss's contiguity relations (to 1F1(1/2; 3/2; z), erf). t^g exp(-b/t) through 2 (b/s)^(nu/2)
  K_nu(2 sqrt(b s)) (DLMF 10.32.10, elementary for half-integer nu), erfc(c/sqrt(t)) and erfc(a sqrt(t) + k/(2 sqrt(t)))
  (Abramowitz-Stegun 29.3.83, 29.3.89).
- Inverse transforms rational in sqrt(s + a) (times exp(-k sqrt(s + a))): partial fractions in u = sqrt(s + a) and
  the pairs 1/(sqrt(s) - r) (derivatives in r for repeated factors), (alpha u + beta)/(u^2 + c) (erf/erfi), A-S 29.3.37,
  29.3.88. A sum whose terms have no inverse one by one is expanded at s = oo; when the coefficient ratio is a rational
  function of the index (fitted on 16 terms, checked numerically against F at three points) it is a pFq in 1/s^h and
  inverted term by term.

## Related functions

[`inverse_laplace_transform`](inverse_laplace_transform.md) · [`fourier_transform`](fourier_transform.md) · [`mellin_transform`](mellin_transform.md)

## Guides

[Integral transforms](guide-transforms.md)
