# dirac_delta

> `dirac_delta(x)`  
> the Dirac delta distribution as an undefined head (Mathematica's DiracDelta); derivatives are diff(dirac_delta(x), x, n).

*Module:* `wolfsymb`

## Details

- Handled by `laplace_transform`, `fourier_transform` and their inverses (shifts, derivatives of delta, products with smooth functions); not evaluated by `integrate`.

## Examples

### Basic examples

```python
laplace_transform(dirac_delta(t - 1), t, s)
```
```text
= exp(-s)
```

```python
fourier_transform(dirac_delta(x), x, k)
```
```text
= sqrt(2 / pi) / 2
```

```python
inverse_laplace_transform(s**2, s, t)
```
```text
= diff[t, t](diracDelta(t))
```

## Returns

expression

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

[`heaviside_theta`](heaviside_theta.md) · [`laplace_transform`](laplace_transform.md)

## Guides

[Integral transforms](guide-transforms.md)
