# inverse_laplace_transform

> `inverse_laplace_transform(F, s, t)`  
> the inverse Laplace transform (Mathematica's InverseLaplaceTransform).

*Module:* `wolfsymb`

## Details

- Rational functions of s by residues: a polynomial part gives derivatives of `dirac_delta`, every irreducible factor of the denominator over Q contributes exponentials times polynomials (repeated roots), trigonometric forms for complex pairs, and one `rootSum` for factors of degree >= 3. Factors exp(-a s) give `heaviside_theta(t - a)` times the shifted result. Table (Erdelyi 1954; Abramowitz-Stegun 29.3): s^-a, (s + a)^-b, K_0(a s), asinh(s/w)/sqrt(s^2 + w^2), log(s)^2/s, arctan, s^p exp(-a sqrt(s)) for 2p an integer (erfc and Gaussian kernels), log(s)/s^n and logs of ratios of linear and quadratic factors, s^p exp(+-a/s) (Bessel J_n, I_n, sine, cosine), s^j (s^2 +- w^2)^-(m + 1/2) and (sqrt(s^2 + w^2) - s)^n / (w^n sqrt(s^2 + w^2)) (Bessel J_m, I_m), (s + a)^-1/2, 1/(s sqrt(s + a)) (erf), exp(s^2/(4 w^2)) erfc(s/(2 w))/s^j. Then: functions rational in sqrt(s + a) (partial fractions in sqrt(s + a); erf, erfc, erfi and exp(-k^2/(4t)) kernels), s^-rho exp(c/s^M) and s^-rho (s^M + c)^e term by term (Bessel, 1F1), a shift s -> s + b that makes a factor pure, and for a sum without termwise inverses its series at s = oo.

## Examples

### Basic examples

```python
inverse_laplace_transform(1/(s**2 + 1), s, t)
```
```text
= sin(t)
```

```python
inverse_laplace_transform(1/(s*(s + 1)), s, t)
```
```text
= 1 - exp(-t)
```

```python
inverse_laplace_transform(exp(-s)/(s**2 + 1), s, t)
```
```text
= heavisideTheta(t - 1) * sin(t - 1)
```

### Scope

```python
inverse_laplace_transform(1/(s + 1)**3, s, t)
```
```text
= t^2 * exp(-t) / 2
```

```python
inverse_laplace_transform((s + 1)/((s + 1)**2 + 4), s, t)
```
```text
= cos(2 * t) * exp(-t)
```

```python
inverse_laplace_transform(s**2/(s**2 + 1), s, t)
```
```text
= diracDelta(t) - sin(t)
```

```python
inverse_laplace_transform(1/(s**3 + s + 1), s, t)
```
```text
= rootSum(wsZ^3 + wsZ + 1, exp(t * wsZ) / (3 * wsZ^2 + 1), wsZ)
```

```python
inverse_laplace_transform(1/sqrt(s), s, t)
```
```text
= 1 / (sqrt(pi) * sqrt(t))
```

```ws
inverseLaplaceTransform(1/(s^3 - 1), s, t)
```
```text
exp(t) / 3 - sqrt(3) * exp(-t / 2) * sin(sqrt(3) * t / 2) / 3 - cos(sqrt(3) * t / 2) * exp(-t / 2) / 3
```

```python
inverse_laplace_transform(exp(-a*sqrt(s)), s, t)
```
```text
= a * exp(-a^2 / (4 * t)) / (2 * sqrt(pi) * t^(3/2))
```

```python
inverse_laplace_transform(exp(-a*sqrt(s))/s, s, t)
```
```text
= erfc(a / (2 * sqrt(t)))
```

```python
inverse_laplace_transform(log(s)/s, s, t)
```
```text
= -EulerGamma - log(t)
```

```python
inverse_laplace_transform(log((s + 1)/(s + 2)), s, t)
```
```text
= (exp(-2 * t) - exp(-t)) / t
```

```python
inverse_laplace_transform(exp(-a/s)/s, s, t)
```
```text
= besselJ(0, 2 * sqrt(a * t))
```

```python
inverse_laplace_transform(1/(s**2 + a**2)**rational(3, 2), s, t)
```
```text
= t * besselJ(1, a * t) / a
```

```python
inverse_laplace_transform(1/(s*sqrt(s + 1)), s, t)
```
```text
= erf(sqrt(t))
```

### Algebraic in sqrt(s)

```python
inverse_laplace_transform(1/(sqrt(s) + 1), s, t)
```
```text
= 1 / (sqrt(pi) * sqrt(t)) - erfc(sqrt(t)) * exp(t)
```

```python
inverse_laplace_transform(1/(s**2*sqrt(s + 1)), s, t)
```
```text
= t * erf(sqrt(t)) + sqrt(t) * exp(-t) / sqrt(pi) - erf(sqrt(t)) / 2
```

```python
inverse_laplace_transform(sqrt(s)/(s + 1), s, t)
```
```text
= 1 / (sqrt(pi) * sqrt(t)) - erfi(sqrt(t)) * exp(-t)
```

```python
inverse_laplace_transform(exp(-sqrt(s))/(sqrt(s)*(sqrt(s) + 1)), s, t)
```
```text
= erfc(sqrt(t) + 1 / (2 * sqrt(t))) * exp(t + 1)
```

```python
inverse_laplace_transform(1/sqrt((s + 1)*(s + 2)), s, t)
```
```text
= besselI(0, t / 2) * exp(-3 * t / 2)
```

```python
inverse_laplace_transform((s**2 + 1)**rational(-1, 3), s, t)
```
```text
= 2^(1/6) * sqrt(pi) * besselJ(-1/6, t) / (t^(1/6) * Gamma(1/3))
```

```python
# the terms have no inverse one by one; the sum is one series at s = oo
F = laplace_transform(besselJ(2, 3*sqrt(t)), t, s)
inverse_laplace_transform(F, s, t)
```
```text
= besselJ(2, 3 * sqrt(t))
```

## Returns

expression in t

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

[`laplace_transform`](laplace_transform.md)

## Guides

[Integral transforms](guide-transforms.md)
