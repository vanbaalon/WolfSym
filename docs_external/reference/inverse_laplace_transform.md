# inverse_laplace_transform

> `inverse_laplace_transform(F, s, t)`  
> the inverse Laplace transform (Mathematica's InverseLaplaceTransform).

*Module:* `wolfsymb`

## Details

- Rational functions of s by residues: a polynomial part gives derivatives of `dirac_delta`, every irreducible factor of the denominator over Q contributes exponentials times polynomials (repeated roots), trigonometric forms for complex pairs, and one `rootSum` for factors of degree >= 3. Factors exp(-a s) give `heaviside_theta(t - a)` times the shifted result. Table: s^-a, 1/sqrt(s^2 +- w^2), arctan.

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

## Returns

expression in t

## Errors

- `E_UNSUPPORTED_DOMAIN`: no table pair, rule or closed-form integral applies, or a pole lies on the real axis (Fourier)

## Algorithms and credits

- Tables and operational rules (shift, scaling, multiplication by t^n, division by t, derivatives with initial values,
  convolution, delta and theta): A. Erdelyi et al., *Tables of Integral Transforms* I-II (Bateman Manuscript Project, 1954);
  F. Oberhettinger, *Tables of Mellin Transforms* (1974).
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

[`laplace_transform`](laplace_transform.md)

## Guides

[Integral transforms](guide-transforms.md)
