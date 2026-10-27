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

## Related functions

[`heaviside_theta`](heaviside_theta.md) · [`laplace_transform`](laplace_transform.md)

## Guides

[Integral transforms](guide-transforms.md)
