# fourier_transform

> `fourier_transform(f, x, k, parameters=(0, 1), conditions=False)`  
> sqrt(|b|/(2 pi)^(1-a)) integral of f(x) exp(i b k x) dx for parameters (a, b) (Mathematica's FourierTransform).

*Module:* `wolfsymb`

## Details

- Gaussians exp(-a x^2 + b x + c), exp(-a |x|), theta, sign, delta and its derivatives, x^n times a transform (derivatives in k), modulation exp(i c x), shifts, trigonometric factors, and rational functions by residues in the upper or lower half plane according to the sign of the frequency (the result is symmetric through `abs`, odd through `sign`, or a `piecewise`). Poles on the real axis raise E_UNSUPPORTED_DOMAIN. Other integrands use the definite integral.

## Examples

### Basic examples

```python
fourier_transform(exp(-x**2), x, k)
```
```text
= sqrt(2) * exp(-k^2 / 4) / 2
```

```python
fourier_transform(1/(1 + x**2), x, k)
```
```text
= exp(-abs(k)) * sqrt(2 * pi) / 2
```

```python
fourier_transform(exp(-x**2), x, k, (1, -1))
```
```text
= sqrt(pi) * exp(-k^2 / 4)
```

```python
fourier_transform(exp(-x**2), x, k, parameters=(1, -1), conditions=True)
```
```text
= (sqrt(pi) * exp(-k^2 / 4), true)
```

```ws
fourierTransform(exp(-abs(x)), x, k)
```
```text
sqrt(2 / pi) / (k^2 + 1)
```

### Scope

```python
fourier_transform(x**2*exp(-x**2), x, k)
```
```text
= -sqrt(2) * exp(-k^2 / 4) * (k^2 - 2) / 8
```

```python
fourier_transform(cos(3*x)*exp(-x**2), x, k)
```
```text
= sqrt(2) * (exp(-(k - 3)^2 / 4) + exp(-(k + 3)^2 / 4)) / 4
```

```python
fourier_transform(heaviside_theta(x)*exp(-x), x, k)
```
```text
= -sqrt(2 / pi) / (2 * (I * k - 1))
```

```python
fourier_transform(dirac_delta(x - 2), x, k)
```
```text
= exp(2 * I * k) * sqrt(2 / pi) / 2
```

```python
fourier_transform(1/(x**2 + 2*x + 2), x, k)
```
```text
= piecewise(pi * exp((-1 - I) * k), 0 < k, pi * exp((1 - I) * k)) * sqrt(2 / pi) / 2
```

```python
fourier_transform(exp(-x**2), x, k, (0, 2*pi))
```
```text
= sqrt(pi) * exp(-pi^2 * k^2)
```

## Options

| Option | Type | Default | Meaning |
|---|---|---|---|
| `parameters` |  | `'(0, 1)'` | The Fourier transform sqrt(\|b\|/(2 pi)^(1-a)) int f(x) exp(i b k x) dx for ``parameters=(a, b)`` (Mathematica's FourierTransform with FourierParameters -> {a, b}; the default (0, 1) is the symmetric convention). |
| `conditions` | bool | `False` |  |

## Returns

expression in k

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

[`inverse_fourier_transform`](inverse_fourier_transform.md) · [`laplace_transform`](laplace_transform.md)

## Guides

[Integral transforms](guide-transforms.md)
