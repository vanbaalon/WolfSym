# Integral transforms

Laplace, Fourier (Mathematica's FourierParameters) and Mellin transforms and their inverses: tables, operational rules, delta and theta distributions, residues for rational functions, and the definite-integration engine as the fallback; regions of convergence on request.

## Laplace

- [`laplace_transform`](laplace_transform.md) — the Laplace transform of f(t) (Mathematica's LaplaceTransform).
- [`inverse_laplace_transform`](inverse_laplace_transform.md) — the inverse Laplace transform (Mathematica's InverseLaplaceTransform).

## Fourier

- [`fourier_transform`](fourier_transform.md) — sqrt(|b|/(2 pi)^(1-a)) integral of f(x) exp(i b k x) dx for parameters (a, b) (Mathematica's FourierTransform).
- [`inverse_fourier_transform`](inverse_fourier_transform.md) — sqrt(|b|/(2 pi)^(1+a)) integral of F(k) exp(-i b k x) dk (Mathematica's InverseFourierTransform).

## Mellin

- [`mellin_transform`](mellin_transform.md) — the integral of x^(s-1) f(x) over (0, oo) (Mathematica's MellinTransform).
- [`inverse_mellin_transform`](inverse_mellin_transform.md) — the inverse Mellin transform of a product of Gamma functions or a tabulated function (Mathematica's InverseMellinTransform).

## Distributions

- [`dirac_delta`](dirac_delta.md) — the Dirac delta distribution as an undefined head (Mathematica's DiracDelta); derivatives are diff(dirac_delta(x), x, n).
- [`heaviside_theta`](heaviside_theta.md) — the unit step as an undefined head (Mathematica's HeavisideTheta); `unit_step` is accepted as well.

## Tutorial

Transforms turn differential equations into algebra and propagators into poles. `laplace_transform` and
`inverse_laplace_transform` handle the textbook table, shifts, `heaviside_theta` and `dirac_delta`, and inverse
transforms of rational functions with repeated and complex roots.

```python
from wolfsymb import *
t, s = symbols("t s")
laplace_transform(t**2 * exp(-3*t), t, s)          # 2/(s + 3)^3
inverse_laplace_transform(exp(-s)/(s**2 + 1), s, t) # heavisideTheta(t - 1) sin(t - 1)
```

Results agree with Mathematica on a 177-pair corpus (`tests/differential/transforms`); every pair closes its round trip. See also
[Recurrences and generating functions](guide-recurrences.md) and the integration guide.
