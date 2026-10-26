# hypergeom.hyper_mb_deform

> `hypergeom.hyper_mb_deform(F, c)`  
> moves the contour to Re s = c and returns the moved integral plus the crossed residues (value = moved integral + Σ weight · residue).

*Module:* `wolfsymb.hypergeom`

## Details

- Returns an MBDeformation: `original` = `moved` integral + Σ weight · residue over `residues`; double poles (colliding families) give log X and polygamma terms. `value(digits)` evaluates the moved integral by quadrature plus the exact residues; `explain()` lists the crossed poles.

## Examples

### Basic examples

```python
D = hyper_mb_deform(hypergeometric2F1(r(1, 3), r(1, 3), r(1, 2), -3), -2)
print(D.explain())
```
```text
contour separating -> -2
+ Res at s = -1/3 (order 2): 3^(2/3) * Gamma(1/2) * log(3) / (3 * Gamma(1/6) * Gamma(1/3)) - 2 * 3^(2/3) * EulerGamma * Gamma(1/2) / (3 * Gamma(1/6) * Gamma(1/3)) - 3^(2/3) * Gamma(1/2) * polygamma(0, 1/6) / (3 * Gamma(1/6) * Gamma(1/3)) - 3^(2/3) * Gamma(1/2) * polygamma(0, 1/3) / (3 * Gamma(1/6) * Gamma(1/3))
+ Res at s = -4/3 (order 2): 3^(2/3) * Gamma(1/2) * Gamma(4/3) * log(3) / (9 * Gamma(-5/6) * Gamma(1/3)^2) - 2 * 3^(2/3) * EulerGamma * Gamma(1/2) * Gamma(4/3) / (9 * Gamma(-5/6) * Gamma(1/3)^2) - 3^(2/3) * Gamma(1/2) * Gamma(4/3) * polygamma(0, -5/6) / (9 * Gamma(-5/6) * Gamma(1/3)^2) - 3^(2/3) * Gamma(1/2) * Gamma(4/3) * polygamma(0, 4/3) / (9 * Gamma(-5/6) * Gamma(1/3)^2) + 2 * 3^(2/3) * Gamma(1/2) * Gamma(4/3) / (9 * Gamma(-5/6) * Gamma(1/3)^2)
```

### Options

```python
len(hyper_mb_deform(hypergeometric2F1(r(1, 3), r(1, 3), r(1, 2), z), -2, z=-3, kmax=10).residues)
```
```text
= 2
```

## Options

| Option | Type | Default | Meaning |
|---|---|---|---|
| `z` |  | `None` | a value for the head's argument (X = -z in the integrand) |
| `kmax` | int | `60` | how many poles per family are considered when collecting the crossed residues (default 60) |

## Algorithms and credits

- DLMF 16.5.1 (the Barnes integral of pFq), 13.4.18 (U); contour moves: I_old = I_new + Σ_P ([P left of old] −
  [P left of new]) Res P; residues as the δ^(−1) coefficient of the Laurent series of the whole integrand
  (WolfSymb's series engine: Γ at its poles, X^δ = exp(δ log X)), so colliding families give log X and ψ terms.
- R. B. Paris and D. Kaminski, "Asymptotics and Mellin-Barnes Integrals", CUP 2001; HGE-1 §8.4.
- Quadrature: Arb's certified Gauss-Legendre integrator (Johansson, "Numerical integration in arbitrary-precision
  ball arithmetic", 2018) on |Im s| ≤ T, tails estimated from the exponential decay (not certified).
- Divergent pFq: Borel–Laplace with the Borel transform pF(q+1)(a; b, 1; zu); lateral sums on the Stokes line.

## Related functions

[`hypergeom.hyper_mb_representation`](hypergeom.hyper_mb_representation.md)

## Guides

[Hypergeometric shifts, poles and limits](guide-hypergeometric-symbolic.md)
