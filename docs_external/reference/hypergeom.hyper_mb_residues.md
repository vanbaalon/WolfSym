# hypergeom.hyper_mb_residues

> `hypergeom.hyper_mb_residues(F, side='left', n=10, z=None)`  
> the first n residues (exact, merged at colliding poles) of the Mellin–Barnes representation of F on the left or right side.

*Module:* `wolfsymb.hypergeom`

## Details

- Each MBResidue carries its pole (position, order, side) and the exact value; coincident poles of two families form a double pole whose residue has log(−z) and polygamma terms.
- The right residues sum to the series at 0 (|z| < 1 for q+1Fq), the left ones to the expansion at infinity.

## Examples

### Basic examples

```python
F = hypergeometric2F1(r(1, 3), r(1, 3), r(1, 2), z)
hyper_mb_residues(F, side='left', n=1)
```
```text
= [MBResidue(MBPole(s = -1/3, order 2, left): Gamma(1/2) * log(-z) / (Gamma(1/6) * Gamma(1/3) * (-z)^(1/3)) - 2 * EulerGamma * Gamma(1/2) / (Gamma(1/6) * Gamma(1/3) * (-z)^(1/3)) - Gamma(1/2) * polygamma(0, 1/6) / (Gamma(1/6) * Gamma(1/3) * (-z)^(1/3)) - Gamma(1/2) * polygamma(0, 1/3) / (Gamma(1/6) * Gamma(1/3) * (-z)^(1/3)))]
```

```python
hyper_mb_residues(F, side='right', n=2, z=-3)
```
```text
= [MBResidue(MBPole(s = 0, order 1, right): -Gamma(1/2) / sqrt(pi)), MBResidue(MBPole(s = 1, order 1, right): 6 * Gamma(1/2) * Gamma(4/3)^2 / (sqrt(pi) * Gamma(1/3)^2))]
```

## Options

| Option | Type | Default | Meaning |
|---|---|---|---|
| `side` | str | `'left'` | 'left' (the families s = −a_i − k) or 'right' (s = k) |
| `n` | int | `10` | number of residues |
| `z` |  | `None` | a value for the head's argument |

## Algorithms and credits

- DLMF 16.5.1 (the Barnes integral of pFq), 13.4.18 (U); contour moves: I_old = I_new + Σ_P ([P left of old] −
  [P left of new]) Res P; residues as the δ^(−1) coefficient of the Laurent series of the whole integrand
  (WolfSymb's series engine: Γ at its poles, X^δ = exp(δ log X)), so colliding families give log X and ψ terms.
- R. B. Paris and D. Kaminski, "Asymptotics and Mellin-Barnes Integrals", CUP 2001; HGE-1 §8.4.
- Quadrature: Arb's certified Gauss-Legendre integrator (Johansson, "Numerical integration in arbitrary-precision
  ball arithmetic", 2018) on |Im s| ≤ T, tails estimated from the exponential decay (not certified).
- Divergent pFq: Borel–Laplace with the Borel transform pF(q+1)(a; b, 1; zu); lateral sums on the Stokes line.

## Related functions

[`hypergeom.hyper_mb_representation`](hypergeom.hyper_mb_representation.md) · [`hypergeom.hyper_mb_value`](hypergeom.hyper_mb_value.md)

## Guides

[Hypergeometric shifts, poles and limits](guide-hypergeometric-symbolic.md)
