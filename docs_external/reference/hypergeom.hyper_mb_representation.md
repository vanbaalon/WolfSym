# hypergeom.hyper_mb_representation

> `hypergeom.hyper_mb_representation(F)`  
> the Mellin–Barnes integral of a pFq (or U) head with its pole families, strip, convergence and residue bookkeeping (an MBRepresentation).

*Module:* `wolfsymb.hypergeom`

## Details

- `poles(side, k)` merges coincident poles (colliding families: higher order), `pinches()`, `strip()`, `residue(pole)` (exact), `residue_series`, `deform(c)` (adds every crossed residue), `integrate(digits)` (Arb quadrature on a vertical line, estimated tails), `white_zone(z)`.
- `MBRepresentation(num, den, X, prefactor)` builds any Gamma-ratio integrand (Barnes' lemmas).

## Examples

### Basic examples

```python
rep = hyper_mb_representation(hypergeometric2F1(r(1, 3), r(1, 3), r(1, 2), z))
rep.poles('left', 2)
```
```text
= [MBPole(s = -1/3, order 2, left), MBPole(s = -4/3, order 2, left)]
```

```python
rep.residue(rep.poles('left', 1)[0]).value
```
```text
= Gamma(1/2) * log(-z) / (Gamma(1/6) * Gamma(1/3) * (-z)^(1/3)) - 2 * EulerGamma * Gamma(1/2) / (Gamma(1/6) * Gamma(1/3) * (-z)^(1/3)) - Gamma(1/2) * polygamma(0, 1/6) / (Gamma(1/6) * Gamma(1/3) * (-z)^(1/3)) - Gamma(1/2) * polygamma(0, 1/3) / (Gamma(1/6) * Gamma(1/3) * (-z)^(1/3))
```

### Scope

```python
hyper_mb_value(hypergeometric2F1(r(1, 3), r(1, 3), r(1, 2), -3), digits=20)
```
```text
= (CBall([0.7290711188651634896469728 +/- 1.01e-25] + [+/- 9.05e-33]*I), 'left residue series (48 poles, colliding ones merged; heuristic tail)')
```

```python
B = MBRepresentation([(r(1, 3), 1), (r(1, 3), 1), (r(1, 4), -1), (r(1, 4), -1)], [], 1)
B.deform(r(-5, 2)).value(15)[0]
```
```text
= [5.8868491372580431304 +/- 1.21e-19] + [+/- 2.01e-20]*I
```

### Options

```python
hyper_mb_representation(hypergeometric2F1(r(1, 3), r(1, 3), r(1, 2), z), z=-3).X
```
```text
= 3
```

## Options

| Option | Type | Default | Meaning |
|---|---|---|---|
| `z` |  | `None` | a value for the head's argument (X = -z in the integrand) |

## Algorithms and credits

- DLMF 16.5.1 (the Barnes integral of pFq), 13.4.18 (U); contour moves: I_old = I_new + Σ_P ([P left of old] −
  [P left of new]) Res P; residues as the δ^(−1) coefficient of the Laurent series of the whole integrand
  (WolfSymb's series engine: Γ at its poles, X^δ = exp(δ log X)), so colliding families give log X and ψ terms.
- R. B. Paris and D. Kaminski, "Asymptotics and Mellin-Barnes Integrals", CUP 2001; HGE-1 §8.4.
- Quadrature: Arb's certified Gauss-Legendre integrator (Johansson, "Numerical integration in arbitrary-precision
  ball arithmetic", 2018) on |Im s| ≤ T, tails estimated from the exponential decay (not certified).
- Divergent pFq: Borel–Laplace with the Borel transform pF(q+1)(a; b, 1; zu); lateral sums on the Stokes line.

## Related functions

[`hypergeom.hyper_mb_deform`](hypergeom.hyper_mb_deform.md) · [`hypergeom.hyper_divergent`](hypergeom.hyper_divergent.md)

## Guides

[Hypergeometric shifts, poles and limits](guide-hypergeometric-symbolic.md)
