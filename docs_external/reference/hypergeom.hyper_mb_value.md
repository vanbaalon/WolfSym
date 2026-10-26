# hypergeom.hyper_mb_value

> `hypergeom.hyper_mb_value(F, z=None, digits=20, method='auto')`  
> (value, how): F through its Mellin–Barnes representation - the residue series that converges at z, the holonomic transport on the boundary circle, or quadrature on a vertical line.

*Module:* `wolfsymb.hypergeom`

## Details

- `method`: 'auto' (the convergent residue series: right for |z| < 1 (q+1Fq) and every z (p ≤ q), left for |z| > 1 (q+1Fq) and z ≠ 0 (p ≥ q + 2); on |z| = 1 the holonomic path transport), 'left', 'right', 'integral' (Arb quadrature on a vertical line, estimated tails).
- The residue series are truncated with an estimated (not certified) tail, as `how` says; certified values come from hyper_eval.

## Examples

### Basic examples

```python
hyper_mb_value(hypergeometric2F1(r(1, 3), r(1, 3), r(1, 2), z), z=-3, digits=20)
```
```text
= (CBall([0.7290711188651634896469728 +/- 1.01e-25] + [+/- 9.05e-33]*I), 'left residue series (48 poles, colliding ones merged; heuristic tail)')
```

### Options

```python
hyper_mb_value(hypergeometric2F1(r(1, 3), r(1, 3), r(1, 2), r(-1, 3)), digits=15, method='right')
```
```text
= (CBall([0.93775128315034592209 +/- 1.01e-20] + [+/- 3.85e-30]*I), 'right residue series (37 poles, colliding ones merged; heuristic tail)')
```

## Options

| Option | Type | Default | Meaning |
|---|---|---|---|
| `z` |  | `None` | a value for the head's argument |
| `digits` | int | `20` | target digits |
| `method` | str | `'auto'` | 'auto', 'left', 'right' or 'integral' |

## Algorithms and credits

- DLMF 16.5.1 (the Barnes integral of pFq), 13.4.18 (U); contour moves: I_old = I_new + Σ_P ([P left of old] −
  [P left of new]) Res P; residues as the δ^(−1) coefficient of the Laurent series of the whole integrand
  (WolfSymb's series engine: Γ at its poles, X^δ = exp(δ log X)), so colliding families give log X and ψ terms.
- R. B. Paris and D. Kaminski, "Asymptotics and Mellin-Barnes Integrals", CUP 2001; HGE-1 §8.4.
- Quadrature: Arb's certified Gauss-Legendre integrator (Johansson, "Numerical integration in arbitrary-precision
  ball arithmetic", 2018) on |Im s| ≤ T, tails estimated from the exponential decay (not certified).
- Divergent pFq: Borel–Laplace with the Borel transform pF(q+1)(a; b, 1; zu); lateral sums on the Stokes line.

## Related functions

[`hypergeom.hyper_mb_representation`](hypergeom.hyper_mb_representation.md) · [`hyper_eval`](hyper_eval.md)

## Guides

[Hypergeometric shifts, poles and limits](guide-hypergeometric-symbolic.md)
