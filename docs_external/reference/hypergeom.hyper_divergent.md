# hypergeom.hyper_divergent

> `hypergeom.hyper_divergent(F, summation='mb')`  
> the value of a divergent pFq (p > q + 1) under the Mellin–Barnes prescription (principal (−z)^s).
>
> `hypergeom.hyper_divergent(F, summation='borel', direction=theta)`  
> Borel–Laplace summation along the ray ph u = theta (p = q + 2; heuristic).

*Module:* `wolfsymb.hypergeom`

## Details

- 2F0(a, b; ; z) = (−1/z)^a U(a, 1 + a − b, −1/z) (Arb, certified); 3F1 and other p = q + 2 by the convergent left residue series; on the Stokes line z > 0 give direction='above' / 'below'.
- `hyper_formal_series(F)` is the formal series object (coefficients, optimal truncation).

## Examples

### Basic examples

```python
F = hypergeometricPFQ([r(1, 3), r(1, 2)], [], r(-1, 5))
hyper_divergent(F, summation='mb')
```
```text
= DivergentValue([0.971628652042142579488060985373 +/- 1.00e-30] + [+/- 7.92e-38]*I, mb, numerically_enclosed)
```

```python
hyper_divergent(F, summation='borel')
```
```text
= DivergentValue([0.971628652042142579488060985373 +/- 1.00e-30] + [+/- 1.15e-41]*I, borel, heuristic)
```

### Scope

```python
F3 = hypergeometricPFQ([r(1, 3), r(1, 2)], [], r(1, 5))
hyper_divergent(F3, summation='mb', direction='above')
```
```text
= DivergentValue([1.04503440290605882367965907692 +/- 1.00e-29] + [0.00322264141225731369536572915471 +/- 1.00e-32]*I, mb, numerically_enclosed)
```

### Options

```python
hyper_divergent(hypergeometricPFQ([r(1, 3), r(1, 2)], [], z), z=r(-1, 2), summation='mb', digits=15)
```
```text
= DivergentValue([0.940022366391523 +/- 1.00e-15] + [+/- 8.29e-23]*I, mb, numerically_enclosed)
```

### Possible issues

```python
try:
    hyper_divergent(hypergeometricPFQ([r(1, 3), r(1, 2)], [], r(-1, 5)))
except Exception as exc:
    print(type(exc).__name__)
```
```text
NoCertifiedMethod
```

## Options

| Option | Type | Default | Meaning |
|---|---|---|---|
| `z` |  | `None` |  |
| `summation` |  | `None` | ``summation="mb"``: the Mellin–Barnes integral (DLMF 16.5.1) with principal (-z)^s, analytic in \|ph(-z)\| < pi (continued to (p - q + 1) pi/2); equal to the convergent left residue series for p >= q + 2. |
| `direction` |  | `None` | On the Stokes line z > 0 give ``direction`` = "above"/"below" (the lateral sums z +- i0). ``summation="borel"``: Borel–Laplace along the ray ph u = ``direction`` (radians, default 0): int e^(-u) pF(q+1)(a; b, 1; z u) du, p = q + 2 (mpmath; heuristic, a cross-check of the MB value off the Stokes line). |
| `digits` | int | `30` | correct significant digits of numerical results |

## Errors

- `E_NO_CERTIFIED_METHOD`: no summation prescription given
- `E_BRANCH_REQUIRED`: z on the Stokes line without a side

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
