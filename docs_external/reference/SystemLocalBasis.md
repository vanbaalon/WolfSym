# SystemLocalBasis

> `system.local_basis(point, *, candidates=None)`  
> A complete canonical local Frobenius basis mapped to system coordinates.

*Module:* `wolfsymb`

## Details

- coefficients_exact(nterms=8) returns scalar-basis [element][power][logpower] coefficients over Q. Within a resonance group the prefactor uses the group leader, with log(t)^k/k!. All log-channel recurrences, including compatibility at integer resonance, are checked exactly.
- series_exact(nterms=8) differentiates those scalar truncations and applies C inverse. The truncation order is before differentiation/gauge conversion; the returned matrix is not a global solution or a uniform error bound.
- evaluate(point,digits=30) uses the full certified local engine and tail bounds. normalization describes the canonical scalar-to-system convention; it need not be the identity matrix in original coordinates.
- system.connection(source,target,path,digits=30) maps source canonical coefficients into target canonical coefficients. system.monodromy(loop,basis=...,digits=30) follows Phi -> Phi M. Branches follow the native path convention; connection endpoints at basis singular points are resolved to ordinary overlap points.

## Examples

### Basic examples

```python
s=RationalLinearSystem([[0,1/x],[0,0]],x)
s.local_basis(0).coefficients_exact(2)
```
```text
= (((1, 0), (0, 0)), ((0, 1), (0, 0)))
```

## Errors

- `E_UNSUPPORTED_DOMAIN`: nonrational entries, unsupported equations, invalid paths or parameters
- `E_NO_CERTIFIED_METHOD`: irregular point, unsupported exponents or bounded cyclic search failure
- `E_NUMERICAL_PRECISION`: enclosure target not reached

## Algorithms and credits

Cyclic-vector uncoupling follows the classical construction discussed by Bostan, Chyzak and de Panafieu (2013). Certified transport reuses the existing Mezzarobba-inspired holonomic engine and FLINT/Arb; constant systems reuse the Stage 6 Arb matrix exponential. See [credits](../development/numerical-methods-credits.md) and [Stage 10 report](../development/physics-stage10-report.md).

## Related functions

[`RationalLinearSystem`](RationalLinearSystem.md) · [`dsolve_linear`](dsolve_linear.md) · [`SystemLocalBasis`](SystemLocalBasis.md) · [`LinearSystemSolution`](LinearSystemSolution.md) · [`SystemTransport`](SystemTransport.md)

## Guides

[Rational differential systems](guide-rational-systems.md)
