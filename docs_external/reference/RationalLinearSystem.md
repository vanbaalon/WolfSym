# RationalLinearSystem

> `RationalLinearSystem(matrix, variable, *, parameters=None, cyclic_row=None, max_dimension=8)`  
> Represent homogeneous Y'=A(x)Y over exact Q(x).

*Module:* `wolfsymb`

## Details

- The default dimension bound is 8; an explicit bound up to 32 is allowed. Parameters must be exact rational assignments. from_scalar(coefficients,variable) accepts low-derivative-first coefficients or a LinearODE. ThetaOperator.to_d() supplies scalar coefficients.
- Coordinate cyclic rows are tried first, then bounded polynomial rows. The gauge C has rows c, c'+cA, ... . Scalar jets equal CY. The identity C'+CA=BC is checked exactly; no separate matrix transport engine is implemented.
- physical_singularities, scalar_singularities, gauge_singularities and apparent_singularities distinguish physical poles from scalarization artifacts. required_conditions retains denominators of supplied expressions; it cannot reconstruct poles erased by earlier simplification.
- transport(path,digits=30) returns SystemTransport. Paths use exact Gaussian rational vertices and must avoid every retained pole; algebraic poles are checked exactly for segment intersection. For non-Gaussian poles word is None; the full path remains recorded. Constant systems use the existing certified Arb matrix exponential.
- local_basis(point,candidates=None) uses the scalar Fuchs criterion, allowing regular derivative companions with higher matrix poles. Rational exponents of degree greater than two require explicit root candidates at singular points. Ordinary points infer exponents 0..n-1. Irregular/Stokes classification and moving through apparent poles are unsupported.
- solve(initial,point=0) requires exact Gaussian rational data at an ordinary point. boundary_solution([(point,weights,value),...],basepoint=...,paths=...) requires exactly n scalar linear conditions; boundary paths have the declared endpoints.

## Examples

### Basic examples

```python
s=RationalLinearSystem([[0,1/x],[0,0]],x)
s.local_basis(0).series_exact(4)
```
```text
= ((1, log(x)), (0, 1))
```

```python
s=RationalLinearSystem.from_scalar([1,0,1],x)
s.transport([0,1],digits=20).matrix.rows
```
```text
= 2
```

## Options

| Option | Type | Default | Meaning |
|---|---|---|---|
| `parameters` |  | `None` |  |
| `cyclic_row` |  | `None` |  |
| `max_dimension` |  | `8` |  |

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
