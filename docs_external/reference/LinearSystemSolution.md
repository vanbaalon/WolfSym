# LinearSystemSolution

> `system.solve(initial, point=0)`  
> A reusable solution selected by exact initial or linear boundary data.

*Module:* `wolfsymb`

## Details

- evaluate(point=None,path=None,digits=30), also __call__, recomputes boundary solves at each precision. Path must start at basepoint. Ball inversion and the boundary residual enclosure are checked, followed by final-value accuracy.
- Precision attempts use digits+10,+30,+70,+150; failure is explicit. The per-entry target is radius <= 10^-digits * max(1,abs(real midpoint),abs(imag midpoint)). This is a mixed absolute/relative enclosure target, not relative significant digits near zero.
- The returned BallMatrix.info records path, word, digits, condition estimate and certification. condition_estimate is a midpoint 1-norm diagnostic (LAPACK, with 30-digit fallback for severe conditioning), not a rigorous bound. Exact point inputs are not silently promoted from machine floats.

## Examples

### Basic examples

```python
s=RationalLinearSystem.from_scalar([1,0,1],x)
s.solve([1,0]).evaluate(0,digits=20)[0,0].contains(1)
```
```text
= True
```

## Options

| Option | Type | Default | Meaning |
|---|---|---|---|
| `conditions` | tuple | `'()'` |  |
| `paths` | Union | `None` |  |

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
