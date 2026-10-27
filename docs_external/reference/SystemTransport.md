# SystemTransport

> `system.transport(path, *, digits=30)`  
> Certified fundamental transport with path and normalization metadata.

*Module:* `wolfsymb`

## Details

- Fields: matrix, path, word, physical_singularities, scalar_singularities, gauge_singularities, requested_digits, working_digits, condition_estimate, certified and normalization.
- The full path is retained even when a compact word cannot be formed. A path word describes winding bookkeeping and does not replace the ordered path. Condition estimates are approximate. Inverse-composition checks use interval containment rather than midpoint equality.

## Examples

### Basic examples

```python
s=RationalLinearSystem.from_scalar([1,0,1],x)
r=s.transport([0,1],digits=20)
r.certified,r.requested_digits
```
```text
= (True, 20)
```

## Options

| Option | Type | Default | Meaning |
|---|---|---|---|
| `certified` | bool | `True` |  |
| `normalization` | str | `'original system coordinates'` |  |
| `gauge_singularities` | tuple | `'()'` |  |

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
