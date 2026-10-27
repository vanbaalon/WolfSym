# dsolve_linear

> `dsolve_linear(equations, functions, variable, *, conditions=(), parameters=None, basepoint=None, paths=None)`  
> Lower selected coupled linear equations to a system or a condition-selected solution.

*Module:* `wolfsymb`

## Details

- Distinct functions y(x), first derivatives, homogeneous equations, invertible rational mass matrices. Nonlinear equations, inhomogeneous forcing, delayed arguments, DAEs and PDEs fail explicitly. Boundary conditions are linear combinations of values at one ordinary point per condition.
- Without conditions returns RationalLinearSystem; with exactly n conditions returns LinearSystemSolution. Converted DSolve with a function list uses this adapter; scalar DSolve retains its prior interface. This is an explicit extension returning a solution object, not Mathematica replacement rules.
- Script dsolveLinear(equations,functions,x) constructs the object, linearSystemValue(solution,point,digits) evaluates certified enclosures, and linearSystemSeries(system,point,terms) displays truncations. The Mathematica bridge uses LinearSystemData metadata and exact Interval rectangles; no executable Wolfram solution is implied.

## Examples

### Basic examples

```python
f,g=function("f",1),function("g",1)
s=dsolve_linear([(diff(f(x),x),g(x)),(diff(g(x),x),-f(x))],[f(x),g(x)],x)
s.dimension
```
```text
= 2
```

## Options

| Option | Type | Default | Meaning |
|---|---|---|---|
| `conditions` |  | `'()'` |  |
| `parameters` |  | `None` |  |
| `basepoint` |  | `None` |  |
| `paths` |  | `None` |  |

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
