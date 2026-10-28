# find_root

> `find_root(function, variables=None, initial=None, *, bracket=None, options=None, digits=15, ...)`  
> Solve a local scalar equation or square nonlinear system.

*Module:* `wolfsymb`

## Details

- Expressions represent zero residuals; vector expressions represent square systems. Give one initial guess per variable. Initial guesses are locators, so machine guesses are accepted for a high-precision solve; function parameters/data keep their source precision limits.
- bracket=(lo,hi) is a real scalar sign bracket and assumes continuity. Supported real expression brackets use native ITP. Other machine brackets use SciPy Brent; other multiprecision brackets use safeguarded Newton and bisection. Python method choices are auto, itp, bisect, newton, brent, toms748 and halley. The two SciPy methods require machine precision. Halley is an unbracketed real scalar method for supported native expressions without an explicit user domain; it propagates two Taylor derivatives and safeguards with Newton/backtracking. Returned candidates undergo an independent residual stopping test. A sign change at a pole alone is not success.
- Unbracketed scalar expressions use native first-order Taylor Newton when supported. Systems use damped Newton and symbolic/supplied derivatives first. linear_solver=auto chooses sparse LU for supplied sparse Jacobians and sufficiently sparse symbolic systems (at least 32 variables), double LU for machine dense systems, and double-factor/multiprecision-residual refinement for larger-precision systems. Explicit choices are dense, mixed and sparse. Mixed machine solves use single factors with double residuals. Failed refinement or unsuitable conditioning falls back to full-precision LU; sparse solving is machine-only. Tiny dense 1x1/2x2 systems retain their direct solve. Singular and ill-conditioned Jacobians, stagnation and work-budget exhaustion return converged=False with a reason.
- complex_mode="auto" splits complex starting points for functions not known holomorphic. Use "split" explicitly for a complex callback with a real initial guess; use "holomorphic" only for a declared holomorphic function. There is no all-roots, uniqueness or certified-existence claim.
- Mathematica/WS FindRoot accepts {x,x0} or {{x,x0},{y,y0}}, WorkingPrecision, AccuracyGoal, PrecisionGoal and MaxIterations with literal integer values. Unsupported methods/options/starting forms are rejected. AccuracyGoal sets absolute step/residual targets; PrecisionGoal sets relative targets (residual scaled by the initial norm). This is an explicit adapter convention, not full Mathematica stopping-rule equivalence.
- Native bracketRoot(expr,{x,lo,hi},...) returns the report. expr/.FindRoot[...] evaluates fully numeric substitutions to NumericValue/Array; partial approximate substitutions with unbound symbols are rejected, keeping the exact DAG exact. findRootReport also retains diagnostics. Script findRoot returns rules on success and a typed error on nonconvergence. High-precision Mathematica equations containing machine literals are rejected; supply exact parameters.
- RootResult fields include root, converged, reason, residual_norm, step_norm, iterations, evaluations, condition_estimate, derivative_method, working_digits, bracket, linear_solver and linear_refinements (corrections in successful refined linear steps). The SciPy path retains the input bracket; native/portable iterative brackets return the final narrowed bracket. The serialized returned point is evaluated again against the residual target; output_precision_limit reports a failure caused by rounding. accuracy_digits=None and certified=False remain explicit.

## Examples

### Basic examples

```ws
findRoot(cos(x)-x,{x,1},WorkingPrecision->50)
```
```text
{x -> 0.73908513321516064165531208767387340401341175890076}
```

```python
r=find_root(cos(x)-x,x,bracket=(0,1),digits=50); r.root, r.converged
```
```text
= (NumericValue(real='0.73908513321516064165531208767387340401341175890636', imag='0', digits=50, error=None, certified=False, source='local root estimate; accuracy unproved'), True)
```

```python
find_root([x*x+y*y-1,x-y],[x,y],[1,1],digits=50).root
```
```text
= NumericArray(shape=(2,), values=(NumericValue(real='0.70710678118654752440084436210484903928483593768862', imag='0.0', digits=50, error=None, certified=False, source='local root estimate; accuracy unproved'), NumericValue(real='0.70710678118654752440084436210484903928483593768862', imag='0.0', digits=50, error=None, certified=False, source='local root estimate; accuracy unproved')))
```

```python
find_root(x*x+1,x,1+1j).root
```
```text
= (8.46373787703672e-23+1*I)
```

```python
find_root(cos(x)-x,variables=x,initial=1,digits=30,atol="1e-25",rtol="1e-25",residual_atol="1e-25",residual_rtol=0,max_iterations=40,max_evaluations=200,complex_mode="auto").converged
```
```text
= True
```

```python
find_root(cos(x)-x,x,1,options=NumericOptions(digits=50)).converged
```
```text
= True
```

```python
find_root(cos(x)-x,x,1,digits=50,method="halley").converged
```
```text
= True
```

```python
z=symbol("z"); find_root([2*x+y-3,x+3*y+z-5,z-1],[x,y,z],[0,0,0],linear_solver="mixed").converged
```
```text
= True
```

## Options

| Option | Type | Default | Meaning |
|---|---|---|---|
| `variables` |  | `None` | the variables (None: the free symbols) |
| `initial` |  | `None` |  |
| `bracket` |  | `None` |  |
| `options` |  | `None` |  |
| `digits` |  | `15` | correct significant digits of numerical results |
| `atol` |  | `None` |  |
| `rtol` |  | `None` |  |
| `residual_atol` |  | `None` |  |
| `residual_rtol` |  | `0` |  |
| `max_iterations` |  | `100` |  |
| `max_evaluations` |  | `2000` |  |
| `complex_mode` |  | `'auto'` |  |
| `method` |  | `'auto'` | Initial guesses locate a root, so machine guesses are allowed at higher working precision. Function parameters and interpolation data retain their own precision contracts. A small step without an acceptable residual is stagnation, never success. observer(event) requires explicit unbracketed method='newton'; it selects the portable iteration loop rather than the opaque native scalar implementation. Events are immutable diagnostics; ordinary return types remain unchanged. |
| `linear_solver` |  | `'auto'` |  |
| `observer` |  | `None` |  |

## Errors

- `E_DOMAIN`: unsupported precision/domain/backend or nonconvergent script FindRoot

## Algorithms and credits

See the [Stage 5 contract, backend inventory and measured comparison](../development/physics-stage5-report.md). See also the [native acceleration methods and benchmarks](../development/physics-numerical-acceleration.md) and [algorithm authors and software credits](../development/numerical-methods-credits.md). Optional runtime dependencies: mpmath>=1.3; SciPy for Brent/TOMS 748, sparse LU and mixed-precision acceleration; NumPy for machine systems of dimension >=3. No additional numerical imports happen until use.

## Related functions

[`find_root`](find_root.md) · [`numeric_function`](numeric_function.md) · [`interpolation`](interpolation.md) · [`evaluate`](evaluate.md)

## Guides

[Numerical functions, local roots and interpolation](guide-numeric-workflows.md)
