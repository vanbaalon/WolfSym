# find_fit

> `find_fit(data, model, parameters, variable, *, initial=None, bounds=None, digits=15, weights=None, max_evaluations=1000, tol=1e-10, source_error=None)`  
> Fit a real scalar model to (x,y) samples.

*Module:* `wolfsymb`

## Details

- One independent variable, distinct parameter symbols and finite real data. Positive weights multiply squared residuals. The preparation limit is 250000 samples times parameters. Cooperative cancellation is checked around preparation/backend calls; an individual LAPACK/SVD call is not interruptible.
- A model exactly linear in its parameters, with no bounds, uses SVD: SciPy GELSD at 15 digits and mpmath at 16..200 digits. Rank-deficient/underdetermined designs return minimum-norm coefficients, infinite condition_number and identifiable=False. A converged residual solve does not make individual parameters identifiable. MP rank cutoff is 10^(-digits)*max(samples,parameters)*largest singular value; machine GELSD uses its default relative cutoff.
- For 32 or more samples, supported real arithmetic design expressions use bounded NumPy batches; other supported expressions use a prepared scalar program or the original evaluator. The trusted DAG order, exceptional-arithmetic checks and full residual/rank/conditioning outputs remain. See [performance details](../development/physics-r2-performance.md).
- Nonlinear or bounded models require initial parameter values and digits=15. SciPy trust-region reflective least squares uses symbolic model derivatives; only box bounds are supported. tol is a machine stopping/validation tolerance in [1e-14,1); max_evaluations controls SciPy base residual evaluations, excluding numerical Jacobian probes. Failed local convergence is returned explicitly.
- Machine samples cannot be promoted to 50 digits. Exact inputs or explicit approximate values retain their source precision. Model error and deterministic ODE/interpolation error are distinct from fit residuals. source_error is an optional caller estimate, not propagated into coefficient bounds. No stochastic noise model is assumed.
- FitResult exposes rules, coefficients, residuals at the rounded public point, residual and weighted residual norms, singular values, numerical rank and conditioning. predict(x,digits=...) evaluates the fitted model at no more than the fitting precision.
- Converted FindFit accepts a scalar model, {parameters} or {{p,start},...}, one independent variable and literal WorkingPrecision/AccuracyGoal/MaxIterations. It returns approximate rules; use Python for diagnostics. AccuracyGoal maps to tol and MaxIterations to the base-evaluation budget, not identical Wolfram stopping semantics. Source exclusions, constraints, weights/options and multivariate models outside this subset are rejected. Partial approximate substitutions into a remaining symbolic expression retain the existing bridge limitation.

## Examples

### Basic examples

```python
r=find_fit([(0,2),(1,5),(2,8)],a+b*x,[a,b],x); tuple(float(v) for v in r.point),r.rank
```
```text
= ((2.0, 3.0), 2)
```

```python
r=find_fit([(0,1),(1,1)],a+b,[a,b],x,digits=50); r.identifiable,r.reason
```
```text
= (False, 'rank_deficient_minimum_norm')
```

```python
r=find_fit([(0,1),(1,exp(-2)),(2,exp(-4))],a*exp(-b*x),[a,b],x,initial=[1,1],bounds=[(0,3),(0,4)]); r.converged
```
```text
= True
```

```ws
findFit({{0,2},{1,5},{2,8}},a+b*x,{a,b},x)
```
```text
{a -> 2, b -> 3}
```

## Options

| Option | Type | Default | Meaning |
|---|---|---|---|
| `initial` |  | `None` |  |
| `bounds` |  | `None` |  |
| `digits` |  | `15` | correct significant digits of numerical results |
| `weights` |  | `None` |  |
| `max_evaluations` |  | `1000` |  |
| `tol` |  | `1e-10` |  |
| `source_error` |  | `None` |  |

## Errors

- `E_UNSUPPORTED_DOMAIN`: unsupported precision, model or source-data precision

## Algorithms and credits

Uses existing SciPy LAPACK GELSD and trust-region reflective least_squares, and mpmath SVD. See [R2 implementation, measurements and limitations](../development/physics-round2-r2-observables.md) and [authors/software credits](../development/numerical-methods-credits.md). No normal equations, source-code port or new dependency.

## Related functions

[`find_fit`](find_fit.md) · [`least_squares`](least_squares.md) · [`numeric_function`](numeric_function.md) · [`interpolation`](interpolation.md) · [`find_maximum`](find_maximum.md)

## Guides

[Numerical fitting and least squares](guide-numeric-fitting.md)
