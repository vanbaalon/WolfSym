# RootResult

> `RootResult(root, converged, reason, residual_norm, step_norm, iterations, evaluations, condition_estimate, derivative_method, working_digits, bracket, certified, accuracy_digits, linear_solver=None, linear_refinements=0)`  
> Structured local-root result; normally returned by find_root.

*Module:* `wolfsymb`

## Details

- Inspect converged before using root. A small step, multiple root or singular Jacobian cannot justify claiming accurate digits. Residual and condition estimates are diagnostics, not certified forward-error bounds.
- For SciPy bracket methods, step_norm is the requested x tolerance because SciPy does not expose its final step. A report with evaluation_limit may retain the last fully evaluated residual and the latest candidate.

## Examples

### Basic examples

```python
r=find_root((x-1)**4,x,2,max_iterations=3); r.converged,r.reason,r.accuracy_digits
```
```text
= (False, 'iteration_limit', None)
```

```python
z=symbol("z"); r=find_root([4*x+y+z-6,x+4*y+z-6,x+y+4*z-6],[x,y,z],[0,0,0],digits=50); r.linear_solver,r.linear_refinements
```
```text
= ('double LU + multiprecision refinement', 4)
```

## Options

| Option | Type | Default | Meaning |
|---|---|---|---|
| `linear_solver` | Union | `None` |  |
| `linear_refinements` | int | `0` |  |

## Errors

- `E_DOMAIN`: unsupported precision/domain/backend or nonconvergent script FindRoot

## Algorithms and credits

See the [Stage 5 contract, backend inventory and measured comparison](../development/physics-stage5-report.md). See also the [native acceleration methods and benchmarks](../development/physics-numerical-acceleration.md) and [algorithm authors and software credits](../development/numerical-methods-credits.md). Optional runtime dependencies: mpmath>=1.3; SciPy for Brent/TOMS 748, sparse LU and mixed-precision acceleration; NumPy for machine systems of dimension >=3. No additional numerical imports happen until use.

## Related functions

[`find_root`](find_root.md) · [`numeric_function`](numeric_function.md) · [`interpolation`](interpolation.md) · [`evaluate`](evaluate.md)

## Guides

[Numerical functions, local roots and interpolation](guide-numeric-workflows.md)
