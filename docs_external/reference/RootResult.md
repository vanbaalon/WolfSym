# RootResult

> `RootResult(root, converged, reason, residual_norm, step_norm, iterations, evaluations, condition_estimate, derivative_method, working_digits, bracket, certified, accuracy_digits)`  
> Structured local-root result; normally returned by find_root.

*Module:* `wolfsymb`

## Details

- Inspect converged before using root. A small step, multiple root or singular Jacobian cannot justify claiming accurate digits. Residual and condition estimates are diagnostics, not certified forward-error bounds.
- Machine bracket step_norm is the requested x tolerance, since SciPy does not expose its final step. A report with evaluation_limit may retain the last fully evaluated residual and the latest candidate.

## Examples

### Basic examples

```python
r=find_root((x-1)**4,x,2,max_iterations=3); r.converged,r.reason,r.accuracy_digits
```
```text
= (False, 'iteration_limit', None)
```

## Errors

- `E_DOMAIN`: unsupported precision/domain/backend or nonconvergent script FindRoot

## Algorithms and credits

See the [Stage 5 contract, backend inventory and measured comparison](../development/physics-stage5-report.md). Optional runtime dependencies: mpmath>=1.3; SciPy for machine bracket roots, NumPy for machine systems of dimension >=3. No additional numerical imports happen until use.

## Related functions

[`find_root`](find_root.md) · [`numeric_function`](numeric_function.md) · [`interpolation`](interpolation.md) · [`evaluate`](evaluate.md)

## Guides

[Numerical functions, local roots and interpolation](guide-numeric-workflows.md)
