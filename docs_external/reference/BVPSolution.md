# BVPSolution

> `BVPSolution`  
> The result of solve_bvp; obtain it from a solve rather than constructing it directly.

*Module:* `wolfsymb`

## Details

- sol(x) returns a NumericArray for one point; sol.sample(points,derivative=0|1) returns a machine array, state-by-point. No extrapolation or precision promotion is permitted.
- mesh and values return detached copies. parameters is a NumericArray. A failure has converged=False and a reason; has_candidate distinguishes a returned approximation from an interrupted solve with no retained candidate.
- boundary_residual, max_rms_residual, max_scaled_defect and defect_samples report the independent checks. callback_counts separates batched calls and sampled RHS points. branch_label is user metadata, not a proof. certified is always False.

## Examples

### Basic examples

```python
isinstance(sol, BVPSolution), sol.has_candidate
```
```text
= (True, True)
```

```python
sol.sample(0.5, derivative=1).shape
```
```text
= (2,)
```

## Options

| Option | Type | Default | Meaning |
|---|---|---|---|
| `branch_label` | Union | `None` |  |
| `working_digits` | int | `15` |  |
| `certified` | bool | `False` |  |
| `method` | str | `'scipy fourth-order collocation'` |  |
| `_mesh` | object | `None` |  |
| `_values` | object | `None` |  |
| `_spline` | object | `None` |  |

## Algorithms and credits

Uses the installed SciPy fourth-order solve_bvp collocation solver and cubic spline, with validation, limits and independent sampled residual checks added here. See [SciPy documentation](https://docs.scipy.org/doc/scipy/reference/generated/scipy.integrate.solve_bvp.html), Kierzenka–Shampine (2001), Shampine–Muir–Xu (2006), and Ascher–Mattheij–Russell (1995). No upstream source is copied. [N4a report](../development/physics-n4a-collocation.md).

## Related functions

[`solve_bvp`](solve_bvp.md)

## Guides

[Boundary-value collocation](guide-numeric-bvp.md)
