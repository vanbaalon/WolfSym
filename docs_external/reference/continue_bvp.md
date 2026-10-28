# continue_bvp

> `continue_bvp(rhs, boundary, first, second, *, steps=40, step_size=.1, min_step=1e-4, max_step=.25, max_retries=8, tolerance=1e-6, max_nodes=1000, max_calls=100000, max_storage_bytes=16777216, state_scale=None, parameter_scale=1., state_weight=.5, correction_limit=.5, rhs_jacobian=None, boundary_jacobian=None, branch_id=None)`  
> Trace a one-parameter real machine BVP family using two converged seeds.

*Module:* `wolfsymb`

## Details

- Each seed is (scalar_parameter, BVPSolution). Both must be converged machine solutions on the same domain with the same physical state dimension. They are copied and checked against the supplied RHS and boundary conditions. Reverse their order to reverse direction. Two accepted branch points can seed another trace.
- rhs(x,y,p) returns (n,m); boundary(ya,yb,p) returns (n,). Here p is a scalar, unlike solve_bvp's parameter vector. RHS Jacobian returns (df_dy[n,n,m],df_dp[n,m]); boundary Jacobian returns (dB_dya[n,n],dB_dyb[n,n],dB_dp[n]). Missing Jacobians use finite differences. Additional free parameters are unsupported.
- The metric is state_weight/(n*(b-a))*integral(sum((dy/state_scale)**2)) + (1-state_weight)*(dp/parameter_scale)**2. A secant predictor and auxiliary integral state impose the arclength hyperplane. Separate four-point Gauss integration checks that constraint on the union of spline partitions.
- Accepted corrections pass solve_bvp residual checks, an absolute arclength residual <= tolerance, and a predictor-correction norm <= correction_limit*step_size. Rejections halve the step. Small successful corrections may increase it up to max_step; larger accepted corrections reduce it down to min_step.
- completed means all requested steps were accepted, not that the entire branch was found. Limit exits return only accepted points and diagnostic attempts; failed candidates are discarded. User callback errors and explicit abort requests propagate.
- max_calls counts user callback batches including seed audits and rejected attempts. max_storage_bytes bounds retained mesh/value/spline array bytes, not peak process memory. Temporary corrector data and a two-batch reference cache are bounded separately by max_nodes and the collocation array limits. At most 256 steps and 16 retries per step are permitted.
- branch_id identifies this ordered trace. turning_intervals bracket sampled changes in parameter direction and are not certified folds. No branch switching, exhaustive discovery, stability classification, bifurcation refinement, MP solve or live iteration controls are provided.

## Examples

### Basic examples

```python
branch.completed, len(branch.points), branch.branch_id
```
```text
= (True, 5, 'constant-family')
```

```python
round(branch.points[-1].parameter,8)
```
```text
= 0.48125
```

### Possible issues

```python
branch.certified, branch.turning_intervals
```
```text
= (False, ())
```

## Options

| Option | Type | Default | Meaning |
|---|---|---|---|
| `steps` |  | `40` | Number of new accepted points requested, 0..256; seeds are additional. |
| `step_size` |  | `0.1` | Initial positive arclength step in the scaled metric. |
| `min_step` |  | `0.0001` | Smallest allowed step; rejection below it ends the trace. |
| `max_step` |  | `0.25` | Largest allowed adaptive step. |
| `max_retries` |  | `8` | Maximum retries after a rejected correction at one branch point, 0..16. |
| `tolerance` |  | `1e-06` | Residual and arclength tolerance, at least 1e-12; not a solution-error bound. |
| `max_nodes` |  | `1000` | Per-corrector mesh cap, 2..10000, also subject to augmented Jacobian size limits. |
| `max_calls` |  | `100000` | Total user callback batch cap, 1..1000000. |
| `max_storage_bytes` |  | `16777216` | Retained numerical array byte cap, at most 64 MiB; seeds must fit. |
| `state_scale` |  | `None` | Positive scale vector of length n; defaults to ones. |
| `parameter_scale` |  | `1.0` | Positive scalar scale for the continuation parameter. |
| `state_weight` |  | `0.5` | Strictly between 0 and 1; weights state versus parameter in the metric. |
| `correction_limit` |  | `0.5` | Positive maximum correction/step ratio, at most 1; defaults to 0.5. |
| `rhs_jacobian` |  | `None` | Optional state and scalar-parameter derivatives of RHS. |
| `boundary_jacobian` |  | `None` | Optional endpoint and scalar-parameter derivatives of boundary equations. |
| `branch_id` |  | `None` | Trace identifier, 1..128 characters; defaults to a fresh UUID. |

## Returns

BVPBranch containing accepted BVPBranchPoint records, bounded attempt diagnostics and an explicit completion reason.

## Algorithms and credits

Authored secant pseudo-arclength construction following Keller, Lectures on Numerical Methods in Bifurcation Problems (1988), with norm and step-control design informed by [Romain Veltz and BifurcationKit contributors](https://bifurcationkit.github.io/BifurcationKitDocs.jl/dev/PALC/). SciPy supplies collocation through solve_bvp. No BifurcationKit/AUTO code or runtime dependency is included. [Delivery report and evidence](../development/physics-n4b-continuation.md).

## Related functions

[`BVPBranch`](BVPBranch.md) · [`solve_bvp`](solve_bvp.md) · [`BVPSolution`](BVPSolution.md)

## Guides

[Boundary-value continuation](guide-numeric-continuation.md)
