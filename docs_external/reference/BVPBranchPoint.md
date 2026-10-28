# BVPBranchPoint

> `BVPBranchPoint`  
> One accepted solution in an ordered continuation trace.

*Module:* `wolfsymb`

## Details

- index and parameter identify the point within its branch. solution is the physical-state BVPSolution, with the auxiliary integral removed. Parameter values are always available on the point; initial seeds can have empty solution.parameters.
- arclength is cumulative weighted chord length, not an exact curve-length integral. step_size is the requested hyperplane step. correction_norm and arc_residual are zero for the seeds. tangent_parameter is the normalized incoming secant component, or None at the first seed.
- Corrected solutions retain conservative residual bounds from the augmented solve, including the integral state. These diagnostics do not certify physical solution error.

## Examples

### Basic examples

```python
branch.points[-1].index, branch.points[-1].solution.sample([0.,1.]).shape
```
```text
= (4, (1, 2))
```

## Algorithms and credits

Authored secant pseudo-arclength construction following Keller, Lectures on Numerical Methods in Bifurcation Problems (1988), with norm and step-control design informed by [Romain Veltz and BifurcationKit contributors](https://bifurcationkit.github.io/BifurcationKitDocs.jl/dev/PALC/). SciPy supplies collocation through solve_bvp. No BifurcationKit/AUTO code or runtime dependency is included. [Delivery report and evidence](../development/physics-n4b-continuation.md).

## Related functions

[`BVPBranch`](BVPBranch.md) · [`BVPSolution`](BVPSolution.md)

## Guides

[Boundary-value continuation](guide-numeric-continuation.md)
