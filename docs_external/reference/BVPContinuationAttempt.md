# BVPContinuationAttempt

> `BVPContinuationAttempt`  
> Compact diagnostic for an accepted or rejected corrector attempt.

*Module:* `wolfsymb`

## Details

- index is the proposed next point index; retries share it. step_size, accepted, reason, iterations, nodes, correction_norm and arc_residual describe the attempt without retaining a failed candidate.
- When interrupted before the backend returns, iterations/nodes are 0 and correction/arc metrics are None; these mean unavailable diagnostics, not evidence that no work occurred.

## Examples

### Basic examples

```python
branch.attempts[0].accepted, branch.attempts[0].reason
```
```text
= (True, 'accepted')
```

## Algorithms and credits

Authored secant pseudo-arclength construction following Keller, Lectures on Numerical Methods in Bifurcation Problems (1988), with norm and step-control design informed by [Romain Veltz and BifurcationKit contributors](https://bifurcationkit.github.io/BifurcationKitDocs.jl/dev/PALC/). SciPy supplies collocation through solve_bvp. No BifurcationKit/AUTO code or runtime dependency is included. [Delivery report and evidence](../development/physics-n4b-continuation.md).

## Related functions

[`BVPBranch`](BVPBranch.md)

## Guides

[Boundary-value continuation](guide-numeric-continuation.md)
