# BVPBranch

> `BVPBranch`  
> The bounded result of continue_bvp; obtain it from a trace.

*Module:* `wolfsymb`

## Details

- points and attempts are tuples of frozen records. Each contained BVPSolution is independently owned but remains mutable; changing it changes that result. Seed inputs are not shared.
- completed, reason and requested_steps distinguish completion from callback_limit, storage_limit, minimum_step, retry_limit or degenerate_secant. A very early callback limit may return no points. Seeds failing residual checks raise NumericalPrecisionError.
- callback_calls counts user callback batches; stored_array_bytes sums retained numerical arrays. turning_intervals stores inclusive point-index pairs around sampled parameter-direction changes. A branch_id is a trace label, not a uniqueness proof.

## Examples

### Basic examples

```python
isinstance(branch,BVPBranch), branch.reason
```
```text
= (True, 'completed')
```

```python
branch.callback_calls > 0, branch.stored_array_bytes > 0
```
```text
= (True, True)
```

## Options

| Option | Type | Default | Meaning |
|---|---|---|---|
| `certified` | bool | `False` |  |

## Algorithms and credits

Authored secant pseudo-arclength construction following Keller, Lectures on Numerical Methods in Bifurcation Problems (1988), with norm and step-control design informed by [Romain Veltz and BifurcationKit contributors](https://bifurcationkit.github.io/BifurcationKitDocs.jl/dev/PALC/). SciPy supplies collocation through solve_bvp. No BifurcationKit/AUTO code or runtime dependency is included. [Delivery report and evidence](../development/physics-n4b-continuation.md).

## Related functions

[`continue_bvp`](continue_bvp.md) · [`BVPBranchPoint`](BVPBranchPoint.md) · [`BVPContinuationAttempt`](BVPContinuationAttempt.md)

## Guides

[Boundary-value continuation](guide-numeric-continuation.md)
