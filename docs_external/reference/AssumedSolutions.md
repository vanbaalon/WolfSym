# AssumedSolutions

> `solve(equations, unknowns, assumptions=conditions)`  
> returns exact candidates and aligned residual conditions.
>
> `result.exact()`  
> the candidate dictionaries; result.conditions[k] applies to candidate k.

*Module:* `wolfsymb`

## Details

- Proved-false candidates are removed; an unknown admissibility condition remains explicit. len(result) counts candidates, not proved admissible solutions.
- This wrapper does not delegate numeric, spectral or multiplicity methods to an unfiltered result. Without scoped facts the original Solutions/ParametricSolutions API is unchanged.
- Conditions include retained input denominators and generic polynomial-solver exclusions. An assumption forcing an excluded or nongeneric locus is rejected: specialize the equations or use the original solver's cases().

## Examples

### Basic examples

```python
r = solve([x*x], [x], assumptions='x>=0')
r.exact(), r.conditions
```
```text
= ([{x: 0}], ((),))
```

```python
r = solve([x-y], [x], assumptions='x>0')
r.exact(), r.conditions
```
```text
= ([{x: y}], ((0 < y,),))
```

## Related functions

[`solve`](solve.md) · [`Assumptions`](Assumptions.md)

## Guides

[Assumptions and conditional calculation](guide-assumptions.md)
