# find_maximum

> `find_maximum(objective, variables, initial, **options)`  
> Find a local maximum candidate with original-objective signs.

*Module:* `wolfsymb`

## Details

- Accepts the same symbolic/numerical objectives and options as find_minimum. Minimizes the negated objective and returns the original value, signed/reordered full tangent spectrum and negated multipliers. Classifications include strict_local_maximum, estimated_local_maximum and positive_tangent_curvature. It is a local search, with global_certified=False.
- The multiplier convention remains gradient(f)-A.T*lambda=0 with constraints c>=0. Active inequality multipliers for a maximum therefore have negative signs. Source error, finite-difference curvature uncertainty, weak constraints and unresolved zero modes are retained. Constraints must still be symbolic; MP supports boxes only.
- Converted FindMaximum uses the bounded FindMinimum starting/option subset. Python exposes MaximumResult; the script returns {value,rules} only after successful strict or estimated local classification.

## Examples

### Basic examples

```python
r=find_maximum(-(x-2)**2,x,0); float(r.value),r.stability.classification
```
```text
= (-0.0, 'strict_local_maximum')
```

```python
r=find_maximum(NumericFunction(lambda z:-(z-1)**2,domain=((0,2),)),x,0); r.converged,r.stability.classification
```
```text
= (True, 'estimated_local_maximum')
```

## Errors

- `E_UNSUPPORTED_DOMAIN`: unsupported expression, domain, constraint or precision
- `E_NUMERICAL_PRECISION`: converted local minimization did not meet independent checks

## Algorithms and credits

FLINT QQbar supplies exact algebraic roots and comparisons. Local machine optimization uses Dieter Kraft’s SLSQP through SciPy; quadratic solves use Cholesky, and the bounded multiprecision path uses mpmath projected damped Newton. See [Stage 9](../development/physics-stage9-report.md) and [credits](../development/numerical-methods-credits.md).

## Related functions

[`reduce_real`](reduce_real.md) · [`find_instance`](find_instance.md) · [`find_minimum`](find_minimum.md) · [`multistart_minimum`](multistart_minimum.md) · [`classify_extremum`](classify_extremum.md)

## Guides

[Admissibility and local optimization](guide-constraints-optimization.md)
