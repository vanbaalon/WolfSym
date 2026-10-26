# hypergeom.pfq_derivative_node

> `hypergeom.pfq_derivative_node(mu, nu, a_list, b_list, z)`  
> ∂^μ1/∂a1^μ1 ⋯ ∂^νq/∂bq^νq pFq(a; b; z) as the derivative node hypergeometricPFQDerivative (the fixed heads' derivative heads for 0F1, 1F1, 2F1).
>
> `hypergeom.derivative_target(e)`  
> (a list, b list, z, mu orders, nu orders, z order) of a parameter-derivative node, or None.

*Module:* `wolfsymb.hypergeom`

## Details

- Layout hypergeometricPFQDerivative(p, q, μ1..μp, ν1..νq, a1..ap, b1..bq, z) (version 1 of the head). Values: Arb's parameter power series inside the disk (or p ≤ q); for q+1Fq with |z| ≥ 1 the planner's parameter_derivative route (path transport of the derivative's annihilator, one parameter at a time).
- Mathematica round trip: to_mathematica prints Derivative[{μ..}, {ν..}, 0][HypergeometricPFQ][{a..}, {b..}, z]; from_mathematica reads it back (a z-order k > 0 becomes diff(node, z, k)).

## Examples

### Basic examples

```python
D = pfq_derivative_node([1, 0, 0], [0, 0], [a, R(1, 2), R(1, 4)], [R(3, 2), R(7, 4)], z)
D
```
```text
= hypergeometricPFQDerivative(3, 2, 1, 0, 0, 0, 0, a, 1/2, 1/4, 3/2, 7/4, z)
```

```python
to_mathematica(D)
```
```text
= Derivative[{1, 0, 0}, {0, 0}, 0][HypergeometricPFQ][{a, 1/2, 1/4}, {3/2, 7/4}, z]
```

```python
from_mathematica(to_mathematica(D)) == D
```
```text
= True
```

### Scope

```python
hyper_eval(pfq_derivative_node([1, 0, 0], [0, 0], [R(1, 3), R(1, 2), R(1, 4)], [R(3, 2), R(7, 4)], 2), digits=20).method
```
```text
= parameter_derivative
```

```python
from wolfsymb.hypergeom import derivative_target
derivative_target(diff(hypergeometric2F1(a, R(1, 2), R(3, 4), z), a))
```
```text
= ([a, 1/2], [3/4], z, [1, 0], [0], 0)
```

### Scripts

```ws
hypergeometricPFQDerivative({1, 0, 0}, {0, 0}, {a, 1/2, 1/4}, {3/2, 7/4}, z)
```
```text
hypergeometricPFQDerivative(3, 2, 1, 0, 0, 0, 0, a, 1/2, 1/4, 3/2, 7/4, z)
```

## Related functions

[`hypergeom.hyper_parameter_derivative`](hypergeom.hyper_parameter_derivative.md) · [`hyper_eval`](hyper_eval.md)

## Guides

[Hypergeometric functions](guide-hypergeometric.md)
