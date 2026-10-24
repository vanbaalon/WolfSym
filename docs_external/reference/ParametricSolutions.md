# ParametricSolutions

> `S.exact()`  
> the generic solutions as dicts unknown → value (free unknowns map to themselves).
>
> `S.parameters, S.free`  
> the symbols the solutions depend on, and the free unknowns among them.
>
> `S.conditions`  
> polynomials in the parameters that must not vanish (denominators, leading coefficients).
>
> `S.at(values)`  
> the exact `Solutions` of the system at {parameter: number}.
>
> `len(S), S.dimension`  
> the number of generic solutions, and the dimension of the solution set.

*Module:* `wolfsymb`

## Details

- Generic means: valid for all parameter values outside a proper algebraic subset. `conditions` lists the obvious part of that subset (necessary, not sufficient): at other special values the specialised system can still have fewer or more solutions; `at` solves it exactly.
- Iterating gives `exact()`; `components` holds, per irreducible factor f(T), the coefficients of f and each unknown as (h, c) with unknown = h(T)/c.

## Examples

### Basic examples

```python
S = solve([a*x**2 - 1], [x])
S.exact(), S.conditions
```
```text
= ([{x: -1 / sqrt(a)}, {x: 1 / sqrt(a)}], [a])
```

```python
S.at({a: 4}).exact()
```
```text
= [{x: 1/2}, {x: -1/2}]
```

### Scope

A circle: y is free:


```python
solve([x**2 + y**2 - 1], [x, y]).exact()
```
```text
= [{x: -sqrt(1 - y^2), y: y}, {x: sqrt(1 - y^2), y: y}]
```

## Related functions

[`solve`](solve.md) · [`AlgebraicFunction`](AlgebraicFunction.md) · [`Solutions`](Solutions.md)

## Guides

[Polynomials, rational functions, linear systems and code generation](guide-polynomials.md)
