# AlgebraicFunction

> `v.at(values)`  
> the deg f values at {parameter: number}: exact expressions or AlgebraicNumber.
>
> `v.f, v.h, v.index`  
> coefficients of f over Q[parameters] (in θ, low to high), of h, and the root number.

*Module:* `wolfsymb`

## Details

- The value h(θ), θ a root of the irreducible f over Q(parameters): one of the deg f conjugate solutions of a parametric system. The `index` only distinguishes the conjugates; after `at` the roots are numbered as in `AlgebraicNumber`.

## Examples

### Basic examples

```python
v = solve([x**3 - a*x + b, y - x**2], [x, y])[0][y]
v
```
```text
= AlgebraicFunction(theta^2, theta = root 0 of theta^3 - a * theta + b)
```

```python
v.at({a: 3, b: 1})
```
```text
= [AlgebraicNumber(theta^2, theta = root 0 of theta^3 - 3 * theta + 1), AlgebraicNumber(theta^2, theta = root 1 of theta^3 - 3 * theta + 1), AlgebraicNumber(theta^2, theta = root 2 of theta^3 - 3 * theta + 1)]
```

## Related functions

[`ParametricSolutions`](ParametricSolutions.md) · [`AlgebraicNumber`](AlgebraicNumber.md)

## Guides

[Polynomials, rational functions, linear systems and code generation](guide-polynomials.md)
