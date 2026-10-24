# AlgebraicNumber

> `a.n(digits=30)`  
> a certified ball for the value.
>
> `a.minimal_polynomial(x)`  
> its minimal polynomial over Q.
>
> `a.to_mathematica()`  
> the value written with Mathematica's `Root`.

*Module:* `wolfsymb`

## Details

- The value h(θ), θ the root number `index` (0-based) of the irreducible polynomial f: real roots in increasing order, then complex roots by real part, conjugates together with the negative imaginary part first (Mathematica's `Root` order).

## Examples

### Basic examples

```python
a = solve([x**3 - x - 1, y - x**2], [x, y])[0][x]
a
```
```text
= AlgebraicNumber(theta^2 - theta, theta = root 0 of theta^3 - 2 * theta^2 + theta - 1)
```

```python
a.n(20), a.minimal_polynomial(t)
```
```text
= (Ball(real='1.3247179572447460260', imag='0', radius=2.6534067356591678e-34, _re=1.324717957244746, _im=0.0, certified=True), t^3 - t - 1)
```

## Related functions

[`solve`](solve.md) · [`Solutions`](Solutions.md)

## Guides

[Polynomials, rational functions, linear systems and code generation](guide-polynomials.md)
