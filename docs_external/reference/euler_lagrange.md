# euler_lagrange

> `euler_lagrange(L, u(x))`  
> the Euler-Lagrange expression E_u = Σ (−D)^α ∂L/∂u_α (the field equation is E_u = 0).
>
> `euler_lagrange(L, [u(x, y), v(x, y)])`  
> a list, one per field (several independent variables are allowed).

*Module:* `wolfsymb`

## Details

- Every derivative of the field occurring in L is a jet variable; total derivatives are taken with the chain rule. Used for reduced actions (Weyl's method), geodesics and field theories.

## Examples

### Basic examples

```python
euler_lagrange(diff(y(t), t)**2/2 - k*y(t)**2/2, y(t))
```
```text
= -k * y(t) - diff[t, t](y(t))
```

### Applications

```python
# geodesics of the flat plane in polar coordinates
R, P = function('R', 1), function('P', 1)
euler_lagrange(diff(R(t), t)**2 + R(t)**2*diff(P(t), t)**2, [R(t), P(t)])
```
```text
= [2 * diff[t](P(t))^2 * R(t) - 2 * diff[t, t](R(t)), -4 * diff[t](P(t)) * R(t) * diff[t](R(t)) - 2 * diff[t, t](P(t)) * R(t)^2]
```

## Options

| Option | Type | Default | Meaning |
|---|---|---|---|
| `variables` |  | `None` | ``variables`` defaults to the arguments of the first function. |

## Related functions

[`substitute_function`](substitute_function.md) · [`dsolve`](dsolve.md)

## Guides

[Integration, differential equations and variational calculus](guide-derivations.md)
