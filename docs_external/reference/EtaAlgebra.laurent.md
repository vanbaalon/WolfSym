# EtaAlgebra.laurent

> `E.laurent(f, n)`  
> the exact Laurent series of f at u = 0 through u^n; f is built from rational functions of u, eta(u + I m, ...), exp, log and integer powers.
>
> `E.laurent(f, n, reduce=False, max_weight=c)`  
> keeps MZVs unreduced, or drops terms of weight > c after every product.

*Module:* `wolfsymb`

## Details

- Each η factor is expanded only as deep as the poles of its co-factors require (see depth_plan); products, quotients, exp and log are truncated series operations in C++, products in parallel.
- Reduce early: unreduced products cannot cancel through MZV relations and grow quickly.
- An unsupported function of u raises an error; it is never ignored.

## Examples

### Basic examples

```python
E.laurent(eta(u, 2) * eta(u + I, 3), 1).coefficients()
```
```text
= [I * zeta(3), -pi^4 / 30, -1/6 * I * pi^2 * zeta(3) - 6 * I * zeta(5), 61 * pi^6 / 3780 + 2 * zeta(3)^2]
```

```python
E.laurent(1 / (1 + u * eta(u + I, 2)), 3).coefficients()
```
```text
= [1, pi^2 / 6, pi^4 / 36 + 2 * I * zeta(3), pi^6 / 216 - pi^4 / 30 + 2/3 * I * pi^2 * zeta(3)]
```

### Scope

```python
E.laurent(exp(u * eta(u + I, 3)), 3).coefficients()
```
```text
= [1, I * zeta(3), -pi^4 / 30 - zeta(3)^2 / 2, -1/30 * I * pi^4 * zeta(3) - 1/6 * I * zeta(3)^3 - 6 * I * zeta(5)]
```

```python
E.laurent(log(1 + u**2 * eta(u, 2)), 3).coefficients()
```
```text
= [log(2), 0, -pi^2 / 12, -I * zeta(3)]
```

### Options

```python
E.laurent(eta(u, 2) * eta(u + I, 3), 2, max_weight=6).coefficient(2)
```
```text
= 0
```

```python
E.laurent(eta(u, 2) * eta(u + I, 3, 2), 0, reduce=False).reduce().coefficients()
```
```text
= [11/2 * I * zeta(5) - 1/2 * I * pi^2 * zeta(3), 4 * zeta(3)^2 - pi^6 / 189, 1/4 * I * pi^4 * zeta(3) - 11/12 * I * pi^2 * zeta(5) - 18 * I * zeta(7)]
```

## Options

| Option | Type | Default | Meaning |
|---|---|---|---|
| `reduce` | bool | `True` |  |
| `max_weight` | int \| None | `None` |  |

## Related functions

[`EtaAlgebra.depth_plan`](EtaAlgebra.depth_plan.md) · [`EtaAlgebra.taylor`](EtaAlgebra.taylor.md) · [`eta.EtaSeries`](eta.EtaSeries.md)

## Guides

[η-functions, zeta values and polylogarithms](guide-eta-zeta.md)
