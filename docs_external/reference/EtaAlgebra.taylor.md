# EtaAlgebra.taylor

> `E.taylor(w, m, n)`  
> η_w(u + i m) at u = 0 through u^n as an exact EtaSeries, for any integer m (poles included for m ≤ 0).
>
> `E.taylor(w, m, n, reduce=False, max_weight=c)`  
> keeps unreduced MZVs, or drops terms of MZV weight > c.

*Module:* `wolfsymb`

## Details

- Computed in C++ from the shift relation and the lattice values η_w(i m): no generic series expansion. The coefficient of u^n of η_w(u + i) is homogeneous of MZV weight |w| + n.
- Reduced series are cached per algebra, so repeated requests are free.

## Examples

### Basic examples

```python
E.taylor([3, 2], 1, 2).coefficients()
```
```text
= [11/2 * I * zeta(5) - 1/2 * I * pi^2 * zeta(3), 4 * zeta(3)^2 - pi^6 / 189, 1/6 * I * pi^4 * zeta(3) - 18 * I * zeta(7)]
```

```python
s = E.taylor([2], 0, 2)
(s.valuation, s.coefficients())
```
```text
= (-2, [1, 0, -pi^2 / 6, -2 * I * zeta(3), pi^4 / 30])
```

### Options

```python
E.taylor([3, 2], 1, 2, reduce=False).coefficients()
```
```text
= [-I * zeta(3, 2), 2 * zeta(3, 3) + 3 * zeta(4, 2), 3 * I * zeta(3, 4) + 6 * I * zeta(4, 3) + 6 * I * zeta(5, 2)]
```

```python
E.taylor([3], 1, 4, max_weight=5).coefficients()
```
```text
= [I * zeta(3), -pi^4 / 30, -6 * I * zeta(5), 0, 0]
```

## Options

| Option | Type | Default | Meaning |
|---|---|---|---|
| `reduce` | bool | `True` |  |
| `max_weight` | int \| None | `None` |  |

## Related functions

[`EtaAlgebra.laurent`](EtaAlgebra.laurent.md) · [`EtaAlgebra.small_u`](EtaAlgebra.small_u.md) · [`eta.EtaSeries`](eta.EtaSeries.md)

## Guides

[η-functions, zeta values and polylogarithms](guide-eta-zeta.md)
