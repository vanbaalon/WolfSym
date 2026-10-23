# EtaAlgebra.small_u

> `E.small_u(f, order=n)`  
> the Laurent series at u = 0 through u^n, with zeta values reduced to the Data Mine basis.
>
> `E.small_u(f, order=n, at=a, reduce=False, even_basis="zeta")`  
> expands at a, keeps raw MZVs, or writes ζ(2) instead of π²/6.

*Module:* `wolfsymb`

## Details

- Near a lattice point, η_w(u) = Z_w η_w(u + i) + Z_{w'} u^(−|s_k|) η_{w'}(u + i); the regular parts have Taylor coefficients in MZVs (Euler sums for twisted words).

## Examples

### Basic examples

```python
E.small_u(eta(u, 2), order=1)
```
```text
= 1 / u^2 - pi^2 / 6 + -2 * I * u * zeta(3) + O(u^2)
```

```python
E.small_u(eta(u, 3, 2), order=1)
```
```text
= I * zeta(3) / u^2 - pi^4 / (30 * u) + (-1/2 * I * pi^2 * zeta(3) - 1/2 * I * zeta(5)) + u * (pi^6 / 189 + 4 * zeta(3)^2) + O(u^2)
```

### Scope

```python
E.small_u(eta(u, -2, 1), order=1)
```
```text
= pi^2 / (12 * u) + 13/8 * I * zeta(3) - 47 * pi^4 * u / 1440 + O(u^2)
```

### Options

```python
E.small_u(eta(u, 2), order=1, even_basis='zeta')
```
```text
= 1 / u^2 - zeta(2) + -2 * I * u * zeta(3) + O(u^2)
```

```python
E.small_u(eta(u, 3, 2), order=0, reduce=False)
```
```text
= I * zeta(3) / u^2 - 3 * zeta(4) / u + (-I * zeta(3, 2) - 6 * I * zeta(5)) + O(u)
```

```python
E.small_u(eta(u, 2), order=1, at=-I)
```
```text
= 1 / (u + I)^2 + (-(pi^2) / 6 - 1) + (u + I) * (2 * I - 2 * I * zeta(3)) + O((u + I)^2)
```

## Related functions

[`EtaAlgebra.large_u`](EtaAlgebra.large_u.md) · [`zeta_reduce`](zeta_reduce.md) · [`series`](series.md)

## Guides

[η-functions, zeta values and polylogarithms](guide-eta-zeta.md)
