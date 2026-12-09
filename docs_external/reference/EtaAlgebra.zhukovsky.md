# EtaAlgebra.zhukovsky

> `E.zhukovsky([f0, f1, ...], K)`  
> the series in w of [h^k] Σ_r h^r f_r(w + h/w) for k = 0..K, from the series f_r(w).

*Module:* `wolfsymb`

## Details

- [h^k w^m] = Σ_l binomial(m + 2l, l) [w^(m+2l)] f_(k−l), generalised binomials for negative powers; exact where every contributing f_r is known.

## Examples

### Basic examples

```python
g = E.zhukovsky([E.from_coefficients(2, [1, 0, 0, 0, 0]), E.from_coefficients(0, [0] * 7)], 1)
g[1].coefficient(0)
```
```text
= 2
```

### Options

```python
f = [E.taylor([3], 1, 6), E.taylor([2], 1, 6)]
[g.coefficients() for g in E.zhukovsky(f, 1, max_weight=4)]
```
```text
= [[I * zeta(3), -pi^4 / 30, 0, 0, 0, 0, 0], [0, -pi^4 / 30, -pi^2 / 6, -2 * I * zeta(3), pi^4 / 30, 0, 0]]
```

## Options

| Option | Type | Default | Meaning |
|---|---|---|---|
| `max_weight` | int \| None | `None` |  |

## Related functions

[`EtaAlgebra.from_coefficients`](EtaAlgebra.from_coefficients.md)

## Guides

[η-functions, zeta values and polylogarithms](guide-eta-zeta.md)
