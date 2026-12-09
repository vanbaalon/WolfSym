# eta.EtaSeries

> `s * t, s + t, s - t, s / t, s ** k`  
> truncated arithmetic of exact Laurent series in u with MZV coefficients.
>
> `s.inv(), s.log(), s.exp(), s.reduce(), s.weight_filter(c), s.truncate(e), s.times_power(k)`  
> inverse, log, exp, reduction to the Data Mine basis, weight filter, truncation, multiplication by u^k.
>
> `s.valuation, s.end, s.coefficients(), s.coefficient(k), s.check(w, m)`  
> the known range, the coefficients, and the exactness self-check against Arb.

*Module:* `wolfsymb.eta`

## Details

- Coefficients are polynomials over Q(i) in MZVs, γ_E and other u-free atoms, held in C++; the series is exact modulo u^end.
- check(w, m) compares with a Cauchy integral of η_w(u + i m) evaluated with Arb: about 10^-digits when exact.

## Examples

### Basic examples

```python
s = E.taylor([2], 0, 3)
(s * s).coefficients()
```
```text
= [1, 0, -pi^2 / 3, -4 * I * zeta(3), 17 * pi^4 / 180, 2/3 * I * pi^2 * zeta(3) + 8 * I * zeta(5)]
```

```python
E.taylor([3, 2], 1, 3).check([3, 2], 1)
```
```text
= 9.403893959253497e-40
```

### Options

```python
from wolfsymb.eta import EtaSeries
# products of a series made with max_weight drop terms above it
s = EtaSeries(E.taylor([3], 1, 4)._p, max_weight=5)
(s * s).coefficients()
```
```text
= [0, 0, 0, 0, 0]
```

## Options

| Option | Type | Default | Meaning |
|---|---|---|---|
| `max_weight` | int | `-1` |  |

## Related functions

[`EtaAlgebra.taylor`](EtaAlgebra.taylor.md) · [`EtaAlgebra.laurent`](EtaAlgebra.laurent.md)

## Guides

[η-functions, zeta values and polylogarithms](guide-eta-zeta.md)
