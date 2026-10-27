# gegenbauer_c

> `gegenbauer_c(n,lam,x=None)`  
> Gegenbauer C_n^lambda(x), or the renormalized two-argument form.

*Module:* `wolfsymb`

## Details

- Three arguments: integer degree 0..256, C_0=1 and C_1=2*lambda*x. Two arguments: 2*T_n(x)/n, degree 1..256. The two-argument degree-zero pole raises a typed error.

## Examples

### Basic examples

```ws
gegenbauerC(3,3/4,x)
```
```text
77 * x^3 / 16 - 21 * x / 8
```

```python
gegenbauer_c(3,rational(3,4),x)
```
```text
= 77 * x^3 / 16 - 21 * x / 8
```

```python
gegenbauer_c(2,x)
```
```text
= 2 * x^2 - 1
```

## Options

| Option | Type | Default | Meaning |
|---|---|---|---|
| `x` |  | `None` |  |

## Errors

- `E_DOMAIN`: outside the documented domain or degree/index bounds

## Algorithms and credits

Native Arb/FLINT evaluation. Operation support and benchmark evidence: [Stage 4 report](../development/physics-stage4-report.md).

## Related functions

[`evaluate`](evaluate.md) · [`series`](series.md) · [`diff`](diff.md) · [`function_expand`](function_expand.md)

## Guides

[Physics special functions](guide-physics-special-functions.md)
