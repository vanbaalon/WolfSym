# special_values

> `special_values(expr, report=False)`  
> expr with every subexpression of known special value replaced by its exact value.

*Module:* `wolfsymb`

## Details

- Bottom-up, repeated on the produced values (Li₃(−1) → −3/4 ζ(3); ζ(4) → π⁴/90). Arguments that match no rule are left alone: ζ(3), Li₂(x), sin(π/7), besselJ(1/3, x).
- `report=True` returns `{"value", "applied"}` where `applied` lists `(old, new, source)` with the reference of each rule used. `simplify` applies `special_values` first when the expression contains a head with registered values; it is not an L0 rule and not part of `functionExpand`.
- Registry: `wolfsymb.specialvalues.register(head, matcher, value_fn, condition=None, source=..., samples=...)` adds a rule (see the module docstring); `rules()` lists them with their sources.

## Examples

### Basic examples

```python
special_values(zeta(2) + zeta(-1))
```
```text
= pi^2 / 6 - 1/12
```

```python
special_values(polyLog(2, Fraction(1, 2)))
```
```text
= pi^2 / 12 - log(2)^2 / 2
```

```python
special_values(besselJ(Fraction(3, 2), x))
```
```text
= sqrt(2) * (sin(x) / x - cos(x)) / (sqrt(pi) * sqrt(x))
```

```python
special_values(gamma(Fraction(1, 3))*gamma(Fraction(2, 3)))
```
```text
= 2 * sqrt(3) * pi / 3
```

### Scope

```python
special_values(sin(pi/15))
```
```text
= -(sqrt(3) * sqrt(5) / 8 - sqrt(3) / 8 - sqrt(2 * sqrt(5) + 10) / 8)
```

```python
special_values(ellipticK(Fraction(1, 2)))
```
```text
= Gamma(1/4)^2 / (4 * sqrt(pi))
```

```python
special_values(besselK(Fraction(-5, 2), x))
```
```text
= sqrt(2) * sqrt(pi) * exp(-x) * (3 / x + 3 / x^2 + 1) / (2 * sqrt(x))
```

### Properties and relations

Unknown values stay:


```python
special_values(zeta(3) + besselJ(Fraction(1, 3), x))
```
```text
= besselJ(1/3, x) + zeta(3)
```

```python
special_values(polyLog(3, -1), report=True)['applied']
```
```text
= [(polyLog(3, -1), -3 * zeta(3) / 4, 'DLMF 25.12.1 and 25.2.3')]
```

### Scripts

```ws
specialValues(zeta(2) + besselJ(3/2, x))
```
```text
pi^2 / 6 + sqrt(2) * (sin(x) / x - cos(x)) / (sqrt(pi) * sqrt(x))
```

## Options

| Option | Type | Default | Meaning |
|---|---|---|---|
| `report` |  | `False` |  |

## Related functions

[`special_value`](special_value.md) · [`simplify`](simplify.md) · [`zeta`](zeta.md) · [`polyLog`](polyLog.md) · [`besselJ`](besselJ.md) · [`gamma`](gamma.md) · [`ellipticK`](ellipticK.md) · [`trig.exact_values`](trig.exact_values.md)

## Guides

[Special values](guide-special-values.md)
