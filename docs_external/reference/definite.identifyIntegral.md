# definite.identifyIntegral

> `definite.identifyIntegral(f, x, a, b, digits=50, check_digits=80)`  
> a closed form of a parameter-free definite integral found by an integer relation, or None.

*Module:* `wolfsymb.definite`

## Details

- The integral is computed by `integration.integrate_numeric` to check_digits + 20 digits; PSLQ looks at `digits` digits for an integer relation with one of eight bases built from 1, π, π², …, log 2, ζ(3), ζ(5), Catalan's G, γ, log π, √2, √3, log(1 + √2), log 3, Γ(1/4)²/√π; a candidate is returned only when it agrees with the integral to check_digits digits.
- `integrate` uses it as the last resort for parameter-free integrals and then emits the message W_IDENTIFIED (trust "identified (numerical)"): the value is a candidate, not a theorem.

## Examples

### Basic examples

```python
identifyIntegral(log(sin(x)), x, 0, pi/2)
```
```text
= -pi * log(2) / 2
```

```python
identifyIntegral(exp(-x)*log(x), x, 0, oo)
```
```text
= -EulerGamma
```

### Options

```python
identifyIntegral(log(sin(x)), x, 0, pi/2, digits=50, check_digits=80)
```
```text
= -pi * log(2) / 2
```

### Possible issues

```python
# through integrate the result carries the message W_IDENTIFIED
from wolfsymb import messages
with messages.collect() as got:
    v = integrate(log(sin(x)), x, 0, pi/2)
v, [m.code for m in got]
```
```text
= (-pi * log(2) / 2, ['W_IDENTIFIED'])
```

## Options

| Option | Type | Default | Meaning |
|---|---|---|---|
| `digits` | int | `50` | digits at which the integer relation is searched (default 50) |
| `check_digits` | int | `80` | digits to which the candidate must agree with the integral (default 80) |

## Related functions

[`integrate`](integrate.md) · [`relations.identify`](relations.identify.md) · [`relations.find_integer_relation`](relations.find_integer_relation.md) · [`definite.lastMethod`](definite.lastMethod.md)

## Guides

[Integration, summation and elliptic integrals](guide-integration.md)
