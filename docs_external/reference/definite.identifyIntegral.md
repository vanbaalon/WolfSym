# definite.identifyIntegral

> `definite.identifyIntegral(f, x, a, b, digits=50, check_digits=80)`  
> a closed form of a parameter-free definite integral found by an integer relation, or None.

*Module:* `wolfsymb.definite`

## Details

- The integral is computed by `integration.integrate_numeric` to check_digits + 20 digits; PSLQ looks at `digits` digits for an integer relation with one of eight bases built from 1, π, π², …, log 2, ζ(3), ζ(5), Catalan's G, γ, log π, √2, √3, log(1 + √2), log 3, Γ(1/4)²/√π; a candidate is returned only when it agrees with the integral to check_digits digits.
- `integrate` uses it as the last resort for parameter-free integrals and then emits the message W_IDENTIFIED (trust "identified (numerical)"): the value is a candidate, not a theorem.
- Logarithmic endpoint singularities (K(x²) at x = 1), where Arb does not converge, use mpmath's tanh-sinh at the working precision, repeated at 15 digits more: ∫₀¹ K(k²)/(1 + k) dk = π²/8 and ∫₀¹ K(k²)/(1 + k)² dk = (π² + 4)/16 come out this way. Constants of hyperlogarithms with letters that are roots of unity of order 3, 4, 6 are searched over graded bases of their level and certified to 160 digits, within 2.5 s (else the hyperlogarithm form is kept).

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

```python
identifyIntegral(ellipticK(x**2)/(1 + x), x, 0, 1)
```
```text
= pi^2 / 8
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
