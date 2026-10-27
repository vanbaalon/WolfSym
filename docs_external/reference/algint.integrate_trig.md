# algint.integrate_trig

> `algint.integrate_trig(f, x, sample, interval=None)`  
> an antiderivative of an algebraic function of sin, cos (tan, …) of c·x.

*Module:* `wolfsymb.algint`

## Details

- The substitution with the shortest result; branches chosen at the sample; back-substitution with asin(sin x) → x on the interval. a + b sin x + c cos x under a root: the phase shift to a + R sin y.
- `interval`: only substitutions monotone on all of it. The antiderivative holds on the interval of monotonicity around the sample.

## Examples

### Basic examples

```python
integrate_trig(1/sqrt(1 - k**2*sin(x)**2), x, {x: Fraction(7, 10), k: Fraction(1, 2)})
```
```text
= ellipticF(x, k^2)
```

```python
integrate_trig(sin(x)**2/sqrt(1 - k**2*sin(x)**2), x, {x: Fraction(7, 10), k: Fraction(1, 2)})
```
```text
= ellipticF(x, k^2) / k^2 - ellipticE(x, k^2) / k^2
```

### Scope

```python
integrate_trig(1/sqrt(a + b*sin(x) + c*cos(x)), x, {a: 2, b: 1, c: 1, x: Fraction(-3, 4)})
```
```text
= -2 * ellipticF(asin(sqrt(2) * sqrt(1 - (b * sin(x) + c * cos(x)) / sqrt(b^2 + c^2)) / 2), 2 * sqrt(b^2 + c^2) / (a + sqrt(b^2 + c^2))) * sqrt(1 / ((b * cos(x) - c * sin(x))^2 * (a + sqrt(b^2 + c^2)))) * (b * cos(x) - c * sin(x))
```

### Options

```python
integrate_trig(1/sqrt(1 - k**2*sin(x)**2), x, {x: Fraction(7, 10), k: Fraction(1, 2)}, interval=(0, 1))
```
```text
= ellipticF(x, k^2)
```

## Options

| Option | Type | Default | Meaning |
|---|---|---|---|
| `interval` | (lo, hi) \| None | `None` | require a substitution valid on this whole interval of x |

## Related functions

[`algint.integrate_algebraic`](algint.integrate_algebraic.md) · [`integrate`](integrate.md)

## Guides

[Integration, summation and elliptic integrals](guide-integration.md)
