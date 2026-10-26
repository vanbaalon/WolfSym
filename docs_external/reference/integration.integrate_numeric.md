# integration.integrate_numeric

> `integration.integrate_numeric(f, x, a, b, digits=30)`  
> the definite integral as a `Ball`, certified by Arb where possible.

*Module:* `wolfsymb.integration`

## Details

- Arb's `acb_calc_integrate` in analytic mode (branch cuts checked), after substitutions that remove endpoint singularities ((x − a)^(−p/q) by s^q) and splitting at kinks and jumps (abs, floor, piecewise, min, max); infinite intervals by x = a + (1 − s²)/s², exponential decay by exp-sinh.
- `.certified` is False for a double-exponential estimate (error from successive levels).
- Also `integrate(f, x, a, b, backend="arb")`.

## Examples

### Basic examples

```python
integrate_numeric(1/sqrt(1 - x**4), x, 0, 1, 25)
```
```text
= 1.311028777146059905232420
```

```python
integrate_numeric(besselK(0, x), x, 0, oo, 20)
```
```text
= 1.5707963267948966192
```

### Scope

```python
integrate_numeric(abs(x - Fraction(1, 3)), x, 0, 1, 20)
```
```text
= 0.27777777777777777778
```

```python
integrate_numeric(((x - 2)*(x - 1))**Fraction(-3, 4), x, 2, 3, 20)
```
```text
= 3.5823226762223646784
```

### Options

```python
integrate_numeric(x**2, x, 0, 1, digits=15)
```
```text
= 0.333333333333333
```

## Options

| Option | Type | Default | Meaning |
|---|---|---|---|
| `digits` | int | `30` | correct significant digits of numerical results |

## Related functions

[`integrate`](integrate.md) · [`evaluate`](evaluate.md)

## Guides

[Integration, summation and elliptic integrals](guide-integration.md)
