# power_recurrence

> `power_recurrence(eq, y(x))`  
> {j: c_j(m)} with L[x^m] = Σ_j c_j(m) x^(m+j) for the linear operator L of the equation.

*Module:* `wolfsymb`

## Details

- For a linear ODE with Laurent-polynomial coefficients. For y = Σ a_k x^(k+s), the lowest shift gives the indicial equation c_jmin(s) = 0, and two shifts give a two-term recurrence for the coefficients (the Frobenius method); a recurrence that must terminate gives quantisation conditions.

## Examples

### Basic examples

```python
# Hermite's equation: c_(k+2)/c_k = 2(k - n)/((k+1)(k+2))
power_recurrence(diff(y(x), x, 2) - 2*x*diff(y(x), x) + 2*k*y(x), y(x))
```
```text
= {-2: m * (m - 1), 0: 2 * (k - m)}
```

### Options

```python
power_recurrence(diff(y(x), x, 2) + y(x), y(x), m=k)
```
```text
= {-2: k * (k - 1), 0: 1}
```

### Applications

```python
# Bessel's equation of order k: indicial equation m^2 = k^2
power_recurrence(x**2*diff(y(x), x, 2) + x*diff(y(x), x) + (x**2 - k**2)*y(x), y(x))
```
```text
= {0: -(k - m) * (k + m), 2: 1}
```

### Scripts

```ws
powerRecurrence(diff[x, x](y(x)) - 2 x diff[x](y(x)) + 2 k y(x), y(x))
```
```text
{-2: m * (m - 1), 0: 2 * (k - m)}
```

## Options

| Option | Type | Default | Meaning |
|---|---|---|---|
| `m` |  | `None` | Symbol standing for the exponent in the returned coefficients c_j(m); None (default) creates the symbol m. |

## Related functions

[`dsolve`](dsolve.md) · [`series`](series.md)

## Guides

[Integration, differential equations and variational calculus](guide-derivations.md)
