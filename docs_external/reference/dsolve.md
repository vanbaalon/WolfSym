# dsolve

> `dsolve(eq, y(x))`  
> the general solution of an ordinary differential equation (eq is an expression = 0 or a pair (lhs, rhs)).

*Module:* `wolfsymb`

## Details

- First order: y' = G(x) (integration), linear (integrating factor), separable; the implicit relation is solved for y when it is polynomial in y (factors of degree ≤ 2), a power of a function of y, or a combination of logarithms (the constant becomes multiplicative).
- Second order: y missing (a first-order equation for y'), linear with constant coefficients or of Euler-Cauchy type (complex roots give real cos/sin forms, double roots x or log x factors), with a right-hand side by variation of parameters.
- Integration constants are C1, C2, … (names already in the equation are skipped). Several branches are returned as a list. Each solution is substituted into the equation and checked.

## Examples

### Basic examples

```python
dsolve(diff(y(x), x) - y(x), y(x))
```
```text
= C1 * exp(x)
```

```python
dsolve(diff(y(x), x, 2) + k**2*y(x), y(x))
```
```text
= C1 * cos(k * x) + C2 * sin(k * x)
```

### Scope

```python
# Schwarzschild's G_tt = 0 is separable:
dsolve(diff(y(r), r) - y(r)*(1 - y(r))/r, y(r))
```
```text
= -r / (C1 - r)
```

```python
dsolve(x**2*diff(y(x), x, 2) + x*diff(y(x), x) + y(x), y(x))
```
```text
= C1 * cos(log(x)) + C2 * sin(log(x))
```

```python
# resonance: the particular solution grows like x sin(x)
dsolve(diff(y(x), x, 2) + y(x) - cos(x), y(x))
```
```text
= C1 * cos(x) + C2 * sin(x) + x * sin(x) / 2 + cos(x) / 4
```

```python
dsolve(diff(y(t), t) - sqrt(k/y(t)), y(t))
```
```text
= 2^(1/3) * 3^(2/3) * k * ((C1 + t) / k)^(2/3) / 2
```

### Scripts

```ws
dsolve(diff[x](y(x)) - y(x), y(x))
dsolve(diff[x, x](y(x)) + y(x), y(x))
```
```text
C1 * exp(x)
C1 * cos(x) + C2 * sin(x)
```

## Related functions

[`integrate`](integrate.md) · [`power_recurrence`](power_recurrence.md) · [`substitute_function`](substitute_function.md)

## Guides

[Integration, differential equations and variational calculus](guide-derivations.md)
