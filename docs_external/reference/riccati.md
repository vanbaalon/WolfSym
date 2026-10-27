# riccati

> `riccati(G, y, x, C, particular=None)`  
> the solutions of y' = G(x, y), G = q0 + q1 y + q2 y², as a list.

*Module:* `wolfsymb.odeclasses`

## Details

- Without `particular` the second-order linear equation u'' − (q1 + q2'/q2) u' + q2 q0 u = 0 is solved by the second-order solvers of `dsolve` (Kovacic's algorithm among them) and y = −(u1' + C u2')/(q2 (u1 + C u2)); with `particular` (checked to satisfy the equation) y = yp + 1/v with a linear v.
- `dsolve(y' − q0 − q1 y − q2 y², y)` reaches this through its first-order fallback, together with exact equations and integrating factors (μ(x), μ(y), μ(x + y), μ(x y), x^a y^b), Bernoulli equations of any exponent, homogeneous equations (implicit solutions F(x, y) = C1 as equations) and Clairaut's equation.

## Examples

### Basic examples

```python
y0 = symbol('y0')
riccati(y0**2 + 1, y0, x, symbol('C1'))
```
```text
= [(C1 * sin(x) - cos(x)) / (C1 * cos(x) + sin(x))]
```

```python
# func: the unknown as an applied function, used in implicit answers:
riccati(y0**2 + 1, y0, x, symbol('C1'), func=parse('y(x)'))
```
```text
= [(C1 * sin(x) - cos(x)) / (C1 * cos(x) + sin(x))]
```

```python
dsolve(diff(y(x), x) - y(x)**2 + 2/x**2, y(x))
```
```text
= -(2 - 3 / (C1 * x^3 + 1)) / x
```

### Scope

```python
# a known particular solution y = 1/x
y0 = symbol('y0')
riccati(y0**2 - 2/x**2, y0, x, symbol('C1'), particular=1/x)
```
```text
= [1 / x - 3 * x^2 / (x^3 - 3 * C1)]
```

```python
# exact equation with an integrating factor, solved for y
dsolve((3*x*y(x) + y(x)**2) + (x**2 + x*y(x))*diff(y(x), x), y(x))
```
```text
= -log(x) - log(2 * y(x) / x + y(x)^2 / x^2) / 4 = C1
```

```python
# Clairaut: the general solution and the envelope
dsolve(y(x) - x*diff(y(x), x) - diff(y(x), x)**2, y(x))
```
```text
= [C1 * (C1 + x), -x^2 / 4]
```

```python
# Bernoulli with n = 3/2
dsolve(diff(y(x), x) - 2*y(x)/x - x*y(x)**Fraction(3, 2), y(x))
```
```text
= 36 * x^2 / (x^3 - 6 * C1)^2
```

```python
# homogeneous, implicit
dsolve(x*diff(y(x), x) - y(x)*log(y(x)/x), y(x))
```
```text
= log((log(y(x) / x) - 1)^2) / 2 - log(x) = C1
```

### Options

```python
# initial conditions fix the constant (explicit solutions; an implicit one takes one condition y(x0) = y0):
dsolve(diff(y(x), x) - y(x)**2 - 1, y(x), (y(0), 1))
```
```text
= (cos(x) + sin(x)) / (cos(x) - sin(x))
```

### Possible issues

```python
# Only one branch of a square root is returned for separable and homogeneous equations:
dsolve(diff(y(x), x) - (x**2 + y(x)**2)/(x*y(x)), y(x))
```
```text
= [sqrt(x^2 * (C1 + 2 * log(x))), -sqrt(x^2 * (C1 + 2 * log(x)))]
```

## Options

| Option | Type | Default | Meaning |
|---|---|---|---|
| `func` |  | `None` |  |
| `particular` |  | `None` | With `particular` (a known solution yp) the substitution y = yp + 1/v leads to a linear equation; otherwise y = -u'/(q2 u) and the second-order linear equation for u goes to the second-order solvers (Kovacic's algorithm among them): y = -(u1' + C u2') / (q2 (u1 + C u2)). |

## Returns

a list of expressions in x and the constant C

## Algorithms and credits

- Bernoulli: y' = p y + q y^n, v = y^(1-n) is linear (J. Bernoulli 1695). Homogeneous: u = y/x separates (Euler).
- Riccati: y = -u'/(q2 u) gives a second-order linear equation, solved by the second-order solvers (constant
  coefficients, Euler, Bessel and Airy, polynomial and hypergeometric solutions, Kovacic); with a known particular
  solution y = yp + 1/v is linear (Riccati 1724, Euler; E. Kamke, *Differentialgleichungen: Loesungsmethoden und
  Loesungen I*, 1977, 1.1-1.2).
- Exact equations and integrating factors mu(x), mu(y), mu(x+y), mu(x y), x^a y^b (a, b by linear algebra, checked
  exactly): E. L. Ince, *Ordinary Differential Equations* (1926) ch. 2; W. E. Boyce, R. C. DiPrima, *Elementary
  Differential Equations* sec. 2.6. Clairaut: general solution C x + f(C) and the envelope (Clairaut 1734).
- Implicit solutions F(x, y) = C1 (when y cannot be solved for) are returned as equations and checked by implicit
  differentiation.

## Related functions

[`dsolve`](dsolve.md) · [`kovacic`](kovacic.md)

## Guides

[Integration, differential equations and variational calculus](guide-derivations.md)
