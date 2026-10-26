# Integration, differential equations and variational calculus

The calculus used in derivations: antiderivatives and definite integrals, ordinary differential equations
(first order: linear, separable; second order: constant coefficients, Euler-Cauchy, variation of
parameters, reduction of order), Euler-Lagrange equations of Lagrangians in unknown functions, functions
substituted into expressions with their derivatives, and power-series recurrences for linear ODEs (the
Frobenius method). Every result is checked before it is returned: integrate differentiates its
antiderivative, dsolve substitutes its solution into the equation; when the check needs (x y)^p = x^p y^p it
is made for positive variables (power_expand). Unsupported cases raise instead of guessing.

## Integration

- [`integrate`](integrate.md) — an antiderivative of f in x (no constant).
- [`root_sum`](root_sum.md) — the sum of form over the roots t of the polynomial p, with multiplicity (t is bound).
- [`root_sum_explicit`](root_sum_explicit.md) — expr with its rootSum terms written explicitly where possible.

## Differential equations

- [`dsolve`](dsolve.md) — the general solution of an ordinary differential equation (eq is an expression = 0 or a pair (lhs, rhs)).
- [`power_recurrence`](power_recurrence.md) — {j: c_j(m)} with L[x^m] = Σ_j c_j(m) x^(m+j) for the linear operator L of the equation.

## Variational calculus and functions

- [`euler_lagrange`](euler_lagrange.md) — the Euler-Lagrange expression E_u = Σ (−D)^α ∂L/∂u_α (the field equation is E_u = 0).
- [`substitute_function`](substitute_function.md) — e with the function y replaced by g (an expression in x, or a Python callable), derivatives included.
- [`power_expand`](power_expand.md) — (x y)^p → x^p y^p, (x^a)^p → x^(a p), log(x y) → log x + log y: identities valid for positive quantities.

## Tutorial

```python
from wolfsymb import *
x, k = symbols("x k"); y = function("y", 1)
integrate(x**2 * exp(-x), x, 0, oo)                  # 2
dsolve(diff(y(x), x, 2) + k**2 * y(x), y(x))          # C1 cos(k x) + C2 sin(k x)
euler_lagrange(diff(y(x), x)**2/2 - k*y(x)**2/2, y(x))   # -k y - y''
```
