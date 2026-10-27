# Legendre functions

The Legendre functions of the first and second kind P and Q, plain and associated, as heads with
Mathematica's argument order (LegendreP[n, x], LegendreP[n, m, x], LegendreP[n, m, type, x]): exact expansion for
integer degree, values in certified ball arithmetic (Arb), derivatives by the three-term recurrence, links to the
hypergeometric functions, and use as kernels of holonomic creative telescoping.

## Functions

- [`legendreP`](legendreP.md) — the Legendre function of the first kind P_n(x).
- [`legendreQ`](legendreQ.md) — the Legendre function of the second kind Q_n(x).

## Links to hypergeometric functions

- [`hypergeom.legendre_to_hyper`](hypergeom.legendre_to_hyper.md) — every legendreP / legendreQ head of expr written with hypergeometric heads.

## Tutorial

```python
from wolfsymb import *
x, n, m, p, nu = symbols("x n m p nu")
legendreP(3, x)                                  # 5 x^3/2 - 3 x/2
legendreP(2, 1, x)                               # -3 x sqrt(1 - x^2)   (Ferrers, Condon-Shortley phase)
legendreP(1, 1, 3, x)                            # sqrt(x^2 - 1)        (type 3: Hobson)
evaluate(legendreP(Fraction(1, 2), Fraction(3, 10)), backend="arb", digits=20)
diff(legendreP(n, x), x)                         # n (x P_n - P_(n-1))/(x^2 - 1)
from wolfsymb.hypergeom import legendre_to_hyper, hyper_simplify
hyper_simplify(legendre_to_hyper(legendreP(nu, x)))        # back to legendreP(nu, x)
integrate(exp(-p*x)*legendreP(nu, x), x, 1, oo, assume="p > 0")    # sqrt(2/(pi p)) K_(nu + 1/2)(p)
```
