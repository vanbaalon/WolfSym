# dsolve

> `dsolve(eq, y(x))`  
> the general solution of an ordinary differential equation (eq is an expression = 0 or a pair (lhs, rhs)).

*Module:* `wolfsymb`

## Details

- First order: y' = G(x) (integration), linear (integrating factor), separable; the implicit relation is solved for y when it is polynomial in y (factors of degree ≤ 2), a power of a function of y, or a combination of logarithms (the constant becomes multiplicative).
- Second order: y missing (a first-order equation for y'), linear with constant coefficients or of Euler-Cauchy type (complex roots give real cos/sin forms, double roots x or log x factors), with a right-hand side by variation of parameters.
- Hypergeometric equations (HG-11, `wolfsymb.hypergeom.recognize`): Gauss's x(1 − x)y'' + [c − (a + b + 1)x]y' − ab y = 0, Kummer's x y'' + (b − x)y' − a y = 0, the 0F1 equation and the generalized θ-form of pFq of any order (θ = x d/dx), also after affine and Möbius changes of x (three regular singular points: Riemann's P-equation), x → κ x^m, and gauges x^ρ(1 − x)^σ, exp(λx). The answer is a basis in the heads hypergeometric2F1, hypergeometric1F1, hypergeometricU, hypergeometric0F1, hypergeometricPFQ (simplified where `hyperSimplify` has a closed form). In degenerate cases the second solution is Frobenius-correct: the local basis at 1 or ∞, or the solution holomorphic at 1 (it carries the logarithm at 0: K(x), K(1 − x) for a = b = 1/2, c = 1), U(a, b, x) for Kummer's equation with integer b, Bessel K or Y for 0F1 with integer b. Solutions with heads are checked numerically at points inside |x| < 1; conditions at a regular point fix the constants exactly (values of the heads there).
- Systems (core plan C7b): `dsolve([eq1, eq2, ...], [x(t), y(t), ...], conditions...)` solves linear systems with constant coefficients, of any order (reduced to the first-order form z' = A z + b(t)), by the exact matrix exponential (see `matrix_exp`, `jordan_form`) and variation of constants; forcing terms may be any integrable functions of t. Conditions fix the constants; the answer is a list of equations x(t) = .... Coefficients depending on t, nonlinear terms and singular leading coefficients raise E_UNSUPPORTED_DOMAIN. Solutions with `root` objects are checked numerically (50 digits), the others exactly.
- New classes (core plan C7, `wolfsymb.kovacic` and `wolfsymb.odeclasses`): second-order linear equations with rational coefficients by Kovacic's algorithm (Liouvillian solutions: exponentials of rational functions, algebraic solutions of the dihedral case, the tetrahedral, octahedral and icosahedral case 3 as 2F1 of Klein's rational pullback; the second solution by reduction of order, an `integral(f, x)` when it is not closed; Bessel functions of half-integer order come out elementary), and first-order Riccati (by linearisation or a known solution), exact equations with integrating factors, Bernoulli of any exponent, homogeneous and Clairaut equations. Implicit solutions F(x, y) = C1 are returned as equations. See `kovacic`, `riccati`.
- Special functions through the normal form u'' = r u (W7-3): r linear (Airy, after the gauge exp(−∫a/2)), r = αX² + δ (Weber's equation: the parabolic cylinder functions D_ν(sX), D_(−ν−1)(i sX) with s⁴ = 4α, ν = −δ/s² − 1/2, Mathematica's DSolve pair; see `parabolicCylinderD`), r = A X^m + C/X² (Lommel's generalized Bessel equation: √X Z_ν(β X^((m+2)/2))); coefficients rational in exp(λx) by z = exp(λx) (Bessel of exp(x)). These solutions get a certified numerical residual check at rational points.
- Polynomial solutions (Hermite, Laguerre, Legendre, Chebyshev, Gegenbauer at integer parameters): the second solution y₁ ∫ W/y₁², W = h(x) exp(p(x)), comes from one exact linear system (Risch's algorithm for an exponential extension, Bronstein 2005, 6.2: (Q exp(p)/E)' plus an erf/erfi, Ei or logarithmic remainder), and Bessel bases of half-integer order are written with the explicit sums of DLMF 10.49 (sin, cos or exp); these residuals are checked exactly in Q(x)(√…)[exp, sin, cos, erf, …] (`integrate_fast.exact_zero`), numerically only when that test does not apply.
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
# Hermite's equation: a polynomial solution and an erfi second solution
dsolve(diff(y(x), x, 2) - 2*x*diff(y(x), x) + 6*y(x), y(x))
```
```text
= C1 * x * (2 * x^2 - 3) / 2 + C2 * (sqrt(pi) * x * erfi(x) * (2 * x^2 - 3) - 2 * exp(x^2) * (x - 1) * (x + 1))
```

```python
# half-integer Bessel order: elementary
dsolve(x**2*diff(y(x), x, 2) + 2*x*diff(y(x), x) + (x**2 - 6)*y(x), y(x))
```
```text
= (C1 * (3 * x * cos(x) + sin(x) * (x^2 - 3)) + C2 * (3 * x * sin(x) + cos(x) * (3 - x^2))) / x^3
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

### Hypergeometric equations

```python
a, b, c = symbols('a b c')
dsolve(x*(1 - x)*diff(y(x), x, 2) + (c - (a + b + 1)*x)*diff(y(x), x) - a*b*y(x), y(x))
```
```text
= C2 * x^(1 - c) * hypergeometric2F1(a - c + 1, b - c + 1, 2 - c, x) + C1 * hypergeometric2F1(a, b, c, x)
```

```python
# Kummer's equation with integer b: the second solution is Tricomi's U
dsolve(x*diff(y(x), x, 2) + (2 - x)*diff(y(x), x) - y(x)/3, y(x))
```
```text
= C1 * hypergeometric1F1(1/3, 2, x) + C2 * hypergeometricU(1/3, 2, x)
```

```python
# logarithmic case a = b = 1/2, c = 1
dsolve(x*(1 - x)*diff(y(x), x, 2) + (1 - 2*x)*diff(y(x), x) - y(x)/4, y(x))
```
```text
= 2 * (C1 * ellipticK(x) + C2 * ellipticK(1 - x)) / pi
```

```python
# Legendre's equation of non-integer degree: 2F1 in x^2
dsolve((1 - x**2)*diff(y(x), x, 2) - 2*x*diff(y(x), x) + Fraction(4, 9)*y(x), y(x))
```
```text
= C2 * x * hypergeometric2F1(1/3, 7/6, 3/2, x^2) + C1 * hypergeometric2F1(-1/6, 2/3, 1/2, x^2)
```

```python
# third order: 0F2 in x^4/64
dsolve(diff(y(x), x, 3) - x*y(x), y(x))
```
```text
= C2 * x^2 * hypergeometricPFQ(0, 2, 3/2, 5/4, x^4 / 64) + C3 * x * hypergeometricPFQ(0, 2, 5/4, 3/4, x^4 / 64) + C1 * hypergeometricPFQ(0, 2, 1/2, 3/4, x^4 / 64)
```

### Special functions

```python
# Weber's equation: parabolic cylinder functions, as Mathematica's DSolve
dsolve(diff(y(x), x, 2) + (x**2 + 1)*y(x), y(x))
```
```text
= C1 * parabolicCylinderD(-1/2 - 1/2 * I, (1 + I) * x) + C2 * parabolicCylinderD(-1/2 + 1/2 * I, (-1 + I) * x)
```

```python
dsolve(diff(y(x), x, 2) + diff(y(x), x) + x*y(x), y(x))
```
```text
= exp(-x / 2) * (C1 * airyAi(1/4 - x) + C2 * airyBi(1/4 - x))
```

```python
dsolve(x**2*diff(y(x), x, 2) + x*diff(y(x), x) + (4*x**4 - Fraction(4, 9))*y(x), y(x))
```
```text
= C1 * besselJ(1/3, x^2) + C2 * besselY(1/3, x^2)
```

```python
dsolve(diff(y(x), x, 2) + (exp(2*x) - Fraction(1, 9))*y(x), y(x))
```
```text
= C1 * besselJ(1/3, exp(x)) + C2 * besselY(1/3, exp(x))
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

[`integrate`](integrate.md) · [`power_recurrence`](power_recurrence.md) · [`substitute_function`](substitute_function.md) · [`hyper_simplify`](hyper_simplify.md) · [`kovacic`](kovacic.md) · [`riccati`](riccati.md)

## Guides

[Integration, differential equations and variational calculus](guide-derivations.md)
