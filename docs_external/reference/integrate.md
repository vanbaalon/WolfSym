# integrate

> `integrate(f, x)`  
> an antiderivative of f in x (no constant).
>
> `integrate(f, x, assumptions=conditions, report=True)`  
> scoped refinement plus retained input-domain and residual-assumption metadata.
>
> `integrate(f, x, a, b)`  
> the definite integral from a to b (a, b may be -oo, oo).
>
> `integrate(f, x, a, b, assume="a > b > u > c")`  
> a definite integral with parameters, valid in the stated region.
>
> `integrate(f, x, a, b, backend="arb", digits=30)`  
> the numerical value as a certified `Ball`.
>
> `integrate(f, x, special=False)`  
> an elementary antiderivative only; NonElementaryError with a proof when none exists.
>
> `integrate(f, x, rational_forms="radicals")`  
> logarithmic parts of rational integrals as explicit real forms whatever their size.
>
> `integrate(f, x, real=True)`  
> logarithms of real functions that change sign written as log(u²)/2 (= log|u|): integrate(1/x, x, real=True) = log(x²)/2.

*Module:* `wolfsymb`

## Details

- Rational functions with rational coefficients: Hermite reduction and the Lazard-Rioboo-Trager algorithm (C++ on FLINT). The logarithmic part is written with real logarithms and arctangents of polynomials (Rioboo's algorithm: no spurious jumps on the real line, ∫(x² + 1)/(x⁴ − x² + 1) = atan(x) + atan(x³)) when its roots have compact radicals: degree ≤ 2, pure cubics, quartics that split over a real quadratic or biquadratic field (∫1/(x⁴ + 1), ∫1/(x⁵ + 1)); poles on circles (binomials a xⁿ + b and cyclotomic denominators: ∫1/(x⁸ + 1), ∫1/(x⁷ + 1)) give real logarithms and arctangents with the constants cos(qπ), sin(qπ), as Mathematica writes them; otherwise it stays a `rootSum` over the poles (∫1/(x³ + x + 1), as Mathematica's RootSum), real and continuous between real poles. Rational functions with parameters use partial fractions (logarithms and arctangents).
- Real and continuous answers (`wolfsymb.realform`): for real integrands, logarithms of sign-changing transcendental or algebraic functions are written log(B²)/2 (log|B| without abs), reduced to multiple angles, and (1/2) log((1 + sin x)/(1 − sin x)) becomes atanh(sin x): ∫sec x = atanh(sin x), ∫cot x = log(sin(x)²)/2. Arctangents that jump where t = tan(x/2) passes through infinity although the integrand is finite are rewritten by Rioboo's LogToAtan and Jeffrey and Rich's atan(k tan u) = u + atan(a sin 2u/(1 − a cos 2u)): ∫1/(2 + cos x) = (x + 2 atan((√3 − 2) sin x/(1 − (√3 − 2) cos x)))/√3, continuous on the whole line. Logarithms of polynomials keep the usual form (log x for 1/x). sec, csc, cot (and sech, csch, coth) are integrated through sin and cos and written back with the reciprocal heads where shorter.
- Rules: powers and polynomials; rational functions (above); polynomials times exponentials, sines and cosines of linear arguments and their products (through exponentials, results written back with cos and sin); polynomials times logarithms (by parts); derivatives of unknown functions; the substitution rule, forwards (f(u) u') and inverse (x = x(u) for a linear-fractional u).
- Inverse functions, Lambert W and exponentials of inverse functions (open-items plan, maintenance queue): an inverse trigonometric or hyperbolic function g(u) times a constant or a rational c with a rational antiderivative P integrates by parts, P g(u) - ∫P g'(u) u' (∫x² asech(x), ∫x acoth(x)); integrands in productLog(a + b x) or productLog(a xⁿ) through w = W(u), u = w eʷ, with e^(c W(u)) written (u/W(u))^c (∫W(x) = x (W + 1/W - 1)); exp(c atanh u), exp(c acosh u), exp(c asinh u) and exp(i c atan u) are first written algebraically by exact principal-branch identities (exp(c atanh u) = (1 + u)^(c/2) (1 - u)^(-c/2)), and such a result must also match f at complex points.
- Elementary integration beyond the rules (plan P7, module `wolfsymb.risch`): Risch-Norman (parallel integration over a tower of x, exp, log, tan(x/2) or tan(x), atan: ∫log(x)², ∫x atan(x), ∫sec x, ∫1/(1 + eˣ)); the transcendental Risch algorithm of Bronstein for towers of exp and log over Q(i)(x), trigonometric functions through exp(ix) and back to real form (Hermite reduction, the residue criterion with Lazard-Rioboo-Trager logarithms and Rioboo arctangents, limited integration, the Risch differential equation). It is a decision procedure in the transcendental case: an indefinite integral proved not elementary raises NonElementaryError whose message (and `err.data["proof"]`) states the proof, e.g. ∫x^x: y' + (log x + 1) y = 1 has no solution in Q(x, log x). With parameters the proof holds for generic values. Then special-function answers (an extended Liouville ansatz): Ei, li, erf, erfi, Si, Ci, Shi, Chi, Fresnel S and C, Li₂: ∫eˣ/x = Ei(x), ∫1/log x = li(x), ∫sin(x)/x = Si(x), ∫log(x)/(1 − x) = Li₂(1 − x), ∫exp(eˣ) = Ei(eˣ). `special=False` allows only elementary answers. Algebraic integrands are outside this stage (asin and acosh by parts aside); R(x, √P) with deg P ≤ 4 is decided by the torsion test of `algint.pseudoelliptic` ("not elementary" there means an elliptic integral remains, returned in Legendre form).
- Definite integrals use the antiderivative and limits at the endpoints (termwise when the whole limit is not decided; rootSum terms at ±∞ by their finite parts, log(x − t) taking the branch iπ (1 − 2[Im t > 0]) at −∞, so ∫_{−∞}^{∞} 1/(x⁴ + x + 1) = −rootSum(t⁴ + t + 1, −iπ sign(Im t)/(4t³ + 1), t)); Gaussian moments P(x) exp(-c x^2) over (-oo, oo) or (0, oo) are evaluated directly. A pole of the integrand inside the interval is refused (the integral diverges), never integrated over.
- The antiderivative is differentiated and compared with f before it is used; otherwise UnsupportedDomainError is raised. The closed forms of the fast classes (polynomial times exp/sin/cos, logarithm powers, trigonometric powers, quadratic radicals, inverse functions by parts) are proved exactly (W9-3): d/dx F − f is computed in Q(x)(√g₁, …, √p₁, …, i) with exp, sin, cos of rational arguments through exp(m(x)), exp(i m(x)) and other heads taken as independent indeterminates; for A + B√q both A = B = 0 is checked by polynomial arithmetic, and square-root branches are fixed at a sample point where every radicand is positive (the identity then holds on that component of the real domain).
- Algebraic integrands R(x, √P), deg P ≤ 4, and algebraic functions of sin and cos go through `algint` (elliptic integrals in Legendre form: ∫dx/√(1 − k² sin²x) = F(x|k²)); definite integrals of R(x)/√(cubic or quartic) through Carlson's reduction (`elliptic.definite`); see the integration guide.
- Definite integrals beyond antiderivatives (module `wolfsymb.definite`, tried before the antiderivative route): contour integration — rational functions over the real line, rational functions times cos(kx), sin(kx), exp(ikx) (Jordan's lemma; ∫sin(x)/x, ∫sin²x/x² through indented contours), rational functions of sin and cos over a period (z = e^{iθ}), the keyhole contour for x^(a−1) R(x) and R(x) logⁿx over (0, ∞); moments of the complete elliptic integrals (∫₀¹ K(k²) dk = 2G); hyperlogarithms for rational functions times logarithms and polylogarithms over [0, 1], [a, b] or [0, ∞) (`hyperint`: results in multiple zeta values reduced to the Data Mine basis, alternating sums, Catalan's G and dilogarithm values). After the antiderivative route: parametric integrals by creative telescoping (an ODE in the parameter, solved with initial values: ∫₀^∞ e^(−x²) cos(tx) dx), for holonomic integrands — products of a hyperexponential factor and Bessel, Airy, complete elliptic or 1F1/2F1/0F1 functions of rational arguments — by Chyzak's algorithm in Koutschan's ansatz form (`telescoping.holonomicTelescoping`: a Pfaffian system in (x, t), a telescoper and a certificate by exact linear algebra over Q(t)): ∫₀^∞ e^(−ax) J₀(bx) dx = 1/√(a² + b²), ∫₀^∞ e^(−ax²) J₀(bx) dx = √π e^(−b²/8a) I₀(b²/8a)/(2√a); constants of the ODE from values or limits at a point (Laurent coefficients); differentiation under the integral sign, Γ-function and shifted Gaussian integrals; ∫₀^∞ x^(p−1)/(xⁿ + b) dx = b^(p/n − 1) π/(n sin(pπ/n)) directly. Closed forms tried first (W9-3): ∫ log(A + Bx)/(C + Dx) over a finite interval as dilogarithms (Lewin 1.2: ∫₀¹ log(1 + x)/x = π²/12, ∫₀¹ log(x)/(1 − x) = −π²/6), x^m/(xⁿ + c) over (0, ∞) and the real line by the formula above (∫₀^∞ 1/(x⁸ + 1) = π/(8 sin(π/8))), other rational functions without parameters by the antiderivative at the endpoints (poles inside the interval found by exact real-root isolation), and the complete elliptic integrals ∫₀^(π/2) (p + q sin²x)^(∓1/2) and ∫₀¹ (p + q x²)^(∓1/2)/√(1 − x²) in Legendre's form K(m), E(m).
- When every method fails, the most specific refusal is reported instead of "no antiderivative found": a divergence shown by a route (∫₀^∞ e^(−x)/x: "the integral diverges at 0 … (Euler integrals)"; a pole of order ≥ 2 on the axis), then failed conditions; all refusals are in `err.data["refusals"]`.
- Hypergeometric answers (HG-11, `wolfsymb.hypergeom.recognize`): when the elementary and special-function stages find nothing, x^α(A + B x^β)^γ is integrated as the incomplete Beta function x^(α+1)/(α+1) 2F1(−γ, s; s + 1; −B x^β/A), s = (α + 1)/β, and (a + bx)^p (c + dx)^q through u = a + bx (checked by differentiation; R(x, √P) with deg P ≤ 4 stays with the algebraic route). Definite integrals after the antiderivative route: Euler integrals ∫ₗᵘ (x − l)^p (u − x)^q (e + fx)^r = Beta·2F1 and, with exp(λx) for the linear factor, Beta·1F1; over (0, ∞) x^(ν−1)(β + x)^(−μ)(γ + x)^(−ρ) (G&R 3.197.1, Beta·2F1), x^(s−1) e^(−px)(e + cx)^r = Γ(s) U (Laplace type), and the incomplete Beta at the end points. Convergence conditions (Re p > −1, Re q > −1, Re ν > 0, …) and the positivity of the linear factors are decided at the sample point and returned as the region of a piecewise result; outside the strip the formula is refused (the integral diverges there), never used silently.
- An integral that exists only as a Cauchy principal value (simple poles on the real line) is returned as that value with the message W_PRINCIPAL. A parameter-free integral that no method closes is computed to about 100 digits and matched by an integer relation (PSLQ at 50 digits over small bases of π, log 2, ζ(3), ζ(5), G, γ, log π, √2, √3, log(1 + √2), Γ(1/4)²/√π; `definite.identifyIntegral`), accepted only when it agrees to 80 digits; it carries the message W_IDENTIFIED (trust "identified (numerical)", not a proof). `definite.lastMethod()` names the method and trust of the last result of these routes. Catalan's constant is the constant `Catalan`.
- Order of the definite routes: Gaussian moments and the elliptic route (Carlson), then residues, moments of K and E and hyperlogarithms (parameter-free), then the antiderivative and its limits, then hyperlogarithms with parameters, creative telescoping, differentiation under the integral sign, Euler (Γ, Beta, hypergeometric) integrals, and last the numerical identification. The guide [Integration and summation](../definite-integration.md) shows each with examples.

## Examples

### Basic examples

```python
integrate(sqrt(k*k), x, assumptions='k>=0', report=True)['value']
```
```text
= k * x
```

```python
integrate(x * sin(3*x), x)
```
```text
= (sin(3 * x) - 3 * x * cos(3 * x)) / 9
```

```python
integrate((2*x + 3)/(x**2 + 2*x + 5), x)
```
```text
= atan(x / 2 + 1/2) / 2 + log(x^2 + 2 * x + 5)
```

```python
integrate(x**2 * exp(-x), x, 0, oo)
```
```text
= 2
```

### Scope

```python
integrate(1/(x**4 + 1), x)
```
```text
= sqrt(2) * atan(sqrt(2) * x - 1) / 4 + sqrt(2) * atan(sqrt(2) * x + 1) / 4 - sqrt(2) * log(x^2 - sqrt(2) * x + 1) / 8 + sqrt(2) * log(x^2 + sqrt(2) * x + 1) / 8
```

```python
integrate((x**2 + 1)/(x**4 - x**2 + 1), x)
```
```text
= atan(x) + atan(x^3)
```

```python
integrate(1/(x**3 + x + 1), x)
```
```text
= rootSum(t^3 + t + 1, log(x - t) / (3 * t^2 + 1), t)
```

```python
integrate(sin(x)**2 * cos(x)**3, x)
```
```text
= sin(x) / 8 - sin(3 * x) / 48 - sin(5 * x) / 80
```

```python
integrate(exp(-x) * cos(x), x)
```
```text
= exp(-x) * (sin(x) - cos(x)) / 2
```

```python
integrate(diff(A(r), r) / A(r), r)
```
```text
= log(A(r))
```

```python
integrate(x**2 * exp(-a*x**2), x, -oo, oo)
```
```text
= sqrt(pi) / (2 * a^(3/2))
```

### Options

```python
integrate(1/sqrt((3 - x)*(2 - x)*(x - 1)), x, 1, Fraction(3, 2))
```
```text
= 2 * carlsonRF(4, 3, 2)
```

```python
integrate(besselK(0, x), x, 0, oo, backend='arb', digits=20)
```
```text
= 1.5707963267948966192
```

```python
integrate(1/(x**3 + x + 1), x, rational_forms='rootsum')
```
```text
= rootSum(t^3 + t + 1, log(x - t) / (3 * t^2 + 1), t)
```

```python
integrate(1/(x**4 + 1), x, rational_forms='radicals')
```
```text
= sqrt(2) * atan(sqrt(2) * x - 1) / 4 + sqrt(2) * atan(sqrt(2) * x + 1) / 4 - sqrt(2) * log(x^2 - sqrt(2) * x + 1) / 8 + sqrt(2) * log(x^2 + sqrt(2) * x + 1) / 8
```

```python
a, b, c, u = symbols('a b c u')
integrate(1/sqrt((a - x)*(b - x)*(x - c)), x, c, u, assume='a > b > u > c')
```
```text
= 2 * ellipticF(asin(sqrt(-(c - u) / (b - c))), (b - c) / (a - c)) / sqrt(a - c)
```

```python
from wolfsymb.errors import NonElementaryError
try:
    integrate(exp(x**2), x, special=False)
except NonElementaryError as err:
    print(err.code)
```
```text
E_NOT_ELEMENTARY
```

### Applications

```python
k = symbol('k')
integrate(1/sqrt(1 - k**2*sin(x)**2), x)
```
```text
= ellipticF(x, k^2)
```

```python
integrate(sqrt(x**2 + x + 1), x)
```
```text
= sqrt(x^2 + x + 1) * (2 * x + 1) / 4 + 3 * asinh(sqrt(3) * (2 * x + 1) / 3) / 8
```

```python
# definite integrals by residues, hyperlogarithms, creative telescoping
integrate(1/(x**4 + 1), x, -oo, oo)
```
```text
= sqrt(2) * pi / 2
```

```python
integrate(sin(x)**2/x**2, x, -oo, oo)
```
```text
= pi
```

```python
integrate(1/(2 + cos(x)), x, 0, 2*pi)
```
```text
= 2 * sqrt(3) * pi / 3
```

```python
integrate(log(x)*log(1 - x)/x, x, 0, 1)
```
```text
= zeta(3)
```

```python
integrate(hpl(x, 0, 1)**2/x, x, 0, 1)
```
```text
= pi^2 * zeta(3) / 3 - 3 * zeta(5)
```

```python
integrate(log(1 + x)/(1 + x**2), x, 0, 1)
```
```text
= pi * log(2) / 8
```

```python
integrate(exp(-x**2)*cos(t*x), x, 0, oo)
```
```text
= sqrt(pi) * exp(-t^2 / 4) / 2
```

```python
integrate(ellipticK(x**2), x, 0, 1)
```
```text
= 2 * Catalan
```

### Possible issues

```python
# an integral proved not elementary raises NonElementaryError with the proof
from wolfsymb.errors import NonElementaryError
try:
    integrate(x**x, x)
except NonElementaryError as err:
    print(err.data['proof'])
```
```text
Risch differential equation: the coefficient of exp(x * log(x))^1 needs y in Q(i)(x, log(x)) with y' + (log(x) + 1) y = 1, and there is none
```

```python
# a principal value is returned with the message W_PRINCIPAL
integrate(cos(x)/(x - 1), x, -oo, oo)
```
```text
= -pi * sin(1)
```

```python
# a numerically identified value carries the message W_IDENTIFIED
integrate(log(sin(x)), x, 0, pi/2)
```
```text
= -pi * log(2) / 2
```

```python
# a divergent integral: the reason of the method that showed it
try:
    integrate(exp(-x)/x, x, 0, oo)
except Exception as err:
    print(err)
```
```text
integrate: the integral diverges at 0: the integrand behaves like x^(-1) with Re <= -1 there (Gamma(0) is infinite) (Euler integrals); the antiderivative route: integrate: the integral diverges at 0 (the antiderivative expIntegralEi(-x) tends to -oo)
```

### Real and continuous forms

```python
integrate(sec(x), x)
```
```text
= atanh(sin(x))
```

```python
integrate(cot(x), x)
```
```text
= log(sin(x)^2) / 2
```

```python
integrate(1/(2 + cos(x)), x)
```
```text
= sqrt(3) * (x + 2 * atan(sin(x) * (sqrt(3) - 2) / (1 - cos(x) * (sqrt(3) - 2)))) / 3
```

```python
integrate(1/(x**8 + 1), x)
```
```text
= atan((x - sin(pi / 8)) / cos(pi / 8)) * cos(pi / 8) / 4 + atan((x + sin(pi / 8)) / cos(pi / 8)) * cos(pi / 8) / 4 + atan((x - cos(pi / 8)) / sin(pi / 8)) * sin(pi / 8) / 4 + atan((x + cos(pi / 8)) / sin(pi / 8)) * sin(pi / 8) / 4 - cos(pi / 8) * log(x^2 - 2 * x * cos(pi / 8) + 1) / 8 + cos(pi / 8) * log(x^2 + 2 * x * cos(pi / 8) + 1) / 8 - log(x^2 - 2 * x * sin(pi / 8) + 1) * sin(pi / 8) / 8 + log(x^2 + 2 * x * sin(pi / 8) + 1) * sin(pi / 8) / 8
```

```python
integrate(1/(x**4 + x + 1), x, -oo, oo)
```
```text
= -rootSum(t^4 + t + 1, -I * pi * sign(im(t)) / (4 * t^3 + 1), t)
```

```python
integrate(1/(x**8 + 1), x, 0, oo)
```
```text
= pi / (8 * sin(pi / 8))
```

### Holonomic integrands

```python
a, b = symbols('a b')
integrate(exp(-a*x)*besselJ(0, b*x), x, 0, oo, assume='a > 0 && b > 0')
```
```text
= 1 / sqrt(a^2 + b^2)
```

```python
a, b = symbols('a b')
integrate(exp(-a*x**2)*besselJ(0, b*x), x, 0, oo, assume='a > 0 && b > 0')
```
```text
= sqrt(pi) * besselI(0, b^2 / (8 * a)) * exp(-b^2 / (8 * a)) / (2 * sqrt(a))
```

### Elementary and special-function answers

```python
integrate(log(x)**2, x)
```
```text
= x * (log(x)^2 - 2 * log(x) + 2)
```

```python
integrate(1/cos(x)**3, x)
```
```text
= atanh(sin(x)) / 2 + sin(x) / (2 * cos(x)^2)
```

```python
integrate(exp(x)/(1 + exp(2*x)), x)
```
```text
= atan(exp(x))
```

```python
integrate(log(log(x))/x, x)
```
```text
= log(x) * (log(log(x)) - 1)
```

```python
integrate(exp(x)/x, x)
```
```text
= expIntegralEi(x)
```

```python
integrate(sin(x)/x, x)
```
```text
= sinIntegral(x)
```

```python
integrate(log(x)/(1 - x), x)
```
```text
= polyLog(2, 1 - x)
```

```python
integrate(exp(exp(x)), x)
```
```text
= expIntegralEi(exp(x))
```

```python
integrate(log(1 + x)/x, x, 0, 1)
```
```text
= pi^2 / 12
```

```python
integrate(1/(x**8 + 1), x, 0, oo)
```
```text
= pi / (8 * sin(pi / 8))
```

```python
integrate(1/sqrt(1 - sin(x)**2/7), x, 0, pi/2)
```
```text
= ellipticK(1/7)
```

```python
# Ei of complex arguments, in the conjugate pair that is real for real x
integrate(exp(x)*sin(x)/x, x)
```
```text
= 1/2 * I * (expIntegralEi((1 - I) * x) - expIntegralEi((1 + I) * x))
```

```python
# polylogarithms of higher weight
integrate(log(x)**2/(1 - x), x)
```
```text
= 2 * polyLog(3, x) - log(x)^2 * log(1 - x) - 2 * log(x) * polyLog(2, x)
```

```python
integrate(log(1 + x)**2/x, x)
```
```text
= log(-x) * log(x + 1)^2 + 2 * log(x + 1) * polyLog(2, x + 1) - 2 * polyLog(3, x + 1)
```

```python
integrate(polyLog(2, x)/x, x)
```
```text
= polyLog(3, x)
```

```python
# trigonometric functions of inverse functions are rewritten algebraically
integrate(sin(atan(x)), x)
```
```text
= sqrt(x^2 + 1)
```

```python
integrate(log(exp(x**2)), x)
```
```text
= x^3 / 3
```

```python
# real=True: log|u| forms
integrate(1/x, x, real=True)
```
```text
= log(x^2) / 2
```

### Hypergeometric answers

```python
integrate(x**Fraction(1, 3) * (1 + x**2)**Fraction(1, 2), x)
```
```text
= 3 * x^(4/3) * hypergeometric2F1(-1/2, 2/3, 5/3, -x^2) / 4
```

```python
a, b = symbols('a b')
integrate(x**a * (1 + x**2)**b, x)
```
```text
= x^(a + 1) * hypergeometric2F1(-b, (a + 1) / 2, (a + 3) / 2, -x^2) / (a + 1)
```

```python
b, c, z = symbols('b c z')
integrate(x**(b - 1) * (1 - x)**(c - b - 1) * (1 - z*x)**(-a), x, 0, 1, assume='0 < b < c && z < 1')
```
```text
= Gamma(b) * Gamma(c - b) * hypergeometric2F1(a, b, c, z) / Gamma(c)
```

```python
# without assumptions the strip of convergence is the region of a piecewise result
integrate(x**(b - 1) * (1 - x)**(c - b - 1) / sqrt(1 - x/3), x, 0, 1)
```
```text
= piecewise(Gamma(b) * Gamma(c - b) * hypergeometric2F1(1/2, b, c, 1/3) / Gamma(c), 0 < b && 0 < c - b, integral(x^(b - 1) * (1 - x)^(c - b - 1) / sqrt(1 - x / 3), x, 0, 1))
```

```python
integrate(sqrt(x) * exp(-2*x) * (1 + x)**Fraction(1, 3), x, 0, oo)
```
```text
= sqrt(pi) * hypergeometricU(3/2, 17/6, 2) / 2
```

### Scripts

```ws
integrate[x : 0 .. 1](x^2)
integrate(x exp(x), x)
integrate(1/(1 + x^2), x, 0, 1)
```
```text
1/3
exp(x) * (x - 1)
pi / 4
```

## Options

| Option | Type | Default | Meaning |
|---|---|---|---|
| `backend` | str | `'exact'` | "exact" (default): a closed form, checked; "arb": the numerical value of a definite integral as a `Ball` (`integration.integrate_numeric`: certified by Arb's integrator where it applies, else a double-exponential estimate whose `.certified` is False). "arb" needs both limits; any other value raises UnsupportedDomainError. |
| `digits` | int | `30` | correct significant digits of the Ball returned with backend="arb" (default 30); ignored by the exact backend. |
| `assume` |  | `None` | region of the parameters, as a string of inequality chains ("a > b > u > c", "0 < k < 1 && p > 0") or comparison expressions. Sample values inside it orient the factors of elliptic integrals, decide convergence conditions and the half plane of parameter-dependent poles; the result holds on that region. None (default): the result is piecewise(value, region, integral(...)) on the region of default sample values. |
| `special` | bool | `True` | True (default): special-function answers (Ei, li, erf, erfi, Si, Ci, Shi, Chi, Fresnel, Li₂, hypergeometric) are allowed when no elementary antiderivative exists; False: elementary answers only, and an integral that the Risch algorithm proves non-elementary raises NonElementaryError (E_NOT_ELEMENTARY) with the proof in `err.data["proof"]`. |
| `real` | bool | `False` | False (default): the antiderivative keeps Mathematica's convention, integrate(1/x, x) = log(x) (complex by the constant iπ for x < 0); logarithms of transcendental or algebraic functions that change sign are always made real by `realform`. True: every log(u) of a real u that is negative somewhere on the real domain of f becomes log(u²)/2 (same derivative u'/u, real on both sides); checked numerically, and left alone when the check fails. |
| `rational_forms` | str | `'auto'` | how logarithmic parts of rational integrals are written. "auto" (default): real logarithms and arctangents of polynomials (Rioboo; radicals, real radical towers Q(sqrt a, sqrt b, ...) or cos/sin of rational multiples of pi) when that form is verified and has at most max(600, 3 x the rootSum's) leaves, and forms needing a non-pure cubic (Cardano, cosine form) only when not longer than the rootSum; otherwise rootSum. "radicals": the shortest verified explicit form, up to 20000 leaves. "rootsum": rootSum for every part whose residue polynomial has degree >= 3. |
| `assumptions` |  | `None` | Stage 2 scoped predicates or Assumptions; distinct from the legacy assume region-selection option. Unsupported facts remain residual constraints. For definite integration these may constrain parameters, but assumptions on the integration variable are rejected until interval-wide validity can be proved; use the bounds for its domain. |
| `report` | bool | `False` | False: the existing expression/Ball return. True: value, assumptions, residual_assumptions and required_conditions from the retained input domain. |

## Returns

An expression. Without `assume`, a definite integral whose value depends on the region of its parameters is `piecewise(value, region, integral(f, x, a, b))`; a result valid under a convergence condition is `piecewise(value, condition, divergent())`. With backend="arb" a `Ball`. With report=True, a dictionary containing the value and scoped/domain metadata.

## Conventions

- elliptic integrals in Mathematica's parameter m = k^2 (ellipticF(phi, m)); Gradshteyn-Ryzhik's modulus k is converted by `elliptic.GR`
- principal branches; an antiderivative holds on the interval around the sample point it was built at (between singularities and branch points of the integrand); real integrands get real antiderivatives, continuous wherever the integrand is finite, except log x for 1/x and logarithms of polynomials
- no integration constant; the antiderivative of a rational function is the one Hermite and Lazard-Rioboo-Trager give (Mathematica's form up to a constant)
- a divergent integral with simple real poles is returned as its Cauchy principal value with the message W_PRINCIPAL; a numerically identified value carries W_IDENTIFIED

## Errors

- `E_UNSUPPORTED_DOMAIN`: no method applies (the message names the most specific refusal: a divergence, a pole inside the interval, a failed condition; all refusals in `err.data["refusals"]`), or a candidate disagrees with the numerical integral
- `E_NOT_ELEMENTARY`: the transcendental Risch algorithm proves that the indefinite integral is not elementary (and no special-function answer was found, or special=False)
- `E_BUDGET_TIME`: a time budget ran out

## Related functions

[`dsolve`](dsolve.md) · [`diff`](diff.md) · [`limit`](limit.md) · [`integration.integrate_numeric`](integration.integrate_numeric.md) · [`elliptic.definite`](elliptic.definite.md) · [`root_sum`](root_sum.md) · [`algint.pseudoelliptic`](algint.pseudoelliptic.md) · [`risch.decide`](risch.decide.md) · [`residues.residueIntegral`](residues.residueIntegral.md) · [`hyperint.hyperlogIntegrate`](hyperint.hyperlogIntegrate.md) · [`telescoping.holonomicODE`](telescoping.holonomicODE.md) · [`definite.identifyIntegral`](definite.identifyIntegral.md) · [`definite.lastMethod`](definite.lastMethod.md) · [`summation.closed_sum`](summation.closed_sum.md)

## Guides

[Integration, differential equations and variational calculus](guide-derivations.md) · [Integration, summation and elliptic integrals](guide-integration.md)
