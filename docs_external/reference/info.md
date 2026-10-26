# info

> `info(name)`  
> the help entry of a function as an object: `.usage`, `.options`, `.examples`, `.to_json()`; it renders as the full page in notebooks.

*Module:* `wolfsymb`

## Examples

### Basic examples

```python
e = info('integrate')
e.summary
```
```text
= Antiderivative or definite integral of f in x, every result checked.
```

```python
sorted(info('series').options)
```
```text
= ['order', 'point', 'side', 'terms']
```

```python
info('besselY').name  # documented with besselJ
```
```text
= besselJ
```

### Scripts

```ws
info("integrate")
```
```text
# integrate

`integrate(f, x)`  
an antiderivative of f in x (no constant).

`integrate(f, x, a, b)`  
the definite integral from a to b (a, b may be -oo, oo).

`integrate(f, x, a, b, assume="a > b > u > c")`  
a definite integral with parameters, valid in the stated region.

`integrate(f, x, a, b, backend="arb", digits=30)`  
the numerical value as a certified `Ball`.

`integrate(f, x, special=False)`  
an elementary antiderivative only; NonElementaryError with a proof when none exists.

## Details

- Rational functions with rational coefficients: Hermite reduction and the Lazard-Rioboo-Trager algorithm (C++ on FLINT). The logarithmic part is written with real logarithms and arctangents of polynomials (Rioboo's algorithm: no spurious jumps on the real line, ∫(x² + 1)/(x⁴ − x² + 1) = atan(x) + atan(x³)) when its roots have compact radicals: degree ≤ 2, pure cubics, quartics that split over a real quadratic or biquadratic field (∫1/(x⁴ + 1), ∫1/(x⁵ + 1)); poles on circles (binomials a xⁿ + b and cyclotomic denominators: ∫1/(x⁸ + 1), ∫1/(x⁷ + 1)) give real logarithms and arctangents with the constants cos(qπ), sin(qπ), as Mathematica writes them; otherwise it stays a `rootSum` over the poles (∫1/(x³ + x + 1), as Mathematica's RootSum), real and continuous between real poles. Rational functions with parameters use partial fractions (logarithms and arctangents).
- Real and continuous answers (`wolfsymb.realform`): for real integrands, logarithms of sign-changing transcendental or algebraic functions are written log(B²)/2 (log|B| without abs), reduced to multiple angles, and (1/2) log((1 + sin x)/(1 − sin x)) becomes atanh(sin x): ∫sec x = atanh(sin x), ∫cot x = log(sin(x)²)/2. Arctangents that jump where t = tan(x/2) passes through infinity although the integrand is finite are rewritten by Rioboo's LogToAtan and Jeffrey and Rich's atan(k tan u) = u + atan(a sin 2u/(1 − a cos 2u)): ∫1/(2 + cos x) = (x + 2 atan((√3 − 2) sin x/(1 − (√3 − 2) cos x)))/√3, continuous on the whole line. Logarithms of polynomials keep the usual form (log x for 1/x). sec, csc, cot (and sech, csch, coth) are integrated through sin and cos and written back with the reciprocal heads where shorter.
- Rules: powers and polynomials; rational functions (above); polynomials times exponentials, sines and cosines of linear arguments and their products (through exponentials, results written back with cos and sin); polynomials times logarithms (by parts); derivatives of unknown functions; the substitution rule, forwards (f(u) u') and inverse (x = x(u) for a linear-fractional u).
- Elementary integration beyond the rules (plan P7, module `wolfsymb.risch`): Risch-Norman (parallel integration over a tower of x, exp, log, tan(x/2) or tan(x), atan: ∫log(x)², ∫x atan(x), ∫sec x, ∫1/(1 + eˣ)); the transcendental Risch algorithm of Bronstein for towers of exp and log over Q(i)(x), trigonometric functions through exp(ix) and back to real form (Hermite reduction, the residue criterion with Lazard-Rioboo-Trager logarithms and Rioboo arctangents, limited integration, the Risch differential equation). It is a decision procedure in the transcendental case: an indefinite integral proved not elementary raises NonElementaryError whose message (and `err.data["proof"]`) states the proof, e.g. ∫x^x: y' + (log x + 1) y = 1 has no solution in Q(x, log x). With parameters the proof holds for generic values. Then special-function answers (an extended Liouville ansatz): Ei, li, erf, erfi, Si, Ci, Shi, Chi, Fresnel S and C, Li₂: ∫eˣ/x = Ei(x), ∫1/log x = li(x), ∫sin(x)/x = Si(x), ∫log(x)/(1 − x) = Li₂(1 − x), ∫exp(eˣ) = Ei(eˣ). `special=False` allows only elementary answers. Algebraic integrands outside the elementary tower (asin and acosh by parts aside) are not decided.
- Definite integrals use the antiderivative and limits at the endpoints (termwise when the whole limit is not decided; rootSum terms at ±∞ by their finite parts, log(x − t) taking the branch iπ (1 − 2[Im t > 0]) at −∞, so ∫_{−∞}^{∞} 1/(x⁴ + x + 1) = −rootSum(t⁴ + t + 1, −iπ sign(Im t)/(4t³ + 1), t)); Gaussian moments P(x) exp(-c x^2) over (-oo, oo) or (0, oo) are evaluated directly. A pole of the integrand inside the interval is refused (the integral diverges), never integrated over.
- The antiderivative is differentiated and compared with f before it is used; otherwise UnsupportedDomainError is raised.
- Algebraic integrands R(x, √P), deg P ≤ 4, and algebraic functions of sin and cos go through `algint` (elliptic integrals in Legendre form: ∫dx/√(1 − k² sin²x) = F(x|k²)); definite integrals of R(x)/√(cubic or quartic) through Carlson's reduction (`elliptic.definite`); see the integration guide.
- Definite integrals beyond antiderivatives (module `wolfsymb.definite`, tried before the antiderivative route): contour integration — rational functions over the real line, rational functions times cos(kx), sin(kx), exp(ikx) (Jordan's lemma; ∫sin(x)/x, ∫sin²x/x² through indented contours), rational functions of sin and cos over a period (z = e^{iθ}), the keyhole contour for x^(a−1) R(x) and R(x) logⁿx over (0, ∞); moments of the complete elliptic integrals (∫₀¹ K(k²) dk = 2G); hyperlogarithms for rational functions times logarithms and polylogarithms over [0, 1], [a, b] or [0, ∞) (`hyperint`: results in multiple zeta values reduced to the Data Mine basis, alternating sums, Catalan's G and dilogarithm values). After the antiderivative route: parametric integrals by creative telescoping (an ODE in the parameter, solved with initial values: ∫₀^∞ e^(−x²) cos(tx) dx), for holonomic integrands — products of a hyperexponential factor and Bessel, Airy, complete elliptic or 1F1/2F1/0F1 functions of rational arguments — by Chyzak's algorithm in Koutschan's ansatz form (`telescoping.holonomicTelescoping`: a Pfaffian system in (x, t), a telescoper and a certificate by exact linear algebra over Q(t)): ∫₀^∞ e^(−ax) J₀(bx) dx = 1/√(a² + b²), ∫₀^∞ e^(−ax²) J₀(bx) dx = √π e^(−b²/8a) I₀(b²/8a)/(2√a); constants of the ODE from values or limits at a point (Laurent coefficients); differentiation under the integral sign, Γ-function and shifted Gaussian integrals; ∫₀^∞ x^(p−1)/(xⁿ + b) dx = b^(p/n − 1) π/(n sin(pπ/n)) directly.
- When every method fails, the most specific refusal is reported instead of "no antiderivative found": a divergence shown by a route (∫₀^∞ e^(−x)/x: "the integral diverges at 0 … (Euler integrals)"; a pole of order ≥ 2 on the axis), then failed conditions; all refusals are in `err.data["refusals"]`.
- Hypergeometric answers (HG-11, `wolfsymb.hypergeom.recognize`): when the elementary and special-function stages find nothing, x^α(A + B x^β)^γ is integrated as the incomplete Beta function x^(α+1)/(α+1) 2F1(−γ, s; s + 1; −B x^β/A), s = (α + 1)/β, and (a + bx)^p (c + dx)^q through u = a + bx (checked by differentiation; R(x, √P) with deg P ≤ 4 stays with the algebraic route). Definite integrals after the antiderivative route: Euler integrals ∫ₗᵘ (x − l)^p (u − x)^q (e + fx)^r = Beta·2F1 and, with exp(λx) for the linear factor, Beta·1F1; over (0, ∞) x^(ν−1)(β + x)^(−μ)(γ + x)^(−ρ) (G&R 3.197.1, Beta·2F1), x^(s−1) e^(−px)(e + cx)^r = Γ(s) U (Laplace type), and the incomplete Beta at the end points. Convergence conditions (Re p > −1, Re q > −1, Re ν > 0, …) and the positivity of the linear factors are decided at the sample point and returned as the region of a piecewise result; outside the strip the formula is refused (the integral diverges there), never used silently.
- An integral that exists only as a Cauchy principal value (simple poles on the real line) is returned as that value with the message W_PRINCIPAL. A parameter-free integral that no method closes is computed to 80+ digits and matched by an integer relation (PSLQ at 50 digits over π, log 2, ζ(3), G, γ, √2, √3, Γ(1/4), …), accepted only when it agrees to 80 digits; it carries the message W_IDENTIFIED (trust "identified (numerical)", not a proof). `definite.lastMethod()` names the method of the last such result. Catalan's constant is the constant `Catalan`.

## Options

| Option | Type | Default | Meaning |
|---|---|---|---|
| `assume` |  | `None` | Region of the parameters in which an elliptic or algebraic integral is evaluated, as a string of inequality chains such as 'a > b > u > c' or '0 < k < 1 && p > 0', or comparison expressions; with None (default) the result is piecewise(value, region, integral(...)) on the region of default sample values. |
| `backend` | str | `'exact'` | backend="arb": the numerical integral as a Ball (wolfsymb.integration.integrate_numeric: certified by Arb's integrator where possible, else a double-exponential estimate with certified=False). After the rules (plan P7, wolfsymb.risch): Risch-Norman, the transcendental Risch algorithm for exp/log towers (trigonometric functions through exp(i x)) and special-function answers (Ei, li, erf, erfi, Si, Ci, Shi, Chi, Fresnel, Li2). |
| `digits` | int | `30` | correct significant digits of numerical results |
| `special` | bool | `True` | An indefinite integral proved not elementary raises NonElementaryError with the proof; special=False allows elementary answers only. |

## Returns

An expression. Without `assume`, a definite integral whose value depends on the region of its parameters is `piecewise(value, region, integral(f, x, a, b))`; a result valid under a convergence condition is `piecewise(value, condition, divergent())`.

## Conventions

- elliptic integrals in Mathematica's parameter m = k^2 (ellipticF(phi, m))
- principal branches; an antiderivative holds on the interval around the sample point it was built at (between singularities and branch points of the integrand)

## Errors

- `E_BUDGET_TIME`: a time budget ran out
- `E_NOT_ELEMENTARY`: the transcendental Risch algorithm proves that the indefinite integral is not elementary (and no special-function answer was found or allowed)
- `E_UNSUPPORTED_DOMAIN`: no antiderivative found, or a result that disagrees with the numerical integral

## Related

`dsolve` · `diff` · `limit` · `integration.integrate_numeric` · `elliptic.definite` · `root_sum`
```

## Related functions

[`help`](help.md) · [`options`](options.md)

## Guides

[Expressions, syntax and contexts](guide-core.md)
