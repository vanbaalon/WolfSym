# info

> `info(name)`  
> the help entry of a function as an object: `.usage`, `.options`, `.examples`, `.to_json()`; it renders as the full page in notebooks.
>
> `info(f)`  
> the same for a function object (`info(integrate)`); its name is looked up.

*Module:* `wolfsymb`

## Details

- The result is a `HelpEntry`. Its attributes are the fields of the reference record: `name`, `summary`, `usage` (a list of [form, meaning]), `details`, `options` ({name: {type, default, doc}}), `returns`, `conventions`, `errors` ({code: when}), `aliases`, `category`, `related`, `status`, `trust`, `examples` (by section, with the real outputs) and `numerics` (domain, branch and evaluators of built-in heads).
- `print(e)` and `repr(e)` give the usage card; `e.markdown()` (and the notebook display) the full page; `e.to_json()` the record as a dict, the same data as `wolfsymb help NAME --json`.
- Names resolve as in `help`: case-insensitively, through script names, Mathematica names and siblings documented on one page. An unknown name raises `KeyError` whose message lists the nearest names.
- In scripts `info(name)` returns the full page as text.

## Examples

### Basic examples

```python
e = info('integrate')
e.summary
```
```text
= Antiderivative or definite integral of f in x; every result is checked before it is returned.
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

### Scope

```python
info(integrate).usage[0]
```
```text
= ['integrate(f, x)', 'an antiderivative of f in x (no constant).']
```

```python
info('Integrate').name  # the Mathematica name
```
```text
= integrate
```

```python
sorted(info('integrate').to_json())[:6]
```
```text
= ['algorithms', 'aliases', 'args', 'category', 'conventions', 'definition']
```

### Possible issues

```python
# raises: an unknown name lists the nearest ones
info('integrat')
```
```text
! KeyError: "no help for 'integrat'; did you mean integrate, nintegrate, floor, integerQ, sinIntegral?"
```

### Scripts

```ws
info("integrate")
```
```text
# integrate

`integrate(f, x)`  
an antiderivative of f in x (no constant).

`integrate(f, x, assumptions=conditions, report=True)`  
scoped refinement plus retained input-domain and residual-assumption metadata.

`integrate(f, x, a, b)`  
the definite integral from a to b (a, b may be -oo, oo).

`integrate(f, x, a, b, assume="a > b > u > c")`  
a definite integral with parameters, valid in the stated region.

`integrate(f, x, a, b, backend="arb", digits=30)`  
the numerical value as a certified `Ball`.

`integrate(f, x, special=False)`  
an elementary antiderivative only; NonElementaryError with a proof when none exists.

`integrate(f, x, rational_forms="radicals")`  
logarithmic parts of rational integrals as explicit real forms whatever their size.

`integrate(f, x, real=True)`  
logarithms of real functions that change sign written as log(u²)/2 (= log|u|): integrate(1/x, x, real=True) = log(x²)/2.

Also: `Integrate`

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

## Options

| Option | Type | Default | Meaning |
|---|---|---|---|
| `assume` |  | `None` | region of the parameters, as a string of inequality chains ("a > b > u > c", "0 < k < 1 && p > 0") or comparison expressions. Sample values inside it orient the factors of elliptic integrals, decide convergence conditions and the half plane of parameter-dependent poles; the result holds on that region. None (default): the result is piecewise(value, region, integral(...)) on the region of default sample values. |
| `assumptions` |  | `None` | Stage 2 scoped predicates or Assumptions; distinct from the legacy assume region-selection option. Unsupported facts remain residual constraints. For definite integration these may constrain parameters, but assumptions on the integration variable are rejected until interval-wide validity can be proved; use the bounds for its domain. |
| `backend` | str | `'exact'` | "exact" (default): a closed form, checked; "arb": the numerical value of a definite integral as a `Ball` (`integration.integrate_numeric`: certified by Arb's integrator where it applies, else a double-exponential estimate whose `.certified` is False). "arb" needs both limits; any other value raises UnsupportedDomainError. |
| `digits` | int | `30` | correct significant digits of the Ball returned with backend="arb" (default 30); ignored by the exact backend. |
| `rational_forms` | str | `'auto'` | how logarithmic parts of rational integrals are written. "auto" (default): real logarithms and arctangents of polynomials (Rioboo; radicals, real radical towers Q(sqrt a, sqrt b, ...) or cos/sin of rational multiples of pi) when that form is verified and has at most max(600, 3 x the rootSum's) leaves, and forms needing a non-pure cubic (Cardano, cosine form) only when not longer than the rootSum; otherwise rootSum. "radicals": the shortest verified explicit form, up to 20000 leaves. "rootsum": rootSum for every part whose residue polynomial has degree >= 3. |
| `real` | bool | `False` | False (default): the antiderivative keeps Mathematica's convention, integrate(1/x, x) = log(x) (complex by the constant iπ for x < 0); logarithms of transcendental or algebraic functions that change sign are always made real by `realform`. True: every log(u) of a real u that is negative somewhere on the real domain of f becomes log(u²)/2 (same derivative u'/u, real on both sides); checked numerically, and left alone when the check fails. |
| `report` | bool | `False` | False: the existing expression/Ball return. True: value, assumptions, residual_assumptions and required_conditions from the retained input domain. |
| `special` | bool | `True` | True (default): special-function answers (Ei, li, erf, erfi, Si, Ci, Shi, Chi, Fresnel, Li₂, hypergeometric) are allowed when no elementary antiderivative exists; False: elementary answers only, and an integral that the Risch algorithm proves non-elementary raises NonElementaryError (E_NOT_ELEMENTARY) with the proof in `err.data["proof"]`. |

## Returns

An expression. Without `assume`, a definite integral whose value depends on the region of its parameters is `piecewise(value, region, integral(f, x, a, b))`; a result valid under a convergence condition is `piecewise(value, condition, divergent())`. With backend="arb" a `Ball`. With report=True, a dictionary containing the value and scoped/domain metadata.

## Conventions

- elliptic integrals in Mathematica's parameter m = k^2 (ellipticF(phi, m)); Gradshteyn-Ryzhik's modulus k is converted by `elliptic.GR`
- principal branches; an antiderivative holds on the interval around the sample point it was built at (between singularities and branch points of the integrand); real integrands get real antiderivatives, continuous wherever the integrand is finite, except log x for 1/x and logarithms of polynomials
- no integration constant; the antiderivative of a rational function is the one Hermite and Lazard-Rioboo-Trager give (Mathematica's form up to a constant)
- a divergent integral with simple real poles is returned as its Cauchy principal value with the message W_PRINCIPAL; a numerically identified value carries W_IDENTIFIED

## Errors

- `E_BUDGET_TIME`: a time budget ran out
- `E_NOT_ELEMENTARY`: the transcendental Risch algorithm proves that the indefinite integral is not elementary (and no special-function answer was found, or special=False)
- `E_UNSUPPORTED_DOMAIN`: no method applies (the message names the most specific refusal: a divergence, a pole inside the interval, a failed condition; all refusals in `err.data["refusals"]`), or a candidate disagrees with the numerical integral

## Related

`dsolve` · `diff` · `limit` · `integration.integrate_numeric` · `elliptic.definite` · `root_sum` · `algint.pseudoelliptic` · `risch.decide` · `residues.residueIntegral` · `hyperint.hyperlogIntegrate` · `telescoping.holonomicODE` · `definite.identifyIntegral` · `definite.lastMethod` · `summation.closed_sum`
```

## Related functions

[`help`](help.md) · [`options`](options.md) · [`search`](search.md)

## Guides

[Expressions, syntax and contexts](guide-core.md)
