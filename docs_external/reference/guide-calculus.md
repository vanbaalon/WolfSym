# Calculus, series, limits and numerics

Exact differentiation on the shared expression graph (forward mode, all orders at once by Leibniz'
rule and ODE recurrences, reverse mode for gradients), a lazy power-series engine with Puiseux
exponents, logarithmic terms and non-analytic prefactors (asymptotic expansions at infinity,
Stirling's series, Stieltjes constants at ζ(1)), inverse and weighted multivariate series, limits
read off leading terms, the built-in elementary and special functions with their exact (L0) values,
and numerical evaluation in certified ball arithmetic (Arb).

## Derivatives

- [`diff`](diff.md) — the exact derivative ∂f/∂x.
- [`gradient`](gradient.md) — the list [∂f/∂x₁, …, ∂f/∂xₙ], by reverse-mode differentiation.
- [`jacobian`](jacobian.md) — the m × n matrix ∂fᵢ/∂xⱼ (rows for functions, columns for variables).
- [`hessian`](hessian.md) — the symmetric matrix of second derivatives ∂²f/∂xᵢ∂xⱼ.
- [`derivatives_at`](derivatives_at.md) — [f(a), f'(a), …, f⁽ⁿ⁾(a)] from one Taylor expansion at a.

## Series

- [`series`](series.md) — the series of f at x = a with the terms of exponent ≤ n (Mathematica's `Series[f, {x, a, n}]`).
- [`Series`](Series-class.md) — a truncated series: prefactor · Σ c_k t^(k/den) + O(t^(end/den)), returned by `series`.
- [`Series.coefficient`](Series.coefficient.md) — the coefficient of t^k (k an integer or a Fraction), like Mathematica's `SeriesCoefficient`.
- [`Series.terms`](Series.terms.md) — the nonzero terms as a list of (exponent, coefficient), exponents as Fractions.
- [`Series.truncate`](Series.truncate.md) — the series without its O-term, as an expression (prefactor included).
- [`Series.diff`](Series.diff.md) — the derivative d/dx of the series, term by term (the remainder order drops by one).
- [`Series.inverse`](Series.inverse.md) — the series of the inverse function x(y) at y = b₀, for s = b₀ + b₁(x − a) + … with b₁ ≠ 0.
- [`Series.map_coefficients`](Series.map_coefficients.md) — a series with the same exponents and remainder and the coefficients replaced by f(c).
- [`Series.to_text`](Series.to_text.md) — the series as text: "surface" (default), "mathematica" (`SeriesData[...]`) or "latex".
- [`SeriesSum`](SeriesSum.md) — a sum of series with different non-analytic prefactors, returned by `series` when the terms of a sum cannot share one prefactor.
- [`inverse_series`](inverse_series.md) — the series of the inverse function, in the same variable (Mathematica's `InverseSeries[s]`).
- [`asymptotic`](asymptotic.md) — the leading term of f as x → +∞ (an expression).
- [`asymptotic_solve`](asymptotic_solve.md) — the branches y(x) of the polynomial equation F(x, y) = 0 as x → +∞, up to n terms c·x^a each.
- [`series_weighted`](series_weighted.md) — the multivariate expansion of f keeping the terms of total weight ≤ n.
- [`GradedSeries`](GradedSeries.md) — a multivariate expansion truncated by weight, returned by `series_weighted`.

## Limits

- [`limit`](limit.md) — the two-sided limit of f as x → a.
- [`limit_multivariate`](limit_multivariate.md) — the limit of f as the variables tend to the point (finite values, `oo`, `-oo`).
- [`directional_limit`](directional_limit.md) — the limit of f as x → a with Mathematica's `Direction` vocabulary.
- [`max_limit`](max_limit.md) — the upper limit (lim sup) of f as x → a (a finite point, `oo` or `-oo`).
- [`min_limit`](min_limit.md) — the lower limit (lim inf) of f as x → a; see `max_limit`.
- [`DirectedInfinity`](DirectedInfinity.md) — an infinite limit in the complex direction z (a unit number): |f| → ∞ with arg f → arg z, like Mathematica's `DirectedInfinity[z]`.

## Elementary and special functions

- [`exp`](exp.md) — the exponential function eᶻ.
- [`log`](log.md) — the natural logarithm (principal branch, cut along (−∞, 0]).
- [`sqrt`](sqrt.md) — the principal square root z^(1/2) (a power, not a function head).
- [`sin`](sin.md) — the sine function.
- [`cos`](cos.md) — the cosine function.
- [`tan`](tan.md) — the tangent function.
- [`sec`](sec.md) — the secant 1/cos(z).
- [`sinh`](sinh.md) — the hyperbolic sine.
- [`cosh`](cosh.md) — the hyperbolic cosine.
- [`tanh`](tanh.md) — the hyperbolic tangent.
- [`sech`](sech.md) — the hyperbolic secant 1/cosh(z).
- [`asin`](asin.md) — the inverse sine (principal branch).
- [`acos`](acos.md) — the inverse cosine (principal branch).
- [`atan`](atan.md) — the inverse tangent (principal branch).
- [`asinh`](asinh.md) — the inverse hyperbolic sine.
- [`acosh`](acosh.md) — the inverse hyperbolic cosine.
- [`atanh`](atanh.md) — the inverse hyperbolic tangent.
- [`acot`](acot.md) — atan(1/z): Mathematica's ArcCot[z] on its principal branch.
- [`asec`](asec.md) — acos(1/z): Mathematica's ArcSec[z] on its principal branch.
- [`acsc`](acsc.md) — asin(1/z): Mathematica's ArcCsc[z] on its principal branch.
- [`acoth`](acoth.md) — atanh(1/z): Mathematica's ArcCoth[z] on its principal branch.
- [`asech`](asech.md) — acosh(1/z): Mathematica's ArcSech[z] on its principal branch.
- [`acsch`](acsch.md) — asinh(1/z): Mathematica's ArcCsch[z] on its principal branch.
- [`gamma`](gamma.md) — Euler's Gamma function Γ(z) (FacetIR head `Gamma`).
- [`polygamma`](polygamma.md) — the polygamma function ψ⁽ᵐ⁾(z) = dᵐ⁺¹ log Γ(z)/dzᵐ⁺¹; polygamma(0, z) is the digamma ψ(z).

## Error, Bessel, Airy, elliptic and exponential integrals

- [`erf`](erf.md) — the error function 2/√π ∫₀ᶻ e^(−t²) dt (entire).
- [`besselJ`](besselJ.md) — Bessel functions of the first and second kind.
- [`airyAi`](airyAi.md) — the Airy functions (entire).
- [`parabolicCylinderD`](parabolicCylinderD.md) — Weber's parabolic cylinder function D_ν(z) (entire in z).
- [`ellipticK`](ellipticK.md) — the complete elliptic integral of the first kind, parameter m.
- [`expIntegralEi`](expIntegralEi.md) — the exponential integral Ei(z) = −PV∫_{−z}^∞ e^(−t)/t dt.

## Special functions of integration (Si, Ci, li, erfi, Fresnel, Li₂)

- [`sinIntegral`](sinIntegral.md) — the sine integral Si(z) = ∫₀ᶻ sin(t)/t dt (entire).
- [`logIntegral`](logIntegral.md) — the logarithmic integral li(z) = Ei(log z) = PV∫₀ᶻ dt/log t.
- [`erfi`](erfi.md) — the imaginary error function erfi(z) = −i erf(iz) = 2/√π ∫₀ᶻ e^(t²) dt (entire).
- [`fresnelS`](fresnelS.md) — the Fresnel integral S(z) = ∫₀ᶻ sin(πt²/2) dt (entire).
- [`polyLog`](polyLog.md) — the polylogarithm Li_s(z) = Σ_{k≥1} zᵏ/kˢ, order first; polyLog(2, z) is the dilogarithm.

## Complex parts and phase

- [`re`](re.md) — the real part of z.
- [`im`](im.md) — the imaginary part of z.
- [`conjugate`](conjugate.md) — the complex conjugate of z.
- [`modulus`](modulus.md) — the modulus |z|; `wolfsymb.abs(z)` is the same for expressions (and Python's `abs` on Python numbers, so `from wolfsymb import *` leaves `abs(-3)` alone).
- [`arg`](arg.md) — the principal argument of z, in (−π, π].
- [`atan2`](atan2.md) — the angle of the point (x, y) in (−π, π], for real x, y; y first, as C's atan2.

## Predicates and piecewise

- [`lt`](lt.md) — a < b for real values.
- [`eq`](eq.md) — the predicate a = b.
- [`and_`](and_.md) — the conjunction c1 ∧ c2 ∧ … of conditions (three-valued).
- [`not_`](not_.md) — negation of a predicate.
- [`piecewise`](piecewise.md) — the first value whose condition holds, else the default.
- [`truth`](truth.md) — True, False or Unknown.

## Real scalar helpers

- [`floor`](floor.md) — the greatest integer ≤ x.
- [`sign`](sign.md) — −1, 0 or 1 for real x (not the phase of a complex number).
- [`minimum`](minimum.md) — the least of real values.
- [`discontinuities`](discontinuities.md) — predicates that hold where e may jump or have a kink in the real variable x.

## Numerical evaluation

- [`evaluate`](evaluate.md) — substitutes exact values (backend "exact", the default) and returns an expression.
- [`Ball`](Ball.md) — a numerical value in ball arithmetic returned by `evaluate(..., backend="arb")`: decimal midpoints and a radius.
- [`evaluate_batch`](evaluate_batch.md) — ball values of the outputs at each point (a row of values for the input symbols), with a status per point and output: a `BatchResult`.
- [`evaluate_box`](evaluate_box.md) — outward enclosures of the outputs over whole boxes of inputs: a `BoxResult`.
- [`function_catalogue`](function_catalogue.md) — for every typed function head: identity, arity, domain, branch convention and the evaluators that implement it.
- [`domain_info`](domain_info.md) — where e is defined and where its principal branches jump: a `DomainInfo` of entries with typed predicates and provenance.

## Tutorial

```python
from wolfsymb import *
x, u, a = symbols("x u a")
diff(sin(x) * exp(x**2), x)                  # forward mode on the DAG
diff(exp(x) * sin(x), x, 6)                  # all orders at once: -8*cos(x)*exp(x)
gradient(x * u * sin(x * u), [x, u])         # reverse mode: one pass for all variables
series(sin(x) / x, x, 0, 6)                  # Mathematica's Series[f, {x, 0, 6}]
series(gamma(u + a) / gamma(u), u, oo, 2)    # Stirling: u^a (1 + ...)
series(zeta(1 + x), x, 0, 1)                 # Laurent series with Stieltjes constants
inverse_series(series(x * exp(x), x, 0, 5))  # Lambert W: x - x^2 + 3 x^3/2 - ...
limit((1 + 1/x)**x, x, oo)                   # exp(1)
max_limit(sin(x), x, oo), min_limit(sin(x), x, oo)   # 1 and -1: limsup and liminf of an oscillation
evaluate(gamma(rational(1, 3)), backend="arb", digits=30)   # certified ball
```
