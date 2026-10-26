# Hypergeometric functions

The hypergeometric heads 0F1, 1F1 (Kummer M), U (Tricomi), 2F1 (Gauss) with their regularized forms and the
generalized pFq, with Mathematica's names, argument order and principal values (2F1: cut (1, ∞), continuous
from below; U: cut (−∞, 0]). Values are certified balls by Arb (acb_hypgeom), with the exact-integer-difference
flags of 2F1 and terminating series summed exactly; the ordinary functions raise ParameterPole at a genuine
lower-parameter pole, where the regularized forms are finite. Derivatives and series in z are closed forms;
hyper_simplify rewrites special cases (polynomials, elementary, Bessel, erf, incomplete gamma, elliptic K/E,
Gauss/Kummer/Bailey values) only when their preconditions are decided. 341 reference points agree with
Mathematica 15 to at least 45 digits, including the points on the cuts. `evaluate(..., backend='arb')` is Arb's direct method; `hyper_eval` plans a certified route also where it stops (q+1Fq at |z| >= 1 and at z = 1, far parameter shifts, resonant limits, divergent series under a stated summation) and says how (`plan.explain()`). Appell heads take `convention='principal'` (the radial continuation, cuts from below; default) or `'mathematica'` (Mathematica's AppellF3 sheet where its rule is known). User guide: docs_external/hypergeometric.md.

## Heads

- [`hypergeometric0F1`](hypergeometric0F1.md) — the confluent hypergeometric limit function ₀F₁(; b; z) = Σ zᵏ/((b)ₖ k!).
- [`hypergeometric1F1`](hypergeometric1F1.md) — Kummer's confluent hypergeometric function M(a, b, z) = ₁F₁(a; b; z).
- [`hypergeometricU`](hypergeometricU.md) — Tricomi's confluent hypergeometric function U(a, b, z), the solution of Kummer's ODE with U ~ z^(−a) at infinity.
- [`hypergeometric2F1`](hypergeometric2F1.md) — Gauss's hypergeometric function ₂F₁(a, b; c; z) = Σ (a)ₖ(b)ₖ/(c)ₖ zᵏ/k!.
- [`hypergeometricPFQ`](hypergeometricPFQ.md) — the generalized hypergeometric function ₚF_q(a₁…aₚ; b₁…b_q; z) = Σ ∏(aᵢ)ₖ/∏(bⱼ)ₖ zᵏ/k!.

## Regularized forms

- [`hypergeometric0F1Regularized`](hypergeometric0F1Regularized.md) — ₀F₁(; b; z)/Γ(b), entire in b and z.
- [`hypergeometric1F1Regularized`](hypergeometric1F1Regularized.md) — ₁F₁(a; b; z)/Γ(b), entire in a, b and z.
- [`hypergeometric2F1Regularized`](hypergeometric2F1Regularized.md) — ₂F₁(a, b; c; z)/Γ(c), entire in a, b and c.
- [`hypergeometricPFQRegularized`](hypergeometricPFQRegularized.md) — ₚF_q(a; b; z)/∏Γ(bⱼ), finite at the lower-parameter poles.

## The engine

- [`hyper`](hyper.md) — the hypergeometric function pFq(a; b; z) as a head (0F1, 1F1, 2F1 or hypergeometricPFQ).
- [`hyper_eval`](hyper_eval.md) — a HyperResult: the value (a certified ball, or the exact number), its trust label, the plan.
- [`hypergeom.hyper_plan`](hypergeom.hyper_plan.md) — the evaluation plan of one hypergeometric head: the chosen route, its nodes and the rejected alternatives.
- [`hyper_simplify`](hyper_simplify.md) — expr with hypergeometric heads replaced by closed forms where a special case applies and its precondition is decided.

## Appell functions

- [`appellF1`](appellF1.md) — Appell's F1(a; b1, b2; c; x, y) = Σ (a)_{m+n}(b1)_m(b2)_n/((c)_{m+n} m! n!) x^m y^n (Mathematica AppellF1).
- [`appellF2`](appellF2.md) — Appell's F2(a; b1, b2; c1, c2; x, y) = Σ (a)_{m+n}(b1)_m(b2)_n/((c1)_m (c2)_n m! n!) x^m y^n (Mathematica AppellF2).
- [`appellF3`](appellF3.md) — Appell's F3(a1, a2; b1, b2; c; x, y) = Σ (a1)_m(a2)_n(b1)_m(b2)_n/((c)_{m+n} m! n!) x^m y^n (Mathematica AppellF3).
- [`appellF4`](appellF4.md) — Appell's F4(a, b; c1, c2; x, y) = Σ (a)_{m+n}(b)_{m+n}/((c1)_m (c2)_n m! n!) x^m y^n (Mathematica AppellF4).

## Parameter derivatives

- [`hypergeom.pfq_derivative_node`](hypergeom.pfq_derivative_node.md) — ∂^μ1/∂a1^μ1 ⋯ ∂^νq/∂bq^νq pFq(a; b; z) as the derivative node hypergeometricPFQDerivative (the fixed heads' derivative heads for 0F1, 1F1, 2F1).

## Results, plans and batches

- [`hypergeom.HyperResult`](hypergeom.HyperResult.md) — the result of hyper_eval: value, trust, plan, digits, sheet, path, warnings, enclosure, relation, method, crosscheck.
- [`hypergeom.Plan`](hypergeom.Plan.md) — an evaluation plan from hyper_plan: the chosen route, the candidates with status and reason, cost and condition estimates; explain(), execute(digits), replay(), to_dict().
- [`hypergeom.hyper_eval_batch`](hypergeom.hyper_eval_batch.md) — hyper_eval of every expression with the plan cache on: nearby inputs with the same signature reuse the method of the first plan.
- [`hypergeom.plan_appell`](hypergeom.plan_appell.md) — the plan of an Appell head with numerical arguments: special_case, appell_series, pfaffian_transport or mpmath (what hyper_plan does for appellF1..F4).

## Tutorial

```python
from wolfsymb import *
x, a, b, c = symbols("x a b c")
F = hyper([a, b], [c], x)                       # hypergeometric2F1(a, b, c, x)
diff(F, x)                                      # a b/c 2F1(a+1, b+1; c+1; x)
series(F, x, 0, 2)                              # 1 + a b x/c + ...
evaluate(hypergeometric2F1(Fraction(1, 3), Fraction(1, 2), Fraction(1, 5), 3), backend="arb", digits=30)
hyper_simplify(hyper([-2, b], [c], x))          # 1 - 2 b x/c + b (b+1) x^2/(c (c+1))
hyper_simplify(hyper([Fraction(1, 2), Fraction(1, 2)], [2], 1))   # Gauss: 4/pi
hyper_eval(hyper([1, 1], [0], x, regularized=True), z=0).trust   # 'symbolically_certified'
```
