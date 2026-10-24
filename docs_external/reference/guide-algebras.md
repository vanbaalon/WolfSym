# Commutative quotients and noncommutative algebras

Algebras with relations: commutative quotient rings over ℚ(i)(parameters) with canonical normal
forms, inverses, minimal polynomials and certified series on a chosen branch (Zhukovsky variables),
and noncommutative algebras given by generators and relations, with indexed families (Virasoro modes),
Ore generators (shift and differential operators), confluence checks and bounded Knuth–Bendix completion.

## Quotient rings and Zhukovsky variables

- [`quotient_ring`](quotient_ring.md) — the commutative quotient ring K[generators]/(relations) over K = ℚ(i)(parameters).
- [`QuotientRing`](QuotientRing.md) — a commutative quotient ring over ℚ(i)(parameters); usually built with `quotient_ring`.
- [`QuotientRing.reduce`](QuotientRing.reduce.md) — the canonical normal form of e in the quotient ring R (also `R(e)`).
- [`QuotientRing.is_zero`](QuotientRing.is_zero.md) — True when e is zero in the quotient ring R.
- [`QuotientRing.equal`](QuotientRing.equal.md) — True when a and b are equal in the quotient ring R.
- [`QuotientRing.inverse`](QuotientRing.inverse.md) — the inverse of e in the quotient ring R, in normal form.
- [`QuotientRing.minimal_polynomial`](QuotientRing.minimal_polynomial.md) — the minimal polynomial of e over K = ℚ(i)(parameters), in the variable t.

## Gröbner bases and backends

- [`QuotientRing.basis`](QuotientRing.basis.md) — the reduced Gröbner basis of the ideal over K = ℚ(i)(parameters).
- [`QuotientRing.dimension`](QuotientRing.dimension.md) — the dimension of R as a vector space over K = ℚ(i)(parameters), or None when it is infinite.
- [`QuotientRing.standard_monomials`](QuotientRing.standard_monomials.md) — the monomials not divisible by any leading monomial of the basis: a K-basis of R.

## Branches and certified series

- [`QuotientRing.branch`](QuotientRing.branch.md) — the root of gen's defining polynomial whose expansion starts with L, as a series in the parameter var at point.
- [`QuotientRing.series`](QuotientRing.series.md) — the series of the ring element e in var with each listed generator replaced by its chosen branch.

## Defining noncommutative algebras

- [`algebra`](algebra.md) — a noncommutative algebra given by generators and relations; elements multiply with `*`.
- [`Algebra.gen`](Algebra.gen.md) — the generator called name.
- [`Algebra.parse`](Algebra.parse.md) — the element written in text, in normal form (also `A(text)`).
- [`NCElement`](NCElement.md) — an element of a noncommutative algebra: a sum of coefficient × word, always in normal form.
- [`NCElement.terms`](NCElement.terms.md) — the terms of e as a list of (word as a list of generators, coefficient), largest word first.
- [`NCElement.to_expr`](NCElement.to_expr.md) — e as an expression: a sum of coefficient * ncmul(generators...).

## Built-in families

- [`weyl_algebra`](weyl_algebra.md) — the oscillator (Weyl) algebra with [a, ad] = 1; normal ordering puts ad before a.
- [`lie_algebra`](lie_algebra.md) — the universal enveloping algebra of a Lie algebra, with PBW normal ordering.
- [`clifford_algebra`](clifford_algebra.md) — the Clifford algebra {g_i, g_j} = 2·metric[i][j] on generators g0, g1, ….
- [`grassmann_algebra`](grassmann_algebra.md) — the exterior (Grassmann) algebra on anticommuting generators: θ_i θ_j = −θ_j θ_i, θ_i² = 0.
- [`q_commuting_algebra`](q_commuting_algebra.md) — generators with x_i x_j = q x_j x_i for i < j (the quantum plane for two generators).
- [`q_oscillator`](q_oscillator.md) — the q-deformed oscillator a·ad − q·ad·a = 1.
- [`shift_algebra`](shift_algebra.md) — shift operators S·f(u) = f(u + I)·S with the inverse Si (S·Si = Si·S = 1).
- [`differential_algebra`](differential_algebra.md) — differential operators with D·f(x) = f(x)·D + f′(x).
- [`virasoro_algebra`](virasoro_algebra.md) — the Virasoro algebra [L(m), L(n)] = (m − n) L(m + n) + c/12 (m³ − m) δ_{m+n,0}.

## Commutators and confluence

- [`commutator`](commutator.md) — the commutator a·b − b·a of two algebra elements, in normal form.
- [`anticommutator`](anticommutator.md) — the anticommutator a·b + b·a of two algebra elements, in normal form.
- [`Algebra.check_confluence`](Algebra.check_confluence.md) — reduces every critical overlap two ways and reports whether normal forms are unique: {confluent, checked, failures, complete, added, proved, proof}.
- [`Algebra.prove_confluence`](Algebra.prove_confluence.md) — a proof of confluence for all labels of the indexed families: {proved, method, reason}.
- [`Algebra.rules`](Algebra.rules.md) — the word rules as (left-hand word as a list of generators, right-hand side).

## Tutorial

```python
from wolfsymb import *
xp, xm, u, g = symbols("xp xm u g")
R = quotient_ring([xp, xm], [g*xp**2 - (u + I/2)*xp + g, g*xm**2 - (u - I/2)*xm + g])
R.reduce(xp + 1/xp)                       # (u + 1/2 * I) / g
R.inverse(xp - xm)                        # canonical, by fraction-free elimination
R.series(xp/xm, u, oo, order=3, branches={xp: u/g, xm: u/g})   # certified expansion at u -> oo

W = weyl_algebra()                        # [a, ad] = 1, normal ordering ad before a
W.a**2 * W.ad**2                          # ad^2**a^2 + 4*ad**a + 2
V = virasoro_algebra()
commutator(V.L(2), V.L(-2))               # 4*L(0) + c / 2
S = shift_algebra("u")                    # S*f(u) = f(u + I)*S
S.S * u                                   # (u + I)*S
algebra(["x", "y"], ["x*y = y", "y*x = x"]).check_confluence()["confluent"]   # False
```
