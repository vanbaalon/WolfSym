# η-functions, zeta values and polylogarithms

The special functions of weak-coupling Quantum Spectral Curve computations: the η-functions
(nested sums with shifted arguments) and their algebra, multiple zeta values and Euler sums with
exact reduction to a basis, harmonic and multiple polylogarithms in certified ball arithmetic, and
integer-relation discovery with explicit trust levels.

## η-functions

- [`eta`](eta.md) — the η-function η_{s1,…,sk}(u); a negative index is a twisted (alternating) slot.
- [`EtaAlgebra`](EtaAlgebra.md) — the algebra of rational functions of u times η-functions of u + c, with canonical forms, products, shifts, derivatives and Σ.
- [`EtaAlgebra.canonical`](EtaAlgebra.canonical.md) — the canonical form of an expression built from rational functions of u and η-functions.
- [`EtaAlgebra.shift`](EtaAlgebra.shift.md) — F(u + d) in canonical form, for a Gaussian rational d.
- [`EtaAlgebra.product`](EtaAlgebra.product.md) — the canonical form of f·g (quasi-shuffle within each shift class).
- [`EtaAlgebra.diff`](EtaAlgebra.diff.md) — the derivative dF/du in canonical form.
- [`EtaAlgebra.Sigma`](EtaAlgebra.Sigma.md) — Σ[F], the inverse of the difference operator: `Σ[F](u + i) − Σ[F](u) = F(u)` (default convention).
- [`EtaAlgebra.large_u`](EtaAlgebra.large_u.md) — the asymptotic series of f at u → ∞ through u^(−n).
- [`EtaAlgebra.small_u`](EtaAlgebra.small_u.md) — the Laurent series at u = 0 through u^n, with zeta values reduced to the Data Mine basis.
- [`EtaAlgebra.terms`](EtaAlgebra.terms.md) — the canonical form as a list of (coefficient, [(shift, word), …]).
- [`EtaAlgebra.summary`](EtaAlgebra.summary.md) — a size report: terms, distinct words, maximal weight and depth, shift classes.
- [`EtaAlgebra.check_numeric`](EtaAlgebra.check_numeric.md) — the largest relative difference of lhs and rhs at random complex points (ball arithmetic).
- [`eta.stuffle`](eta.stuffle.md) — the quasi-shuffle (stuffle) product of two words, as {word: multiplicity}.

## Exact η-series packets

- [`EtaAlgebra.taylor`](EtaAlgebra.taylor.md) — η_w(u + i m) at u = 0 through u^n as an exact EtaSeries, for any integer m (poles included for m ≤ 0).
- [`EtaAlgebra.laurent`](EtaAlgebra.laurent.md) — the exact Laurent series of f at u = 0 through u^n; f is built from rational functions of u, eta(u + I m, ...), exp, log and integer powers.
- [`EtaAlgebra.depth_plan`](EtaAlgebra.depth_plan.md) — how deep each eta(u + I m, w) in f must be expanded for the coefficient of u^n of f, without computing.
- [`EtaAlgebra.from_coefficients`](EtaAlgebra.from_coefficients.md) — the EtaSeries c0 u^v + c1 u^(v+1) + … , exact modulo u^(v + len).
- [`EtaAlgebra.zhukovsky`](EtaAlgebra.zhukovsky.md) — the series in w of [h^k] Σ_r h^r f_r(w + h/w) for k = 0..K, from the series f_r(w).
- [`eta.EtaSeries`](eta.EtaSeries.md) — truncated arithmetic of exact Laurent series in u with MZV coefficients.

## Multiple zeta values and Euler sums

- [`zeta`](zeta.md) — the Riemann zeta function ζ(s).
- [`mzv`](mzv.md) — the multiple zeta value or Euler sum with indices s (negative = alternating slot); depth 1 keeps the alternating meaning.
- [`zeta_reduce`](zeta_reduce.md) — rewrites every multiple zeta value in e (expression or series) in the Data Mine basis.
- [`zeta_basis`](zeta_basis.md) — the irreducible MZVs of weight ≤ w used by zeta_reduce, as index tuples.
- [`eta.zeta_reduce_check`](eta.zeta_reduce_check.md) — the largest |ζ(w) − reduction(w)| over the words, both evaluated with Arb: an exactness check.
- [`eta.zeta_stats`](eta.zeta_stats.md) — the counters of the MZV/η layer: words reduced, table loads (lazy), builds and their seconds, refusals by code, η requests, self-checks, the weight cap and the build policy.
- [`eta.zeta_max_weight`](eta.zeta_max_weight.md) — the MZV weight cap (20 by default, $WOLFSYMB_MAX_ZETA_WEIGHT); the C++ kernel is its only source.
- [`eta.set_zeta_max_weight`](eta.set_zeta_max_weight.md) — raises or lowers the weight cap (2 ≤ w ≤ 30). Weights above the cached tables need a build: `wolfsymb zeta-tables build w`.
- [`eta.set_zeta_table_builds`](eta.set_zeta_table_builds.md) — a reduction that needs a table that is neither loaded nor on disk raises E_ETA_TABLES at once instead of starting a build (minutes to hours from weight 17).
- [`eta.zeta_tables_cached`](eta.zeta_tables_cached.md) — whether every reduction table up to weight w is loaded or on disk, so no build is needed.

## Single-valued and motivic MZVs

- [`mzv_motivic.zeta_sv`](mzv_motivic.zeta_sv.md) — the single-valued MZV zetaSV(s1, …, sk) = sv(ζ(s1, …, sk)) as an expression.
- [`mzv_motivic.zeta_sv_expand`](mzv_motivic.zeta_sv_expand.md) — every zetaSV(...) in e written in ordinary MZVs (Data Mine basis), expanded.
- [`mzv_motivic.to_zeta_sv`](mzv_motivic.to_zeta_sv.md) — e (a polynomial in MZVs, weight-0 symbols as coefficients) in the single-valued basis: products of zetaSV(g), g the odd-weight Data Mine generators.
- [`mzv_motivic.zeta_sv_numeric`](mzv_motivic.zeta_sv_numeric.md) — the value of e (zetaSV and MZVs), a certified Arb ball.
- [`mzv_motivic.is_single_valued`](mzv_motivic.is_single_valued.md) — whether e lies in the algebra of single-valued MZVs.
- [`mzv_motivic.zeta_sv_generators`](mzv_motivic.zeta_sv_generators.md) — the odd-weight Data Mine generators of weight ≤ w; zetaSV of them, and their products, span the single-valued MZVs.
- [`mzv_motivic.zeta_derivative`](mzv_motivic.zeta_derivative.md) — Brown's derivation ∂_r (r odd ≥ 3), "the derivative with respect to ζ(r)": an MZV expression of weight (weight − r).
- [`mzv_motivic.zeta_coaction`](mzv_motivic.zeta_coaction.md) — the infinitesimal motivic coaction D_r(e), r odd ≥ 3, as [(h, X_h)]: D_r(e) = Σ h ⊗ X_h over the weight-r Data Mine generators h.
- [`mzv_motivic.zeta_f_alphabet`](mzv_motivic.zeta_f_alphabet.md) — Brown's f-alphabet image φ(e) = Σ c f2^k fWord(a1, …, an).
- [`mzv_motivic.from_f_alphabet`](mzv_motivic.from_f_alphabet.md) — an expression in f2 and fWord(...) back to MZVs (the inverse of zeta_f_alphabet).

## Polylogarithms

- [`hpl`](hpl.md) — the harmonic polylogarithm H(m₁,…,m_k; x) as an expression (letters −1, 0, 1).
- [`mpl`](mpl.md) — Goncharov's multiple polylogarithm G(a₁,…,a_n; y) as an expression.
- [`polylog.mzv`](polylog.mzv.md) — the multiple zeta value (or Euler sum, negative indices) as a certified ball.
- [`polylog.euler_sum`](polylog.euler_sum.md) — the alternating sum ζ(s; σ), from separate signs or signed indices.
- [`polylog.mzv_batch`](polylog.mzv_batch.md) — many MZVs / Euler sums at once; words sharing suffixes share their sums.
- [`polylog.mzv_method`](polylog.mzv_method.md) — the evaluator `method="auto"` chooses for a batch, with both predicted costs.
- [`polylog.hpl`](polylog.hpl.md) — H(word; x) for x anywhere in the complex plane, as a certified ball.
- [`polylog.hpl_batch`](polylog.hpl_batch.md) — many HPLs at one argument (shared suffixes evaluated once).
- [`polylog.G`](polylog.G.md) — Goncharov's G(a₁,…,a_n; y) for complex letters and argument, as a certified ball.
- [`polylog.G_batch`](polylog.G_batch.md) — many G functions at one argument.
- [`polylog.mzv_dual`](polylog.mzv_dual.md) — the dual word: ζ(s) = ζ(dual s) (positive indices).
- [`polylog.mzv_letters`](polylog.mzv_letters.md) — the G-word of an MZV / Euler sum: ζ(s) = (−1)ᵏ G(a; 1), letters 0, ±1.
- [`polylog.stuffle`](polylog.stuffle.md) — the quasi-shuffle product of two signed words.
- [`polylog.shuffle`](polylog.shuffle.md) — the shuffle product of two letter words (G(a) G(b) = Σ n G(w)).
- [`polylog.clear_cache`](polylog.clear_cache.md) — forgets the cached MZV values.

## Integer relations

- [`relations.find_integer_relation`](relations.find_integer_relation.md) — a candidate integer relation Σ aᵢxᵢ = 0 among numerical constants (LLL).
- [`relations.check_relation`](relations.check_relation.md) — "rejected" if the ball of Σ aᵢxᵢ excludes zero (a proof the relation is false), else "consistent".
- [`relations.prove_relation`](relations.prove_relation.md) — tries to prove Σ aᵢxᵢ = 0 exactly (zeta_reduce, then exact expansion): "proved" or "unproved".
- [`relations.identify`](relations.identify.md) — x as a rational combination of the basis: (expression, relation, proof).

## Tutorial

```python
from wolfsymb import *
u = symbol("u")
E = EtaAlgebra(u)                                # Sigma inverts F(u + I) - F(u), as in QSCWeakCoupling2.m
E.canonical(eta(u, 2) * eta(u, 3))               # quasi-shuffle: eta(u,2,3) + eta(u,3,2) + eta(u,5)
E.Sigma(u**2 * eta(u, 3))                        # closed form, rational part without constant term
E.large_u(eta(u, 2, 1), order=8)                 # asymptotic series in 1/u
E.small_u(eta(u, 3, 2), order=2)                 # Laurent series, MZVs in the Data Mine basis
E.taylor([3, 2], 1, 4)                           # exact packet of eta(u + I, 3, 2) through u^4 (C++)
E.depth_plan(eta(u, 2) * eta(u + I, 3), 2)       # eta(u, 2) to u^2, eta(u + I, 3) to u^4
s = E.laurent(eta(u, 2) * eta(u + I, 3) / (1 + u * eta(u + I, 2)), 4, max_weight=9)
s.coefficients()                                 # truncated products and quotients, weight <= 9
zeta_reduce(zeta(3, 5))                          # zeta(3)*zeta(5) - pi^8/9450 - zeta(5, 3)
zeta_reduce(zeta(1, 2), regularization="stuffle")   # EulerGamma*pi^2/6 - 2*zeta(3)
from wolfsymb.mzv_motivic import *
zeta_sv_expand(zeta_sv(5, 3))                    # -10*zeta(3)*zeta(5)   (Brown's zeta_sv(3,5))
to_zeta_sv(4 * zeta(3)**2 + 6 * zeta(7))         # zetaSV(3)^2 + 3*zetaSV(7)
zeta_derivative(zeta(5, 3), 5)                   # -5*zeta(3): Brown's derivation d_5
zeta_f_alphabet(zeta(5, 3))                      # -5*fWord(5, 3)
from wolfsymb.relations import identify
identify(zeta(4, 2), [zeta(3)**2, pi**6], digits=60)   # candidate by LLL, proved by zeta_reduce
```
