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

## Multiple zeta values and Euler sums

- [`zeta`](zeta.md) — the Riemann zeta function ζ(s).
- [`mzv`](mzv.md) — the multiple zeta value or Euler sum with indices s (negative = alternating slot); depth 1 keeps the alternating meaning.
- [`zeta_reduce`](zeta_reduce.md) — rewrites every multiple zeta value in e (expression or series) in the Data Mine basis.
- [`zeta_basis`](zeta_basis.md) — the irreducible MZVs of weight ≤ w used by zeta_reduce, as index tuples.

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
zeta_reduce(zeta(3, 5))                          # zeta(3)*zeta(5) - pi^8/9450 - zeta(5, 3)
from wolfsymb.relations import identify
identify(zeta(4, 2), [zeta(3)**2, pi**6], digits=60)   # candidate by LLL, proved by zeta_reduce
```
