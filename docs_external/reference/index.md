# WolfSymb reference

One page per function, laid out like the Mathematica documentation: usage, details, definition, examples whose outputs are produced by running them, algorithms with credits, related functions. Start from a guide, or use the alphabetical index.

## Guides

- [η-functions, zeta values and polylogarithms](guide-eta-zeta.md) — The special functions of weak-coupling Quantum Spectral Curve computations: the η-functions

## All functions

- [`eta`](eta.md) — the η-function η_{s1,…,sk}(u); a negative index is a twisted (alternating) slot.
- [`eta.stuffle`](eta.stuffle.md) — the quasi-shuffle (stuffle) product of two words, as {word: multiplicity}.
- [`EtaAlgebra`](EtaAlgebra.md) — the algebra of rational functions of u times η-functions of u + c, with canonical forms, products, shifts, derivatives and Σ.
- [`EtaAlgebra.canonical`](EtaAlgebra.canonical.md) — the canonical form of an expression built from rational functions of u and η-functions.
- [`EtaAlgebra.check_numeric`](EtaAlgebra.check_numeric.md) — the largest relative difference of lhs and rhs at random complex points (ball arithmetic).
- [`EtaAlgebra.diff`](EtaAlgebra.diff.md) — the derivative dF/du in canonical form.
- [`EtaAlgebra.large_u`](EtaAlgebra.large_u.md) — the asymptotic series of f at u → ∞ through u^(−n).
- [`EtaAlgebra.product`](EtaAlgebra.product.md) — the canonical form of f·g (quasi-shuffle within each shift class).
- [`EtaAlgebra.shift`](EtaAlgebra.shift.md) — F(u + d) in canonical form, for a Gaussian rational d.
- [`EtaAlgebra.Sigma`](EtaAlgebra.Sigma.md) — Σ[F], the inverse of the difference operator: Σ[F](u + i) − Σ[F](u) = F(u) (default convention).
- [`EtaAlgebra.small_u`](EtaAlgebra.small_u.md) — the Laurent series at u = 0 through u^n, with zeta values reduced to the Data Mine basis.
- [`EtaAlgebra.summary`](EtaAlgebra.summary.md) — a size report: terms, distinct words, maximal weight and depth, shift classes.
- [`EtaAlgebra.terms`](EtaAlgebra.terms.md) — the canonical form as a list of (coefficient, [(shift, word), …]).
- [`hpl`](hpl.md) — the harmonic polylogarithm H(m₁,…,m_k; x) as an expression (letters −1, 0, 1).
- [`mpl`](mpl.md) — Goncharov's multiple polylogarithm G(a₁,…,a_n; y) as an expression.
- [`mzv`](mzv.md) — the multiple zeta value or Euler sum with indices s (negative = alternating slot); depth 1 keeps the alternating meaning.
- [`polylog.clear_cache`](polylog.clear_cache.md) — forgets the cached MZV values.
- [`polylog.euler_sum`](polylog.euler_sum.md) — the alternating sum ζ(s; σ), from separate signs or signed indices.
- [`polylog.G`](polylog.G.md) — Goncharov's G(a₁,…,a_n; y) for complex letters and argument, as a certified ball.
- [`polylog.G_batch`](polylog.G_batch.md) — many G functions at one argument.
- [`polylog.hpl`](polylog.hpl.md) — H(word; x) for x anywhere in the complex plane, as a certified ball.
- [`polylog.hpl_batch`](polylog.hpl_batch.md) — many HPLs at one argument (shared suffixes evaluated once).
- [`polylog.mzv`](polylog.mzv.md) — the multiple zeta value (or Euler sum, negative indices) as a certified ball.
- [`polylog.mzv_batch`](polylog.mzv_batch.md) — many MZVs / Euler sums at once; words sharing suffixes share their sums.
- [`polylog.mzv_dual`](polylog.mzv_dual.md) — the dual word: ζ(s) = ζ(dual s) (positive indices).
- [`polylog.mzv_letters`](polylog.mzv_letters.md) — the G-word of an MZV / Euler sum: ζ(s) = (−1)ᵏ G(a; 1), letters 0, ±1.
- [`polylog.mzv_method`](polylog.mzv_method.md) — the evaluator `method="auto"` chooses for a batch, with both predicted costs.
- [`polylog.shuffle`](polylog.shuffle.md) — the shuffle product of two letter words (G(a) G(b) = Σ n G(w)).
- [`polylog.stuffle`](polylog.stuffle.md) — the quasi-shuffle product of two signed words.
- [`relations.check_relation`](relations.check_relation.md) — "rejected" if the ball of Σ aᵢxᵢ excludes zero (a proof the relation is false), else "consistent".
- [`relations.find_integer_relation`](relations.find_integer_relation.md) — a candidate integer relation Σ aᵢxᵢ = 0 among numerical constants (LLL).
- [`relations.identify`](relations.identify.md) — x as a rational combination of the basis: (expression, relation, proof).
- [`relations.prove_relation`](relations.prove_relation.md) — tries to prove Σ aᵢxᵢ = 0 exactly (zeta_reduce, then exact expansion): "proved" or "unproved".
- [`zeta`](zeta.md) — the Riemann zeta function ζ(s).
- [`zeta_basis`](zeta_basis.md) — the irreducible MZVs of weight ≤ w used by zeta_reduce, as index tuples.
- [`zeta_reduce`](zeta_reduce.md) — rewrites every multiple zeta value in e (expression or series) in the Data Mine basis.
