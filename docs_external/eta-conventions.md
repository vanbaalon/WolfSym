# η functions and MZVs: conventions, packets, errors

This page is for anyone doing weak-coupling perturbation theory with WolfSymb's η functions and multiple zeta
values (MZVs), from Python or from Mathematica. It states every convention in one place, describes the exact
series packets, lists the error codes with their fixes, and ends with a worked perturbative order.

The computations are in the C++ kernel (`cpp/eta/packet.hpp`, `cpp/mzv/reduce.hpp`). Python (`wolfsymb.eta`)
and Mathematica (`mathematica/WolfSymb.wl`) only wrap them.

## Conventions

| Item | Convention |
|---|---|
| η function | `eta(u, s1, ..., sk) = Σ_{n1 > ... > nk ≥ 0} Π_j (u + i n_j)^(−s_j)`, `eta(u) = 1` |
| Index order | **s1 sits on the largest summation index** ("LargestFirst"). A solver whose first index is the smallest writes `KonishiEta[{a1..ak}, u] = eta[u, ak..a1]` and `KonishiMZV[a1..ak] = MZV[ak..a1]`. |
| MZV | `MZV[s1, ..., sk] = Σ_{n1 > ... > nk ≥ 1} Π_j n_j^(−s_j)`, the same order. A negative index is an alternating slot (Euler sums). |
| Lattice values | `eta(i m, w)`, m ≥ 1, is a combination of MZVs; `eta(i, w) = i^(−|w|) ζ(w)`. |
| Shift relation | `eta(x, w) − eta(x + i, w) = x^(−sk) eta(x + i, w′)`, where `w′` is `w` without its last letter. |
| Σ (inverse difference) | `"QSCWeakCoupling"` (default): `Σ[F](u + i) − Σ[F](u) = F(u)`; `"C1"`: `Σ[F](u) − Σ[F](u + i) = F(u)`. The purely rational part of the result has no constant term at u = ∞. |
| Words starting with 1 | They diverge. They are regularised by truncating the sums and dropping log N, so `eta(u, 1) = i ψ(−iu)` and `eta(i, 1) = −i γ_E`. For MZVs this is stuffle (harmonic) regularisation with `ζ(1) = γ_E`. |
| Divergent MZVs | `zeta_reduce` refuses them (E_ETA_DIVERGENT) unless you choose a scheme: `regularization="stuffle"` (ζ(1) = T, with T = γ_E by default, as for η) or `"shuffle"` (ζ(1) = T, with T = 0 by default). |
| Basis | MZV Data Mine basis: ζ(3), ζ(5), ζ(5,3), ζ(7,3), ζ(5,3,3), …; even zetas are written as powers of π² (`even_basis="zeta"` keeps ζ(2)). |
| Mathematica heads | One head on every return path (reduced or unreduced, single or batch): **`WolfSymb`MZV[s1, ..., sk]`**. Depth one is `Zeta[k]`, even zetas are `Pi^(2k)`, and the regularised ζ(1) is `EulerGamma`. The η head is `eta[u + I m, s1, ...]`. |
| Weight | ζ(w) has weight \|w\|; π, γ_E and log 2 have weight 1; other symbols have weight 0. The coefficient of u^n of `eta(u + i, w)` has weight exactly \|w\| + n. |

In Mathematica, `"IndexOrder" -> "SmallestFirst"` reverses every input word. `"MZVHead" -> f` writes
`f @@ word` (in that order) in place of `MZV[word]`. So `"IndexOrder" -> "SmallestFirst", "MZVHead" ->
KonishiMZV` reads and writes the solver's convention directly. Every association these functions return also
states the order (`"IndexOrder"`, `"MZV"`).

## Exact series packets

A packet is an exact truncated Laurent series at u = 0. Its coefficients are polynomials over Q(i) in MZVs, γ_E
and any other u-free factors. Products, quotients, powers, exp and log are truncated series operations in C++,
and products of the coefficients run in parallel.

| Python (`EtaAlgebra E`) | Mathematica | What it does |
|---|---|---|
| `E.taylor(w, m, n)` | `WolfSymbEtaTaylorArray[{{w, m, n}, ...}]` | `eta(u + i m, w)` through u^n for any integer m. For m ≤ 0 the poles are included and the valuation is returned. It uses the shift relation and the lattice values directly. |
| `E.laurent(f, n)` | `WolfSymbEtaLaurent[f, n]` | The Laurent series of f (rational in u, η, exp, log, integer powers) through u^n. |
| `E.depth_plan(f, n)` | `WolfSymbEtaDepthPlan[f, n]` | How deep each η must be expanded for [u^n] of f, without computing anything. |
| `a * b`, `a / b`, `a ** k`, `a.log()`, `a.exp()` | (inside `WolfSymbEtaLaurent`) | Truncated arithmetic on packets. |
| `E.zhukovsky([f0, f1, ...], K)` | `WolfSymbZhukovsky[{{v0, c0}, ...}, K]` | `[h^k] Σ_r h^r f_r(w + h/w)` for k ≤ K. |
| `max_weight=c` | `"MaxWeight" -> c` | Drops terms of MZV weight > c after every product. Factors `eta(u + i, w)` are expanded only through n = c − \|w\|. |
| `reduce=False`, then `.reduce()` | `"Reduce" -> False`, then `WolfSymbZetaReduceAll` | Keeps MZVs unreduced (no tables needed) and reduces only what survives. |
| `s.check(w, m)`, `zeta_reduce_check(words)` | `WolfSymbEtaCheck`, `WolfSymbZetaCheck` | Exactness self-checks against Arb: a Cauchy integral of η, and direct MZV values. |
| `api.evaluate(..., backend="arb")` | `WolfSymbZetaN[expr, d]`, `N[MZV[...], d]` | Numerical values; the MZVs of an expression are evaluated in one batch. |

**Depth planning.** A factor with a pole of order p at u = 0 forces every other factor of its product p orders
deeper. For each factor the planner takes the target order minus the valuations of its co-factors, and for an
integer power k it takes `n − (k − 1) v`. Valuations are exact for η: `eta(u + i m, w)` has valuation
`−max{|s_j| : k − j ≤ −m}` for m ≤ 0 and 0 for m ≥ 1. Under a negative power of a sum that contains η, the
plan reports `"Exact" -> False` (it used an estimate), but `laurent` still computes the valuation exactly.

## Single-valued and motivic MZVs

Brown's single-valued map sv is a ring homomorphism on MZVs with sv(ζ(2)) = 0 and sv(ζ(2n+1)) = 2ζ(2n+1).
WolfSymb computes it exactly through the motivic coaction and the f-alphabet (`wolfsymb.mzv_motivic`, C++
`cpp/mzv/svmzv.*`). Words keep the WolfSymb order, s1 on the largest index; Brown writes the reverse, so his
ζ_sv(3,5) is `zeta_sv(5, 3)` here.

| Python | Mathematica | What it does |
|---|---|---|
| `zeta_sv(5, 3)` | `ZetaSV[5, 3]` | the single-valued MZV, as an expression |
| `zeta_sv_expand(e)` | `WolfSymbFromZetaSV[e]` | ζ_sv in ordinary MZVs: `zeta_sv(5, 3)` → −10 ζ(3) ζ(5) |
| `to_zeta_sv(e)` | `WolfSymbToZetaSV[e]` | MZVs in the single-valued basis (products of ζ_sv of the odd-weight generators); E_NOT_SINGLE_VALUED otherwise |
| `zeta_sv_numeric(e, d)` | `WolfSymbZetaSVN[e, d]`, `N[ZetaSV[...], d]` | numerical values with Arb |
| `is_single_valued(e)` | `WolfSymbSingleValuedQ[e]` | membership in the single-valued algebra |
| `zeta_derivative(e, r)` | `WolfSymbZetaDerivative[e, r]` | Brown's derivation ∂_r, "the derivative with respect to ζ(r)" (r odd ≥ 3) |
| `zeta_coaction(e, r)` | `WolfSymbZetaCoaction[e, r]` | the infinitesimal coaction D_r(e) = Σ h ⊗ X_h over the weight-r generators |
| `zeta_f_alphabet(e)`, `from_f_alphabet(f)` | `WolfSymbFAlphabet`, `WolfSymbFromFAlphabet` | Brown's f-alphabet: ζ(5,3) → −5 f5 f3 (`fWord(5, 3)`, Mathematica `FWord[5, 3]`, f2 as `FTwo`) |

The derivations ∂_r for r ≤ 9 are canonical. From r = 11 on they depend on the basis chosen for the Lie
coalgebra L_r; WolfSymb uses the Data Mine generators. The pure f2 term of an even-weight generator's
f-alphabet image is a free choice, taken as 0. None of these choices affects sv. The results are checked
against Brown's published values (ζ_sv(3,5) = −10 ζ(3)ζ(5), and ζ_sv(3,5,3)), and the coaction of a word agrees
with that of its reduction. Through weight 18, a single-valued value takes at most a few tenths of a second
cold and is memoised afterwards.

## Refusals and statistics

A refused request is **never** answered by a number. In Python a refusal raises an exception carrying the code.
In Mathematica it returns a `Failure["WolfSymbRejected", <|...|>]` and issues the message `WolfSymb::rej`.
The failure's `"Rejected"` key lists every refused item with its index, word, shift, depth, weight, reason
and fix.

You can change what happens to refused items with the `"OnReject"` option:

- `"Partial"` puts a `Failure` in each refused slot and still computes the other items.
- `"Zero"` puts zeros in the refused slots. It always issues a message and increments a counter.
- `"Message"` returns `$Failed`.

**No operation falls back silently to another backend.** `WolfSymbStats[]` (Python: `zeta_stats()`) reports
the following counters:

- requests and seconds per operation;
- refusals per code;
- table loads and builds, with the seconds per weight;
- the weight cap and the weights whose tables are cached;
- `"fallbacks"`, which is always 0;
- `"zero_substitutions"`.

| Code | Trigger | Fix |
|---|---|---|
| `E_ETA_WEIGHT` | The MZV weight needed (\|w\| + depth for a Taylor request) exceeds the cap. | Raise the cap with `WolfSymbSetMaxWeight[w]` or `set_zeta_max_weight(w)` (at most 30), then build the tables. Alternatively pass `"Reduce" -> False`, or a `"MaxWeight"` within the cap. |
| `E_ETA_TABLES` | The reduction table for a weight ≥ 10 is neither loaded nor on disk, and table builds are off (the default for the Mathematica bridge). | Run `wolfsymb zeta-tables build W` once, or pass `"AllowSlow" -> True`. |
| `E_ETA_DIVERGENT` | You asked to reduce an MZV whose first index is 1. | Pass `"Regularization" -> "Stuffle"` or `"Shuffle"`. |
| `E_ETA_POLE` | You called `WolfSymbEtaSmallU` with m ≤ 0, which has a pole and would have to drop it. | Use `WolfSymbEtaTaylorArray`, which returns Laurent coefficients with the valuation. |
| `E_NOT_SINGLE_VALUED` | `to_zeta_sv` was given an expression outside the single-valued algebra. | Check the input with `is_single_valued`; π² and ζ(5,3) alone, for example, are not single-valued. |
| `E_ETA_DEPTH` | A coefficient beyond the computed order was requested, or a denominator vanishes to every computed order. | Ask for a higher order, or check that the denominator is nonzero. |

## Reduction tables

The weight cap has a single source, the C++ kernel. It is 20 by default and can be set with
`$WOLFSYMB_MAX_ZETA_WEIGHT` or at runtime. Tables for weights ≥ 10 are cached in `~/.cache/wolfsymb`
(`$WOLFSYMB_CACHE_DIR`), one file per weight, written once per machine.

```
wolfsymb zeta-tables status              # cached weights, files, sizes, the cap
wolfsymb zeta-tables build 19            # progress lines on stderr; uses every hardware thread
wolfsymb zeta-tables manifest            # SHA-256 manifest of the cached tables
wolfsymb zeta-tables verify MANIFEST     # after copying tables from another machine
```

Builds of weight ≥ 12 print a progress line on stderr for each phase: relation generation, row reduction,
primes, done. The relation rows and the primes run on every hardware thread (`$WOLFSYMB_TABLE_THREADS`
overrides this). Copying tables built on another machine and checking them with `verify` avoids rebuilding them.

Table sizes grow about 2.8× per weight:

| Weight | Text on disk | zstd -19 |
|---|---|---|
| 17 | 36 MB (measured) | 7 MB (measured) |
| 18 | 100 MB (measured) | about 20 MB |
| 19 | about 280 MB (estimated) | about 55 MB |
| 20 | about 780 MB (estimated) | about 150 MB |

Weights 19 and 20 are therefore meant as an optional add-on, not part of the package.

Loading is lazy. A session reads only each weight's generators at start (all weights through 18 in about
0.03 s). On the first lookup at a weight it memory-maps the file and indexes its words (0.02 s for weight 18),
and it parses a word's coefficients only when that word is reduced. A mapped table stays file-backed, so an
unused part of a weight-20 table costs no resident memory.

## Performance notes

- Reduce early. `laurent(..., reduce=True)` reduces each η series once (cached per algebra) and multiplies in
  the basis, where terms cancel at once. Unreduced products cannot cancel through MZV relations and grow fast:
  one test product has 1.9 M unreduced terms against 10 k reduced. Keep `reduce=False` for sums or few
  products whose reduction you want to defer.
- `zeta_reduce` of a polynomial in MZVs goes through the packet ring: each monomial's reduction is formed once
  over a shared prefix tree, with no global expansion.
- A repeated identical Taylor request in a session is answered from the algebra's cache.
- The η-algebra products, shifts, Σ and derivatives run on several threads for large elements (`set_threads`).

## Worked example: one perturbative order

The pattern is: expand η-series inputs, multiply and shift them, invert the difference operator, cancel
poles, and reduce at the end.

```python
from wolfsymb import symbol, I
from wolfsymb.eta import EtaAlgebra, eta

u = symbol("u")
E = EtaAlgebra(u)
# 1. the source of this order: a product with a pole at u = 0
src = eta(u, 2) * eta(u + I, 3) / u**2 + eta(u - I, 2, 1)
# 2. how deep each eta must go for [u^4], within the answer's weight 2L - 3 = 11
print(E.depth_plan(src, 4, max_weight=11))
# 3. the Laurent data, exact, unreduced until the end
s = E.laurent(src, 4, reduce=False, max_weight=11)
# 4. the particular solution: Sigma in the declared convention, analytically
part = E.Sigma(eta(u + I, 2) / u**3)          # = -eta(u, 2, 3) under "QSCWeakCoupling"
# 5. reduce only the surviving coefficients and check them
s = s.reduce()
print(s.valuation, s.coefficients()[:2])
```

In Mathematica:

```wolfram
plan = WolfSymbEtaDepthPlan[eta[u, 2] eta[u + I, 3]/u^2 + eta[u - I, 2, 1], 4, "MaxWeight" -> 11];
ser  = WolfSymbEtaLaurent[eta[u, 2] eta[u + I, 3]/u^2 + eta[u - I, 2, 1], 4, "Reduce" -> False, "MaxWeight" -> 11];
WolfSymbZetaReduceAll[ser["Coefficients"]]
WolfSymbEtaTaylorArray[{{{3, 2}, 1, 6}, {{2}, 0, 4}}, "IndexOrder" -> "SmallestFirst", "MZVHead" -> KonishiMZV]
```

## Credits

- η functions in weak-coupling QSC perturbation theory: C. Marboe, D. Volin, *Quantum spectral curve as a tool for a
  perturbative quantum field theory*, Nucl. Phys. B 899 (2015) 810, [arXiv:1411.4758](https://arxiv.org/abs/1411.4758);
  *The full spectrum of AdS5/CFT4 I*, [arXiv:1701.03704](https://arxiv.org/abs/1701.03704); N. Gromov, F. Levkovich-Maslyuk,
  G. Sizov, [arXiv:1504.06640](https://arxiv.org/abs/1504.06640).
- The MZV Data Mine basis and reduction: J. Blümlein, D. J. Broadhurst, J. A. M. Vermaseren,
  [arXiv:0907.2557](https://arxiv.org/abs/0907.2557); the dimension conjecture: D. Zagier; its upper bound: F. Brown,
  [arXiv:1102.1312](https://arxiv.org/abs/1102.1312), T. Terasoma, A. B. Goncharov.
- Quasi-shuffle algebra: M. E. Hoffman, [math/9907173](https://arxiv.org/abs/math/9907173); regularisation and double
  shuffle relations: K. Ihara, M. Kaneko, D. Zagier, Compositio Math. 142 (2006) 307.
- Single-valued MZVs, the motivic coaction and the f-alphabet: F. Brown, [arXiv:1309.5309](https://arxiv.org/abs/1309.5309),
  [arXiv:1102.1310](https://arxiv.org/abs/1102.1310), [arXiv:1102.1312](https://arxiv.org/abs/1102.1312); A. B. Goncharov,
  [math/0208144](https://arxiv.org/abs/math/0208144); O. Schnetz, [arXiv:1302.6445](https://arxiv.org/abs/1302.6445).
- Numerics: Arb/FLINT (F. Johansson et al.); rigorous continuation in the style of M. Mezzarobba,
  [arXiv:1607.01967](https://arxiv.org/abs/1607.01967).
