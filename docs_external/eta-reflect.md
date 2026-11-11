# Reflection u → −u of multiple eta functions (`eta_reflect`)

`wolfsymb.eta_reflect.eta_reflect(word)` rewrites a multiple eta function at `u` exactly through eta
functions at `−u`, the i-periodic monotangents and multiple zeta values.

## Conventions

* `eta(u, s1, ..., sk) = Σ_{n1 > ... > nk ≥ 0} Π_j (u + i n_j)^(−s_j)`: **s1 sits on the largest
  summation index** (the WolfSymb order). The Konishi weak-coupling solver writes the reverse:
  `KonishiEta[{a1..ak}, u] = eta[u, ak..a1]`.
* `per_k(u) = Σ_{n∈Z} (u + i n)^(−k) = ((−1)^(k−1)/(k−1)!) d^(k−1)/du^(k−1) [π coth(πu)]`, a principal value
  for k = 1 (`per_1 = π coth πu`). It is the solver's `KonishiPeriodic[k, u]`. In expressions it is the inert
  head `etaPeriodic(k, u)` (Mathematica `etaPeriodic[k, u]`); `to_expr(periodic="explicit")` writes
  `π^k p_k(coth πu)` instead (`per_poly(k)` gives the coefficients of the monic polynomial p_k).
* Words starting with 1 are regularised as everywhere in `wolfsymb.eta`: truncate, drop log N,
  so `eta(u, 1) = i ψ(−iu)`. Regularised MZVs `ζ(1, ...)` are stuffle-regularised with `ζ(1) = γ`
  (`EulerGamma`).

## Result

```
eta(u, s) = Σ c_{k,w,a} per_k(u) u^(−a) eta(−u, w)        form="minus_u" (default)
eta(u, s) = Σ c_{k,w}   per_k(u)        eta(−u + i, w)     form="minus_u_plus_i" (no powers of 1/u)
```

with `per_0 = 1`. The result is **linear** in the `per_k` (no products). Each coefficient is an MZV of
weight `|s| − k − |w| − a`, reduced by `zeta_reduce` (Data Mine basis, even zetas as powers of π),
possibly with `i` and `EulerGamma`. Depth one: `eta(u, k) + (−1)^k eta(−u, k) = per_k(u) + u^(−k)`.

```python
from wolfsymb.eta_reflect import eta_reflect
r = eta_reflect([2, 1])          # EtaReflection; r.terms = [(coef, k, w, a), ...]
r.to_expr()
# I*EulerGamma*etaPeriodic(2, u) + eta(-u, 1)*etaPeriodic(2, u) - eta(-u, 2, 1) - eta(-u, 3)
#   - eta(-u, 2)/u + etaPeriodic(2, u)/u
```

Mathematica: `WolfSymbEtaReflect[{s1, ..., sk}, form:"minus_u", u:Global`u]` (bridge op `eta_reflect`)
returns the same expression with heads `eta[-u, ...]` (or `eta[I - u, ...]`) and `etaPeriodic[k, u]`.

## Algorithm

1. The regularised multitangent `T_s(u) = Σ_{n1>...>nk ∈ Z} Π (u + i n_j)^(−s_j)` is i-periodic. Splitting
   each chain at zero gives `T_s = Σ_{j=0}^{k} eta(u, s1..sj) R_{s_{j+1}..s_k}(u)` with
   `R_t(u) = (−1)^{|t|} eta(−u + i, reverse t)`. The j = k term is `eta(u, s)`, so
   `eta(u, s) = T_s − Σ_{j<k} eta(u, s1..sj) R(u)`; the shorter words are reflected recursively and products
   of `eta(−u + i, ·)` words are linearised by the quasi-shuffle.
2. `T_s − Σ_m c_m per_m` is periodic, entire and of at most logarithmic growth, hence a constant. The `c_m`
   are the principal part of `T_s` at u = 0 (one index n_j = 0, the rest Taylor-expanded into MZVs); the
   constant is fixed by the u^0 coefficient there.
3. `eta(−u + i, w) = Σ_l (−1)^l (−u)^{−(w_{r−l+1}+...+w_r)} eta(−u, w_1..w_{r−l})` gives the default form.

Raw coefficients are Gaussian-integer combinations of MZV words (pure integer arithmetic); regularised words
are expanded in γ directly in the space of reduced monomials. Everything is memoised per word.

## Limits

* Total weight up to the cached MZV tables (`~/.cache/wolfsymb/zeta-v1-L1-w*.txt`, at most 20); the bridge
  refuses uncached weights with `E_ETA_WEIGHT` unless `"allow_slow": true`.
* Timings (one process, all words of a weight in order, memo warm from lower weights): mean 1 ms at weight 8,
  4 ms at 10, 17 ms at 12 (all 2048 weight-12 words in 34 s); the slowest weight-12 words take 0.5–0.65 s.
  Repeated calls are cached.
* Only integer shifts are involved: the output lives at `−u` (or `−u + i`).
