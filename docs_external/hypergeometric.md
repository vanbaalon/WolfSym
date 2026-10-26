# Hypergeometric functions in WolfSymb

WolfSymb treats a hypergeometric function as a branch-aware, parameter-dependent solution of a holonomic system
that has many representations: a series, a transformed series, an ODE germ transported along a path, an expansion
at a singular point, a contiguity relation to a better-conditioned anchor, a Mellin–Barnes integral. The engine
picks a representation for each request, says which one and why (`plan.explain()`), and labels every number with
what is known about it. This guide shows what the engine does and how to use it. Every function and option has a
reference page, grouped by five reference guides:

- [Hypergeometric functions](reference/guide-hypergeometric.md): the heads, `hyper`, `hyper_eval`, `hyper_plan`,
  `hyper_simplify`, the Appell heads, results and plans;
- [Shifts, poles and limits](reference/guide-hypergeometric-symbolic.md): declarations, contiguity, stable
  recurrences, poles, resonant limits, unit argument, Mellin–Barnes, divergent series, ε-expansions;
- [Continuation, monodromy and asymptotics](reference/guide-hypergeometric-continuation.md): germs, paths,
  connection and monodromy matrices, the 2F1 transformation graph, asymptotic expansions;
- [Multivariate functions](reference/guide-hypergeometric-multivariate.md): Horn series, Appell F1–F4,
  Lauricella F_D, Pfaffian systems, sheets;
- [Fast batches, plots and visual analysis](reference/guide-hypergeometric-visual.md): the FP64 fast path and the
  `viz.hyper_*` figures (guide: [hypergeometric-visual.md](hypergeometric-visual.md)).

At run time `help("hyper_eval")`, `help("Hypergeometric2F1")` (Mathematica names work) and
`guide("hypergeometric")` show the same records.

The examples below run in order as one session (outputs in the comments are abridged). They start with:

```python
from wolfsymb import *
from wolfsymb.hypergeom import *          # the engine's functions that are not top-level exports
from fractions import Fraction as R
a, b, c, z, x, y, e = symbols("a b c z x y e")
```

## 1. The heads

| WolfSymb | Mathematica | |
|---|---|---|
| `hypergeometric0F1(b, z)`, `hypergeometric1F1(a, b, z)`, `hypergeometric2F1(a, b, c, z)` | `Hypergeometric0F1` … | Kummer M, Gauss F |
| `hypergeometricU(a, b, z)` | `HypergeometricU` | Tricomi U |
| `hypergeometricPFQ([a..], [b..], z)` | `HypergeometricPFQ[{a..}, {b..}, z]` | generalized pFq |
| `...Regularized` forms | `...Regularized` | divided by ∏Γ(b_j), entire in the parameters |
| `appellF1(a, b1, b2, c, x, y)` … `appellF4(a, b, c1, c2, x, y)` | `AppellF1` … `AppellF4` | Appell's double series |
| `hypergeometricPFQDerivative` (built by `diff`) | `Derivative[{m..}, {n..}, 0][HypergeometricPFQ]` | parameter derivatives |

`hyper(a_list, b_list, z, regularized=False)` builds the right head (2F1 for two upper and one lower parameter,
the variadic pFq otherwise). Argument order and principal values are Mathematica's; the heads print and parse as
Mathematica, LaTeX (`{}_2F_1(a, b; c; z)`, `F_1(a; b_1, b_2; c; x, y)`), FacetIR, CBOR and in scripts.

```python
hyper([a, b], [c], z)                     # hypergeometric2F1(a, b, c, z)
diff(hypergeometric2F1(a, b, c, z), z)    # a * b * hypergeometric2F1(a + 1, b + 1, c + 1, z) / c
diff(appellF1(a, b, c, R(5, 4), x, y), x) # 4 * a * b * appellF1(a + 1, b + 1, c, 9/4, x, y) / 5
evaluate(hypergeometric2F1(R(1, 3), R(1, 2), R(1, 5), 3), backend="arb", digits=30)
# -0.732757968130532859488002091513 + -0.675166690322385102319061462218*I
```

### Conventions at a glance

| question | WolfSymb's answer |
|---|---|
| argument order, names | Mathematica's (`hypergeometric2F1(a, b, c, z)` = `Hypergeometric2F1[a, b, c, z]`); Python, scripts and FacetIR use the same camelCase head names |
| branch cuts | the principal branch: q+1Fq (2F1, 3F2, …) has the cut z ∈ (1, ∞), **continuous from below** (the value at z = 3 is the limit from Im z < 0, as Mathematica and DLMF); U has the cut (−∞, 0], continuous from above; Appell heads: the radial continuation, cuts approached from below (§8) |
| regularized vs ordinary | `...Regularized` divides by ∏Γ(b_j) and is entire in the parameters; the ordinary function raises `ParameterPole` (E_PARAMETER_POLE) at a lower parameter 0, −1, −2, … unless the series terminates first, and is never replaced silently by the regularized one (§3) |
| terminating series | an upper parameter −n gives a polynomial, also when a lower parameter −m with m ≥ n would be a pole (Mathematica's convention) |
| `z = 1` | Gauss's sum only when Re(c − a − b) > 0 is decided; q+1Fq at 1 through `hyper_eval` (connection value) when Re(Σb − Σa) > 0 |
| `evaluate` vs `hyper_eval` | `evaluate(..., backend="arb")` is Arb's direct method: certified, but it refuses q+1Fq at \|z\| ≥ 1 and divergent series (`NoCertifiedMethod`); `hyper_eval` plans a route (transport, expansion at ∞, shifts, …) and covers those cases |
| divergent p > q + 1 | no value unless a summation is stated: `summation="mb"` or `"borel"` (§6) |
| `convention=` | `"principal"` (default) everywhere; `"mathematica"` only for Appell heads, where it reproduces Mathematica's `AppellF3` sheet in the region where its rule is known (§8); univariate heads already follow Mathematica's branches |
| trust | every number says how it was obtained: `symbolically_certified`, `numerically_enclosed`, `numerically_crosschecked` or `heuristic` (§5) |

## 2. Principal values and germs

A plain call is the **principal value**: the cut of q+1Fq is z ∈ (1, ∞), approached from below (Im z < 0), as
Mathematica and DLMF; U's cut is (−∞, 0]. `evaluate(..., backend="arb")` returns a certified ball or raises; it
never returns an unenclosed number.

Everything off the principal sheet is a **germ**: a local basis with certified initial data and the path that
produced it. Two germs at the same point are equal only if their paths are in the same class:

```python
g = hyper_germ(hypergeometric2F1(1, 1, 2, z), at=R(1, 2))     # -log(1 - z)/z
up = hyper_continue(g, [R(1, 2), 1 + I, 2])                  # value  +i pi/2, sheet "z = 2, g[1]^-1"
dn = hyper_continue(g, [R(1, 2), 1 - I, 2])                  # value  -i pi/2, sheet "z = 2, trivial word (principal)"
hyper_monodromy(hypergeometric2F1(1, 1, 2, z), around=1).matrix   # 2x2 ball matrix (entries 1 - 2 pi i, ..., 4 pi i)
```

The transport is certified Taylor stepping of the hypergeometric ODE with majorant tail bounds (NumGfun design,
`cpp/holonomic`): connection matrices between local Frobenius bases (logarithms included) and monodromy around 0, 1
and ∞ come out as ball matrices. `ContinuationPath` holds exact polygons, loops (`ContinuationPath.loop`) and
their homotopy words.

## 3. Parameters: the regularized family and poles

The ordinary function has poles where a lower parameter is a non-positive integer; the regularized function is
finite there. The engine never silently replaces one by the other:

```python
hyper_poles(hypergeometric2F1(a, b, c, z), c)        # PoleFamily(c = 0, -1, -2, ..., order 1)
try:
    evaluate(hypergeometric2F1(1, 1, 0, R(1, 2)), backend="arb")
except errors.ParameterPole as err:
    print(err.code)                                                      # E_PARAMETER_POLE
evaluate(hypergeometric2F1Regularized(1, 1, 0, R(1, 2)), backend="arb")   # 2.0000000000000000000
hyper_parameter_limit(hypergeometric2F1Regularized(a, b, c, z), {c: 0})
# ParameterLimit(Regular: a * b * z * hypergeometric2F1Regularized(a + 1, b + 1, 2, z))
```

`hyper_laurent(F, c, around, order)` gives parameter Laurent jets; resonant connection formulas (c − a − b ∈ ℤ at
z = 1, a − b ∈ ℤ at ∞) are expanded as a whole combination, so the separate poles of the connection coefficients
cancel before anything is evaluated (`hyper_parameter_limit(..., at=1)`).

## 4. Shifts, contiguity and certificates

Integer parameter shifts reduce to the jet basis [F, θF] (θ = z d/dz) with exact rational coefficients, along a
lattice path that avoids the singular divisors; each reduction carries a certificate.

```python
annihilator(hypergeometric2F1(a, b, c, z))
# theta^2 * (1 - z) - a * b * z + theta * (c - a * z - b * z - 1)
hyper_shift_reduce(hypergeometric2F1(a, b, c, z), (1, 0, 0))
# ShiftReduction(2F1([a + 1, b]; [c]; z) = [1, 1 / a] . ['F', 'θF']; 1 steps, divisor ['a = 0'])
contiguous_relation(hypergeometric2F1(a, b, c, z))
# (a - c) F(-1, 0, 0) + (a z - b z - 2 a + c) F(0, 0, 0) + (a - a z) F(1, 0, 0) = 0   (DLMF 15.5.11)
```

The planner uses these relations to evaluate outside the Euler-integral strip from an anchor inside it, and runs
long shifts as a three-term recurrence in the stable direction (forward, Olver or Miller, decided by a
Poincaré–Perron analysis) with an interval transfer-matrix certificate.

`hyper_simplify` rewrites special cases only when their preconditions are decided: terminating series,
elementary, Bessel, erf and incomplete-gamma forms, elliptic K/E, Gauss's sum at z = 1 (only if Re(c − a − b) > 0
is decided), Kummer at z = −1, the z = 1/2 theorems, and the Appell reductions of §8.

```python
hyper_simplify(hyper([1, 1], [2], z))                   # -log(1 - z) / z
hyper_simplify(hyper([R(1, 2), R(1, 2)], [2], 1))       # 4 / pi
```

## 5. The planner and `explain()`

`hyper_eval(expr, digits=30)` plans every head with numeric parameters and returns a `HyperResult`: `value` (a
Ball), `trust`, `plan`, `sheet`, `path`, `warnings`, `enclosure` (the exact ball), `relation` (the identity used,
when exact). `hyper_plan` returns the plan without running it.

```python
F = hypergeometric2F1(R(1, 3), R(1, 2), R(3, 4), 3 + I)
print(hyper_plan(F, digits=25).explain())
# chosen: arb_direct - predicted cost 71 us, digits lost ~0.0, trust numerically_enclosed
#   1. [evaluate] ... acb_hypgeom_2f1; transformations and continuation chosen by Arb (cut z in (1, inf), ...)
# alternatives:
#   - transformation: pruned, cost 137 us (lower bound): ...
#   - asymptotic: applicable, cost 14.2 ms: costlier than arb_direct: ...
#   - transport: applicable, cost 23.8 ms: costlier than arb_direct: certified ODE continuation (germ); ...
#   - divergent_summation: not_applicable: only for divergent series (p > q + 1)
#   - mpmath: rejected, cost 475 us: no enclosure (trust heuristic): needs certified=False
hyper_eval(F, digits=25).value       # 0.7125828224920944015556834 + 0.5270641107514945491503021 I
```

The edges of the representation graph:

| edge | what it does |
|---|---|
| `arb_direct` | Arb's own evaluation (acb_hypgeom, with the exact-integer-difference flags of 2F1) |
| `special_case` | a closed form from `hyper_simplify`, evaluated by Arb |
| `transformation` | an edge of the 2F1 transformation graph (DLMF 15.8) with its branch factors |
| `parameter_shifts` | an anchor in a good region plus exact contiguity / a certified stable recurrence |
| `transport` | the ODE germ along the principal (or given) path |
| `asymptotic` | Kummer U with Olver's bound; the convergent expansion of q+1Fq at ∞ |
| `resonant_limit` | 2F1 near 1 / ∞ at integer c − a − b / a − b: the combined logarithmic limit |
| `connection_value` | q+1Fq exactly at z = 1 from the connection matrix 0 → 1 |
| `unit_argument` | q+1Fq (p ≥ 3) with 0 < \|1 − z\| < 1/2: the Frobenius basis at 1 with certified constants |
| `divergent_summation` | p > q + 1 **only** with `summation="mb"` (certified for p = q + 2) or `"borel"` (heuristic) |
| `parameter_derivative` | derivative nodes at \|z\| ≥ 1: transport of the derivative's annihilator (one parameter), or of the block system of the whole derivative family (mixed orders ∂a∂b…, z-derivatives below the order; §7) |
| `appell_series`, `pfaffian_transport` | the Appell graph (§8) |
| `mpmath` | a heuristic value, only with `certified=False` |

Options: `method=` forces an edge, `allow=[...]` restricts the set, `goal=` is `certified` (default),
`fast_float`, `continuation` (the germ) or `symbolic_relation` (routes that yield an exact relation), `path=`
selects a sheet, `cache=True` reuses plans for nearby inputs (`hyper_eval_batch`). Plans are deterministic and
replayable (`plan.replay()`, `plan.to_dict()`).

**Cost model.** `plan.estimated_cost` predicts the execution time in µs; `plan.planning_us` is the measured
planning time. The model was recalibrated on 2026-10-26 against 33 cold evaluations (`h_cost` in
`tests/benchmarks/hypergeom_bench.py`: recurrences of 30–1000 steps forward and minimal, exact reductions, U shifts,
transport of 1F1…4F3 at 1/2, 0.9, 0.99, 0.999, 2, 3i, −20, Arb, unit argument, the expansion at infinity, the
transformation graph): every prediction lies within 0.48–2.24 of the measured time (88 % within a factor 2), where
the previous model ranged over 0.03–4.6 (3F2 transport near z = 1 over-predicted 2.4–2.9×, exact steps 3×, U steps
4.5×, the expansion at infinity under-predicted 3×). Transport costs are a least-squares fit over 102 transports
with a measured factor per rank (rank 2 : 3 : 4 : 5 = 1 : 2.6 : 10 : 45). The anchor search of `parameter_shifts`
is now branch-and-bound (shortest shifts first; an anchor whose lower bound cannot win is not built): the 1000-step
recurrence plans in 83 ms instead of 0.8 s (a 46 ms evaluation — the old ×40 miss of predicted against total time),
and a minimal solution whose loss exceeds 3000 digits is priced as the Arb evaluation it falls back to. A minimal
recurrence whose mpmath Olver value falls outside the rigorous interval enclosure (2F1(1/3, 1/2; 3/4 + 300; 1/10)) now
returns the enclosure with a note in `crosscheck` instead of failing. `tests/unit/test_hypergeom_cost.py` checks 12
cases relative to their median ratio (within 3.5×).

```python
G = hyper([R(1, 3), R(1, 2), R(1, 4)], [R(3, 2), R(7, 4)], R(999, 1000))
hyper_plan(G).method                        # 'unit_argument'
hyper_eval(G, digits=20).value              # 1.0207975732681804771...
D = substitute(diff(hyper([a, R(1, 2), R(1, 4)], [R(3, 2), R(7, 4)], 2), a), {a: R(1, 3)})
to_mathematica(D)     # Derivative[{1, 0, 0}, {0, 0}, 0][HypergeometricPFQ][{1/3, 1/2, 1/4}, {3/2, 7/4}, 2]
hyper_eval(D, digits=20).method             # 'parameter_derivative'  (0.14921362735986485 - 0.09284348681967835 I)
```

### Trust labels

| label | meaning |
|---|---|
| `symbolically_certified` | an exact value (an L0 fold, a closed form that is a number) |
| `numerically_enclosed` | a ball that provably contains the value (every Arb, transport, recurrence and series route) |
| `numerically_crosschecked` | agreement of independent numerical routes without a proof |
| `heuristic` | an estimate without a bound (mpmath, Borel sums, the FP64 fast path); warning `W_HEURISTIC` |

**Radii.** A `Ball`'s `radius` is a double (an upper bound: it saturates at 2⁻¹⁰⁰⁰ for tiny radii and is `inf`
beyond 10³⁰⁸); `radius_exact` (a Fraction, from the exact dyadic radius `rad`), `radius_log10` and `radius_text`
carry the radius at any magnitude, and the repr shows it: `hyper_eval(hypergeometric2F1(R(1, 3), R(1, 2), R(5, 4),
R(1, 3)), digits=1000).value.radius_text` is `'1.01e-1004'`, `evaluate(exp(1000), backend="arb", digits=20)` shows
`radius=2.41e+403`. `HyperResult` enclosures (`CBall`) compute digits from exact exponents.

`certified=True` (the default) never returns a heuristic value: it raises `NoCertifiedMethod` when no route
delivers an enclosure. Warnings: `W_NEAR_SINGULAR` (a point or parameter next to a singular locus, precision
raised), `W_PRECISION` (an enclosure 0 ± r of a value too small to resolve: correct, but without relative
digits). `crosscheck=True` adds independent checks (Euler quadrature of a shift anchor, the series certificate,
Bühring's formula at z = 1, the other transport route).

## 6. Divergent series and Mellin–Barnes

A pFq with p > q + 1 has no value without a summation prescription, and the engine does not invent one:

```python
G = hyper([R(1, 3), R(1, 2)], [], R(-1, 2))
try:
    hyper_eval(G)
except errors.NoCertifiedMethod as err:             # no summation prescription: no value
    print(err.code)                            # E_NO_CERTIFIED_METHOD
hyper_eval(G, summation="mb", digits=20).value # 0.94002236639152328747...   (MB integral = (-1/z)^a U(a, 1+a-b, -1/z))
```

On the Stokes line z > 0 the MB value needs `direction="above"` or `"below"`. `hypergeom.hyper_mb_representation`
gives the Mellin–Barnes integral with its pole families (colliding poles and residues tracked exactly),
`hyper_mb_deform` moves the contour (every crossed residue is added), `hyper_mb_residues` lists the exact residues,
`hyper_mb_value` sums the residue series that converges at z (a cross-check with an estimated tail), and
`hyper_formal_series` gives the divergent series itself (coefficients, optimal truncation, Stokes lines).
`hyper_divergent(F, summation=...)` is the same request as `hyper_eval(F, summation=...)` with the sector of validity
in the result.

## 7. ε-expansions

Parameters a₀ + αε, b₀ + βε with integer base points expand into HPLs (letters 0, 1) with rational prefactors,
certified by the ε-hierarchy of the hypergeometric equation; at z = 1 into MZVs (weights 5–6 in a few seconds):

```python
hyper_epsilon_expand(hypergeometric2F1(1, e, 1 + e, z), e, 3)
# EpsilonExpansion(e^3 * hpl(z, 0, 0, 1) - e^2 * hpl(z, 0, 1) - e * log(1 - z) + 1 + O(e^4), symbolically_certified)
hyper_epsilon_expand(hypergeometricPFQ([e, e, e], [1, 1], 1), e, 6).coefficients[6]
# 5 * pi^6 / 3024 + zeta(3)^2 / 2                      (Dixon's theorem through weight 6)
```

**Half-integer base points.** A half-integer local exponent at 0 (a lower b₀ ∈ ℤ + ½) or at 1 (s₀ = Σb₀ − Σa₀ ∈ ℤ + ½)
puts the coefficients on a double cover (Kalmykov–Ward–Yost, Davydychev–Kalmykov). One rational change of variable per
cover makes them Goncharov polylogarithms with three letters:

| cover | z = φ(u) | u(z) | letters |
|---|---|---|---|
| √(1 − z) (half s₀) | 4u/(1 + u)² | (1 − √(1 − z))/(1 + √(1 − z)) | 0, 1, −1 (HPLs) |
| √z (half 1 − b₀) | u² | √z | 0, 1, −1 (HPLs) |
| √(z(1 − z)) (both) | −u²/(4(1 − u)) | 2z − 2√(z² − z) | 0, 1, 2 (`mpl`) |

optionally times √(1 − z) (e.g. arcsin(√z)/√z = √(1 − z) · arcsin(√z)/√(z(1 − z))). The ansatz is fitted on the exact
Taylor coefficients in u and certified by the ε-hierarchy as an identity in u (θ = (φ/φ′) d/du), so the trust is
`symbolically_certified`; the closed forms hold on the whole cut plane (checked against mpmath up to |z| ≈ 3 and next
to the cut), at z = 1 they become Euler sums (maps with u(1) = 1); on the cut itself numeric z values are left to the
numerics. Elliptic families (2F1(½, ½; 1 + ε; z)) have no such form and stay holonomic.

```python
E = hyper_epsilon_expand(hypergeometric2F1(a*e, b*e, R(1, 2) + c*e, z), e, 2)
E.trust, E.algebraic_map, E.change      # 'symbolically_certified', 'w', (u, 2 * z - 2 * sqrt(z^2 - z))
E.u_coefficients[2]                     # -a * b * hpl(u, 1, 1)  = 2 a b arcsin(sqrt z)^2
hyper_epsilon_expand(hypergeometric2F1(R(1, 2) + 2*e, 3*e, 1 + 5*e, 1), e, 3).coefficients[3]
# 36 * log(2)^3 - 3 * pi^2 * log(2) + 24 * zeta(3)    (Gauss's theorem)
```

**Parameter derivatives and ε-numerics beyond the disk.** Inside |z| < 1 Arb sums the parameter power series; for
q+1Fq beyond it, `hypergeom.pfq_mixed_derivative(a, b, z, mu, nu, kz=0)` and `pfq_directional_series(a, b, z,
direction, order)` continue the whole derivative family: with x(t) = x₀ + V t, the Taylor coefficients
G_β = [t^β] F (β ≤ α) satisfy Σ_(γ ≤ β) L_γ G_(β−γ) = 0 (L is affine in each parameter, its θ^r coefficient 1 − z
does not depend on t), a first-order system of rank (q + 1) Π(α_l + 1) for (θ^m G_β); its initial vector comes
from Arb inside the disk and it is transported by the certified Pfaffian transport along the principal path. Mixed
orders (∂a∂b, ∂a∂c, ∂a²∂b∂d, …), z-derivatives below the order, any direction (the ε-coefficients:
`hyper_parameter_series` now works at |z| ≥ 1 too, so ε-expansion numerics are certified beyond the disk), real
rational parameters. `hyper_eval` of a derivative node at |z| ≥ 1 plans it as `parameter_derivative` (also for one
parameter: 0.3 s against 4.7 s for the order-6 annihilator R₁ of 3F2 and > 10 min for R₂).

```python
pfq_mixed_derivative([R(1, 3), R(1, 2), R(1, 4)], [R(3, 2), R(7, 4)], 2, [1, 1, 0], [0, 0], digits=30)
# 0.283592649763556680695396005049594550 - 0.289662646035613356902226032171065166 I   (Mathematica: same 34 digits)
pfq_directional_series([R(1, 3), R(1, 2), R(1, 4)], [R(3, 2), R(7, 4)], -3, [1, 2, 0, -1, 0], 3)
# [t^k] 3F2(1/3 + t, 1/2 + 2t, 1/4; 3/2 - t, 7/4; -3), k = 0..3
```

Checks (tests/unit/test_hypergeom_pderiv.py): Mathematica's `Derivative[{m..}, {n..}, 0][HypergeometricPFQ]` at
z = 2, −3, 3 (the cut, from below) and a 4F3 at −5: 33–35 digits; Arb's polarization inside the disk; the R₁ route;
the polarization identity between the mixed and the directional initial data; mpmath's ε-Taylor coefficients.

## 8. Appell functions

`appellF1` … `appellF4` are heads like the others. Values: the double series with a rigorous tail bound near the
origin; elsewhere the certified Pfaffian continuation (Gröbner basis of the Horn system in the θ-algebra, exact
integrability check, Taylor transport of the rank-3/4 system with majorant bounds) along the radial path. Plain
`evaluate(..., backend="arb")` does this through a hook into the multivariate layer, so Appell heads work inside
any expression.

```python
H = appellF1(R(1, 3), R(1, 2), R(2, 7), R(5, 4), -2, R(-3, 2))
evaluate(H, backend="arb", digits=30)       # 0.792059233955614154792410718810
hyper_plan(H).method                        # 'pfaffian_transport'
evaluate(appellF1(R(1, 3), R(1, 2), R(2, 7), R(5, 4), 2, R(1, 2)), backend="arb", digits=20)
# 1.1293575330487460388 - 0.53641513130230899686 I     (on the cut x > 1: the limit from below, as Mathematica)
hyper_simplify(appellF1(a, b, c, R(5, 4), x, x))   # hypergeometric2F1(a, b + c, 5/4, x)   (F1 on the diagonal)
hyper_simplify(appellF2(a, b, c, b, R(3, 5), x, y))  # hypergeometric2F1(a, c, 3/5, y / (1 - x)) * (1 - x)^(-a)
```

**Conventions.** The principal value is the radial continuation of the series (the Mittag-Leffler star of the
origin). On a cut — a real point whose radial path meets the singular locus — the value is the limit from below
(Im x, Im y → 0−), which is Mathematica's convention for `AppellF1` and `Hypergeometric2F1`; a non-real point whose
radial path meets the locus raises `BranchRequired` (give `path=` to `hyper_eval`). For real x, y > 0 with
√x + √y > 1, F4's radial path meets the conic (1 − x − y)² = 4xy: `BranchRequired`. `hyper_simplify` applies only
reductions that hold on the whole principal sheet: F(x, 0) and F(0, y), F1 on x = y, F1 with a = c, F2 with
b_i = c_i, and Bailey's F4 product for real rational arguments.

**Points on singular components.** On a component through the origin (x = 0, y = 0, F1's x = y) the germ is
continued along that line. On a component that does not pass through the origin — F1, F2, F3 on x = 1 and y = 1,
F2 on x + y = 1, F4 on the conic (1 − x − y)² = 4xy — the value is the limit of the principal value along the radial
path (on a cut: along the segment from below), when it is finite:

- closed forms where they hold on the whole component (rules of `hyper_simplify`, preconditions decided exactly):
  `appell_f1_unit` F1(a; b1, b2; c; 1, y) = Γ(c)Γ(c − a − b1)/(Γ(c − a)Γ(c − b1)) ₂F₁(a, b2; c − b1; y) for
  Re(c − a − b1) > 0 (also at y = 1), and `appell_f3_unit` F3(a1, a2, b1, b2; c; 1, y) = Γ(c)Γ(c − a1 − b1)/
  (Γ(c − a1)Γ(c − b1)) ₃F₂(a2, b2, c − a1 − b1; c − a1, c − b1; y) for Re(c − a1 − b1) > 0 (Gauss's sum termwise).
  (The analogous termwise formula for F2 at x = 1 is false; WolfSymb does not use it.)
- everywhere else a certified limit (`wolfsymb.hypergeom.locus`): the Pfaffian system restricted to the last
  segment Q → P is turned into a scalar equation for F (cyclic vector, exact over Q(i)), its local exponents at P are
  identified exactly from the residue matrix, and the certified connection from Q to its Frobenius basis at P gives
  F(P) as the coefficient of u⁰ — provided every other exponent has positive real part (F1/F3 on x = 1:
  c − a − b1; F4 on the conic: c1 + c2 − a − b − 1/2). Otherwise `NoCertifiedMethod` ("no finite limit" when the
  singular coefficient is provably nonzero).

```python
evaluate(appellF2(R(1,3), R(1,2), R(2,7), R(9,4), R(5,3), 1, R(-1,5)), backend="arb", digits=20)  # 1.1086313091690658627
evaluate(appellF4(R(1,3), R(1,2), R(9,4), R(5,3), R(1,4), R(1,4)), backend="arb", digits=20)   # on the conic: 1.0596595654078745722
```

Checks: F1 on x = 1 against the closed form at 28 digits (real, complex and cut points of y; the generic limit and the
rule agree), F3 on x = 1 against the ₃F₂ form, F4 on the conic against Bailey's product (c2 = a + b − c1 + 1, real
and complex points) at 28 digits, F2 on x = 1 and x + y = 1 against Euler double integrals (Mathematica NIntegrate,
12 digits; Mathematica's `AppellF2` is unevaluated there) and convergence of nearby principal values.

**Where Mathematica differs.** In the comparison with Mathematica 15.0.1 (tests/fixtures/hypergeom/appell.json,
246 points) WolfSymb agrees to ≥ 28 digits at 47 (F1), 53 (F2), 47 (F3) and 50 (F4) points: everywhere inside the
series regions and at the real points outside them where Mathematica returns a number on the same sheet. The rest:

- `AppellF3` outside max(|x|, |y|) < 1: Mathematica is on another sheet at 15 of 16 real points (it differs from
  both lateral limits of the radial continuation; Euler-type integrals confirm WolfSymb to the quadrature's ~10
  digits). Off the real axis, at (2 − i, 3 + i), WolfSymb gives Maple's −1.8122092 + 0.3425970 i and Mathematica
  −3.7786647 + 3.9434886 i, the value after one more loop around y = 1 (Bezuglov et al. 2026, eq. 6.38).
  **Mathematica's rule (experiments, Mathematica 15.0, tests/fixtures/hypergeom/appell_f3_mathematica.json):**
  for real x > 1, y > 0 Mathematica rewrites F3 by the four-term connection formula
  F3 = Σ Γ(c)Γ(β − α)Γ(β′ − α′)/(Γ(β)Γ(β′)Γ(c − α − α′)) (−x)^(−α) (−y)^(−α′)
  F2(1 + α + α′ − c; α, α′; 1 + α − β, 1 + α′ − β′; 1/x, 1/y) over α ∈ {a1, b1}, α′ ∈ {a2, b2} (seen with `Trace`),
  with principal powers and its (principal) F2; `hyper_eval(..., convention="mathematica")` evaluates exactly this
  (`hypergeom.appell.appell_f3_mathematica`) and reproduces Mathematica at 32 of 32 points (28 new ones at 25 digits:
  ≥ 22 digits; 4 of appell.json at 50 digits). For |x| < 1 Mathematica's value is the principal one. Elsewhere (a
  negative real coordinate, complex points) Mathematica uses a numerical scheme (`AppellF1Dump`) that is not a
  consistent sheet: at y = 1/4 its |x| > 1 values form one solution germ of the F3 system (verified: residual 10⁻²⁶)
  on |x| > 1 slit along x < −1 — at (7/2, 1/4) the below-cut principal germ continued around x = −1/3 (the curve
  xy = x + y) and then around y = 1 — glued to the principal value with a spurious jump across |x| = 1 at regular
  points (x = 0.9i: 1.0690 + 0.0629i = principal; x = 1.1i: −5.667 − 2.250i, principal 1.0617 + 0.0732i), and at
  (−3, −7/2), where F3 is real, it returns 0.8537 − 0.0286i. There `convention="mathematica"` raises
  `NoCertifiedMethod`; the default stays the principal radial convention.
- `AppellF1`: 5 points where Mathematica's 50-digit values are correct to only 9–26 digits (an independent
  Euler-integral quadrature confirms WolfSymb to 45 digits at (1/2, −9/4)); at (−2, −3/2) Mathematica's
  `N[AppellF1[1/3, 1/2, 2/7, 5/4, -2, -3/2], 20]` is off by 8·10⁻¹¹. One point (x = −15/4, y = 4 on the cut) is on
  another sheet in Mathematica.
- `AppellF4` outside √|x| + √|y| < 1: Mathematica returns the call unevaluated (or times out) at 19 of 21 points.

`multi_eval`, `multi_continue` and `multi_monodromy` (in `wolfsymb.hypergeom`) give the germs with their winding
vectors around every component of the singular locus, monodromy matrices of loops, and Lauricella F_D.

**Sheets: homotopy words and sheet equality (F1).** The winding vector is only the abelian shadow of a path. For the
F1 arrangement x y (x − 1)(y − 1)(x − y) = 0 (`wolfsymb.hypergeom.sheets`) the complement is M₀,₅ and a path is a
pure braid of the points 0, 1, x, y; its braid word comes from an exact generic projection (rational crossing times
on every segment), and Artin's faithful action on F₄ decides homotopy exactly. Classes print as words of
π₁ = F₃ ⋊ F₂ at b* = (i/8, 1/16 + i/4), combed as l_y · l_x with the straight counter-clockwise lassos x1, x0 (x around
1, 0) and y1, y0, yx (y around 1, 0, x) as generators:

```python
from wolfsymb.hypergeom.sheets import loop_class, same_continuation, BASE_POINT as b
X1, Y1 = multi_loop(b, 0, 1, radius=R(1, 4)), multi_loop(b, 1, 1, radius=R(1, 4))
loop_class(X1 + Y1[1:])                                  # y1^-1*yx^-1*y1*yx*y1 . x1
loop_class(X1 + Y1[1:] + X1[::-1][1:] + Y1[::-1][1:])    # y1^-1*yx^-1*y1*yx: winding 0, not null-homotopic
F1 = appell_f1(R(1, 3), R(1, 2), R(2, 7), R(5, 4)); p = (R(1, 2), R(1, 4))
up = multi_continue(F1, [p, ((1, R(1, 2)), R(1, 4)), (R(3, 2), R(1, 4))])      # passing above x = 1
down = multi_continue(F1, [p, ((1, R(-1, 2)), R(1, 4)), (R(3, 2), R(1, 4))])   # below: the principal value
up.path_class(), down.path_class()                       # x1^-1, 1
up.same_sheet(down).verdict                              # 'different'
```

What is decided: `germ.same_sheet(other)` says **same** when the two paths differ by a loop that provably fixes F —
homotopic, or in the local fundamental group of the origin (loops near 0 around x = 0, y = 0, x = y, where F1 is
analytic; decided exactly as the stabilizer of the curve around {0, x, y}) — **different** when the certified germ
vectors (θ^s F) are disjoint balls, and **undecided** otherwise. `same_continuation(H, path1, path2)` compares the
continuation of the whole solution space: same iff homotopic, different when the certified transport matrices
differ. Undecided is a real outcome: with c − a − b1 = 1/2 the loop around x = 1 is a reflection of order 2, so going
twice around gives the identity matrix although the paths are not homotopic. `germ.path_class().local` certifies
the principal sheet (the reference path is the radial one, on a cut the limit from below). Other arrangements (F2,
F3, F4, F_D) keep the winding vector and the numerical comparison only.

## 9. Fast floating point and plots

For plotting and large batches, `wolfsymb.hypergeom.fast` evaluates 0F1, 1F1, U, 2F1 and pFq on numpy arrays in
FP64 with an error estimate per point and Arb for the points whose estimate is too large (trust `heuristic` for
the fast points). `evaluate_batch(..., digits=12, backend="fast")` uses it when every output is such a head.
Kummer U between the connection formula (|z| ≤ 4) and its asymptotic series (|z| ≳ 22) is evaluated by Taylor
transport of Kummer's equation from an asymptotic anchor inwards for Re z ≥ 0, and for Re z < 0 by the reflection
U(a, b, z) = Γ(b−a) e^(∓πia) [M̃(a, b, z) − e^(∓πi(b−a)) e^z U(b−a, b, −z)/Γ(a)] (any b); the transport carries every
local error to z through the product of the later transfer matrices (H-B01-U: Arb recomputes 5 % of the points,
was 53 %, and 4–11 % in 4 < |z| < 25, was 94–100 %).
q+1Fq (3F2, 4F3, …) beyond |z| = 0.75, where Arb has no method, uses the convergent expansion at infinity
(DLMF 16.8.8, |z| ≥ 1.8, upper parameters not differing by integers; Gamma coefficients by Arb once per batch) and
otherwise Taylor transport of the generalized hypergeometric equation in double precision (steps of half the distance
to 0 and 1, z = 1 passed on the side of Im z: the principal branch), with the local errors carried to z by the
backward product of the transfer matrices; points whose estimate stays above the tolerance are recomputed by the
certified planner when there are at most `certified_limit` (64) of them, else flagged. H-B01-PFQ (120 points:
3F2/4F3/5F4 at |z| < 3, near 1, up to 10⁴, on the cut, near e^(±iπ/3); reference: the certified planner at 20
digits): 96 % fast, max relative error 5.9·10⁻¹⁵, no optimistic estimate; plotting grids of [−3, 3]² are filled
completely (2·10⁴–1.8·10⁵ points/s on one thread, 1.4·10⁵–6·10⁵ threaded).
`viz.hyper_complex_plot`, `viz.hyper_plane` (paths and sheets), `viz.hyper_sheets`, `viz.hyper_riemann`,
`viz.hyper_monodromy_figure` draw the principal branch, its cuts, continuation paths and monodromy
(see `docs_external/hypergeometric-visual.md`). `viz.complex_plot`, `viz.complex_density` and `viz.plot` of a
single head with numeric parameters delegate to these sampled figures (the browser cannot evaluate the heads):
`viz.complex_plot(hyper([R(1, 3), R(1, 2), R(1, 4)], [R(3, 2), R(7, 4)], z), x=(-3, 3), y=(-3, 3))`.

## 10. Scripts and Mathematica

Scripts use camelCase names: `hyper`, `hyperEval`, `hyperSimplify`, `hyperPlan`, `hyperGerm`, `hyperContinue`,
`hyperMonodromy`, `hyperAsymptotic`, `hyperEpsilonExpand`, `hyperParameterLimit`, `hyperPoles`, `hyperLaurent`,
`contiguousRelation`, `hyperShiftReduce`, `annihilator`, `hypergeometricPFQDerivative`, `appellF1`…`appellF4`,
`hyperFast`, `hyperPlot`, `hyperPlane`, `hyperPathPlot`, `hyperSheets`, `hyperMonodromyPlot`, `hyperRiemann`,
`hyperExplorer`, `appellF1Slice`:

```ws
hyperPlan(hypergeometricPFQ({1/3, 1/2, 1/4}, {3/2, 7/4}, 999/1000), 20)
hyperContinue(hypergeometric2F1(1, 1, 2, z), {1/2, 1 + I, 2}, 15)     # 1.5707963267948966... I
N(appellF1(1/3, 1/2, 2/7, 5/4, -2, -3/2), 20)                         # 0.79205923395561415479
```

In Mathematica (`mathematica/WolfSymb.wl`), `WAppellF1` … `WAppellF4` and the other W-functions evaluate in
WolfSymb; derivative heads round-trip: `WD[HypergeometricPFQ[{a, 1/2, 1/4}, {3/2, b}, z], a]` returns Mathematica's
own `Derivative[{1, 0, 0}, {0, 0}, 0][HypergeometricPFQ][...]`, and `Derivative[...][Hypergeometric2F1]`,
`AppellF1` … `AppellF4` are read back into the native heads (also by the notebook converter `wolfsymb convert`).

## 11. Benchmarks H-B01 … H-B18

The benchmark programme of the specification (HGE-1 §13), with the status measured on an Apple M5 Max (Python
3.14, warm process, best of 3) on 2026-10-26. "Test" means the number is asserted by a unit test; "measured" means
a timing or accuracy run of this date; reference values come from Arb at independent precision, mpmath
(non-certified), and the Mathematica 15.0.1 fixtures.

| ID | benchmark | status | measured |
|---|---|---|---|
| H-B01 | 2F1, random complex z, 53 bit | implemented | FP64 fast path (HG6): 1.56·10⁵ points/s on one thread incl. fallbacks, 1.0·10⁶ on 18 cores, max relative error 7.7·10⁻¹⁴ vs Arb over 10⁴ adversarial points, 3.4 % recomputed by Arb; certified Arb at 17 digits 1.6·10⁴ values/s (max error 2.1·10⁻¹⁶ vs mpmath); q+1Fq beyond the disk (H-B01-PFQ, 120 points vs the certified planner): 96 % fast, max error 5.9·10⁻¹⁵, the rest flagged or recomputed by the planner; complex plots of 3F2/4F3/5F4 filled |
| H-B02 | 2F1 at 100–5000 digits | implemented | Arb: 0.4 ms (100 d), 64–74 ms (1000 d), 0.97 s (5000 d), 186 MB peak; certified balls; radii exact at any magnitude (`radius_exact`, `radius_text`: 1.01·10⁻¹⁰⁰⁴ at 1000 digits, was saturated at 2⁻¹⁰⁰⁰) |
| H-B03 | z ≈ 1, integer / near-integer c − a − b | implemented | 60 cases (c − a − b ∈ {0, ±1, ±2}, exact and +10⁻²⁰, z up to 1 − 10⁻¹⁰): ≥ 54.3 digits at 50 requested; forced resonant limit 61 digits in 2–6 ms; test: m = 0, ±1, ±2 to 10⁻¹⁰⁵ |
| H-B04 | z ≈ ∞, integer / near-integer a − b | implemented | 64 cases (z = −10⁶ … 10⁸ + 10⁸ i): ≥ 54.4 digits at 50; resonant limit 61 digits in 1–19 ms |
| H-B05 | terminating / singular parameters | implemented | 162-case grid: 90/90 polynomials exact, 72/72 genuine poles raise ParameterPole, 162/162 regularized values finite and correct to 10⁻²⁵; 0 misclassifications |
| H-B06 | outside the Euler strip, 1–1000 shifts | implemented | HGE §5.3 example to 80 digits (Euler anchor, 4.4 ms vs Arb 0.24 ms); c − n out of strip: 1000 steps plan in 83 ms and run in 46 ms (was 0.8 s of planning; predicted 49 ms); minimal solution certified for 30–300 steps (a wrong mpmath Olver value at 300 steps no longer discards the rigorous enclosure); parameter ladders n ≤ 200 4.5× faster than Arb; cost model within 0.48–2.24 of the measured times (H-COST, 33 cases); test: all 1331 shifts in [−5, 5]³ to 10⁻⁴⁰ |
| H-B07 | large parameters at fixed z | partial | 64 cases (parameters up to 10⁴, 2000 + 300 i): 48 values in median 1 ms (≤ 88 ms), ≥ 34 digits; values beyond 10³⁰⁸ now handled, with exact radii (1F1(1000; 1/2; 1000) ≈ 1.8·10¹¹²⁰ ± 1.0·10¹⁰⁹⁶, U(1000, 1/2, 1000) ≈ 6.9·10⁻³²⁵³ ± 1.0·10⁻³²⁷⁷ with 24 digits); 4 U values ~10⁻¹¹⁴⁰ come back as 0 ± r with warning W_PRECISION (Arb's enclosure has no relative digits) |
| H-B08 | Kummer M, U, large z across sectors | implemented | 288 points (\|z\| ≤ 400, 16 directions, U's cut): ≥ 34.3 digits at 30 (Arb); the engine's own Olver-bounded U expansion certifies 36/96 points in its sector and refuses the rest |
| H-B09 | 3F2, q+1Fq near unit argument | implemented | test corpus: 61 certified values (3F2 with s generic, 0, 1, 2, −1/2; 4F3; 5F4) ≥ 25 digits vs mpmath; new `unit_argument` route: 1.2–3.5 ms at \|1 − z\| ≤ 0.3 (cached connection) vs 32–211 ms by transport; 3F2 at 0.999 to 50 digits 13× faster than Arb's series |
| H-B10 | 100+ identities | partial | 22 special-case rules (41 cases), 1331 contiguity reductions (25 exactly certified), DLMF 15.5.11, transformation edges, 7 Appell reduction rules checked numerically inside and outside the series regions; no single 100-identity certified-count benchmark yet |
| H-B11 | monodromy around 0, 1, ∞ | implemented | 2F1(1, 1; 2; z) loop to 10⁻¹¹⁴ (0.23 s); local monodromies e^{2πiλ} to 28 digits; g∞ g₁ g₀ = I enclosed |
| H-B12 | MB integrals with colliding poles | implemented | double poles of 2F1(a, a; c; z): residues vs Arb 22 digits, quadrature 18 digits; 3F2 with double and triple collisions 20 digits vs transport |
| H-B13 | Appell F1, F2, F4 outside the series | implemented | Pfaffian transport at 30 digits: F1 30–60 ms, F2 0.3–0.6 s, F4 0.25–1.2 s; Mathematica comparison 47/53/47/50 points per head ≥ 28 digits (§8); reductions to 2F1 to 58–60 digits; points on singular components not through the origin (F1/F2/F3 on x, y = 1, F2 on x + y = 1, F4 on the conic): certified limits in 0.2–1 s, ≥ 28 digits against the closed forms (F1, F3, Bailey's F4) and 12 digits against Euler integrals (F2); AppellF3 `convention="mathematica"` 32/32 points ≥ 22 digits in its known region |
| H-B14 | Appell complex loops | implemented | F1 loop around x = 1: eigenvalues {1, 1, e^{2πi(c − a − b1)}} to 10⁻²⁰; F2, F4 loops: det M matches the exponent formula to 10⁻²⁰; homotopic paths agree, non-homotopic differ; F1 paths get exact homotopy words in π₁ = F₃ ⋊ F₂ (braid-group decision): a commutator loop (abelian winding 0) is non-homotopic and its monodromy is certified ≠ I; sheet decisions same / different / undecided (test_hypergeom_sheets.py, 10 tests) |
| H-B15 | Horn / Lauricella cases from 2026 papers | partial | HyperPrecision F2 values (14 digits vs their 15-digit table), Bezuglov et al. F3 sheets (Maple / Mathematica / P3), Lauricella F_D in 3 variables; two papers only |
| H-B16 | ε-expansions through weight 4–6 | implemented | integer base points: weights 5–6 symbolically certified (Dixon 3F2 and Gauss 2F1 at 1 through ε⁶ exactly vs Γ expansions, 2.2 s each; 2F1(2ε, 3ε; 1 + 5ε; z) through ε⁶ in 3.3 s, symbolic 2F1(aε, bε; 1 + cε; z) through ε⁵ in 5 s; modular linear algebra, 4–6× faster than before); half-integer base points: 2F1 with one or three half-integer parameters (all three covers) and 3F2(1, 1, 1 + ε; 3/2, 2; z) certified through ε² in 0.05–3.4 s (weight 5, ε⁴, in 11–19 s), agreeing with mpmath at 5 points off the disk, with DLMF 15.4.11/15.4.16 to all orders checked through ε³, Davydychev–Kalmykov's 2ab arcsin²√z, Gauss at 1 (log 2, ζ₃); elliptic 2F1(½, ½; 1 + ε) stays holonomic; ε-coefficient numerics (hyper_parameter_series) and mixed parameter derivatives of q+1Fq certified beyond \|z\| < 1 by the derivative-family system (Mathematica 33–35 digits at 4 points, 0.3–0.8 s) |
| H-B17 | 10,000 nearby evaluations | implemented | fast path 1.9·10⁵/s vectorised; certified planner with plan cache 4.1·10³/s at 30 digits (10⁴ values, 9,998 cache hits); `api.evaluate` without planning 1.0·10⁴/s |
| H-B18 | independent check of certified results | partial | `crosscheck=True` routes (Euler quadrature, series certificates, Olver vs Miller, Bühring, two transport routes), Arb at two precisions (47 points), forced routes over the 341-point Mathematica corpus each ≥ 48.9 digits; no false-claim-rate statistic yet |

Reproduce: the tests named in `tests/unit/test_hypergeom_*.py` (they carry the benchmark IDs), the H-B01 harness
`tests/benchmarks/hypergeom_bench.py`, and the Mathematica fixtures `tests/fixtures/hypergeom/*.json`.

## References

F. Johansson, *Computing hypergeometric functions rigorously*, ACM TOMS 45 (2019) — Arb's acb_hypgeom. M. Mezzarobba,
NumGfun (ISSAC 2010) and arXiv:1607.01967 — certified holonomic continuation. W. Bühring, SIAM J. Math. Anal. 18
(1987) — q+1Fq at unit argument. F. W. J. Olver, J. Res. NBS 71B (1967); W. Gautschi, SIAM Rev. 9 (1967) — stable
recurrences. NIST DLMF chapters 13, 15, 16. S. Banik, S. Bera, *HyperPrecision* (arXiv:2605.30216, 2026); M. A.
Bezuglov, B. A. Kniehl, A. I. Onishchenko, O. L. Veretin, Nucl. Phys. B 1030 (2026) 117627 — multivariate
continuation. J. Horn, Math. Ann. 34 (1889); H. M. Srivastava, P. W. Karlsson, *Multiple Gaussian Hypergeometric
Series* (1985).
