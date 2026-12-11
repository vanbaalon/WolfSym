# Coupled-cluster equations (Wick's theorem)

`cc_equations` (script `ccEquations`) derives the spin-orbital CCSD (or CCD) energy and amplitude residuals over a
single reference |Φ>: the projections of e^{-T} H_N e^{T} = Σ_n (H_N T^n)_c / n! on <Φ|, <Φ_i^a| and <Φ_ij^ab|, with
H_N = Σ f(p, q) {p† q} + 1/4 Σ v(p, q, r, s) {p† q† s r}, v = <pq||rs> (real orbitals), T1 = Σ t1(a, i) a† i and
T2 = 1/4 Σ t2(a, b, i, j) a† b† j i. Occupied indices are i, j, k, l, m, n and virtual ones a, b, c, d, e, g
(configurable).

The kernel (C++) contracts each product of normal-ordered groups with the generalised Wick theorem relative to the
Fermi vacuum, keeps the connected terms, resolves the Kronecker deltas and renames the summed indices canonically under
the tensor symmetries, so equal terms merge. CCSD gives 3, 14 and 63 terms (energy, singles, doubles, every
permutation P(ij), P(ab) written out) in 0.3 s; SymPy's secondquant takes 8 s for the same equations.

Checks (tests/golden/test_flagship_f4.py): an exact computation in the 64-state Fock space of 3 occupied and 3 virtual
spin orbitals (Jordan-Wigner matrices, random integrals and amplitudes), and term-by-term agreement with
sympy.physics.secondquant after canonical relabelling. `cc_canonicalize` brings another program's terms to the same
canonical form; `cc_evaluate` evaluates a residual numerically with numpy.

## Coupled cluster

- [`manybody.cc_equations`](manybody.cc_equations.md) — the coupled-cluster energy and residuals: a dict 'energy', 't1' (CCSD only), 't2' of WickResult.
- [`manybody.cc_canonicalize`](manybody.cc_canonicalize.md) — the canonical form of terms in f, v, t1, t2: summed indices renamed, tensor symmetries applied, equal terms merged.
- [`manybody.cc_evaluate`](manybody.cc_evaluate.md) — the numeric value of a residual for numpy arrays f, v (all orbitals, occupied first), t1 (nv × no) and t2 (nv × nv × no × no).
- [`ccEquations`](ccEquations.md) — list(energy, singles residual, doubles residual) in a script; ccEquations("CCD") gives list(energy, doubles residual).
