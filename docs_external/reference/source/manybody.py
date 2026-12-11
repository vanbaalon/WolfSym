"""Reference sources: coupled-cluster equations by Wick's theorem (wolfsymb.manybody; flagship F4 of PLAN-V4 §2.6)."""

from build_reference import entry

G = ["manybody"]

GUIDE = dict(
    name="manybody",
    title="Coupled-cluster equations (Wick's theorem)",
    summary="""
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
""",
    sections=[("Coupled cluster", ["manybody.cc_equations", "manybody.cc_canonicalize", "manybody.cc_evaluate",
                                   "ccEquations"])],
)

_SETUP = "from wolfsymb.manybody import cc_equations, cc_canonicalize, cc_evaluate\neq = cc_equations('CCSD')"

ENTRIES = [
    entry("manybody.cc_equations",
          [("cc_equations(level='CCSD', occupied='ijklmn', virtual='abcdeg', max_power=4)",
            "the coupled-cluster energy and residuals: a dict 'energy', 't1' (CCSD only), 't2' of WickResult.")],
          module="wolfsymb.manybody", setup=_SETUP,
          details=["A WickResult has `terms` (coefficient, ((tensor, (indices...)), ...)), `expr` (the sum as an "
                   "expression of f, v, t1, t2), `contractions` (full contractions before merging) and `len`.",
                   "`level` is 'CCSD' or 'CCD'. The first two occupied and virtual names are the externals "
                   "(i, j, a, b); the rest name the summed indices. `max_power` truncates the commutator series "
                   "(4 is exact for a two-body Hamiltonian).",
                   "Conventions: f(p, q) = f(q, p); v(p, q, r, s) = <pq||rs>, antisymmetric in (p, q) and (r, s), "
                   "v(p, q, r, s) = v(r, s, p, q); t2 antisymmetric in (a, b) and in (i, j)."],
          examples={"Basic examples": ["eq['energy'].expr", "[len(eq[k]) for k in ('energy', 't1', 't2')]"],
                    "Scope": ["cc_equations('CCD')['t2'].terms[:3]",
                              "len(cc_equations('CCSD', max_power=2)['t2'])"]},
          errors={"E_UNSUPPORTED_DOMAIN": "an unknown level, or too few index names"},
          related=["manybody.cc_canonicalize", "manybody.cc_evaluate", "ccEquations"], guides=G),
    entry("manybody.cc_canonicalize",
          [("cc_canonicalize(terms, occupied='ijklmn', virtual='abcdeg', external=())",
            "the canonical form of terms in f, v, t1, t2: summed indices renamed, tensor symmetries applied, equal "
            "terms merged.")],
          module="wolfsymb.manybody", setup=_SETUP,
          details=["Use it to compare another program's equations with `cc_equations` term by term."],
          examples={"Basic examples": [
              "cc_canonicalize([(1, (('v', ('k', 'l', 'c', 'd')), ('t2', ('d', 'c', 'k', 'l'))))])",
              "cc_canonicalize([(1, (('v', ('i', 'j', 'a', 'b')), ('t2', ('a', 'b', 'i', 'j')))), "
              "(1, (('v', ('j', 'i', 'a', 'b')), ('t2', ('a', 'b', 'i', 'j'))))])"]},
          related=["manybody.cc_equations"], guides=G),
    entry("manybody.cc_evaluate",
          [("cc_evaluate(result, arrays, external=None)",
            "the numeric value of a residual for numpy arrays f, v (all orbitals, occupied first), t1 (nv × no) "
            "and t2 (nv × nv × no × no).")],
          module="wolfsymb.manybody", setup=_SETUP + "\nimport numpy as np",
          details=["`external` maps the external index names to orbital numbers within their space."],
          examples={"Basic examples": [
              "f = np.eye(4); v = np.zeros((4, 4, 4, 4)); t1 = np.ones((2, 2)); t2 = np.zeros((2, 2, 2, 2))\n"
              "cc_evaluate(eq['t1'], {'f': f, 'v': v, 't1': t1, 't2': t2}, {'i': 0, 'a': 1})"]},
          related=["manybody.cc_equations"], guides=G),
    entry("ccEquations", [("ccEquations(\"CCSD\")", "list(energy, singles residual, doubles residual) in a script; "
                                                    "ccEquations(\"CCD\") gives list(energy, doubles residual).")],
          module="wolfsymb.script", details=["The expressions of `manybody.cc_equations`."],
          examples={"Basic examples": ['%ws\nfirst(ccEquations("CCSD"))']},
          related=["manybody.cc_equations"], guides=G),
]
