"""Flagship F4 (PLAN-V4 §2.6): spin-orbital CCSD equations by Wick's theorem.

Two independent references:
* an exact computation in the Fock space of 3 occupied and 3 virtual spin orbitals (64 states, Jordan-Wigner
  matrices): <Φ_μ| e^{-T} H e^{T} |Φ> with random real h, <pq||rs>, t1, t2 must equal the residuals evaluated
  numerically, for every external index value; the energy is compared after subtracting the reference energy, which
  also checks the normal ordering of H (f(p, q) = h(p, q) + Σ_i <pi||qi>);
* SymPy's sympy.physics.secondquant (the coupled-cluster example of its documentation: nested commutators with
  wicks, evaluate_deltas and substitute_dummies), compared term by term after canonical relabelling.
Term counts: energy 3, singles 14 (Crawford and Schaefer, Rev. Comput. Chem. 14 (2000), eq. 141 lists 14 terms),
doubles 63 once every permutation P(ij), P(ab) is written out.
"""

import itertools
from fractions import Fraction

import numpy as np
import pytest

from wolfsymb.manybody import cc_canonicalize, cc_equations, cc_evaluate

NO, NV = 3, 3
N = NO + NV


@pytest.fixture(scope="module")
def ccsd():
    return cc_equations("CCSD")


# ---------------------------------------------------------------- Fock space by Jordan-Wigner

def _annihilators(n):
    a = np.array([[0.0, 1.0], [0.0, 0.0]])
    z = np.diag([1.0, -1.0])
    ops = []
    for p in range(n):
        m = np.array([[1.0]])
        for q in range(n):
            m = np.kron(m, z if q < p else (a if q == p else np.eye(2)))
        ops.append(m)
    return ops


def _random_inputs(seed):
    rng = np.random.default_rng(seed)
    h = rng.normal(size=(N, N))
    h = h + h.T
    v = rng.normal(size=(N, N, N, N))
    v = v - v.transpose(1, 0, 2, 3)
    v = v - v.transpose(0, 1, 3, 2)
    v = v + v.transpose(2, 3, 0, 1)          # <pq||rs> = <rs||pq> (real orbitals)
    t1 = rng.normal(size=(NV, NO)) * 0.3
    t2 = rng.normal(size=(NV, NV, NO, NO)) * 0.3
    t2 = t2 - t2.transpose(1, 0, 2, 3)
    t2 = t2 - t2.transpose(0, 1, 3, 2)
    return h, v, t1, t2


def _exact(seed):
    h, v, t1, t2 = _random_inputs(seed)
    A = _annihilators(N)
    Ad = [x.T for x in A]
    H = sum(h[p, q] * Ad[p] @ A[q] for p in range(N) for q in range(N))
    H = H + 0.25 * sum(v[p, q, r, s] * Ad[p] @ Ad[q] @ A[s] @ A[r]
                       for p, q, r, s in itertools.product(range(N), repeat=4) if v[p, q, r, s] != 0)
    T = sum(t1[a, i] * Ad[NO + a] @ A[i] for a in range(NV) for i in range(NO))
    T = T + 0.25 * sum(t2[a, b, i, j] * Ad[NO + a] @ Ad[NO + b] @ A[j] @ A[i]
                       for a, b, i, j in itertools.product(range(NV), range(NV), range(NO), range(NO)))

    def expm(M, sign):
        out, term, k = np.eye(len(M)), np.eye(len(M)), 1
        while True:
            term = term @ (sign * M) / k
            if not np.any(term):
                return out
            out = out + term
            k += 1

    Hbar = expm(T, -1) @ H @ expm(T, 1)
    phi = np.zeros(2 ** N)
    phi[int("1" * NO + "0" * NV, 2)] = 1.0        # Jordan-Wigner bit order: orbital 0 is the most significant
    assert np.allclose(Ad[0] @ A[0] @ phi, phi) and np.allclose(A[NO] @ phi, 0)
    e_ref = sum(h[i, i] for i in range(NO)) + 0.5 * sum(v[i, j, i, j] for i in range(NO) for j in range(NO))
    f = h + np.einsum("piqi->pq", v[:, :NO, :, :NO])
    arrays = {"f": f, "v": v, "t1": t1, "t2": t2}
    return Hbar, phi, e_ref, arrays, A, Ad


@pytest.mark.parametrize("seed", [1, 2])
def test_ccsd_against_fock_space(ccsd, seed):
    Hbar, phi, e_ref, arrays, A, Ad = _exact(seed)
    energy = phi @ Hbar @ phi - e_ref
    assert cc_evaluate(ccsd["energy"], arrays) == pytest.approx(energy, rel=1e-11, abs=1e-11)
    for i in range(NO):
        for a in range(NV):
            bra = Ad[NO + a] @ A[i] @ phi
            want = bra @ Hbar @ phi
            got = cc_evaluate(ccsd["t1"], arrays, {"i": i, "a": a})
            assert got == pytest.approx(want, rel=1e-10, abs=1e-10)
    scale = np.abs(Hbar).max()
    for i, j in itertools.combinations(range(NO), 2):
        for a, b in itertools.product(range(NV), repeat=2):
            bra = Ad[NO + a] @ Ad[NO + b] @ A[j] @ A[i] @ phi
            want = bra @ Hbar @ phi
            got = cc_evaluate(ccsd["t2"], arrays, {"i": i, "j": j, "a": a, "b": b})
            assert abs(got - want) < 1e-10 * scale, (i, j, a, b, got, want)


def test_ccsd_term_counts_and_energy(ccsd):
    assert (len(ccsd["energy"]), len(ccsd["t1"]), len(ccsd["t2"])) == (3, 14, 63)
    assert set(ccsd["energy"].terms) == {
        (Fraction(1), (("f", ("i", "a")), ("t1", ("a", "i")))),
        (Fraction(1, 4), (("v", ("i", "j", "a", "b")), ("t2", ("a", "b", "i", "j")))),
        (Fraction(1, 2), (("v", ("i", "j", "a", "b")), ("t1", ("a", "i")), ("t1", ("b", "j")))),
    }
    assert str(ccsd["energy"].expr).count("v(i, j, a, b)") == 2


def test_ccd_is_ccsd_without_singles(ccsd):
    ccd = cc_equations("CCD")
    assert set(ccd) == {"energy", "t2"}
    no_t1 = [t for t in ccsd["t2"].terms if all(name != "t1" for name, _ in t[1])]
    assert ccd["t2"].terms == no_t1
    # linear 11: v_abij, P(ab) f t (2), P(ij) f t (2), two ladders, P(ij)P(ab) ring (4); quadratic 7: 1 + 2 + 2 + 2
    assert len(ccd["t2"]) == 18


def test_truncating_the_commutator_series_changes_the_doubles():
    full = cc_equations("CCSD")["t2"]
    short = cc_equations("CCSD", max_power=2)["t2"]
    assert len(short) < len(full)
    assert all(t in full.terms for t in short.terms)
    assert max(sum(n == "t1" for n, _ in f) for _, f in full.terms) == 4      # t1^4 v survives in the doubles


def test_canonicalizer_is_invariant(ccsd):
    """Renaming summed indices and applying tensor symmetries (with their signs) leaves the canonical form."""
    rng = np.random.default_rng(7)
    swap_occ = {"k": "m", "m": "k", "l": "n", "n": "l"}
    swap_vir = {"c": "e", "e": "c", "d": "g", "g": "d"}
    scrambled = []
    for c, factors in ccsd["t2"].terms:
        fs, sign = [], 1
        for name, idx in factors:
            idx = [swap_occ.get(x, swap_vir.get(x, x)) for x in idx]
            if name in ("v", "t2") and rng.random() < 0.5:
                idx = [idx[1], idx[0], idx[2], idx[3]]
                sign = -sign
            if name == "v" and rng.random() < 0.5:
                idx = idx[2:] + idx[:2]
            fs.append((name, tuple(idx)))
        rng.shuffle(fs)
        scrambled.append((c * sign, tuple(fs)))
    back = cc_canonicalize(scrambled, external=("i", "j", "a", "b"))
    assert back == ccsd["t2"].terms
    # a term and its negative under a symmetry cancel
    t = (("v", ("i", "j", "a", "b")), ("t2", ("a", "b", "i", "j")))
    assert cc_canonicalize([(1, t), (1, (("v", ("j", "i", "a", "b")), ("t2", ("a", "b", "i", "j"))))]) == []


# ---------------------------------------------------------------- SymPy secondquant, term by term

def _sympy_ccsd():
    from sympy import Dummy, Rational, symbols
    from sympy.physics.secondquant import (AntiSymmetricTensor, Commutator, F, Fd, NO as NOrd, evaluate_deltas,
                                           substitute_dummies, wicks)
    p, q, r, s = symbols("p,q,r,s", cls=Dummy)
    H = (AntiSymmetricTensor("f", (p,), (q,)) * NOrd(Fd(p) * F(q))
         + Rational(1, 4) * AntiSymmetricTensor("v", (p, q), (r, s)) * NOrd(Fd(p) * Fd(q) * F(s) * F(r)))

    def get_T():
        i = symbols("i", below_fermi=True, cls=Dummy)
        a = symbols("a", above_fermi=True, cls=Dummy)
        i2, j2 = symbols("i,j", below_fermi=True, cls=Dummy)
        a2, b2 = symbols("a,b", above_fermi=True, cls=Dummy)
        return (AntiSymmetricTensor("t", (a,), (i,)) * NOrd(Fd(a) * F(i))
                + Rational(1, 4) * AntiSymmetricTensor("t", (a2, b2), (i2, j2)) * NOrd(Fd(a2) * Fd(b2) * F(j2) * F(i2)))

    comms, prev = [], H
    for _ in range(4):
        prev = substitute_dummies(evaluate_deltas(wicks(Commutator(prev, get_T()))))
        comms.append(prev)
    eq = (H + comms[0] + comms[1] / 2 + comms[2] / 6 + comms[3] / 24).expand()
    eq = substitute_dummies(evaluate_deltas(eq), new_indices=True)
    i, j = symbols("i,j", below_fermi=True)
    a, b = symbols("a,b", above_fermi=True)
    opts = dict(simplify_dummies=True, keep_only_fully_contracted=True, simplify_kronecker_deltas=True)
    return {"energy": substitute_dummies(wicks(eq, **opts)),
            "t1": substitute_dummies(wicks(NOrd(Fd(i) * F(a)) * eq, **opts)),
            "t2": substitute_dummies(wicks(NOrd(Fd(i) * Fd(j) * F(b) * F(a)) * eq, **opts))}


def _from_sympy(expr):
    from sympy import Add, Dummy, Mul
    from sympy.physics.secondquant import AntiSymmetricTensor
    out = []
    for term in Add.make_args(expr):
        coeff, factors, names = Fraction(1), [], {}
        pools = {"occ": iter("klmn"), "vir": iter("cdeg")}
        for x in Mul.make_args(term):
            if isinstance(x, AntiSymmetricTensor):
                idx = []
                for s in tuple(x.upper) + tuple(x.lower):
                    if isinstance(s, Dummy):
                        if s not in names:
                            names[s] = next(pools["occ" if s.assumptions0.get("below_fermi") else "vir"])
                        idx.append(names[s])
                    else:
                        idx.append(s.name)
                name = str(x.symbol)
                if name == "t":
                    name = "t1" if len(idx) == 2 else "t2"
                factors.append((name, tuple(idx)))
            else:
                coeff *= Fraction(str(x))
        out.append((coeff, tuple(factors)))
    return out


def test_ccsd_matches_sympy_term_by_term(ccsd):
    pytest.importorskip("sympy.physics.secondquant")
    ref = _sympy_ccsd()
    for key, ext in (("energy", ()), ("t1", ("i", "a")), ("t2", ("i", "j", "a", "b"))):
        theirs = cc_canonicalize(_from_sympy(ref[key]), external=ext)
        assert theirs == ccsd[key].terms, key


def test_script_function():
    import io
    from wolfsymb import api
    from wolfsymb.script import Interpreter
    it = Interpreter(io.StringIO(), echo=False)
    it.run('r := ccEquations("CCD")\n', "<test>")
    energy, doubles = it.env["r"]
    assert api.expand(energy) == api.expand(api.parse("t2(a, b, i, j)*v(i, j, a, b)/4"))
    assert doubles == cc_equations("CCD")["t2"].expr
