"""Flagship F2 (PLAN-V4 §2.6): traces of Dirac matrices in symbolic D (wolfsymb.dirac, cpp/dirac/trace.cpp).

Gates: the expansion has (2n − 1)!! metric products for 2n free indices; D-dimensional contraction identities
(γ^μ γ_μ = D, γ^μ γ^a γ_μ = (2 − D) γ^a, ...) inside traces; agreement at D = 4 with explicit 4x4 Dirac matrices
for random momenta and for index structures (the independent check in place of FORM, which is not installed here);
γ5 refused without a scheme; NDR with at most four other γ, with γ5 = i γ^0 γ^1 γ^2 γ^3 and ε^{0123} = +1.
"""

import itertools
import random

import numpy as np
import pytest

from wolfsymb import api
from wolfsymb.dirac import gamma_trace
from wolfsymb.errors import ConventionRequiredError, UnsupportedDomainError

# Dirac representation (Peskin & Schroeder use the Weyl representation; traces do not depend on it)
I2, Z2 = np.eye(2), np.zeros((2, 2))
SIG = [np.array([[0, 1], [1, 0]]), np.array([[0, -1j], [1j, 0]]), np.array([[1, 0], [0, -1]])]
G = [np.block([[I2, Z2], [Z2, -I2]]).astype(complex)] + [np.block([[Z2, s], [-s, Z2]]).astype(complex) for s in SIG]
G5 = 1j * G[0] @ G[1] @ G[2] @ G[3]
ETA = np.diag([1.0, -1.0, -1.0, -1.0])


def dfact(n):
    return 1 if n <= 0 else n * dfact(n - 2)


def slash(p):
    return sum(ETA[m, m] * p[m] * G[m] for m in range(4))     # p̸ = p_μ γ^μ = η_{μμ} p^μ γ^μ


def numeric(expr, vectors, D=4):
    """Evaluate a trace result: Pair(p, q) = p·q (Minkowski), Pair(p, mu) = p^mu, Pair(mu, nu) = η^{mu nu}, eps = ε^{...}."""
    def ev(e):
        k = e.kind
        if k == "number":
            try:
                return complex(e.to_python())
            except TypeError:                                    # a Gaussian number such as -4*I
                return complex(api.to_mathematica(e).replace(" ", "").replace("*I", "j").replace("I", "1j"))
        if k == "symbol":
            return D if e.name == "D" else vectors[e.name]
        if k == "add":
            return sum(ev(a) for a in e.args)
        if k == "mul":
            r = 1
            for a in e.args:
                r = r * ev(a)
            return r
        if k == "pow":
            b, x = e.args
            return ev(b) ** int(x.to_python())
        if k == "constant":
            return 1j
        if k == "call" and e.name == "Pair":
            a, b = (ev(x) for x in e.args)
            if isinstance(a, np.ndarray) and isinstance(b, np.ndarray):
                return float(a @ ETA @ b)
            if isinstance(a, np.ndarray):
                return a[b]
            if isinstance(b, np.ndarray):
                return b[a]
            return ETA[a, b]
        if k == "call" and e.name == "eps":
            idx = [ev(x) for x in e.args]
            perm = tuple(idx)
            if len(set(perm)) < 4:
                return 0
            sign = 1
            p = list(perm)
            for i in range(4):
                for j in range(i + 1, 4):
                    if p[i] > p[j]:
                        sign = -sign
            return sign                                      # ε^{0123} = +1
        raise AssertionError(f"unexpected {e}")
    return ev(expr)


@pytest.mark.parametrize("n", range(1, 8))
def test_number_of_metric_products(n):
    idx = [f"i{k}" for k in range(2 * n)]
    r = gamma_trace(idx)
    assert api.term_count(r) == dfact(2 * n - 1)
    assert gamma_trace(idx[:-1]) == api.number(0)                   # odd number of γ


@pytest.mark.parametrize("text,expected", [
    (["mu", "mu"], "4*D"),
    (["mu", "a", "mu", "b"], "4*(2 - D)*Pair(a, b)"),
    (["mu", "a", "b", "mu", "c", "d"], "4*(4*Pair(a, b)*Pair(c, d) - (4 - D)*(Pair(a, b)*Pair(c, d) - Pair(a, c)*Pair(b, d) + Pair(a, d)*Pair(b, c)))"),
    (["mu", "nu", "mu", "nu"], "4*D*(2 - D)"),
])
def test_contraction_identities(text, expected):
    assert api.expand(gamma_trace(text)) == api.expand(api.parse(expected))


@pytest.mark.parametrize("seed", range(6))
def test_momenta_against_explicit_matrices(seed):
    rnd = random.Random(seed)
    names = ["p", "q", "k"]
    vecs = {n: np.array([rnd.uniform(-2, 2) for _ in range(4)]) for n in names}
    for length in (2, 4, 6, 8):
        word = [rnd.choice(names) for _ in range(length)]
        sym = gamma_trace(word, momenta=names, D=4)
        M = np.eye(4, dtype=complex)
        for w in word:
            M = M @ slash(vecs[w])
        assert abs(numeric(sym, vecs) - np.trace(M)) < 1e-9 * max(1, abs(np.trace(M)))


@pytest.mark.parametrize("word", [["mu", "p", "mu", "q"], ["mu", "nu", "p", "mu", "nu", "q"], ["a", "b", "a", "b"],
                                  ["mu", "p", "q", "k", "mu", "p"]])
def test_contracted_indices_against_explicit_matrices(word):
    rnd = random.Random(7)
    vecs = {n: np.array([rnd.uniform(-2, 2) for _ in range(4)]) for n in ("p", "q", "k")}
    idx = sorted({w for w in word if w not in vecs})
    total = 0
    for vals in itertools.product(range(4), repeat=len(idx)):
        a = dict(zip(idx, vals))
        M = np.eye(4, dtype=complex)
        seen = set()
        weight = 1.0
        for w in word:
            if w in vecs:
                M = M @ slash(vecs[w])
            else:
                M = M @ G[a[w]]
                if w in seen:
                    weight *= ETA[a[w], a[w]]                     # the second occurrence is lowered
                seen.add(w)
        total += weight * np.trace(M)
    sym = gamma_trace(word, momenta=["p", "q", "k"], D=4)
    assert abs(numeric(sym, vecs) - total) < 1e-9 * max(1, abs(total))


def test_gamma5_ndr_and_refusals():
    with pytest.raises(ConventionRequiredError) as ex:
        gamma_trace(["a", "b", "c", "d", "5"])
    assert ex.value.code == "E_CONVENTION_REQUIRED" and [c["value"] for c in ex.value.data["choices"]] == ["NDR", "BMHV", "Larin"]
    r = gamma_trace(["a", "b", "c", "d", "5"], gamma5_scheme="NDR")
    assert r == api.parse("-4*I*eps(a, b, c, d)")
    # the ε convention, checked with explicit matrices: tr(γ^0 γ^1 γ^2 γ^3 γ5) = −4 i ε^{0123} = −4 i
    assert abs(np.trace(G[0] @ G[1] @ G[2] @ G[3] @ G5) + 4j) < 1e-12
    assert abs(numeric(r, {"a": 0, "b": 1, "c": 2, "d": 3}) + 4j) < 1e-12
    for perm in itertools.permutations(range(4)):              # every ordering against the matrices
        M = G[perm[0]] @ G[perm[1]] @ G[perm[2]] @ G[perm[3]] @ G5
        assert abs(numeric(r, dict(zip("abcd", perm))) - np.trace(M)) < 1e-12
    assert gamma_trace(["a", "5", "b"], gamma5_scheme="NDR") == api.number(0)
    assert gamma_trace(["a", "5", "b", "5"], gamma5_scheme="NDR") == api.parse("-4*Pair(a, b)")
    assert gamma_trace(["a", "a", "c", "d", "5"], gamma5_scheme="NDR") == api.number(0)
    with pytest.raises(UnsupportedDomainError):
        gamma_trace(["a", "b", "c", "d", "e", "f", "5"], gamma5_scheme="NDR")
    with pytest.raises(UnsupportedDomainError):
        gamma_trace(["a", "b", "c", "d", "5"], gamma5_scheme="BMHV")


def test_script_function():
    import io
    from wolfsymb.script import Interpreter
    it = Interpreter(io.StringIO(), echo=False)
    it.run('r := gammaTrace(list("mu", "p", "mu", "q"), "Momenta" -> list("p", "q"))\n', "<test>")
    assert api.expand(it.env["r"]) == api.expand(api.parse("4*(2 - D)*Pair(p, q)"))
