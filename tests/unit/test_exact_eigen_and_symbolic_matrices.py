"""Core plan W9-6: exact symbolic det/inverse (fraction-free elimination over Q(symbols)) and exact eigensystems in
Mathematica's order and normalization (corpus and Mathematica answers: tests/differential/eigen)."""
import random
import sys
import warnings
from pathlib import Path

import pytest

import wolfsymb as w
from wolfsymb import api
from wolfsymb.errors import UnsupportedDomainError
from wolfsymb.matrices import exact_eigensystem

a, b, c, d, x = w.symbols("a b c d x")
P = w.parse


def zero(e):
    return api.cancel(api.together(e)) == 0


def test_inverse_matches_mathematica_shape():
    inv = w.matrix_inverse([[a, b, 3], [1, a, b], [0, 1, a]])
    den = a**3 - 2*a*b + 3
    want = [[(a**2 - b)/den, (3 - a*b)/den, (b**2 - 3*a)/den], [-a/den, a**2/den, (3 - a*b)/den],
            [1/den, -a/den, (a**2 - b)/den]]
    assert all(zero(u - v) for r, s in zip(inv, want) for u, v in zip(r, s))
    assert str(inv[0][0]) == "(a^2 - b) / (a^3 - 2 * a * b + 3)"
    # each entry in lowest terms (Mathematica cancels entry by entry)
    assert w.matrix_inverse([[a, 0], [0, b]]) == [[1/a, 0], [0, 1/b]]


def test_det_and_inverse_report_and_singular():
    assert w.matrix_det([[P(f"{(i*l) % 5 + 1} + x*{(i + l) % 3} + 2*{i}") for l in range(5)] for i in range(5)]) == \
        P("225*x^3 + 675*x^2 - 225*x")
    r = w.matrix_inverse([[a, 1], [1, a]], report=True)
    assert r["method"] == "fraction_free" and r["conditions"] == [w.ne(a**2 - 1, 0)]
    with pytest.raises(UnsupportedDomainError, match="singular"):
        w.matrix_inverse([[a, b], [2*a, 2*b]])
    assert w.matrix_det([[a, b], [2*a, 2*b]]) == 0
    # rational-function entries keep their source restrictions
    r = w.matrix_inverse([[1/a, b], [c, x/(a + 1)]], report=True)
    assert any("a" in str(p) for p in r["conditions"])


def test_random_symbolic_inverse_and_det():
    rng = random.Random(7)
    syms = ["a", "b", "x", "1", "2", "-3", "1/2"]
    for _ in range(60):
        n = rng.randint(1, 4)
        M = [[P("0" if rng.random() < 0.2 else f"{rng.choice(syms)}*{rng.choice(syms)} + {rng.choice(syms)}")
              for _ in range(n)] for _ in range(n)]
        if n <= 3:
            ref = M[0][0] if n == 1 else (M[0][0]*M[1][1] - M[0][1]*M[1][0] if n == 2 else
                  sum(M[0][j]*(M[1][(j+1) % 3]*M[2][(j+2) % 3] - M[1][(j+2) % 3]*M[2][(j+1) % 3]) for j in range(3)))
            assert zero(w.matrix_det(M) - ref)
        try:
            inv = w.matrix_inverse(M)
        except UnsupportedDomainError:
            assert zero(w.matrix_det(M))
            continue
        for i in range(n):
            for j in range(n):
                assert zero(sum((M[i][k]*inv[k][j] for k in range(n)), api.number(0)) - (1 if i == j else 0))


def test_exact_eigensystem_mathematica_examples():
    assert exact_eigensystem([[2, 1], [1, 2]]) == ([3, 1], [[1, 1], [-1, 1]])
    assert exact_eigensystem([[1, 1], [0, 1]]) == ([1, 1], [[1, 0], [0, 0]])
    assert exact_eigensystem([[2, 0, 0], [0, 3, 4], [0, 4, 9]])[1] == [[0, 1, 2], [1, 0, 0], [0, -2, 1]]
    vals, vecs = exact_eigensystem([[a, b], [b, a]])
    assert vals == [a - b, a + b] and vecs == [[-1, 1], [1, 1]]
    vals, vecs = exact_eigensystem([[0, 1, 0], [0, 0, 1], [1, 0, 0]])     # ties: real part up, imaginary part down
    assert vals[2] == 1 and complex(w.evaluate(vals[0], backend="arb", digits=15)).imag > 0
    vals, vecs = exact_eigensystem([[0, 0, 1], [1, 0, 0], [0, 1, 1]])
    assert str(vals[0]) == "root(x^3 - x^2 - 1, 1)" and str(vecs[0][0]) == "root(x^3 + x - 1, 1)"


def test_python_and_script_surfaces():
    assert w.eigenvectors([[2, 1], [1, 2]]) == [[1, -1], [1, 1]]        # Python: columns
    from wolfsymb.script import Interpreter
    import io
    it = Interpreter(out=io.StringIO(), echo=False)
    it.run("eigensystem({{2,1},{1,2}})", "t")
    assert it.env.get("previousResult") == [[3, 1], [[1, 1], [-1, 1]]]   # script: rows, as Mathematica
    assert w.eigenvectors([[2, 1], [1, 2]], digits=20).shape == (2, 2)  # numeric on request


def test_eigen_corpus_agrees_with_mathematica():
    here = str(Path(__file__).resolve().parents[1] / "differential" / "eigen")
    saved = {k: sys.modules.pop(k) for k in ("run", "corpus") if k in sys.modules}
    sys.path.insert(0, here)
    try:
        import run
        with warnings.catch_warnings():
            warnings.simplefilter("ignore")
            assert run.main() == 0
    finally:            # other harnesses (transforms, limits_fuzz) also have modules named run and corpus
        sys.path.remove(here)
        for k in ("run", "corpus"):
            sys.modules.pop(k, None)
        sys.modules.update(saved)
