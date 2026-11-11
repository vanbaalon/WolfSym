"""The Mathematica package's server side (mathematica/WolfSymb.wl, wolfsymb.mathematica_bridge)."""

import json
import subprocess
import sys
from pathlib import Path

import pytest

from wolfsymb.mathematica_bridge import Session, wfunctions

ROOT = Path(__file__).resolve().parents[2]


@pytest.fixture(scope="module")
def session():
    return Session()


@pytest.mark.parametrize("text, output", [
    ("Integrate[x^2, {x, 0, 1}]", "1/3"),
    ("Simplify[Sqrt[x^2], Assumptions -> x > 0]", "x"),
    ("Solve[x^2 == 4, x]", "{{x -> 2}, {x -> -2}}"),
    ("Series[Exp[x], {x, 0, 3}]", "x^3/6 + x^2/2 + x + 1 + O[x]^4"),
    ("Sum[1/k^2, {k, 1, Infinity}]", "Pi^2/6"),
    ("MatrixExp[{{0, 1}, {-1, 0}}]", "{{Cos[1], Sin[1]}, {-Sin[1], Cos[1]}}"),
    ("Eigenvalues[{{2, 1}, {1, 2}}]", "{3, 1}"),
    ("Residue[Exp[x]/(x - 1)^2, {x, 1}]", "Exp[1]"),
    ("Eliminate[{x == y + 1, y == z^2}, y]", "x - z^2 - 1 == 0"),
    ("N[Pi]", "3.1415926535897932385`20"),
])
def test_eval(session, text, output):
    r = session.eval(text)
    assert r["ok"], r
    assert r["output"] == output


def test_definitions_persist_and_errors_have_payloads(session):
    assert session.eval("f[x_] := x^3")["output"] == "Null"
    assert session.eval("D[f[y], y]")["output"] == "3*y^2"
    r = session.eval("1/0")
    assert not r["ok"] and r["error"]["code"] == "E_DIVISION_BY_ZERO"
    r = session.eval("Integrat[x, x]")
    assert r["ok"] and r["messages"][0]["code"] == "W_SPELL"


def test_plots_are_published(session):
    r = session.eval('Plot[Sin[x], {x, 0, 1}, PlotLabel -> "sine"]')
    assert r["ok"] and r["output"].startswith("WolfSymb`Private`figure[")
    folder = json.loads(r["output"][len("WolfSymb`Private`figure["):-1])
    assert (Path(folder) / "figure.svg").exists() and (Path(folder) / "manifest.json").exists()


def test_wfunctions_cover_the_main_operations():
    names = dict(wfunctions())
    for m in ("Integrate", "Simplify", "Series", "Limit", "Sum", "D", "DSolve", "Solve", "Factor", "EllipticK",
              "Plot", "Plot3D", "Eigenvalues", "GroebnerBasis", "MatrixExp"):
        assert m in names, m
    assert "Set" not in names and "Plus" not in names


def test_package_and_table_are_current():
    r = subprocess.run([sys.executable, str(ROOT / "tools" / "make_mathematica_package.py"), "--check"],
                       capture_output=True, text=True)
    assert r.returncode == 0, r.stdout


def test_server_round_trip():
    exe = [sys.executable, "-c", "from wolfsymb.script import main; import sys; sys.exit(main(sys.argv[1:]))",
           "mathematica-server"]
    reqs = [{"id": 1, "op": "ping"}, {"id": 2, "op": "eval", "input": "Factor[x^2 - 1]"},
            {"id": 3, "op": "help", "name": "Integrate"}, {"op": "quit"}]
    r = subprocess.run(exe, input="\n".join(json.dumps(q) for q in reqs) + "\n", capture_output=True, text=True,
                       timeout=120)
    replies = [json.loads(line) for line in r.stdout.splitlines()]
    assert [x["id"] for x in replies] == [1, 2, 3]
    assert replies[1]["output"] == "(-1 + x)*(1 + x)" or replies[1]["output"] == "(x - 1)*(x + 1)"
    assert replies[2]["output"].startswith("integrate(f, x)")


def test_eta_small_u_ops(session):
    # eta(u + I, 3, 2): s1 on the largest summation index; coefficients [u^0..u^3], MZVs in the Data Mine basis
    r = session.handle({"op": "eta_small", "word": [2, 3], "shift": 1, "order": 1})
    assert r["ok"] and r["output"] == "{1/3*I*Pi^2*Zeta[3] - 9/2*I*Zeta[5], Pi^6/180 - 2*Zeta[3]^2}"
    # a word starting with 1 is regularised (Log N dropped): EulerGamma appears
    r = session.handle({"op": "eta_small", "word": [1, 1], "shift": 1, "order": 0})
    assert r["ok"] and r["output"] == "{Pi^2/12 - EulerGamma^2/2}"


def test_eta_large_u_and_zeta_reduce_ops(session):
    r = session.handle({"op": "eta_large", "word": [2], "order": 4})
    assert r["ok"] and r["output"].startswith("1/(2*u^2) - I/u")
    r = session.handle({"op": "zeta_reduce", "words": [[5, 3], [3, 5], [2, 2]]})
    assert r["ok"] and r["output"] == "{MZV[5, 3], Zeta[3]*Zeta[5] - Pi^8/9450 - MZV[5, 3], Pi^4/120}"
    r = session.handle({"op": "eta_small", "word": [], "order": "x"})
    assert not r["ok"] and r["error"]["code"] == "E_ETA"


def test_eta_weight_guard(session, monkeypatch, tmp_path):
    # above the supported maximum: always refused
    r = session.handle({"op": "eta_small", "word": [3, 2], "shift": 1, "order": 16, "allow_slow": True})  # weight 21 > 20
    assert not r["ok"] and r["error"]["code"] == "E_ETA_WEIGHT"
    # uncached tables (empty cache directory): refused without allow_slow
    monkeypatch.setenv("WOLFSYMB_CACHE_DIR", str(tmp_path))
    r = session.handle({"op": "zeta_reduce", "words": [[10, 8]]})
    assert not r["ok"] and r["error"]["code"] == "E_ETA_WEIGHT"
    monkeypatch.undo()
    r = session.handle({"op": "eta_small", "word": [3, 2], "shift": 1, "order": 5})
    assert r["ok"]


def test_zeta_basis_op(session):
    r = session.handle({"op": "zeta_basis", "weight": 11})
    assert r["ok"] and r["output"] == "{{2}, {3}, {5}, {7}, {5, 3}, {9}, {7, 3}, {11}, {5, 3, 3}}"
    assert not session.handle({"op": "zeta_basis", "weight": 21})["ok"]
