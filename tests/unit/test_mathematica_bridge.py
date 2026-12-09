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


def test_unreduced_eta_taylor_skips_basis_weight_guard(session):
    single = {"op": "eta_small", "word": [21], "shift": 1, "order": 1}
    guarded = session.handle(single)
    assert not guarded["ok"] and guarded["error"]["code"] == "E_ETA_WEIGHT"
    raw = session.handle({**single, "reduce": False})
    batch = session.handle({"op": "eta_small_batch", "items": [[[21], 1, 1]], "reduce": False})
    assert raw["ok"] and batch["ok"]
    assert "Zeta[21]" in raw["output"] and "Zeta[22]" in raw["output"]
    assert batch["output"] == "{" + raw["output"] + "}"


def test_eta_large_u_and_zeta_reduce_ops(session):
    r = session.handle({"op": "eta_large", "word": [2], "order": 4})
    assert r["ok"] and r["output"].startswith("1/(2*u^2) - I/u")
    r = session.handle({"op": "zeta_reduce", "words": [[5, 3], [3, 5], [2, 2]]})
    assert r["ok"] and r["output"] == ("{WolfSymb`MZV[5, 3], Zeta[3]*Zeta[5] - Pi^8/9450 - WolfSymb`MZV[5, 3], "
                                       "Pi^4/120}")
    r = session.handle({"op": "eta_small", "word": [], "order": "x"})
    assert not r["ok"] and r["error"]["code"] == "E_ETA"


def test_eta_weight_guard(session, monkeypatch, tmp_path):
    # above the supported maximum: always refused
    r = session.handle({"op": "eta_small", "word": [3, 2], "shift": 1, "order": 16, "allow_slow": True})  # weight 21 > 20
    assert not r["ok"] and r["error"]["code"] == "E_ETA_WEIGHT"
    assert r["error"]["data"]["rejected"][0]["weight"] == 21
    # a table neither loaded nor on disk (empty cache directory, weight 19): refused without allow_slow
    monkeypatch.setenv("WOLFSYMB_CACHE_DIR", str(tmp_path))
    r = session.handle({"op": "zeta_reduce", "words": [[10, 9]]})
    assert not r["ok"] and r["error"]["code"] == "E_ETA_TABLES"
    monkeypatch.undo()
    r = session.handle({"op": "eta_small", "word": [3, 2], "shift": 1, "order": 5})
    assert r["ok"]


def test_zeta_basis_op(session):
    r = session.handle({"op": "zeta_basis", "weight": 11})
    assert r["ok"] and r["output"] == "{{2}, {3}, {5}, {7}, {5, 3}, {9}, {7, 3}, {11}, {5, 3, 3}}"
    assert not session.handle({"op": "zeta_basis", "weight": 21})["ok"]


def test_batch_rejections_name_every_item(session):
    r = session.handle({"op": "eta_small_batch", "items": [[[2], 1, 2], [[3, 2], 1, 16], [[2], 1, 30]]})
    assert not r["ok"] and r["error"]["code"] == "E_ETA_WEIGHT"
    rejected = r["error"]["data"]["rejected"]
    assert [(x["index"], x["word"], x["shift"], x["depth"], x["weight"]) for x in rejected] == [
        (1, [3, 2], 1, 16, 21), (2, [2], 1, 30, 32)]
    assert all(x["fix"] for x in rejected)
    # poles are refused, never dropped
    r = session.handle({"op": "eta_small", "word": [2], "shift": 0, "order": 2})
    assert not r["ok"] and r["error"]["code"] == "E_ETA_POLE"


def test_index_order_and_taylor_array(session):
    a = session.handle({"op": "eta_small", "word": [2, 3], "shift": 1, "order": 1})
    b = session.handle({"op": "eta_small", "word": [3, 2], "shift": 1, "order": 1, "index_order": "SmallestFirst"})
    assert a["ok"] and a["output"] == b["output"]
    r = session.handle({"op": "eta_taylor_array", "items": [[[2], 0, 2], [[2], 0, 1], [[2, 3], 1, 1]]})
    assert r["ok"]
    assert r["output"].startswith("{{-2, {1, 0, -Pi^2/6, -2*I*Zeta[3], Pi^4/30}}, {-2, {1, 0, -Pi^2/6, -2*I*Zeta[3]}}")
    assert r["output"].endswith("{0, " + a["output"] + "}}")


def test_laurent_plan_and_checks(session):
    p = session.handle({"op": "eta_plan", "expr": "eta[u, 2]*eta[u + I, 3]", "order": 2})
    assert p["ok"] and '"Word" -> {3}, "Shift" -> 1, "Depth" -> 4' in p["output"] and '"Exact" -> True' in p["output"]
    r = session.handle({"op": "eta_laurent", "expr": "eta[u, 2]*eta[u + I, 3]", "order": 0})
    assert r["ok"] and r["output"].startswith("{-2, {")
    capped = session.handle({"op": "eta_laurent", "expr": "eta[u, 2]*eta[u + I, 3]", "order": 2, "max_weight": 6})
    assert capped["ok"] and capped["output"].endswith(", 0}}")
    c = session.handle({"op": "eta_check", "word": [3, 2], "shift": 1, "order": 4})
    assert c["ok"] and float(c["output"]) < 1e-25
    z = session.handle({"op": "zeta_check", "words": [[5, 3], [3, 3, 2]]})
    assert z["ok"] and float(z["output"]) < 1e-25
    reg = session.handle({"op": "zeta_reduce", "words": [[1, 2]], "regularization": "stuffle"})
    assert reg["ok"] and reg["output"] == "{Pi^2*EulerGamma/6 - 2*Zeta[3]}"
    n = session.handle({"op": "zeta_n", "exprs": ["MZV[5, 3] + Zeta[3]"], "digits": 20})
    assert n["ok"] and n["output"].startswith("{1.2397645761444418")
    bad = session.handle({"op": "eta_plan", "expr": "Eta[u, 2]", "order": 0})
    assert not bad["ok"] and "unsupported function of u" in bad["error"]["message"]
    s = session.handle({"op": "eta_stats"})
    assert s["ok"] and '"fallbacks" -> 0' in s["output"] and '"max_weight" -> 20' in s["output"]


def test_single_valued_and_motivic_ops(session):
    r = session.handle({"op": "zeta_motivic", "fn": "expand", "expr": "zetaSV[5, 3]"})
    assert r["ok"] and r["output"] == "-10*Zeta[3]*Zeta[5]"
    r = session.handle({"op": "zeta_motivic", "fn": "to_sv", "expr": "4*Zeta[3]^2 + 6*Zeta[7]"})
    assert r["ok"] and r["output"] == "WolfSymb`ZetaSV[3]^2 + 3*WolfSymb`ZetaSV[7]"
    r = session.handle({"op": "zeta_motivic", "fn": "to_sv", "expr": "MZV[5, 3]"})
    assert not r["ok"] and r["error"]["code"] == "E_NOT_SINGLE_VALUED"
    r = session.handle({"op": "zeta_motivic", "fn": "derivative", "expr": "MZV[5, 3]", "r": 5})
    assert r["ok"] and r["output"] == "-5*Zeta[3]"
    r = session.handle({"op": "zeta_motivic", "fn": "f_alphabet", "expr": "MZV[5, 3]"})
    assert r["ok"] and r["output"] == "-5*WolfSymb`FWord[5, 3]"
    r = session.handle({"op": "zeta_motivic", "fn": "from_f", "expr": "-5*fWord[5, 3]"})
    assert r["ok"] and r["output"] == "WolfSymb`MZV[5, 3]"
    r = session.handle({"op": "zeta_motivic", "fn": "coaction", "expr": "Zeta[3]*Zeta[5]", "r": 3})
    assert r["ok"] and r["output"] == "{{Zeta[3], Zeta[5]}}"
    r = session.handle({"op": "zeta_motivic", "fn": "numeric", "expr": "zetaSV[3]", "digits": 20})
    assert r["ok"] and r["output"].startswith("2.4041138063191885")


def test_multiloop_ops(session):
    r = session.handle({"op": "hep", "fn": "ibp_reduce", "args": {"loop": ["k"], "external": ["p"],
                        "propagators": ["k^2", "(k+p)^2"], "kinematics": [[0, 0, "3"]], "targets": [[1, 2]]}})
    assert r["ok"] and '"Masters" -> {WolfSymb`WSInt[1, 1]}' in r["output"]
    assert "WolfSymb`WSInt[1, 2] -> (-(d - 3)/3)*WolfSymb`WSInt[1, 1]" in r["output"]
    r = session.handle({"op": "hep", "fn": "symbol", "args": {"expr": "PolyLog[2, 1 - x]"}})
    assert r["ok"] and r["output"] == "-WolfSymb`SB[x, 1 - x]"
    r = session.handle({"op": "hep", "fn": "integrability_failures", "args": {"expr": "SB[x, y]"}})
    assert r["ok"] and r["output"] == "{1}"
    r = session.handle({"op": "hep", "fn": "integrable_dimensions", "args": {"letters": ["x", "1 - x"], "weight": 3,
                        "last": ["x"]}})
    assert r["ok"] and r["output"] == "{1, 2, 4}", r
    r = session.handle({"op": "hep", "fn": "integrable_basis", "args": {"letters": ["x", "y"], "weight": 2,
                        "steinmann": [["x", "y"], ["y", "x"]]}})
    assert r["ok"] and r["output"] == "{WolfSymb`SB[x, x], WolfSymb`SB[y, y]}", r
    r = session.handle({"op": "hep", "fn": "coaction", "args": {"expr": "PolyLog[2, x]", "right_weight": 1}})
    assert r["ok"] and r["output"] == "-WolfSymb`CT[Log[1 - x], Log[x]]", r
    r = session.handle({"op": "hep", "fn": "lift_symbol", "args": {"expr": "-SB[1 - x, x]", "vars": ["x"]}})
    assert r["ok"] and r["output"] == "HPL[{0, 1}, x]", r
    r = session.handle({"op": "hep", "fn": "intersection_number", "args": {"omega": "a/z + b/(z - 1)", "left": "1/z", "right": "1/z", "z": "z"}})
    assert r["ok"] and r["output"] == "b/(a*(a + b))"
    r = session.handle({"op": "hep", "fn": "solve_canonical", "args": {"A": [["eps/(x - 1)"]], "x": "x", "eps": "eps",
                        "boundary": [["1"], ["0"]], "order": 1}})
    assert r["ok"] and r["output"] == "{eps*Log[1 - x] + 1}"
    r = session.handle({"op": "hep", "fn": "is_fuchsian", "args": {"A": [["eps/x", "0"], ["-1/x^2", "eps/(x + 1)"]], "x": "x"}})
    assert r["ok"] and r["output"] == "False"
    r = session.handle({"op": "hep", "fn": "hpl_transform", "args": {"word": [1, 0], "x": "x", "kind": "1-x"}})
    assert r["ok"] and r["output"] == "HPL[{0, 1}, x] - Pi^2/6", r
    r = session.handle({"op": "hep", "fn": "svhpl", "args": {"word": [1], "z": "z"}})
    assert r["ok"] and "Conjugate[z]" in r["output"], r


def test_epsilon_form_op(session):
    r = session.handle({"op": "hep", "fn": "epsilon_form", "args": {"A": [["eps/x", "0"], ["-1/x^2", "eps/(x + 1)"]], "x": "x", "eps": "eps"}})
    assert r["ok"] and r["output"].startswith("{{{"), r


def test_transport_op(session):
    r = session.handle({"op": "hep", "fn": "transport", "args": {"A": [[["0", "0"], ["1/x", "0"]]], "vars": ["x"],
                        "path": [["1"], ["3"]], "digits": 20}})
    assert r["ok"] and "1.09861228866810969" in r["output"], r
