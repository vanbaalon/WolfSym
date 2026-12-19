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


# ---------------------------------------------------------------- session state, unevaluated heads, long requests

def test_reply_lists_unevaluated_heads():
    s = Session()
    s.eval("known[n_] := n^2; 1")
    r = s.eval("{known[3], unknownF[2], G[{1}, x], Sin[1]}")
    assert r["ok"] and r["output"] == "{9, unknownF[2], G[{1}, x], Sin[1]}"
    assert r["heads"] == ["G", "unknownF"] and r["undefined"] == ["G", "unknownF"]
    s.eval("onlyInt[n_Integer] := n + 1; 1")
    r = s.eval("{onlyInt[2], onlyInt[y]}")    # defined, but not for a symbol
    assert r["output"] == "{3, onlyInt[y]}" and r["heads"] == ["onlyInt"] and r["undefined"] == []


def test_memo_definitions_keep_their_values():
    """f[n_] := f[n] = ... stores values like Mathematica: they survive other assignments, and list arguments
    (f[l, {rules}]) are memoised too."""
    s = Session()
    s.eval("calls = 0; f[n_, opts_] := f[n, opts] = (calls = calls + 1; n + Length[opts]); 1")
    assert s.eval("{f[1, {a -> 1}], f[1, {a -> 1}], calls}")["output"] == "{2, 2, 1}"
    s.eval("unrelated = 5; 1")
    assert s.eval("{f[1, {a -> 1}], calls}")["output"] == "{2, 1}"
    assert {d["name"]: d["memo"] for d in s.definitions()}["f"] == 1


def test_definitions_save_and_restore(tmp_path):
    s = Session()
    s.eval("h[n_] := h[n] = n^3 + 1; k[x_] := x + h[2]; c = 7; h[5]")
    defs = {d["name"]: d for d in s.handle({"op": "definitions"})["output"]}
    assert defs["h"]["kind"] == "function" and defs["h"]["memo"] == 1 and defs["c"]["kind"] == "value"
    assert s.handle({"op": "defined", "names": ["h", "c", "nope"]})["output"] == [True, True, False]
    path = str(tmp_path / "session.pkl")
    assert s.handle({"op": "save", "path": path})["output"]["definitions"] == 3
    t = Session()
    assert t.handle({"op": "restore", "path": path})["ok"]
    assert t.eval("{k[1], h[5], c}")["output"] == "{10, 126, 7}"
    assert {d["name"]: d["memo"] for d in t.definitions()}["h"] == 2
    bad = tmp_path / "bad.pkl"
    bad.write_bytes(b"\x80\x04N.")              # a pickle of None, not a session file
    assert t.handle({"op": "restore", "path": str(bad)})["ok"] is False


def test_analog_and_check():
    s = Session()
    out = {a["mathematica"]: a for a in s.handle({"op": "analog", "names": ["CoefficientRules", "Compile", "NDSolveValue",
                                                                       "Togethr", "Table"],
                                                 "system": [True, True, True, False, True]})["output"]}
    assert out["CoefficientRules"]["status"] == "translated" and out["CoefficientRules"]["wolfsymb"] == "coefficientRules"
    assert out["Compile"]["status"] == "missing"
    assert out["NDSolveValue"]["status"] == "unsupported" and out["NDSolveValue"]["note"]
    assert out["Togethr"]["status"] == "unknown" and "together" in out["Togethr"]["suggestions"]
    assert out["Table"]["status"] == "structural"
    s.eval("rho[n_] := n; 1")
    rep = s.handle({"op": "check", "input": "rho[2] + sigma[3] + CoefficientRules[Expand[q], {x}]"})["output"]
    heads = {h["head"]: h for h in rep["heads"]}
    assert heads["rho"]["session"] is True and heads["sigma"]["session"] is False and "CoefficientRules" not in heads


def test_coefficient_rules_normalises_before_expanding():
    """A sum of terms with denominators in a parameter: the coefficients come from N/D (only N expanded) and
    equal those of the expanded form; CoefficientRules[Expand[e], v] skips the Expand."""
    from wolfsymb import _core, api
    from wolfsymb.convert import convert_text as convert
    s = Session()
    e = "Sum[Pochhammer[-m, j] Pochhammer[m + t/2 + tau/2, k]/(Pochhammer[tau - 2, j] Pochhammer[tau + k, 2]), {j, 0, 3}, {k, 0, 3}]"
    s.eval(f"e = {e}; 1")
    q = s.it.env["e"]
    X = [api.symbol("m"), api.symbol("t")]
    old = {tuple(k): api.together(c) for k, c in _core.coefficients(api.expand(q), X)}
    new = {tuple(k): c for k, c in _core.coefficients_rational(q, X)}
    assert old.keys() == new.keys() and all(api.together(old[k] - new[k]) == 0 for k in old)
    assert "expand" not in convert("CoefficientRules[Expand[p], {m, t}]")
    s.eval("r1 = CoefficientRules[Expand[e], {m, t}]; r2 = CoefficientRules[e, {m, t}]; 1")
    r1, r2 = s.it.env["r1"], s.it.env["r2"]
    assert [list(map(str, a[0])) for a in r1] == [list(map(str, a[0])) for a in r2]
    assert all(api.together(a[1] - b[1]) == 0 for a, b in zip(r1, r2))


def test_server_heartbeat_stream_and_cancel():
    """Progress and print lines while a request runs; cancel stops it (E_ABORTED) and the session keeps its
    definitions; stats is answered while busy."""
    import io
    import threading
    import time
    from wolfsymb.mathematica_bridge import Server

    def requests():
        yield json.dumps({"id": 1, "op": "eval", "input": "g[n_] := g[n] = n + 1; g[1]"}) + "\n"
        yield json.dumps({"id": 2, "op": "eval", "heartbeat": 0.2, "input":
                          "Print[\"begin\"]; Do[Length[Expand[(a + b + c + d)^(60 + k)]], {k, 1, 200}]; 1"}) + "\n"
        time.sleep(1.0)
        yield json.dumps({"id": 3, "op": "stats"}) + "\n"
        time.sleep(0.3)
        yield json.dumps({"id": 4, "op": "cancel", "target": 2}) + "\n"
        time.sleep(0.5)
        yield json.dumps({"id": 5, "op": "eval", "input": "g[1] + 1"}) + "\n"
        yield json.dumps({"id": 6, "op": "quit"}) + "\n"

    out = io.StringIO()
    server = Server(out=out)
    t = threading.Thread(target=server.run, args=(requests(),))
    t.start()
    t.join(60)
    assert not t.is_alive()
    lines = [json.loads(l) for l in out.getvalue().splitlines()]
    replies = {l["id"]: l for l in lines if "event" not in l}
    events = [l for l in lines if "event" in l]
    assert replies[1]["output"] == "2"
    assert any(e["event"] == "print" and "begin" in e["text"] for e in events)
    assert any(e["event"] == "progress" and e["id"] == 2 and e["elapsed"] > 0 for e in events)
    stats = next(e for e in events if e["event"] == "stats")
    assert stats["output"]["busy"] == 2
    assert replies[2]["ok"] is False and replies[2]["error"]["code"] == "E_ABORTED"
    assert replies[5]["output"] == "3"


def test_rejected_input_says_nothing_ran_and_flags_its_assignments():
    s = Session()
    r = s.eval("pc = 5 + y; Interpolation[d]")
    assert r["ok"] is False and "nothing was executed" in r["error"]["message"] and "(pc)" in r["error"]["message"]
    r = s.eval("pc /. y -> 1")
    assert r["output"] == "pc" and r["messages"][0]["code"] == "W_REJECTED_ASSIGNMENT"
    r = s.eval("pc = 2; pc + 1")
    assert r["output"] == "3" and r["messages"] == []


@pytest.mark.parametrize("text, output", [
    ("LeafCount[1 + x]", "3"), ("LeafCount[-x]", "3"), ("LeafCount[x/2]", "5"), ("LeafCount[unusedHead[x, {1, 2}]]", "5"),
    ("LeafCount[2 + 3 I]", "3"), ("LeafCount[Expand[(a + b)^5]]", "35"), ("LeafCount[{1, a -> b}]", "5"),
    ("StringLength[\"abc\"]", "3"),
])
def test_leaf_count_as_mathematica(session, text, output):
    assert session.eval(text)["output"] == output


def test_expression_size_and_reply_stats():
    import io
    from wolfsymb.mathematica_bridge import Server
    r = Session().eval("ExpressionSize[Expand[(a + b)^5]]")
    assert r["output"].startswith('<|"LeafCount" -> 35, "ByteCount" -> ')
    out = io.StringIO()
    Server(out=out).run(iter([json.dumps({"id": 1, "op": "eval", "input": "1 + 1"}) + "\n"]))
    stats = json.loads(out.getvalue().splitlines()[0])["stats"]
    assert set(stats) == {"wall_s", "cpu_s", "rss_after", "peak_rss"} and stats["rss_after"] > 0


def test_where_profile_and_status_file(tmp_path):
    """where (on request), a sampled profile in the reply, and the status file written while a request runs."""
    import io
    import threading
    import time
    from wolfsymb.mathematica_bridge import Server

    status = tmp_path / "status.json"

    def requests():
        yield json.dumps({"id": 1, "op": "configure", "status_file": str(status), "status_interval": 0.2,
                          "profile": True}) + "\n"
        yield json.dumps({"id": 2, "op": "eval", "input":
                          "slow[n_] := Length[Expand[(a + b + c + d)^n]]; Do[slow[40 + k], {k, 1, 400}]; 1"}) + "\n"
        time.sleep(1.0)
        yield json.dumps({"id": 3, "op": "where"}) + "\n"
        time.sleep(0.5)
        yield json.dumps({"id": 4, "op": "cancel", "target": 2}) + "\n"
        yield json.dumps({"id": 5, "op": "quit"}) + "\n"

    out = io.StringIO()
    server = Server(out=out)
    t = threading.Thread(target=server.run, args=(requests(),))
    t.start()
    t.join(60)
    lines = [json.loads(l) for l in out.getvalue().splitlines()]
    where = next(l for l in lines if l.get("event") == "where")["output"]
    assert where["functions"] and where["functions"][-1].startswith("slow[")
    assert "statement" in where and where["profile"]["samples"] > 10
    reply = next(l for l in lines if l.get("id") == 2 and "event" not in l)
    assert reply["profile"]["functions"][0][0] == "slow"
    doc = json.loads(status.read_text())
    assert doc["busy"] == 2 and doc["where"]["functions"] and doc["input"].startswith("slow[")


def test_side_channel(tmp_path, monkeypatch):
    """The session's side channel (wolfsymb.session_channel) on its socket, while a request runs: where, memo,
    describe, terms, eval beside the call, pause/resume, checkpoint, agent tool, and the file fallback."""
    import io
    import os
    import threading
    import time
    from wolfsymb import session_channel as sc
    from wolfsymb.mathematica_bridge import Server

    import shutil
    import tempfile
    short = tempfile.mkdtemp(prefix="wsc")          # Unix socket paths are limited to about 100 bytes
    monkeypatch.setenv("WOLFSYMB_CONTROL_DIR", short)
    server = Server(out=io.StringIO())
    server._control_setup()
    pid = os.getpid()
    feed = threading.Event()

    def requests():
        yield json.dumps({"id": 1, "op": "eval", "input": "g[n_] := g[n] = Expand[(1 + x)^n]; g[30]; 1"}) + "\n"
        yield json.dumps({"id": 2, "op": "eval", "input":
                          "slow[n_, k_] := Length[Expand[(a + b + c + d)^n]]; Do[slow[40 + Mod[k, 20], k], {k, 1, 100000}]; 1"}) + "\n"
        feed.wait(60)
        yield json.dumps({"op": "quit"}) + "\n"

    t = threading.Thread(target=server.run, args=(requests(),))
    t.start()
    try:
        time.sleep(1.5)
        assert [s["pid"] for s in sc.list_sessions()] == [pid]
        w = sc.request(pid, {"op": "where"})["output"]
        assert w["functions"] and w["functions"][-1].startswith("slow[")
        memo = sc.request(pid, {"op": "memo", "name": "g"})["output"]
        assert memo["entries"] == 1 and memo["shown"][0]["args"] == "g[30]"
        d = sc.request(pid, {"op": "describe", "expr": "g[30]"})["output"]
        assert d["kind"] == "add" and d["terms"] == 31
        page = sc.request(pid, {"op": "terms", "expr": "g[30]", "offset": 0, "limit": 2})["output"]
        assert page["total"] == 31 and page["items"] == ["1", "x^30"]
        assert sc.request(pid, {"op": "eval", "input": "Coefficient[g[30], x, 15]"})["output"]["text"] == "155117520"
        cmp = sc.request(pid, {"op": "compare", "a": "g[30]", "b": "g[30] - x^30"})["output"]
        assert cmp["only_in_a"] == 1 and cmp["difference_is_zero"] is False
        assert sc.request(pid, {"op": "pause"})["output"]["paused"]
        c1 = sc.request(pid, {"op": "stats"})["output"]["cpu"]
        time.sleep(1.0)
        c2 = sc.request(pid, {"op": "stats"})["output"]["cpu"]
        assert c2 - c1 < 0.3                       # paused: the request does not compute
        sc.request(pid, {"op": "resume"})
        ck = sc.request(pid, {"op": "checkpoint", "path": str(tmp_path / "ck.pkl")})["output"]
        assert ck["busy"] == 2 and (tmp_path / "ck.pkl").stat().st_size > 0
        assert "integrate" in sc.request(pid, {"op": "tool", "name": "spec", "arguments": {"name": "Integrate"}}
                                         )["output"]["content"][0]["text"]
        assert os.path.exists(os.path.join(short, f"{pid}.sock"))
        os.remove(os.path.join(short, f"{pid}.sock"))   # the file channel answers too
        assert sc.request(pid, {"op": "where"}, timeout=10)["output"]["functions"]
        sc._file_request(pid, {"op": "cancel"}, 10)
    finally:
        feed.set()
        t.join(60)
        shutil.rmtree(short, ignore_errors=True)
    assert not t.is_alive()


def test_side_evaluations_are_read_only():
    """E3 of the open-items plan: bindings, memo values, caches and redefinitions made by a side evaluation stay in
    its copy of the session."""
    import io
    from wolfsymb.mathematica_bridge import Server
    from wolfsymb.session_channel import _side_value
    server = Server(out=io.StringIO())
    s = server.session
    assert s.eval("f[n_] := f[n] = n^2 + g[n]; g[n_] := 10 n; c = 5; f[1]")["output"] == "11"
    f0 = s.it.env["f"]
    before = (dict(f0.cases), dict(f0.cache), set(s.it.env))
    assert str(_side_value(server, "f[7] + c")) == "124"              # memoizes f[7] in the copy
    _side_value(server, "c = 99; h[x_] := x; g[n_] := -n; f[3] = 0; 1")
    assert (dict(f0.cases), dict(f0.cache), set(s.it.env)) == before
    assert s.eval("{c, f[2], g[2]}")["output"] == "{5, 24, 20}"        # the session is unchanged
    assert str(_side_value(server, "g[2]")) == "20"                   # and a later side evaluation sees it as is


@pytest.mark.parametrize("text, expected", [
    ("MZV[2,1]/10^5", "1.2020569031595942854`20*^-5"),
    ("MZV[2,1]*10^25", "1.2020569031595942854`20*^25"),
    ("-MZV[2,1]/1000", "-0.0012020569031595942854`20"),
    ("I*MZV[2,1]/10^7", "(0`2 + 1.2020569031595942854`20*^-7*I)"),
])
def test_small_and_large_numbers_use_mathematica_exponents(text, expected):
    # Mathematica reads '1.2e-5' as 1.2*e - 5: numeric values must carry the exponent as *^.
    from wolfsymb import api
    from wolfsymb.mathematica_bridge import to_mathematica_text
    v = api.evaluate(api.from_mathematica(text), backend="arb", digits=20)
    assert to_mathematica_text(v) == expected


def test_zeta_n_op_has_no_e_notation(session):
    r = session.handle({"op": "zeta_n", "exprs": ["MZV[2,1]/10^9"], "digits": 20})
    assert r["ok"] and "e" not in r["output"].lower() and "*^-9" in r["output"]


def test_raw_greek_letters_and_whole_characters():
    from wolfsymb import api
    for raw, named in (("\u03b7", "Eta"), ("\u03f5", "Epsilon"), ("\u0393", "CapitalGamma"), ("\u03b1", "Alpha")):
        assert api.from_mathematica(f"{raw}*x + {raw}1") == api.from_mathematica(f"\\[{named}]*x + \\[{named}]1")
    assert api.from_mathematica("2*\u03c0") == api.from_mathematica("2*Pi")
    with pytest.raises(api.ParseError if hasattr(api, "ParseError") else Exception, match="\u2603"):
        api.from_mathematica("x + \u2603")
