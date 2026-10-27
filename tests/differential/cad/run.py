"""CAD / real quantifier elimination against Mathematica (core plan C5b).

    .venv/bin/python tests/differential/cad/run.py          # WolfSymb side -> results.json and mathematica_in.wl
    .venv/bin/python tests/differential/cad/run.py compare  # table of checks, timings and leaf counts

The Mathematica side reads mathematica_in.wl on the existing kernel (Wolfbook) and writes mathematica_raw.json:
for each case its own result, its timing and the exact check Resolve[ForAll[vars, Equivalent[ws, mma]], Reals]
(witnesses of findInstance are substituted instead)."""

import json
import pathlib
import statistics
import time

from wolfsymb import parse, symbol, to_mathematica
from wolfsymb import cad
from wolfsymb.cad import cylindrical_decomposition, find_instance_real, resolve_real

HERE = pathlib.Path(__file__).parent

# id, kind, formula (WolfSymb parse syntax), variables, quantifier prefix or None, Mathematica input
CASES = [
    ("cad01", "cd", "x^2 + y^2 < 1", "x y", None, "CylindricalDecomposition[x^2 + y^2 < 1, {x, y}]"),
    ("cad02", "cd", "x^2 + y^2 <= 1", "x y", None, "CylindricalDecomposition[x^2 + y^2 <= 1, {x, y}]"),
    ("cad03", "cd", "eq(x^2 + y^2, 1) && x > 0", "x y", None, "CylindricalDecomposition[x^2 + y^2 == 1 && x > 0, {x, y}]"),
    ("cad04", "cd", "y^3 - x*y + 1 > 0", "x y", None, "CylindricalDecomposition[y^3 - x y + 1 > 0, {x, y}]"),
    ("cad05", "cd", "x*y > 1 && x + y < 4", "x y", None, "CylindricalDecomposition[x y > 1 && x + y < 4, {x, y}]"),
    ("cad06", "cd", "eq(y^2, x^3 - x)", "x y", None, "CylindricalDecomposition[y^2 == x^3 - x, {x, y}]"),
    ("cad07", "cd", "x^4 + y^4 < 1", "x y", None, "CylindricalDecomposition[x^4 + y^4 < 1, {x, y}]"),
    ("cad08", "cd", "(x^2 + y^2 - 1)*(x - y) < 0", "x y", None, "CylindricalDecomposition[(x^2 + y^2 - 1) (x - y) < 0, {x, y}]"),
    ("cad09", "cd", "y^2 < x^3 && x < 2", "x y", None, "CylindricalDecomposition[y^2 < x^3 && x < 2, {x, y}]"),
    ("cad10", "cd", "x^2 + y^2 < 4 && (x - 1)^2 + y^2 > 1", "x y", None, "CylindricalDecomposition[x^2 + y^2 < 4 && (x - 1)^2 + y^2 > 1, {x, y}]"),
    ("cad11", "cd", "x^2 + y^2 + z^2 < 1", "x y z", None, "CylindricalDecomposition[x^2 + y^2 + z^2 < 1, {x, y, z}]"),
    ("cad12", "cd", "eq(x^2 + y^2 + z^2, 1) && x + y + z > 0", "x y z", None, "CylindricalDecomposition[x^2 + y^2 + z^2 == 1 && x + y + z > 0, {x, y, z}]"),
    ("cad13", "cd", "x*y*z > 1 && x^2 + y^2 + z^2 < 4", "x y z", None, "CylindricalDecomposition[x y z > 1 && x^2 + y^2 + z^2 < 4, {x, y, z}]"),
    ("cad14", "cd", "z^2 < x*y && x^2 + y^2 < 1", "x y z", None, "CylindricalDecomposition[z^2 < x y && x^2 + y^2 < 1, {x, y, z}]"),
    ("qe01", "qe", "a*x^2 + b*x + c > 0", "a b c", [("forAll", "x")], "Resolve[ForAll[x, a x^2 + b x + c > 0], Reals]"),
    ("qe02", "qe", "eq(x^2 + a*x + 1, 0)", "a", [("exists", "x")], "Resolve[Exists[x, x^2 + a x + 1 == 0], Reals]"),
    ("qe03", "qe", "x^2 + y^2 < 1 && y > x", "x", [("exists", "y")], "Resolve[Exists[y, x^2 + y^2 < 1 && y > x], Reals]"),
    ("qe04", "qe", "x^2 + a*x + b >= 0", "a b", [("forAll", "x")], "Resolve[ForAll[x, x^2 + a x + b >= 0], Reals]"),
    ("qe05", "qe", "eq(x^2 + y^2, 1) && eq(x + y, a)", "a", [("exists", "x y")], "Resolve[Exists[{x, y}, x^2 + y^2 == 1 && x + y == a], Reals]"),
    ("qe06", "qe", "eq(x^3 + a*x + b, 0) && x > 0", "a b", [("exists", "x")], "Resolve[Exists[x, x^3 + a x + b == 0 && x > 0], Reals]"),
    ("qe07", "qe", "x^2 + y^2 >= 2*a*x*y", "a", [("forAll", "x y")], "Resolve[ForAll[{x, y}, x^2 + y^2 >= 2 a x y], Reals]"),
    ("qe08", "qe", "x*y^2 >= 0", "", [("exists", "x"), ("forAll", "y")], "Resolve[Exists[x, ForAll[y, x y^2 >= 0]], Reals]"),
    ("qe09", "qe", "eq(y^2, x + a)", "a", [("forAll", "x"), ("exists", "y")], "Resolve[ForAll[x, Exists[y, y^2 == x + a]], Reals]"),
    ("qe10", "qe", "x^4 + a*x^2 + b > 0", "a b", [("forAll", "x")], "Resolve[ForAll[x, x^4 + a x^2 + b > 0], Reals]"),
    ("fi01", "fi", "eq(x^2 + y^2, 1) && x*y > 1/4", "x y", None, "FindInstance[x^2 + y^2 == 1 && x y > 1/4, {x, y}, Reals]"),
    ("fi02", "fi", "eq(x^3 + y^3, 1) && x > 1", "x y", None, "FindInstance[x^3 + y^3 == 1 && x > 1, {x, y}, Reals]"),
    ("fi03", "fi", "x^2 + y^2 + z^2 < 1 && x + y + z > 3/2", "x y z", None, "FindInstance[x^2 + y^2 + z^2 < 1 && x + y + z > 3/2, {x, y, z}, Reals]"),
    ("fi04", "fi", "x^2 + y^2 < 0", "x y", None, "FindInstance[x^2 + y^2 < 0, {x, y}, Reals]"),
    ("fi05", "fi", "eq(x^2 - 2, 0) && eq(y^2 - 3*x, 0) && y > 0", "x y", None, "FindInstance[x^2 == 2 && y^2 == 3 x && y > 0, {x, y}, Reals]"),
]


def _syms(s):
    return [symbol(v) for v in s.split()]


def run_case(kind, f, vs, prefix):
    F = parse(f)
    if kind == "cd":
        return cylindrical_decomposition(F, _syms(vs))
    if kind == "qe":
        return resolve_real(F, [(q, _syms(v)) for q, v in prefix], free=_syms(vs))
    return find_instance_real(F, _syms(vs))


def main():
    rows = []
    for cid, kind, f, vs, prefix, mma in CASES:
        row = dict(id=cid, kind=kind, ws=f, vars=vs, mma=mma)
        try:
            ts = []
            for _ in range(3):
                cad._BOUND_CACHE.clear()                 # no warm bounds from the previous repetition
                t0 = time.perf_counter()
                r = run_case(kind, f, vs, prefix)
                ts.append(time.perf_counter() - t0)
            row["seconds"] = statistics.median(ts)
            if kind == "fi":
                row["result_mma"] = "{" + ", ".join("{" + ", ".join(f"{k} -> {to_mathematica(v)}" for k, v in d.items()) + "}"
                                                   for d in r) + "}"
            else:
                row["result_mma"] = to_mathematica(r)
        except Exception as ex:  # noqa: BLE001
            row["error"] = f"{type(ex).__name__}: {str(ex)[:200]}"
        rows.append(row)
        print(f"{cid:6s} {row.get('seconds', float('nan')):8.4f}s  {row.get('result_mma', row.get('error'))[:110]}")
    (HERE / "results.json").write_text(json.dumps(rows, indent=1) + "\n")
    q = lambda s: s.replace("\\", "\\\\").replace('"', '\\"')
    with open(HERE / "mathematica_in.wl", "w") as fh:
        fh.write("indexedRoot[p_, v_, k_] := Root[Function @@ {v, p}, k];\ncadCases = {\n" + ",\n".join(
            f'  <|"id" -> "{r["id"]}", "kind" -> "{r["kind"]}", "vars" -> {{{", ".join(r["vars"].split() or [])}}}, '
            f'"in" -> "{q(r["mma"])}", "ws" -> "{q(r.get("result_mma", "$Failed"))}"|>' for r in rows) + "\n};\n")


def compare():
    ws = {r["id"]: r for r in json.loads((HERE / "results.json").read_text())}
    mm = json.loads((HERE / "mathematica_raw.json").read_text())["results"]
    ratios, ok = [], 0
    print(f"{'id':6s} {'check':6s} {'WS s':>9s} {'Mma s':>9s} {'speedup':>8s} {'leaves WS/Mma':>14s}")
    for m in mm:
        w = ws[m["id"]]
        sp = m["mma_seconds"] / w["seconds"] if w.get("seconds") else None
        ok += m["check"] == "True"
        if sp:
            ratios.append(sp)
        print(f"{m['id']:6s} {m['check'][:6]:6s} {w.get('seconds', 0):9.5f} {m['mma_seconds']:9.5f} "
              f"{sp or 0:8.2f} {m['ws_leaves']:>7d}/{m['mma_leaves']:<6d}")
    print(f"equivalent to Mathematica: {ok}/{len(mm)}; median speedup {statistics.median(ratios):.2f}x, "
          f"slower than Mathematica: {sum(r < 1 for r in ratios)}")


if __name__ == "__main__":
    import sys
    compare() if sys.argv[1:] == ["compare"] else main()
