"""Run the transform corpus: timing, round trip (forward then inverse), and Mathematica code for comparison.

    .venv/bin/python tests/differential/transforms/run.py               # table of results, JSON in results.json
    .venv/bin/python tests/differential/transforms/run.py --wl 0 12     # Mathematica batch for cases 0..11
"""
import json
import re
import sys
import time
from pathlib import Path

sys.path.insert(0, str(Path(__file__).parent))
from corpus import CASES, t, s, x, k  # noqa: E402
from wolfsymb import api, simplify  # noqa: E402
from wolfsymb.transforms import (laplace_transform, inverse_laplace_transform, fourier_transform,  # noqa: E402
                                 inverse_fourier_transform, mellin_transform, inverse_mellin_transform)

FWD = {"L": lambda f, p: laplace_transform(f, t, s), "IL": lambda F, p: inverse_laplace_transform(F, s, t),
       "F": lambda f, p: fourier_transform(f, x, k, p or (0, 1)), "IF": lambda F, p: inverse_fourier_transform(F, k, x, p or (0, 1)),
       "M": lambda f, p: mellin_transform(f, x, s), "IM": lambda F, p: inverse_mellin_transform(F, s, x)}
BACK = {"L": lambda F, p: inverse_laplace_transform(F, s, t), "IL": lambda f, p: laplace_transform(f, t, s),
        "F": lambda F, p: inverse_fourier_transform(F, k, x, p or (0, 1)), "IF": lambda f, p: fourier_transform(f, x, k, p or (0, 1)),
        "M": lambda F, p: inverse_mellin_transform(F, s, x), "IM": lambda f, p: mellin_transform(f, x, s)}
MM = {"L": "LaplaceTransform[{e}, t, s]", "IL": "InverseLaplaceTransform[{e}, s, t]",
      "F": "FourierTransform[{e}, x, k, FourierParameters -> {p}]", "IF": "InverseFourierTransform[{e}, k, x, FourierParameters -> {p}]",
      "M": "MellinTransform[{e}, x, s]", "IM": "InverseMellinTransform[{e}, s, x]"}


def wl(e):
    t_ = api.to_mathematica(api._as_expr(e))
    for a, b in (("heavisideTheta", "HeavisideTheta"), ("diracDelta", "DiracDelta"), ("laplaceTransform", "LaplaceTransform")):
        t_ = t_.replace(a, b)
    return t_


def same(a, b):
    try:
        if simplify(a - b) == 0:
            return True
    except Exception:  # noqa: BLE001
        pass
    try:                                     # positive parameters: numeric spot check, step functions as 1, deltas dropped
        d = api._as_expr(a) - api._as_expr(b)
        fs = sorted(api._core.free_symbols(d), key=str)
        pts = {v: api.rational(7 + 3 * i, 5) for i, v in enumerate(fs)}
        d = api.substitute(d, pts)
        for nm in ("heavisideTheta",):
            d = api._core.map_calls(d, nm, lambda *_: api.number(1)) if hasattr(api._core, "map_calls") else d
        v = api.evaluate(d, backend="arb", digits=20)
        return abs(float(v.real)) < 1e-12 and abs(float(v.imag)) < 1e-12
    except Exception:  # noqa: BLE001
        return False


def run_all():
    rows = []
    for i, (kind, e, p) in enumerate(CASES):
        row = {"i": i, "kind": kind, "input": str(e), "params": None if p is None else [str(q) for q in p]}
        t0 = time.perf_counter()
        try:
            r = FWD[kind](e, p)
            row["ms"] = round((time.perf_counter() - t0) * 1000, 1)
            row["result"] = str(r)
            row["wl_in"], row["wl_out"] = wl(e), wl(r)
            try:
                back = BACK[kind](r, p)
                row["round_trip"] = "ok" if same(back, e) else "differs: " + str(back)
            except Exception as err:  # noqa: BLE001
                row["round_trip"] = "n/a (" + type(err).__name__ + ")"
        except Exception as err:  # noqa: BLE001
            row["ms"] = round((time.perf_counter() - t0) * 1000, 1)
            row["result"] = "ERROR " + type(err).__name__ + ": " + str(err)[:100]
        rows.append(row)
    return rows


def wl_batch(lo, hi, rows):
    out = []
    for r in rows[lo:hi]:
        if "wl_out" not in r:
            continue
        pp = "{" + ", ".join(p_.replace("pi", "Pi") for p_ in r["params"]) + "}" if r["params"] else "{0, 1}"
        call = MM[r["kind"]].replace("{e}", r["wl_in"]).replace("{p}", pp)
        out.append('{%d, tr[%s, %s]}' % (r["i"], call, r["wl_out"]))
    return "{" + ",\n ".join(out) + "}"


if __name__ == "__main__":
    rows = run_all()
    out_path = Path(__file__).with_name("results.json")
    try:                                     # keep the frozen Mathematica fields (mm_ms, mm_status, ...)
        old = json.loads(out_path.read_text())
    except Exception:  # noqa: BLE001
        old = {}
    keyed = {}
    for r in rows:
        for fk, fv in old.get(str(r["i"]), {}).items():
            if fk.startswith("mm_"):
                r[fk] = fv
        keyed[str(r["i"])] = r
    out_path.write_text(json.dumps(keyed, indent=1))
    if "--wl" in sys.argv:
        j = sys.argv.index("--wl")
        print(wl_batch(int(sys.argv[j + 1]), int(sys.argv[j + 2]), rows))
    else:
        for r in rows:
            print(r["i"], r["kind"], r["input"], "->", r["result"][:90], r["ms"], "ms", r.get("round_trip", ""))
