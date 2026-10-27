"""toRadicals corpus: WolfSymb ``to_radicals`` against Mathematica 15 ``ToRadicals`` (core plan C1b, wave 6).

    .venv/bin/python tests/differential/toradicals/run.py            # run WolfSymb, compare, write results.json
    .venv/bin/python tests/differential/toradicals/run.py mathematica  # regenerate mathematica_in.wl
    .venv/bin/python tests/differential/toradicals/run.py compare      # table from results.json + mathematica_raw.json

Columns: coverage (a result free of ``root``), LeafCount (Mathematica's count for Mathematica's output, our
``leaf_count`` for ours, which counts the same way; ``mathematica_ws.json`` holds Mathematica's LeafCount of our
output after Mathematica re-evaluates it, and Mathematica's own numerical check that it equals the Root;
``run.py wsbatch`` prints the list ``wolfsymb_forms.wl`` that produces it), the DAG size of our output (distinct subexpressions), and the time: ours is
the median of 5 cold runs (caches cleared), Mathematica's the mean of 20 cold runs (``ClearSystemCache[]``) when
one run is under 50 ms. Every WolfSymb result is checked: exactly with FLINT qqbar when its degree stays small
(``qqbar``), otherwise by the exact certificate inside ``to_radicals`` plus a 60-digit comparison with the root
(``certificate``); each output is also evaluated in certified ball arithmetic (``arb``). The ``nested`` columns are ``unity="radicals"`` (nested radicals of rational numbers, no
``(-1)^(k/n)``) for the rows where that differs.
"""
from __future__ import annotations

import json
import os
import statistics
import sys
import time

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)

from cases import CASES, polynomial  # noqa: E402


def _clear():
    from wolfsymb import toradicals, galois
    toradicals._cache.clear()
    getattr(galois, "_elements", {}).clear()


def _check(e, r):
    """('qqbar' | 'certificate' | 'WRONG' | 'unsolved', detail)."""
    import mpmath
    from wolfsymb.algebraic import to_algnum, is_root
    from wolfsymb import toradicals as T
    from wolfsymb.errors import UnsupportedDomainError
    if is_root(e):
        return "unsolved"
    a = to_algnum(r)
    with mpmath.workdps(70):
        en = a.enclosure(240)
        target = mpmath.mpc(mpmath.mpf(en[0]), mpmath.mpf(en[1]))
        v = T._num(e, 70)
        if abs(v - target) > mpmath.mpf(10) ** -55 * (1 + abs(target)):
            return "WRONG"
    try:
        ok = to_algnum(e, 48).equals(a)
        return "qqbar" if ok else "WRONG"
    except (UnsupportedDomainError, ValueError, ArithmeticError):
        return "certificate"


def run_ws():
    from wolfsymb import api, parse
    from wolfsymb.algebraic import root, is_root
    from wolfsymb import toradicals as T
    out = []
    for cid, spec, k, cat, grp in CASES:
        r = root(parse(polynomial(spec)), k)
        row = {"id": cid, "category": cat, "group": grp}
        for mode in ("power", "radicals"):
            ts = []
            e = None
            for _ in range(5):
                _clear()
                t0 = time.perf_counter()
                e = T.to_radicals(r, unity=mode)
                ts.append(time.perf_counter() - t0)
            solved = not is_root(e)
            try:
                b = api.evaluate(e, backend="arb", digits=30)
                arb = bool(b.certified)
            except Exception:  # noqa: BLE001 - a radicand on a branch cut, or out of range
                arb = False
            row[mode] = {"solved": solved, "leaf": api.leaf_count(e), "dag": T.dag_size(e), "arb": arb,
                         "time": statistics.median(ts), "check": _check(e, r),
                         "form": str(e) if api.leaf_count(e) <= 400 else None,
                         "mathematica": api.to_mathematica(e) if solved else None}
        out.append(row)
        p = row["power"]
        print(f"{cid}: solved={p['solved']} leaf={p['leaf']} dag={p['dag']} {1000 * p['time']:.2f} ms {p['check']}",
              flush=True)
    json.dump(out, open(os.path.join(HERE, "results.json"), "w"), indent=1)
    return out


def compare(out=None):
    out = out or json.load(open(os.path.join(HERE, "results.json")))
    raw = {r[0]: r for r in json.load(open(os.path.join(HERE, "mathematica_raw.json")))["rows"]}
    mws_path = os.path.join(HERE, "mathematica_ws.json")
    mws = {r[0]: r for r in json.load(open(mws_path))["rows"]} if os.path.exists(mws_path) else {}
    hdr = (f"{'id':6} {'group':9} {'ws':>3} {'mma':>3} {'leaf ws':>7} {'leaf mma':>8} {'ratio':>5} {'dag':>5} "
           f"{'t ws ms':>8} {'t mma ms':>8} {'speed':>6} {'check':11} {'nested leaf/dag/ms':>20}")
    print(hdr)
    print("-" * len(hdr))
    both, ratios, speeds, speeds_all, losses, slow = [], [], [], [], [], []
    ratios_m, losses_m, mma_disagrees = [], [], []
    cov_ws = cov_mma = wrong = 0
    for row in out:
        m = raw[row["id"]]
        p, n = row["power"], row["radicals"]
        mma_ok, mma_leaf, mma_t = m[1], m[2], m[3]
        ws_leaf = p["leaf"]
        ws_leaf_m = mws[row["id"]][1] if row["id"] in mws else None
        cov_ws += p["solved"]
        cov_mma += mma_ok
        wrong += p["check"] == "WRONG" or n["check"] == "WRONG"
        ratio = ws_leaf / mma_leaf if p["solved"] and mma_ok else None
        sp = mma_t / p["time"] if p["time"] else None
        speeds_all.append(sp)
        if row["id"] in mws and not mws[row["id"]][2]:
            mma_disagrees.append(row["id"])
        if p["solved"] and mma_ok:
            both.append(row["id"])
            ratios.append(ratio)
            if ws_leaf_m is not None:
                ratios_m.append(ws_leaf_m / mma_leaf)
                if ws_leaf_m > mma_leaf:
                    losses_m.append((row["id"], ws_leaf_m, mma_leaf))
            speeds.append(sp)
            if ratio > 1:
                losses.append((row["id"], ws_leaf, mma_leaf))
            if sp < 1:
                slow.append((row["id"], p["time"], mma_t))
        nested = (f"{n['leaf']}/{n['dag']}/{1000 * n['time']:.1f}" if n["solved"] and n["leaf"] != p["leaf"] else "")
        print(f"{row['id']:6} {row['group']:9} {'yes' if p['solved'] else 'no':>3} {'yes' if mma_ok else 'no':>3} "
              f"{ws_leaf if p['solved'] else '-':>7} {mma_leaf if mma_ok else '-':>8} "
              f"{f'{ratio:.2f}' if ratio else '':>5} {p['dag'] if p['solved'] else '':>5} "
              f"{1000 * p['time']:8.3f} {1000 * mma_t:8.3f} {sp:6.2f} {p['check']:11} {nested:>20}")
    print()
    print(f"coverage: WolfSymb {cov_ws}/{len(out)}, Mathematica {cov_mma}/{len(out)}; wrong: {wrong}")
    noarb = [r["id"] for r in out for m in ("power", "radicals") if r[m]["solved"] and not r[m].get("arb", True)]
    print("outputs that do not evaluate in certified ball arithmetic:", ", ".join(sorted(set(noarb))) or "none")
    if ratios:
        le = sum(1 for r in ratios if r <= 1)
        print(f"rows both solve: {len(both)}; leaf count <= Mathematica on {le}/{len(both)} "
              f"({100 * le / len(both):.0f}%), median ratio {statistics.median(ratios):.2f}")
        print(f"speed (Mathematica time / ours), rows both solve: median {statistics.median(speeds):.2f}x; "
              f"all rows: median {statistics.median(speeds_all):.2f}x")
    if ratios_m:
        le = sum(1 for r in ratios_m if r <= 1)
        print(f"same, with Mathematica's LeafCount of our output (mathematica_ws.json): {le}/{len(ratios_m)} "
              f"({100 * le / len(ratios_m):.0f}%); above: "
              + ", ".join(f"{i} {a}/{b}" for i, a, b in losses_m))
    if mws:
        print(f"Mathematica's numerical check of our outputs: {len(mws) - len(mma_disagrees)}/{len(mws)} equal to its Root"
              + (f"; differ: {', '.join(mma_disagrees)}" if mma_disagrees else ""))
    if losses:
        print("leaf count above Mathematica:", ", ".join(f"{i} {a}/{b}" for i, a, b in losses))
    if slow:
        print("slower than Mathematica:", ", ".join(f"{i} {1000 * a:.3f}/{1000 * b:.3f} ms" for i, a, b in slow))


def mathematica_ws_batch():
    """WL list {{id, our output}, ...} to evaluate LeafCount and the numeric difference with the Root in Mathematica."""
    out = json.load(open(os.path.join(HERE, "results.json")))
    items = [f'{{"{r["id"]}", {r["power"]["mathematica"]}}}' for r in out if r["power"]["mathematica"]]
    return "{" + ", ".join(items) + "}"


if __name__ == "__main__":
    cmd = sys.argv[1] if len(sys.argv) > 1 else "run"
    if cmd == "compare":
        compare()
    elif cmd == "wsbatch":
        print(mathematica_ws_batch())
    elif cmd == "mathematica":
        print(open(os.path.join(HERE, "mathematica_in.wl")).read())
    else:
        compare(run_ws())
