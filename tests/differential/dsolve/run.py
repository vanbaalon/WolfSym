"""Run the dsolve C7 corpus: WolfSymb status, time and an independent numerical residual check; writes
results.json and mathematica_input.wl (the equations and WolfSymb solutions for Wolfbook comparison, see
compare.wl). Usage: .venv/bin/python tests/differential/dsolve/run.py [--only name]"""

import json
import signal
import sys
import time
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))

from corpus import CASES                                   # noqa: E402
from wolfsymb import (diff, dsolve, evaluate, function, rational, substitute, symbol, to_mathematica)   # noqa: E402
from wolfsymb.calculus import Equation, substitute_function       # noqa: E402
from wolfsymb.errors import UnsupportedDomainError                # noqa: E402

x = symbol("x")
y = function("y", 1)
Y = y(x)


def D(k=1):
    return diff(Y, x, k)


class _Timeout(Exception):
    pass


def _alarm(signum, frame):
    raise _Timeout


def residual_ok(eq, sol, consts):
    """The residual of an explicit solution at three rational points with the constants at sample values
    (certified balls, 30 digits); None when it cannot be evaluated (unevaluated integrals)."""
    if "integral" in str(sol):
        return None
    vals = {symbol(c): rational(k + 2, k + 3) for k, c in enumerate(consts)}
    solv = substitute(sol, vals)
    res = substitute_function(eq, y, lambda t: substitute(solv, {x: t}))
    try:
        worst = 0.0
        for p in (rational(3, 7), rational(5, 4), rational(9, 5)):
            v = complex(evaluate(substitute(res, {x: p}), backend="arb", digits=30))
            worst = max(worst, abs(v))
        return worst < 1e-15
    except Exception:  # noqa: BLE001
        return None


def main():
    only = sys.argv[sys.argv.index("--only") + 1] if "--only" in sys.argv else None
    rows = []
    signal.signal(signal.SIGALRM, _alarm)
    for name, cls, build, expect in CASES:
        if only and name != only:
            continue
        eq = build(Y, D, x)
        row = {"name": name, "class": cls, "expect": expect, "eq": to_mathematica(eq)}
        t0 = time.time()
        signal.alarm(120)
        try:
            sol = dsolve(eq, Y)
            sols = sol if isinstance(sol, list) else [sol]
            row["status"] = "solved"
            row["solutions"] = [str(s) for s in sols]
            row["wl"] = [to_mathematica(s.lhs) + " == " + to_mathematica(s.rhs) if isinstance(s, Equation)
                         else to_mathematica(s) for s in sols]
            row["implicit"] = any(isinstance(s, Equation) for s in sols)
            if not row["implicit"]:
                row["residual_ok"] = [residual_ok(eq, s, ["C1", "C2"]) for s in sols]
            row["integral"] = any("integral" in str(s) for s in sols)
        except UnsupportedDomainError as err:
            row["status"], row["message"] = "unsupported", str(err)[:200]
        except _Timeout:
            row["status"] = "timeout"
        except Exception as err:  # noqa: BLE001
            row["status"], row["message"] = "error", f"{type(err).__name__}: {str(err)[:200]}"
        finally:
            signal.alarm(0)
        row["seconds"] = round(time.time() - t0, 3)
        rows.append(row)
        print(f"{name:24s} {row['status']:12s} {row['seconds']:7.3f}s  {row.get('message', row.get('solutions', [''])[0])[:90]}",
              flush=True)
    if not only:
        (HERE / "results.json").write_text(json.dumps(rows, indent=1))
    solved = sum(r["status"] == "solved" for r in rows)
    print(f"{solved}/{len(rows)} solved")


if __name__ == "__main__":
    main()
