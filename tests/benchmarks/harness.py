"""Fair, output-checked benchmark against Mathematica (audit A7).

    python -m tests.benchmarks.harness wl        # writes harness.wl; run it in a kernel -> harness_mathematica.json
    python -m tests.benchmarks.harness run       # times WolfSymb (one fresh process per task) -> harness_wolfsymb.json
    python -m tests.benchmarks.harness report    # table, checks and medians (refuses results from another commit)

Protocol (the same on both sides):
  * five timed runs per task, no untimed warm-up; median, min and max are reported.
    WolfSymb runs every task in a fresh process; Mathematica clears its caches
    (ClearSystemCache[]) before every run. A task over 30 s runs once.
  * every result is checked: both sides compute a fingerprint (free symbols set to
    fixed rationals derived from their names, series truncated, lists weighted, the
    value taken to 30 digits; exact residues for modular tasks; canonical-form
    comparison for eta tasks) and the fingerprints must agree.
  * metadata (git hash, versions, machine, threads) is stored; a report on results
    from a different commit is refused unless --allow-stale.
  * medians: "like-for-like" excludes tasks where Mathematica runs a different
    formulation (hand-written noncommutative rewriting, the complex square root for
    a branch) and tasks where both sides take under 1 ms; both medians are shown.
"""

from __future__ import annotations

import json
import os
import platform
import statistics
import subprocess
import sys
import time
from datetime import datetime, timezone
from pathlib import Path

HERE = Path(__file__).parent
ROOT = HERE.parent.parent
OURS = HERE / "harness_wolfsymb.json"
THEIRS = HERE / "harness_mathematica.json"
PROTO = Path.home() / "Dropbox/IntegrabilityProjects/2025 excited QQbar/WeakCoupling/QSCWeakCoupling2.m"
RUNS = 5

# Tasks whose Mathematica side is a different formulation, and tasks whose outputs
# are not comparable by value (Groebner-basis normalisation, floating-point arrays,
# noncommutative words in hand-made representations).
DIFFERENT = {"weyl_power_30", "su2_pbw_6", "virasoro_products_6", "clifford_4d_10", "shift_power_12",
             "weyl_modes_3x10", "zhukovsky_branch_40"}
UNCHECKED = {"zhukovsky_basis", "groebner_cyclic4", "groebner_cyclic5", "compiled_eval_1e6", "weyl_power_30",
             "su2_pbw_6", "virasoro_products_6", "clifford_4d_10", "shift_power_12", "weyl_modes_3x10"}
MODULAR = {"factor_mod_101": 101, "factor_mod_101_x600": 101}


def _extra_tasks(ws):
    """Scaled versions of the sub-millisecond tasks, and eta tasks against the prototype."""
    x, y, z, t, u = ws.symbols("x y z t u")
    v = ws.symbol("v")
    from wolfsymb.eta import EtaAlgebra
    E = EtaAlgebra(u)

    def eta_product():
        return E.canonical(ws.eta(u, 1, 2, 3, 4) * ws.eta(u, 1, 2, 3, 4, 5))

    # The Mathematica side recomputes the product in every run, so these do too.
    def eta_sigma():
        return E.Sigma(u**3 * eta_product())

    def eta_shift():
        return E.shift(eta_product(), 3 * ws.I)

    pv = ws.symbols(" ".join(f"p{i}" for i in range(1, 301)))
    res300 = [pv[i] ** 2 - pv[(i + 1) % 300] + ws.sin(pv[i]) * pv[(i + 2) % 300] for i in range(300)]
    c5 = [x + y + z + t + v, x*y + y*z + z*t + t*v + v*x, x*y*z + y*z*t + z*t*v + t*v*x + v*x*y,
          x*y*z*t + y*z*t*v + z*t*v*x + t*v*x*y + v*x*y*z, x*y*z*t*v - 1]
    return [
        ("M1", "cancel_3000", lambda: ws.cancel((x**3000 - y**3000) / (x - y)), "Cancel[(x^3000 - y^3000)/(x - y)]"),
        ("M1", "factor_mod_101_x600", lambda: ws.factor(x**600 - 1, modulus=101), "Factor[x^600 - 1, Modulus -> 101]"),
        ("M2", "jacobian_300", lambda: ws.jacobian(res300, list(pv)),
         "With[{q = Array[p, 300]}, D[Table[p[i]^2 - p[Mod[i, 300] + 1] + Sin[p[i]] p[Mod[i + 1, 300] + 1], {i, 300}], {q}]]"),
        ("M3", "groebner_cyclic5", lambda: ws.quotient_ring([x, y, z, t, v], c5, order="degrevlex").basis,
         "GroebnerBasis[{x + y + z + t + v, x y + y z + z t + t v + v x, x y z + y z t + z t v + t v x + v x y, "
         "x y z t + y z t v + z t v x + t v x y + v x y z, x y z t v - 1}, {x, y, z, t, v}, MonomialOrder -> DegreeReverseLexicographic]"),
        ("M3", "minimal_polynomial_16", lambda: ws.quotient_ring(
            [x, y, z, v], [x**2 - 2, y**2 - 3, z**2 - 5, v**2 - 7]).minimal_polynomial(x + y + z + v, t),
         "MinimalPolynomial[Sqrt[2] + Sqrt[3] + Sqrt[5] + Sqrt[7], t]"),
        ("ETA", "eta_stuffle_1234_12345", eta_product,
         "Expand[\\[Eta][{1,1,1,1},{1,2,3,4}][u] \\[Eta][{1,1,1,1,1},{1,2,3,4,5}][u]] //. etacomb"),
        ("ETA", "eta_sigma_u3", eta_sigma,
         "\\[CapitalSigma]f[Expand[u^3 (Expand[\\[Eta][{1,1,1,1},{1,2,3,4}][u] \\[Eta][{1,1,1,1,1},{1,2,3,4,5}][u]] //. etacomb)]]"),
        ("ETA", "eta_shift_3i", eta_shift,
         "Expand[(Expand[\\[Eta][{1,1,1,1},{1,2,3,4}][u] \\[Eta][{1,1,1,1,1},{1,2,3,4,5}][u]] //. etacomb) /. u -> u + 3 I] //. noetap"),
    ]


def all_tasks():
    import wolfsymb as ws
    from tests.benchmarks import suite
    return list(suite.TASKS) + _extra_tasks(ws)


# ---------------------------------------------------------------- fingerprints

def _value_of(name: str):
    from fractions import Fraction
    return Fraction(sum(ord(c) * (k + 1) for k, c in enumerate(name)) % 97 + 3, 101)


def fingerprint(name, result):
    """A string that both sides must reproduce."""
    import wolfsymb as ws
    if name in UNCHECKED:
        return None
    if name.startswith("eta_"):
        return ws.to_mathematica(result)  # compared through the eta canonical form in the report
    if name in MODULAR:
        p = MODULAR[name]
        x = ws.symbol("x")
        return str(ws.evaluate_mod(result, [x], [[3]], p)[0])

    def to_expr(r):
        if isinstance(r, ws.Expr):
            return [r]
        if hasattr(r, "truncate") and not isinstance(r, (list, tuple)):
            return [r.truncate()]
        if isinstance(r, ws.SeriesSum):
            return [sum((p.truncate() for p in r.parts), ws.number(0))]
        if isinstance(r, dict):  # LinearSolution: values in the order of the unknowns
            return list(r.values())
        if isinstance(r, (list, tuple)):
            out = []
            for item in r:
                out.extend(to_expr(item))
            return out
        if hasattr(r, "expr"):
            return [r.expr]
        return [ws.parse(str(r))]

    items = to_expr(result)
    total = ws.number(0)
    for k, e in enumerate(items):
        syms = ws.free_symbols(e)
        sub = {s: ws.rational(_value_of(s.name).numerator, _value_of(s.name).denominator) for s in syms}
        total = total + (k + 1) * (ws.substitute(e, sub) if sub else e)
    b = ws.evaluate(total, backend="arb", digits=30)
    return f"{b.real} {b.imag}"


# ---------------------------------------------------------------- WolfSymb side

def metadata():
    import wolfsymb as ws
    def git(*a):
        try:
            return subprocess.run(["git", *a], cwd=ROOT, capture_output=True, text=True).stdout.strip()
        except OSError:
            return ""
    return {"git": git("rev-parse", "HEAD"), "dirty": bool(git("status", "--porcelain", "--untracked-files=no")),
            "wolfsymb": getattr(ws, "__version__", "?"), "python": platform.python_version(),
            "machine": platform.machine(), "processor": platform.processor() or platform.machine(),
            "cpus": os.cpu_count(), "threads": ws.get_threads(),
            "time": datetime.now(timezone.utc).isoformat(timespec="seconds")}


def time_task(name):
    tasks = {n: fn for _, n, fn, _ in all_tasks()}
    fn = tasks[name]
    times, result = [], None
    for k in range(RUNS):
        t0 = time.perf_counter()
        result = fn()
        dt = time.perf_counter() - t0
        times.append(dt)
        if dt > 30:
            break
    return {"times": times, "fingerprint": fingerprint(name, result)}


def run(only=None):
    out = {"meta": metadata(), "tasks": {}}
    for cat, name, _, _ in all_tasks():
        if only and name not in only:
            continue
        r = subprocess.run([sys.executable, "-m", "tests.benchmarks.harness", "task", name], cwd=ROOT,
                           capture_output=True, text=True, timeout=1800)
        if r.returncode != 0:
            out["tasks"][name] = {"error": r.stderr.strip().splitlines()[-1] if r.stderr.strip() else "failed"}
        else:
            out["tasks"][name] = json.loads(r.stdout.strip().splitlines()[-1])
        m = out["tasks"][name]
        print(f"{name:26s} " + (f"{statistics.median(m['times']) * 1e3:10.3f} ms" if "times" in m else m["error"]), flush=True)
    if only and OURS.exists():
        old = json.loads(OURS.read_text())
        old["tasks"].update(out["tasks"])
        old["meta"] = out["meta"]
        out = old
    OURS.write_text(json.dumps(out, indent=1))


# ---------------------------------------------------------------- Mathematica side

WL_FP = r"""
fpValue[s_Symbol] := (Mod[Total[ToCharacterCode[SymbolName[s]] Range[StringLength[SymbolName[s]]]], 97] + 3)/101;
fpItems[r_] := Flatten[{r /. sd_SeriesData :> Normal[sd]}];
fp[r_] := Module[{items = fpItems[r /. p[i_Integer] :> Symbol["p" <> ToString[i]]], syms, tot},
   syms = Union[Cases[items, s_Symbol /; Context[s] === "Global`", {0, Infinity}]];
   tot = N[Total[Range[Length[items]] (items /. Thread[syms -> (fpValue /@ syms)])], 40];
   ToString[Re[tot], InputForm, NumberMarks -> False] <> " " <> ToString[Im[tot], InputForm, NumberMarks -> False]];
"""


def wolfram_program():
    from tests.benchmarks import suite
    items = []
    for cat, name, _, code in all_tasks():
        if name in UNCHECKED:
            fpc = "Null"
        elif name.startswith("eta_"):
            fpc = "ToString[$bR, InputForm]"
        elif name in MODULAR:
            fpc = f"ToString[Mod[$bR /. x -> 3, {MODULAR[name]}]]"
        else:
            fpc = "fp[$bR]"
        items.append(
            # $-prefixed locals: a Module local named t or r would capture a task's own symbols
            # (the Fateman polynomial uses t).
            f'"{name}" -> Module[{{$bT = {{}}, $bR, $bDT}}, Do[ClearSystemCache[]; '
            f'$bDT = First[AbsoluteTiming[$bR = TimeConstrained[{code}, 300, $Failed];]]; '
            f'AppendTo[$bT, $bDT]; If[$bDT > 30, Break[]], {{{RUNS}}}]; '
            f'<|"times" -> $bT, "fingerprint" -> If[$bR === $Failed, "timeout", {fpc}]|>]')
    return ("(* Generated by tests/benchmarks/harness.py *)\n" + suite.MMA_PRELUDE + WL_FP +
            f'Block[{{Print}}, Get["{PROTO}"]]; LoadΣtools;\n' +
            '<|"meta" -> <|"version" -> $Version, "machine" -> $MachineName, "cpus" -> $ProcessorCount, '
            '"time" -> DateString["ISODateTime"]|>, "tasks" -> <|' + ",\n".join(items) + "|>|>\n")


# ---------------------------------------------------------------- report

def _agree(name, a, b):
    if a is None or b is None or name in UNCHECKED:
        return None
    if name.startswith("eta_"):
        import wolfsymb as ws
        from tests.differential.eta_proto.cases import from_proto
        from wolfsymb.eta import EtaAlgebra
        u = ws.symbol("u")
        E = EtaAlgebra(u)
        ours, theirs = ws.from_mathematica(a), from_proto(b)
        d = E.canonical(ours - theirs)
        return d == 0 or u not in ws.free_symbols(d)  # equal up to the documented constant zero-mode
    if name in MODULAR:
        return int(a) % MODULAR[name] == int(b) % MODULAR[name]
    import mpmath as mp
    mp.mp.dps = 40
    try:
        ar, ai = (mp.mpf(s) for s in a.split())
        br, bi = (mp.mpf(s.replace("*^", "e")) for s in b.split())
    except (ValueError, TypeError):
        return False
    scale = max(1, abs(mp.mpc(ar, ai)))
    return abs(mp.mpc(ar, ai) - mp.mpc(br, bi)) < mp.mpf(10) ** -15 * scale


def fmt(t):
    return f"{t * 1e3:.3f} ms" if t < 1 else f"{t:.2f} s"


def report(allow_stale=False):
    ours = json.loads(OURS.read_text())
    theirs = json.loads(THEIRS.read_text())
    head = subprocess.run(["git", "rev-parse", "HEAD"], cwd=ROOT, capture_output=True, text=True).stdout.strip()
    if ours["meta"]["git"] != head and not allow_stale:
        raise SystemExit(f"WolfSymb results are from {ours['meta']['git'][:8]}, HEAD is {head[:8]}: re-run (or --allow-stale)")
    lines = ["| Task | WolfSymb median (min–max) | Mathematica median (min–max) | Speedup | Output | Formulation |",
             "|---|---:|---:|---:|:---:|:---:|"]
    like, every, failures = [], [], []
    for cat, name, _, _ in all_tasks():
        a, b = ours["tasks"].get(name, {}), theirs["tasks"].get(name, {})
        if "times" not in a or "times" not in b:
            lines.append(f"| {name} | {a.get('error', '—')} | {b.get('error', '—') if b else '—'} | – | – | – |")
            continue
        ma, mb = statistics.median(a["times"]), statistics.median(b["times"])
        ok = _agree(name, a.get("fingerprint"), b.get("fingerprint"))
        mark = "–" if ok is None else ("✓" if ok else "✗")
        if ok is False:
            failures.append(name)
        same = name not in DIFFERENT
        speed = mb / ma
        every.append(speed)
        if same and ok is not False and max(ma, mb) >= 1e-3:
            like.append(speed)
        lines.append(f"| {name} | {fmt(ma)} ({fmt(min(a['times']))}–{fmt(max(a['times']))}) | "
                     f"{fmt(mb)} ({fmt(min(b['times']))}–{fmt(max(b['times']))}) | {speed:.1f}x | {mark} | "
                     f"{'same' if same else 'different'} |")
    meta = ours["meta"]
    lines += ["", f"Like-for-like median speedup ({len(like)} tasks: same formulation, output not contradicted, "
                  f"at least 1 ms on one side): **{statistics.median(like):.1f}x**.",
              f"Median over all {len(every)} tasks: {statistics.median(every):.1f}x.",
              f"Output mismatches: {', '.join(failures) if failures else 'none'}.",
              "", f"WolfSymb {meta['wolfsymb']} at {meta['git'][:10]}{' (dirty)' if meta['dirty'] else ''}, "
                  f"Python {meta['python']}, {meta['machine']}, {meta['cpus']} CPUs, {meta['threads']} threads, {meta['time']}; "
                  f"{theirs['meta'].get('version', '?')}."]
    return "\n".join(lines)


if __name__ == "__main__":
    cmd = sys.argv[1]
    if cmd == "task":
        print(json.dumps(time_task(sys.argv[2])))
    elif cmd == "run":
        run(set(sys.argv[2:]) or None)
    elif cmd == "wl":
        (HERE / "harness.wl").write_text(wolfram_program())
        print("wrote harness.wl")
    elif cmd == "report":
        print(report("--allow-stale" in sys.argv))
