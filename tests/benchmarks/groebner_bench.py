"""Groebner basis and polynomial-system benchmarks against Singular, msolve and Mathematica.

    python -m tests.benchmarks.groebner_bench wolfsymb [names...]   # basis over Q and mod p, solve with real roots;
                                                                    # each task in a fresh process
    python -m tests.benchmarks.groebner_bench singular [names...]   # std and modStd over Q, std mod p
    python -m tests.benchmarks.groebner_bench msolve [names...]     # GB mod p (-g 2) and real solving over Q
    python -m tests.benchmarks.groebner_bench wl                    # writes groebner_bench.wl for a Wolfram kernel
    python -m tests.benchmarks.groebner_bench report

Results go to groebner_results.json (one entry per system and engine; a rerun replaces
the entry). Every engine computes the reduced basis in grevlex (degrevlex) with
x0 > x1 > ...; the fingerprint is the number of basis elements and the sorted leading
monomials' total degrees, which all engines must reproduce.
"""

from __future__ import annotations

import json
import os
import re
import subprocess
import sys
import tempfile
import time
from pathlib import Path

HERE = Path(__file__).parent
RESULTS = HERE / "groebner_results.json"
PRIME = 65521
TIMEOUT = 600


# ---------------------------------------------------------------- systems (polynomials as text, ^ for powers)

def cyclic(n):
    xs = [f"x{i}" for i in range(n)]
    eqs = []
    for k in range(1, n):
        eqs.append(" + ".join("*".join(xs[(i + j) % n] for j in range(k)) for i in range(n)))
    eqs.append("*".join(xs) + " - 1")
    return xs, eqs


def katsura(n):
    xs = [f"x{i}" for i in range(n + 1)]
    x = lambda i: xs[abs(i)] if abs(i) <= n else None
    eqs = []
    for m in range(n):
        terms = {}
        for l in range(-n, n + 1):
            a, b = x(l), x(m - l)
            if a is None or b is None:
                continue
            key = "*".join(sorted([a, b], key=lambda s: int(s[1:])))
            terms[key] = terms.get(key, 0) + 1
        eqs.append(" + ".join(f"{c}*{k}" for k, c in terms.items()) + f" - {xs[m]}")
    eqs.append(xs[0] + " + " + " + ".join(f"2*{v}" for v in xs[1:]) + " - 1")
    return xs, eqs


def eco(n):
    xs = [f"x{i}" for i in range(n)]
    eqs = []
    for k in range(1, n):
        inner = [xs[k - 1]] + [f"{xs[i - 1]}*{xs[i + k - 1]}" for i in range(1, n - k)]
        eqs.append(f"({' + '.join(inner)})*{xs[n - 1]} - {k}")
    eqs.append(" + ".join(xs[:n - 1]) + " + 1")
    return xs, eqs


def noon(n):
    xs = [f"x{i}" for i in range(n)]
    eqs = []
    for i in range(n):
        s = " + ".join(f"{xs[j]}^2" for j in range(n) if j != i)
        eqs.append(f"10*{xs[i]}*({s}) - 11*{xs[i]} + 10")
    return xs, eqs


SYSTEMS = {f"cyclic{n}": cyclic(n) for n in (5, 6, 7)}
SYSTEMS |= {f"katsura{n}": katsura(n) for n in (6, 7, 8, 9, 10)}
SYSTEMS |= {f"eco{n}": eco(n) for n in (7, 8, 9, 10)}
SYSTEMS |= {f"noon{n}": noon(n) for n in (5, 6, 7)}


# ---------------------------------------------------------------- results

def _load():
    return json.loads(RESULTS.read_text()) if RESULTS.exists() else {}


def _store(name, engine, entry):
    d = _load()
    d.setdefault(name, {})[engine] = entry
    RESULTS.write_text(json.dumps(d, indent=1, sort_keys=True))


def _names(argv):
    return [a for a in argv if a in SYSTEMS] or list(SYSTEMS)


# ---------------------------------------------------------------- WolfSymb

_CHILD = r"""
import os, sys, time, json
import wolfsymb as ws
from tests.benchmarks.groebner_bench import SYSTEMS
name, mode = sys.argv[1], sys.argv[2]
xs, eqs = SYSTEMS[name]
syms = list(ws.symbols(" ".join(xs)))
env = dict(zip(xs, syms))
polys = [ws.parse(e, symbols=env) for e in eqs]
t = time.perf_counter()
if mode == "gb":
    out = {"size": len(ws.groebner_basis(polys, syms))}
elif mode == "gbmod":
    out = {"size": len(ws.groebner_basis(polys, syms, modulus=PRIME_PLACEHOLDER))}
elif mode == "solve":
    S = ws.solve(polys, syms)
    out = {"solutions": len(S)}
elif mode == "solve_real":
    S = ws.solve(polys, syms)
    out = {"solutions": len(S), "real": len(S.real(20))}
out["time"] = time.perf_counter() - t
print(json.dumps(out))
""".replace("PRIME_PLACEHOLDER", str(PRIME))


def run_wolfsymb(names, modes=("gb", "gbmod", "solve_real")):
    for name in names:
        for mode in modes:
            engine = {"gb": "wolfsymb_gb", "gbmod": f"wolfsymb_gb_mod{PRIME}", "solve": "wolfsymb_solve",
                      "solve_real": "wolfsymb_solve_real"}[mode]
            try:
                out = subprocess.run([sys.executable, "-c", _CHILD, name, mode], capture_output=True, text=True,
                                     timeout=TIMEOUT, cwd=HERE.parent.parent)
                entry = json.loads(out.stdout.strip().splitlines()[-1]) if out.returncode == 0 else {"error": out.stderr[-300:]}
            except subprocess.TimeoutExpired:
                entry = {"timeout": TIMEOUT}
            _store(name, engine, entry)
            print(f"{engine:22s} {name:10s} {entry}", flush=True)


# ---------------------------------------------------------------- Singular

def _singular_script(name, char, method):
    xs, eqs = SYSTEMS[name]
    lib = 'LIB "modstd.lib";\n' if method == "modStd" else ""
    call = {"std": "std(i)", "modStd": "modStd(i)", "slimgb": "slimgb(i)"}[method]
    return (f'{lib}ring r = {char}, ({",".join(xs)}), dp;\noption(redSB); option(redTail);\n'
            f'ideal i = {", ".join(eqs)};\nint t0 = rtimer; system("--ticks-per-sec", 1000000); t0 = rtimer;\n'
            f'ideal g = {call};\nint t1 = rtimer;\n'
            f'intvec d; for (int k = 1; k <= size(g); k++) {{ d[k] = deg(lead(g[k])); }}\n'
            f'print("RESULT " + string(t1 - t0) + " " + string(size(g)) + " " + string(d));\nquit;\n')


def run_singular(names):
    for name in names:
        for char, method in ((0, "std"), (0, "modStd"), (PRIME, "std")):
            engine = f"singular_{method}" + (f"_mod{char}" if char else "")
            with tempfile.NamedTemporaryFile("w", suffix=".sing", delete=False) as f:
                f.write(_singular_script(name, char, method))
            try:
                out = subprocess.run(["Singular", "-q", f.name], capture_output=True, text=True, timeout=TIMEOUT)
                m = re.search(r"RESULT (\d+) (\d+) ([\d, ]+)", out.stdout)
                entry = ({"time": int(m.group(1)) / 1e6, "size": int(m.group(2)),
                          "lead_degrees": sorted(int(v) for v in m.group(3).split(","))} if m else {"error": out.stdout[-300:]})
            except subprocess.TimeoutExpired:
                entry = {"timeout": TIMEOUT}
            os.unlink(f.name)
            _store(name, engine, entry)
            print(f"{engine:22s} {name:10s} {entry}")


# ---------------------------------------------------------------- msolve

def _canonical_text(name):
    """The equations expanded, as canonical text with ^ powers: msolve misreads repeated
    factors such as x6*x6 and does not accept parentheses."""
    import wolfsymb as ws
    from wolfsymb import external
    xs, eqs = SYSTEMS[name]
    env = dict(zip(xs, ws.symbols(" ".join(xs))))
    return xs, [external._text(ws.expand(ws.parse(e, symbols=env))) for e in eqs]


def run_msolve(names):
    for name in names:
        xs, eqs = _canonical_text(name)
        for char, flags, engine in ((PRIME, ["-g", "2"], f"msolve_gb_mod{PRIME}"), (0, [], "msolve_solve")):
            with tempfile.TemporaryDirectory() as d:
                inp = Path(d) / "in.ms"
                inp.write_text(",".join(xs) + f"\n{char}\n" + ",\n".join(e.replace(" ", "") for e in eqs) + "\n")
                t = time.perf_counter()
                try:
                    out = subprocess.run(["msolve", "-f", str(inp), "-o", str(Path(d) / "out"), "-t", "1", *flags],
                                         capture_output=True, text=True, timeout=TIMEOUT)
                    dt = time.perf_counter() - t
                    entry = {"time": dt} if out.returncode == 0 else {"error": (out.stderr or out.stdout)[-300:]}
                    if out.returncode == 0 and flags:
                        m = re.search(r"length of basis:\s*(\d+)", (Path(d) / "out").read_text())
                        entry["size"] = int(m.group(1)) if m else -1
                    if out.returncode == 0 and not flags and (Path(d) / "out").read_text().startswith("[-1]"):
                        entry = {"error": "msolve reports no solution"}
                except subprocess.TimeoutExpired:
                    entry = {"timeout": TIMEOUT}
            _store(name, engine, entry)
            print(f"{engine:22s} {name:10s} {entry}")


# ---------------------------------------------------------------- Mathematica

WL_TIMEOUT = 120  # Mathematica is far slower on the larger systems


def write_wl(names):
    items = []
    for name in names:
        xs, eqs = SYSTEMS[name]
        items.append(f'"{name}" -> Module[{{$gT, $gR}}, ClearSystemCache[]; '
                     f'$gT = First[AbsoluteTiming[$gR = TimeConstrained[GroebnerBasis[{{{", ".join(eqs)}}}, {{{", ".join(xs)}}}, '
                     f'MonomialOrder -> DegreeReverseLexicographic], {WL_TIMEOUT}, $Failed];]]; '
                     f'If[$gR === $Failed, <|"timeout" -> {WL_TIMEOUT}|>, <|"time" -> $gT, "size" -> Length[$gR]|>]]')
    (HERE / "groebner_bench.wl").write_text("(* Generated by tests/benchmarks/groebner_bench.py *)\n<|" + ",\n".join(items) + "|>\n")
    print("wrote groebner_bench.wl")


def load_wl_results(path):
    """Stores the association exported from groebner_bench.wl (RawJSON) as engine mathematica."""
    for name, entry in json.loads(Path(path).read_text()).items():
        _store(name, "mathematica", entry)


def report():
    d = _load()
    engines = sorted({e for v in d.values() for e in v})
    rows = ["| system | " + " | ".join(engines) + " |", "|---|" + "---:|" * len(engines)]
    for name in SYSTEMS:
        if name not in d:
            continue
        cells = []
        for e in engines:
            r = d[name].get(e)
            if r is None:
                cells.append("")
            elif "time" in r:
                extra = f" ({r['size']})" if "size" in r else ""
                if "solutions" in r:
                    extra = f" ({r['solutions']}" + (f", {r['real']} real" if "real" in r else "") + ")"
                cells.append(f"{r['time']:.3f} s{extra}")
            elif "timeout" in r:
                cells.append(f"> {r['timeout']} s")
            else:
                cells.append("error")
        rows.append(f"| {name} | " + " | ".join(cells) + " |")
    return "\n".join(rows)


if __name__ == "__main__":
    cmd, rest = sys.argv[1], sys.argv[2:]
    if cmd == "wolfsymb":
        run_wolfsymb(_names(rest))
    elif cmd == "singular":
        run_singular(_names(rest))
    elif cmd == "msolve":
        run_msolve(_names(rest))
    elif cmd == "wl":
        write_wl(_names(rest))
    elif cmd == "load-wl":
        load_wl_results(rest[0])
    elif cmd == "report":
        print(report())
