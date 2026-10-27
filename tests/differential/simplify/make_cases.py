"""Assembles cases.json from the authored corpora (corpus_a/b/c.py): thins each category to its target count,
converts the Mathematica inputs to WolfSymb (python/wolfsymb/convert.py, read-only), validates that every input
parses and evaluates numerically at points satisfying its assumptions, and writes cases.json and mathematica_in.wl.
Kept for provenance; run.py reads cases.json only (never needs the kernel)."""
import json
import pathlib
import sys

here = pathlib.Path(__file__).parent
sys.path.insert(0, str(here))
import corpus_a as A, corpus_b as B, corpus_c as C
import simlib

TARGETS = [  # (category, entries, count)
    ("Rational functions", A.RATIONAL, 45),
    ("Radicals, denesting, rationalised denominators", A.RADICAL, 50),
    ("Radical products and powers", A.RADPROD, 45),
    ("Logs and exps", A.LOGEXP, 50),
    ("Trig and hyperbolic identities", A.TRIG, 50),
    ("Inverse functions under assumptions", A.INVERSE, 40),
    ("Abs, sign, floor, frac under real/integer facts", B.ABSFLOOR, 45),
    ("Gamma, Pochhammer, Beta ratios", B.GAMMA, 45),
    ("Special values", B.SPECIAL, 45),
    ("Simplification modulo equations", B.EQUATIONS, 35),
    ("Mixed physics-style", C.PHYSICS, 50),
]
FULL_HEADS = ("Gamma", "Pochhammer", "Beta", "PolyGamma", "Zeta", "Bessel", "LambertW", "Erf", "Arc", "Binomial", "Harmonic",
              "Factorial2", "Fibonacci", "Sinh[Log", "Cosh[Log", "Tanh[Log", "GoldenRatio")


def thin(entries, n):
    if len(entries) <= n:
        return list(entries)
    idx = sorted({round(i * len(entries) / n) for i in range(n)})
    k = 0
    while len(idx) < n:                      # rounding collisions
        cand = [i for i in range(len(entries)) if i not in idx]
        idx.append(cand[k * 7 % len(cand)]); idx.sort(); k += 1
    return [entries[i] for i in idx[:n]]


def main(targets=None, outdir=None):
    out_dir = pathlib.Path(outdir) if outdir else here
    import wolfsymb as w
    from wolfsymb.convert import convert_text
    conv = lambda t: convert_text(t) if isinstance(convert_text(t), str) else convert_text(t).text
    cases, problems = [], []
    for cat, entries, n in (targets or TARGETS):
        for ent in thin(entries, n):
            expr = ent[0]
            if cat.startswith("Simplification modulo"):
                eq_mma, sampler = ent[1], ent[2]
                assume_mma = eq_mma
                assume_ws = simlib.convert_expr(eq_mma, conv)
                assume = None
                mode = "S"
            else:
                assume = ent[1] if len(ent) > 1 else None
                sampler = None
                mode = ent[2] if len(ent) > 2 else ("F" if any(h in expr for h in FULL_HEADS) else "S")
                assume_mma = simlib.to_mma(assume)
                assume_ws = simlib.to_ws(assume, conv)
            ws = simlib.convert_expr(expr, conv)
            cid = f"simp{len(cases) + 1:03d}"
            case = {"id": cid, "category": cat, "mode": mode, "mma": expr, "ws": ws, "assume": assume,
                    "assume_mma": assume_mma, "assume_ws": assume_ws, "sampler": sampler}
            try:
                e = w.parse(ws)
                if "mmaUnsupported" in ws or "mmaRule" in ws:
                    raise ValueError("converter marker")
                syms = simlib.free_symbols(e)
                if sampler:
                    import mpmath
                    import random
                    R = random.Random(7)
                    pts = [eval(sampler, {"mp": mpmath})(R) for _ in range(6)]
                else:
                    pts = simlib.sample_points(syms, simlib.split_items(assume), conv, w.parse, count=6)
                good = 0
                for pt in pts:
                    try:
                        v = simlib.evaluate(e, pt)
                        good += abs(v) < 1e30
                    except simlib.NoEval as ex:
                        raise
                    except Exception:
                        pass
                if good < min(2, len(pts)) or not pts:
                    problems.append((cid, expr, f"only {good} finite sample points"))
            except Exception as ex:
                problems.append((cid, expr, f"{type(ex).__name__}: {str(ex)[:100]}"))
            cases.append(case)
    json.dump(cases, open(out_dir / "cases.json", "w"), indent=1)
    with open(out_dir / "mathematica_in.wl", "w") as f:       # read by the kernel for the reference batches
        f.write("caseIn = <|\n" + ",\n".join(
            f'"{c["id"]}" -> {{"{c["mma"].replace(chr(92), chr(92)*2).replace(chr(34), chr(92)+chr(34))}", '
            f'"{c["assume_mma"].replace(chr(34), chr(92)+chr(34))}", "{c["mode"]}"}}' for c in cases) + "\n|>;\n")
    print(len(cases), "cases;", len(problems), "problems")
    for p in problems:
        print(p)


if __name__ == "__main__":
    main()
