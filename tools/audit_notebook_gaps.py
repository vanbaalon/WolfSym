"""Read-only corpus census and isolated, authored WolfSymb compatibility probes.

Run with the current WolfSymb environment; no downloaded notebook code is run.
The existing held-extraction symbol counts are evidence of presence, not calls,
successful execution, or full notebook coverage.
"""
from __future__ import annotations

import argparse
import collections
import hashlib
import io
import json
from pathlib import Path
import re
import subprocess
import sys

ROOT = Path(__file__).resolve().parents[1]
ARCHIVE = ROOT / "wolf_neural_module/local/arxiv-hep-th-notebooks"
EXTRACT = ROOT / "wolf_neural_module/local/arxiv-motif-extraction-v1"
PROBES = [
    'FullSimplify[Sqrt[x^2],x<0]',
    'Simplify[Sqrt[x^2],x>0]',
    'x //. {x->y,y->z}',
    'Eigenvalues[{{2,1},{1,2}}]',
    'Eigenvalues[{{0,0,2},{1,0,0},{0,1,0}}]',
    'Eigensystem[{{2,1},{1,2}}]',
    'LinearSolve[{{2,1},{1,2}},{1,0}]',
    'NullSpace[{{1,1},{2,2}}]',
    'CoefficientArrays[{x+2 y-1,3 x+4 y},{x,y}]',
    'NIntegrate[Exp[-x^2],{x,0,1}]',
    'NDSolve[{y\'[x]==-y[x],y[0]==1},y,{x,0,1}]',
    'HarmonicNumber[5]',
    'HurwitzZeta[2,3]',
    'BarnesG[5]',
    'EllipticTheta[3,0,1/10]',
    'FunctionExpand[Gamma[z+1]/Gamma[z]]',
    'Refine[Sqrt[x^2],x<0]',
    'ComplexExpand[Re[(x+I y)^2]]',
    'FindRoot[Cos[x]==x,{x,1}]',
    'NSolve[x^2==2,x,WorkingPrecision->50]',
    'Integrate[1/x,{x,-1,1},PrincipalValue->True]',
]


def digest(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def probe(index):
    from wolfsymb.convert import convert_text
    from wolfsymb.script import run_text
    result = {"input": PROBES[index]}
    output = io.StringIO()
    try:
        result["converted"] = convert_text(result["input"])
        # Inspect this option-loss case without running a divergent integral.
        if "PrincipalValue" in result["input"]:
            result["execution"] = "conversion only"
        else:
            run_text(result["converted"], out=output, echo=True)
            result["output"] = output.getvalue().strip()
    except Exception as exc:
        result["error"] = f"{type(exc).__name__}: {exc}"
    print(json.dumps(result))


def census():
    rows, receipts = [], []
    for path in sorted(EXTRACT.glob("*.json")):
        data = json.loads(path.read_text())
        if not isinstance(data, dict) or "system_heads" not in data:
            continue
        if digest(ARCHIVE / data["file"]) != data["sha256"]:
            raise ValueError(f"Notebook hash mismatch: {data['file']}")
        rows.append(data)
        receipts.append({"file": data["file"], "notebook_sha256": data["sha256"],
                         "extraction_file": str(path.relative_to(ROOT)),
                         "extraction_sha256": digest(path)})
    counts = collections.Counter(h for row in rows for h in row["system_heads"])
    # Extra candidate names can occur solely in approximate text.
    candidates = set(counts) | set('HeunG MeijerG GegenbauerC DedekindEta FourierTransform '
        'InverseFourierTransform LaplaceTransform DiracDelta NDSolveValue ParametricNDSolve'.split())
    symbols = {}
    for head in sorted(candidates):
        exact = [row for row in rows if head in row["system_heads"]]
        pattern = re.compile(r"(?<![\w$])" + re.escape(head) + r"(?![\w$])")
        approx = [row for row in rows if any(pattern.search(s) for s in row["approximate_text"])]
        symbols[head] = {
            "parsed_notebooks": len(exact),
            "parsed_papers": len({row["file"].split('/')[0] for row in exact}),
            "parsed_symbol_occurrences": sum(row["system_heads"].get(head, 0) for row in exact),
            "including_approximate_notebooks": len({row["file"] for row in exact + approx}),
            "parsed_files": [row["file"] for row in exact],
            "approximate_only_files": sorted({row["file"] for row in approx} - {row["file"] for row in exact}),
        }
    totals = {key: sum(row[key] for row in rows) for key in
              ("input_cells", "statements", "parsed_statements", "approximate_statements")}
    totals["unaccounted_or_filtered_statements"] = totals["statements"] - totals["parsed_statements"] - totals["approximate_statements"]
    probes = []
    for index, source in enumerate(PROBES):
        try:
            run = subprocess.run([sys.executable, __file__, "--probe", str(index)],
                                 capture_output=True, text=True, timeout=15, cwd=ROOT)
            probes.append(json.loads(run.stdout) if run.returncode == 0 else
                          {"input": source, "process_error": run.stderr[-2000:]})
        except subprocess.TimeoutExpired:
            probes.append({"input": source, "timeout_seconds": 15})
    import wolfsymb
    from wolfsymb import _core
    paths = [Path(wolfsymb.__file__), Path(_core.__file__), Path(__file__)]
    paths += [ROOT / 'python/wolfsymb' / name for name in
              ('convert.py', 'script.py', 'api.py', 'calculus.py', 'catalogue.py', 'integration.py', 'solve.py')]
    return {"schema": "wolfsymb-notebook-gap-audit/1", "audit_date": "2026-10-26",
            "method": "Existing held-input extraction, hash-verified against originals; isolated authored probes through convert_text + run_text.",
            "limitations": ["System symbols include options, constants and references, not just calls.",
                           "Approximate sightings are lexical, may include strings/comments and are not verified calls.",
                           "Existing excerpts are capped at 1500 characters and 700 parsed/150 approximate entries per notebook.",
                           "No notebook execution or Mathematica differential benchmark; built extension may differ from dirty source.",
                           "Corpus selected by hep-th notebook search, capped at two notebooks per paper and 5 MiB per notebook; not representative of all physics."],
            "notebooks": len(rows), "papers": len({r['file'].split('/')[0] for r in rows}),
            "totals": totals, "sources": receipts,
            "implementation_sha256": {str(p): digest(p) for p in paths},
            "symbols": symbols, "authored_probes": probes}


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--probe", type=int)
    parser.add_argument("--output", type=Path)
    args = parser.parse_args()
    if args.probe is not None:
        probe(args.probe)
    else:
        result = census()
        text = json.dumps(result, indent=2, ensure_ascii=False) + "\n"
        if args.output:
            args.output.parent.mkdir(parents=True, exist_ok=True)
            args.output.write_text(text)
            print(json.dumps({"output": str(args.output), "notebooks": result["notebooks"],
                              "papers": result["papers"], "totals": result["totals"]}))
        else:
            print(text)
