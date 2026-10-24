"""Convert a directory of Mathematica notebooks to WolfSymb scripts and run them: how much of
real notebook code converts and runs, and which gaps stop the rest.

    python tools/notebook_census.py NBDIR OUTDIR [-j 6] [--timeout 60]

Every NBDIR/**/*.nb is converted (wolfsymb convert, read as text; nothing in the notebook is
evaluated by Mathematica) to OUTDIR/ws/<name>.ws and run with --keep-going to
OUTDIR/runs/<name>.out. The runs use a frozen copy of the package (OUTDIR/snap), so editing the
sources during a census does not mix versions. The summary is printed and written to
OUTDIR/summary.txt: statements converted and running, notebooks running cleanly, the ranked
reasons for unconverted statements, every notebook's first run error, and all run errors ranked.

Notebooks from elsewhere are untrusted: the converted scripts only call WolfSymb functions, but
keep OUTDIR out of the repository unless their licences allow it.
"""

from __future__ import annotations

import argparse
import collections
import os
import pathlib
import re
import shutil
import subprocess
import sys
from concurrent.futures import ThreadPoolExecutor

ROOT = pathlib.Path(__file__).resolve().parents[1]


def snapshot(out: pathlib.Path) -> pathlib.Path:
    import wolfsymb._core as core
    snap = out / "snap" / "wolfsymb"
    if snap.exists():
        shutil.rmtree(snap)
    snap.mkdir(parents=True)
    for f in (ROOT / "python" / "wolfsymb").glob("*.py"):
        shutil.copy(f, snap)
    shutil.copy(core.__file__, snap)
    return snap.parent


def run_one(nb: pathlib.Path, nbdir: pathlib.Path, out: pathlib.Path, snap: pathlib.Path, timeout: int):
    rel = nb.relative_to(nbdir).with_suffix("")
    name = "__".join(rel.parts)
    ws, log = out / "ws" / f"{name}.ws", out / "runs" / f"{name}.out"
    env = {**os.environ, "PYTHONPATH": str(snap)}
    cmd = [sys.executable, "-S", "-m", "wolfsymb"]
    try:
        r = subprocess.run(cmd + ["convert", str(nb)], capture_output=True, text=True, timeout=2 * timeout, env=env)
        ws.write_text(r.stdout)
    except subprocess.TimeoutExpired:
        ws.write_text("")
    with open(log, "w") as fh:      # streamed, so a timed-out run keeps its output so far
        try:
            subprocess.run(cmd + ["run", "--keep-going", "--trace", str(ws)], stdout=fh, stderr=subprocess.STDOUT,
                           timeout=timeout, env=env)
        except subprocess.TimeoutExpired:
            fh.write("timed out\n")
    return name


def _kind(msg: str) -> str:
    return re.sub(r"'[^']*'|\"[^\"]*\"|\d+", "_", msg)[:70]


def summarise(out: pathlib.Path) -> str:
    rows, errs, firsts, reasons = [], collections.Counter(), [], collections.Counter()
    for f in sorted((out / "ws").glob("*.ws")):
        text = f.read_text(errors="replace").split("\n")
        stmts = [ln for ln in text if ln.strip() and not ln.startswith(("#", '"'))]
        notc = [ln for ln in text if ln.startswith("# not converted")]
        for ln in notc:
            m = re.match(r"# not converted \((.*?)\):", ln)
            reasons[_kind(m.group(1)) if m else "?"] += 1
        log = (out / "runs" / f"{f.stem}.out")
        r = log.read_text(errors="replace") if log.exists() else ""
        bad = re.findall(r"^  ! [^\n]*?:(\d+): (.*)$", r, re.M)
        for _, msg in bad:
            errs[_kind(msg)] += 1
        if bad:
            line = text[int(bad[0][0]) - 1] if int(bad[0][0]) <= len(text) else ""
            firsts.append((f.stem, bad[0][1], line))
        rows.append((f.stem, len(stmts), len(notc), len(bad), "checks passed" in r))
    total = sum(r[1] for r in rows)
    lines = [
        f"notebooks {len(rows)}   converted statements {total}   not converted {sum(r[2] for r in rows)}",
        f"statements running without error {sum(max(r[1] - r[3], 0) for r in rows)} / {total}",
        f"notebooks fully converted and running cleanly: {sum(1 for r in rows if r[1] and not r[2] and not r[3] and r[4])}",
        f"notebooks running without errors: {sum(1 for r in rows if r[1] and not r[3] and r[4])}",
        f"timed out or crashed: {[r[0] for r in rows if not r[4]]}",
        "", "== reasons for unconverted statements",
        *[f"{n:5d} {k}" for k, n in reasons.most_common(30)],
        "", "== first run error per notebook",
        *[f"[{name[:50]}] {msg[:100]}\n      {line[:160]}" for name, msg, line in firsts],
        "", "== first run errors ranked",
        *[f"{n:5d} {k}" for k, n in collections.Counter(_kind(m) for _, m, _ in firsts).most_common(30)],
        "", "== all run errors ranked",
        *[f"{n:5d} {k}" for k, n in errs.most_common(30)],
    ]
    return "\n".join(lines) + "\n"


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    ap.add_argument("nbdir", type=pathlib.Path)
    ap.add_argument("out", type=pathlib.Path)
    ap.add_argument("-j", type=int, default=6)
    ap.add_argument("--timeout", type=int, default=60)
    ap.add_argument("--summary-only", action="store_true")
    a = ap.parse_args(argv)
    if not a.summary_only:
        (a.out / "ws").mkdir(parents=True, exist_ok=True)
        (a.out / "runs").mkdir(parents=True, exist_ok=True)
        snap = snapshot(a.out)
        nbs = sorted(a.nbdir.rglob("*.nb"))
        with ThreadPoolExecutor(a.j) as pool:
            for k, name in enumerate(pool.map(lambda nb: run_one(nb, a.nbdir, a.out, snap, a.timeout), nbs), 1):
                print(f"[{k}/{len(nbs)}] {name}", file=sys.stderr, flush=True)
    text = summarise(a.out)
    (a.out / "summary.txt").write_text(text)
    print(text)


if __name__ == "__main__":
    main()
