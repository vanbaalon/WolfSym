"""The C++ simplify pipeline (cpp/simplify, W10-1) is byte-identical to the Python reference.

Each check runs in a subprocess per mode (WOLFSYMB_SIMP_PIPELINE=0 vs the default) so the module-level switch is
decided at import time; the cases are the simplify corpora (first 120 of each) and a seeded fuzz built from the rule
database (tests/differential/simppipe/fuzz_cases.py)."""
import json
import os
import subprocess
import sys
from pathlib import Path

import pytest

ROOT = Path(__file__).resolve().parents[2]
RUNNER = """
import json, sys, warnings
warnings.simplefilter("ignore")
import wolfsymb as w
from wolfsymb import simppipe
from wolfsymb.simplifyext import memo_clear
out = []
for c in json.load(open(sys.argv[1])):
    memo_clear()
    try:
        f = {"S": w.simplify, "F": w.full_simplify}[c["fn"]]
        out.append(str(f(w.parse(c["expr"]), assumptions=c["assume"])))
    except Exception as ex:
        out.append("ERR " + type(ex).__name__)
print(json.dumps([simppipe.active(), out]))
"""


def _run(cases, tmp_path, pipe):
    f = tmp_path / "cases.json"
    f.write_text(json.dumps(cases))
    env = dict(os.environ, WOLFSYMB_SIMP_PIPELINE="1" if pipe else "0")
    env.pop("WOLFSYMB_PY_REFERENCE", None)
    p = subprocess.run([sys.executable, "-c", RUNNER, str(f)], capture_output=True, text=True, env=env, timeout=300)
    assert p.returncode == 0, p.stderr[-500:]
    return json.loads(p.stdout.strip().splitlines()[-1])


def _corpus(name, n):
    rows = []
    for c in json.loads((ROOT / "tests/differential" / name / "cases.json").read_text())[:n]:
        if c.get("sampler"):
            continue
        a = c["assume_ws"]
        rows.append(dict(fn=c["mode"], expr=c["ws"], assume=a.split(" && ") if a else None))
    return rows


def _fuzz(seed, n, tmp_path):
    out = tmp_path / "fz.json"
    subprocess.run([sys.executable, str(ROOT / "tests/differential/simppipe/fuzz_cases.py"), str(seed), str(n), str(out)],
                   check=True, cwd=ROOT)
    return json.loads(out.read_text())


@pytest.mark.parametrize("name", ["simplify", "simplify2"])
def test_corpus_parity(name, tmp_path):
    cases = _corpus(name, 120)
    off, on = _run(cases, tmp_path, False), _run(cases, tmp_path, True)
    if not on[0]:
        pytest.skip("kernel without the simplify pipeline")
    assert off[0] is False
    assert off[1] == on[1]


@pytest.mark.parametrize("seed", [101, 102])
def test_fuzz_parity(seed, tmp_path):
    cases = _fuzz(seed, 400, tmp_path)
    off, on = _run(cases, tmp_path, False), _run(cases, tmp_path, True)
    if not on[0]:
        pytest.skip("kernel without the simplify pipeline")
    assert off[1] == on[1]
