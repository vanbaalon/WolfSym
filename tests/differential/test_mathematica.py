"""Compare WolfSymb with recorded Mathematica answers (see mathematica.py)."""

import json
import shutil
import subprocess

import pytest

import wolfsymb as ws

from .mathematica import CASES, RESULTS, wolfram_program, wolfsymb_result
from .integrity import load_results

pytestmark = pytest.mark.differential


def _load():
    if not CASES.exists():
        pytest.skip("no cases.json: run `python -m tests.differential.mathematica generate`")
    cases = json.loads(CASES.read_text())
    if RESULTS.exists():
        results = load_results(RESULTS, CASES)
    elif shutil.which("wolframscript"):
        out = subprocess.run(["wolframscript", "-code", wolfram_program(cases)], capture_output=True, text=True,
                             check=True, timeout=600)
        results = json.loads(json.loads(out.stdout) if out.stdout.startswith('"') else out.stdout)
    else:
        pytest.skip("no recorded Mathematica results and no wolframscript")
    by_id = {r["id"]: r["output"] for r in results}
    return [(c, by_id[c["id"]]) for c in cases if c["id"] in by_id]


def _pairs():
    try:
        return _load()
    except pytest.skip.Exception:
        return []


PAIRS = _pairs()

SAMPLE_POINTS = [
    {"x": ws.rational(3, 7), "y": ws.rational(-5, 4), "z": ws.rational(2, 9)},
    {"x": ws.rational(-11, 5), "y": ws.rational(7, 3), "z": ws.rational(13, 6)},
]


def _numerically_equal(a, b):
    syms = {s.name: s for s in ws.free_symbols(a - b)}
    for point in SAMPLE_POINTS:
        sub = {syms[k]: v for k, v in point.items() if k in syms}
        v = ws.evaluate(ws.substitute(a - b, sub), backend="arb", digits=30)
        if abs(complex(v)) > 1e-20:
            return False
    return True


@pytest.mark.skipif(not PAIRS, reason="no Mathematica results available")
@pytest.mark.parametrize("case,mma_output", PAIRS, ids=[f"{c['op']}-{c['id']}" for c, _ in PAIRS])
def test_agrees_with_mathematica(case, mma_output):
    e = ws.from_mathematica(case["input"])
    ours = wolfsymb_result(case["op"], e)
    theirs = ws.from_mathematica(mma_output)
    verdict = ws.equivalent(ours, theirs, evidence=True)
    assert verdict["value"] is not False, (case, ws.to_mathematica(ours), mma_output, verdict)
    if verdict["value"] is ws.Unknown:
        # Not decidable by the v0 ladder (e.g. trigonometric identities):
        # require agreement at sample points as evidence, never as proof.
        assert _numerically_equal(ours, theirs), (case, ws.to_mathematica(ours), mma_output)
    if case["op"] in ("Together", "Cancel"):
        # Same canonical rational form, not only the same value.
        assert ws.together(theirs) == ours
