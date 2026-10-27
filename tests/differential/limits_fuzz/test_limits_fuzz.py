"""Smoke run of the limit fuzz (run.py): a fixed slice of random cases, no decided answer contradicted by the certified
numerics. WOLFSYMB_SLOW=1 runs 1500 cases of a complex-leaf seed instead of 200."""
import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
sys.modules.pop("run", None)      # other harnesses (tests/differential/transforms) also have a module named run

import run  # noqa: E402


def test_no_suspect_limits():
    slow = os.environ.get("WOLFSYMB_SLOW")
    cases = run.make_cases(5 if slow else 11, 1500 if slow else 200)
    sys.path.insert(0, HERE)      # the spawned workers import `run` by name: this directory must come first
    sys.modules["run"] = run
    res = run.run_all(cases, workers=3, timeout=2.0)
    bad = [r for r in res if r["status"] == "suspect"]
    assert not bad, [(r["f"], r["point"], r["side"], r.get("result")) for r in bad]
    decided = sum(r["status"] in ("ok", "inconclusive") for r in res)
    assert decided >= 0.75 * len(cases)
