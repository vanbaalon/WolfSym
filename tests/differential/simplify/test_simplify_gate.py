"""C3 acceptance gate: no case of the simplification corpus may be `wrong` (numeric counterexample), and the
leaf-count ratchet is recorded but not enforced yet (see run.py for the status definitions)."""
import json
import subprocess
import sys
from pathlib import Path

import pytest

HERE = Path(__file__).parent
RATCHET = HERE / "ratchet.json"      # {"min_leq_mma_fraction": x}; enforced only when "enforce" is true


@pytest.mark.slow
def test_no_wrong_rows():
    proc = subprocess.run([sys.executable, str(HERE / "run.py")], capture_output=True, text=True, timeout=3000)
    assert proc.returncode == 0, proc.stderr[-2000:]
    results = max(HERE.glob("results-*.json"), key=lambda p: p.stat().st_mtime)
    rows = json.load(open(results))["rows"]
    assert len(rows) == len(json.load(open(HERE / "cases.json")))
    wrong = [(r["id"], r["mma"], r.get("out"), r["assume"], (r.get("numeric_detail") or {}).get("counterexample"))
             for r in rows if r["status"] == "wrong"]
    assert not wrong, f"wrong rows: {wrong}"
    frac = sum(r["status"] in ("better", "equal") for r in rows) / len(rows)
    print(f"leaf count <= Mathematica on {100 * frac:.1f}% of {len(rows)} cases")
    nt = [r for r in rows if not r["trivial"]]
    print(f"non-trivial: {100 * sum(r['status'] in ('better', 'equal') for r in nt) / max(1, len(nt)):.1f}% of {len(nt)}")
    if RATCHET.exists():
        r = json.load(open(RATCHET))
        if r.get("enforce"):
            assert frac >= r["min_leq_mma_fraction"], f"ratchet: {frac:.3f} < {r['min_leq_mma_fraction']}"
            ntf = sum(x["status"] in ("better", "equal") for x in nt) / max(1, len(nt))
            assert ntf >= r.get("min_nontrivial_leq_mma_fraction", 0), f"non-trivial ratchet: {ntf:.3f}"
