"""C0 gate: no probe of the frozen core corpus may be `wrong` (see run.py for the status definitions)."""
import json
import subprocess
import sys
from pathlib import Path

import pytest

HERE = Path(__file__).parent


@pytest.mark.slow
def test_no_wrong_rows(tmp_path):
    proc = subprocess.run([sys.executable, str(HERE / "run.py")], capture_output=True, text=True, timeout=900)
    assert proc.returncode == 0, proc.stderr[-2000:]
    results = max(HERE.glob("results-*.json"), key=lambda p: p.stat().st_mtime)
    rows = json.load(open(results))
    assert len(rows) == len(json.load(open(HERE / "cases.json")))
    wrong = [(r["input"], r.get("out"), r["reference"]) for r in rows if r["status"] == "wrong"]
    assert not wrong, f"wrong rows: {wrong}"
