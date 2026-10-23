"""Every example in the function reference (docs_external/reference) runs."""

import subprocess
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]


def test_reference_examples_run():
    r = subprocess.run([sys.executable, str(ROOT / "tools" / "build_reference.py"), "--check"],
                       capture_output=True, text=True, timeout=900)
    assert r.returncode == 0, r.stdout + r.stderr[-4000:]
