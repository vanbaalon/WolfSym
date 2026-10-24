"""The physics derivations in examples/physics run to the end with every check passing."""

import pathlib
import re
import subprocess
import sys

import pytest

SCRIPTS = sorted((pathlib.Path(__file__).parents[2] / "examples" / "physics").glob("*.ws"))


def test_there_are_ten_derivations():
    assert len(SCRIPTS) == 10


@pytest.mark.parametrize("path", SCRIPTS, ids=[p.stem for p in SCRIPTS])
def test_derivation_runs_and_every_check_passes(path):
    run = subprocess.run([sys.executable, "-m", "wolfsymb", str(path)], capture_output=True, text=True, timeout=600)
    assert run.returncode == 0, run.stdout[-3000:] + run.stderr[-3000:]
    m = re.search(r"(\d+) checks passed", run.stdout)
    assert m and int(m.group(1)) >= 7
    assert "FAILED" not in run.stdout and "✗" not in run.stdout
