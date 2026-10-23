import json
import os
import subprocess
import sys
from pathlib import Path


def run(*args, **kwargs):
    return subprocess.run([sys.executable, "-m", "wolfsymb_neural", *args],
                          text=True, capture_output=True, **kwargs)


def test_system_check_without_importing_mlx():
    result = run("system", "check", "--json")
    assert result.returncode == 0, result.stderr
    report = json.loads(result.stdout)
    assert report["ready"]
    assert report["neural_policy_available"] is False
    code = "import sys; from wolfsymb_neural.diagnostics import system_report; system_report(); assert 'mlx' not in sys.modules"
    assert subprocess.run([sys.executable, "-c", code]).returncode == 0


def test_diagnostics_when_kernel_is_missing():
    source = str(Path(__file__).resolve().parents[1] / "src")
    result = subprocess.run([sys.executable, "-S", "-m", "wolfsymb_neural", "system", "check", "--json"],
                            env={**os.environ, "PYTHONPATH": source}, text=True, capture_output=True)
    assert result.returncode == 1
    assert not json.loads(result.stdout)["kernel"]["available"]


def test_simplify_and_replay_cli(tmp_path):
    trace = tmp_path / "result.json"
    result = run("simplify", "(x^2-1)/(x-1)", "--strategy", "b1", "--output", str(trace), "--json")
    assert result.returncode == 0, result.stderr
    assert json.loads(result.stdout)["value"] == "x + 1"
    assert json.loads(trace.read_text()) == json.loads(result.stdout)
    replay = run("replay", str(trace))
    assert replay.returncode == 0, replay.stderr
    assert "Replay accepted" in replay.stdout


def test_errors_are_actionable():
    for args in [("simplify", "sin(x)"), ("simplify", "x", "--seconds", "nan")]:
        result = run(*args)
        assert result.returncode == 2
        assert "wsn:" in result.stderr
        assert "Traceback" not in result.stderr
