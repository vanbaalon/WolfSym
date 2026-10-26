"""The physics roadmap's reviewed cases run in isolated, budgeted processes."""
import json
from pathlib import Path
import subprocess
import sys


def test_current_audit_fixture_expectations(tmp_path):
    root = Path(__file__).resolve().parents[2]
    output = tmp_path / "compatibility.json"
    process = subprocess.run([sys.executable, str(root / "tools/run_compatibility_fixtures.py"),
                              "--output", str(output)], capture_output=True, text=True, timeout=120)
    assert process.returncode == 0, process.stdout + process.stderr
    report = json.loads(output.read_text())
    assert report["summary"]["expectations_met"] == report["summary"]["total"]
    physics = next(r for r in report["results"] if r["id"] == "physics-basis-conversion")
    assert physics["mathematical_validation"] == "passed"
    assert physics["residual"]["output"] == "0"
    cubic = next(r for r in report["results"] if r["id"] == "audit-05")
    assert cubic["execution"] == "failed" and cubic["mathematical_validation"] == "not_applicable"
    assert cubic["reply"]["error"]["code"] == "E_UNSUPPORTED_DOMAIN"


def test_stage2_fixture_expectations(tmp_path):
    root = Path(__file__).resolve().parents[2]
    output = tmp_path / "stage2.json"
    process = subprocess.run([sys.executable, str(root / "tools/run_compatibility_fixtures.py"),
                              "--manifest", str(root / "tests/fixtures/compatibility/cases-stage2.json"),
                              "--output", str(output)], capture_output=True, text=True, timeout=120)
    assert process.returncode == 0, process.stdout + process.stderr
    report = json.loads(output.read_text())
    physics = next(r for r in report["results"] if r["id"] == "threshold-mass")
    assert physics["mathematical_validation"] == "passed"
    assert all(p["passed"] for p in physics["independent_points"])
    contradiction = next(r for r in report["results"] if r["id"] == "contradiction")
    assert contradiction["mathematical_validation"] == "not_applicable"


def test_stage3_fixture_expectations(tmp_path):
    root = Path(__file__).resolve().parents[2]
    output = tmp_path / "stage3.json"
    process = subprocess.run([sys.executable, str(root / "tools/run_compatibility_fixtures.py"),
                              "--manifest", str(root / "tests/fixtures/compatibility/cases-stage3.json"),
                              "--output", str(output)], capture_output=True, text=True, timeout=120)
    assert process.returncode == 0, process.stdout + process.stderr
    report = json.loads(output.read_text())
    assert report["summary"]["binary_consistent"]
    for name in ("physics-ibp-coefficients", "physics-symmetry-sector"):
        result = next(r for r in report["results"] if r["id"] == name)
        assert result["mathematical_validation"] == "passed"
