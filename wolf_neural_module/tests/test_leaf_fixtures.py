import hashlib
import json
from pathlib import Path

from wolfsymb_neural import kernel
from wolfsymb_neural.measures import leaf_count

ROOT = Path(__file__).resolve().parents[1]
FIXTURE_PATH = ROOT / "tests/fixtures/leaf_counts.json"


def test_all_evaluation_fixtures_match_recorded_mathematica_counts():
    fixtures = json.loads(FIXTURE_PATH.read_text())
    report = json.loads((ROOT / "reports/leafcount_validation.json").read_text())
    assert fixtures["purpose"] == report["purpose"] == "evaluation_only"
    assert report["fixture_sha256"] == hashlib.sha256(FIXTURE_PATH.read_bytes()).hexdigest()
    assert report["all_passed"]
    assert report["fixture_count"] == len(fixtures["fixtures"]) >= 200
    observed = {item["id"]: item["mathematica"] for item in report["results"]}
    assert len(observed) == len(fixtures["fixtures"])
    for fixture in fixtures["fixtures"]:
        expr = kernel.parse(fixture["input_core"], "core")
        # The upstream printer now orders Plus's constant first. Preserve the
        # independently recorded fixtures and compare their parsed structure.
        assert kernel.parse(fixture["full_form"], "mathematica") == expr
        assert leaf_count(expr) == fixture["leaf_count"] == observed[fixture["id"]]
