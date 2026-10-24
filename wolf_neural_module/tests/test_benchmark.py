import copy
import hashlib
import json

import pytest

from wolfsymb_neural import Budget
from wolfsymb_neural.data.dataset import generate_dataset
from wolfsymb_neural.data.generators import GeneratorConfig
from wolfsymb_neural.eval.mathematica import prepare_benchmark, summarize_benchmark, suite_identity


@pytest.fixture
def prepared(tmp_path):
    data, benchmark = tmp_path / "data", tmp_path / "benchmark"
    generate_dataset(data, GeneratorConfig(count=80))
    suite = prepare_benchmark(data, benchmark, count=2, budget=Budget(seconds=1, max_actions=8),
                              time_limits=(0.1,), cache_modes=("cold", "warm"))
    return benchmark, suite


def test_freezes_checked_baselines_and_evaluation_only_runner(prepared):
    directory, suite = prepared
    assert suite["purpose"] == "evaluation_only"
    assert len(suite["tasks"]) == 2
    assert suite["config"]["split"] == "validation"
    for task in suite["tasks"]:
        assert len(task["module_outputs"]) == 3
        for output in task["module_outputs"]:
            assert output["result"]["check"]["accepted"]
            assert output["result"]["stats"]["improvements"]
    assert (directory / "runner.wl").exists()
    assert "WolfSymbNeuralBenchmark`RunSuite" in (directory / "run.wl").read_text()


def mock_report(directory, suite):
    """Synthetic protocol fixture only; never an actual benchmark artifact."""
    return {"schema": "mathematica-report/1", "purpose": "evaluation_only",
            "suite_id": suite["suite_id"], "suite_sha256": hashlib.sha256((directory / "suite.json").read_bytes()).hexdigest(),
            "runner_sha256": hashlib.sha256((directory / "runner.wl").read_bytes()).hexdigest(),
            "wolfram_version": "test fixture",
            "module_checks": [{"task_id": task["id"], "strategy": strategy, "leaf_count": 5, "equivalent": True}
                              for task in suite["tasks"] for strategy in ("b0", "b1", "b2")],
            "runs": [{"task_id": task["id"], "operation": operation, "time_limit": 0.1,
                      "cache_mode": mode, "seconds": 0.01, "status": "ok", "leaf_count": 6, "equivalent": True}
                     for task in suite["tasks"] for operation in ("Simplify", "FullSimplify") for mode in ("cold", "warm")]}


def test_summary_and_incomplete_or_corrupt_results(prepared):
    directory, suite = prepared
    report = mock_report(directory, suite)
    path = directory / "report.json"
    path.write_text(json.dumps(report))
    summary = summarize_benchmark(directory / "suite.json", path)
    assert summary["observations"] == 8
    assert summary["gate_decision"] == "not_evaluated"
    for mutation in ("missing", "duplicate", "check", "suite", "nonfinite"):
        bad = copy.deepcopy(report)
        if mutation == "missing":
            bad["runs"].pop()
        elif mutation == "duplicate":
            bad["runs"].append(bad["runs"][0])
        elif mutation == "check":
            bad["module_checks"][0]["equivalent"] = False
        elif mutation == "suite":
            bad["suite_sha256"] = "0" * 64
        else:
            bad["runs"][0]["seconds"] = float("inf")
        path.write_text(json.dumps(bad))
        with pytest.raises(ValueError):
            summarize_benchmark(directory / "suite.json", path)


def test_no_training_split_or_invalid_limits(tmp_path):
    for kwargs in ({"split": "train"}, {"time_limits": [float("nan")]}, {"time_limits": [0.1, 0.1]}):
        with pytest.raises(ValueError):
            prepare_benchmark(tmp_path / "absent", tmp_path / "output", **kwargs)


def test_explicit_baseline_revision_keeps_complete_checked_protocol(prepared):
    directory, suite = prepared
    for task in suite['tasks']:
        task['module_outputs'] = task['module_outputs'][:2]
        for output, strategy in zip(task['module_outputs'], ('legacy', 'audit-eager')):
            output['strategy'] = strategy
    suite['suite_id'] = suite_identity(suite)
    (directory / 'suite.json').write_text(json.dumps(suite))
    report = mock_report(directory, suite)
    report['module_checks'] = [dict(row, strategy={'b0': 'legacy', 'b1': 'audit-eager'}[row['strategy']])
                               for row in report['module_checks'] if row['strategy'] != 'b2']
    path = directory / 'report.json'
    path.write_text(json.dumps(report))
    summary = summarize_benchmark(directory / 'suite.json', path,
        module_strategies=('legacy', 'audit-eager'), baseline_strategy='audit-eager')
    assert summary['baseline_strategy'] == 'audit-eager'
    assert summary['module_checks'] == 4
    report['module_checks'].pop()
    path.write_text(json.dumps(report))
    with pytest.raises(ValueError, match='missing imported'):
        summarize_benchmark(directory / 'suite.json', path,
            module_strategies=('legacy', 'audit-eager'), baseline_strategy='audit-eager')
