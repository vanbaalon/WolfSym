"""Freeze inputs, run checked local baselines, and validate Wolfram reports."""

import hashlib
import json
import math
import statistics
from dataclasses import asdict
from importlib.resources import files
from pathlib import Path

from .. import kernel, simplify
from ..check import replay
from ..contracts import Budget
from ..data.dataset import audit_dataset, read_rows
from ..serialization import digest_json, load_json

DEFAULT_TIMES = (0.1, 1, 10, 100, 300)
OPERATIONS = ("Simplify", "FullSimplify")


def suite_identity(suite):
    return digest_json({"schema": suite["schema"], "dataset_id": suite["dataset_id"],
                        "config": suite["config"],
                        "tasks": [{"id": task["id"], "input_fullform": task["input_fullform"],
                                   "conditions": task["conditions"],
                                   "outputs": [{"strategy": output["strategy"], "fullform": output["fullform"]}
                                               for output in task["module_outputs"]]}
                                  for task in suite["tasks"]]})


def prepare_benchmark(dataset, output, *, count=20, split="validation", budget=None,
                      time_limits=DEFAULT_TIMES, cache_modes=("cold",)):
    budget = budget or Budget(seconds=0.1, max_actions=48)
    if type(count) is not int or not 1 <= count <= 200:
        raise ValueError("benchmark count must be an integer from 1 to 200")
    if split not in {"validation", "test"}:
        raise ValueError("Mathematica evaluation is restricted to validation/test inputs")
    if (not time_limits or len(set(time_limits)) != len(time_limits)
            or any(isinstance(t, bool) or not isinstance(t, (int, float)) or not math.isfinite(t)
                   or not 0 < t <= 300 for t in time_limits)):
        raise ValueError("time limits must be distinct finite values in (0, 300]")
    if not cache_modes or len(set(cache_modes)) != len(cache_modes) or any(mode not in {"cold", "warm"} for mode in cache_modes):
        raise ValueError("cache modes must be distinct cold/warm values")
    output = Path(output)
    if output.exists():
        raise FileExistsError(f"benchmark output already exists: {output}")
    audit = audit_dataset(dataset)
    selected = [row for row in read_rows(Path(dataset) / "tasks.jsonl") if row["split"] == split][:count]
    if len(selected) < count:
        raise ValueError(f"only {len(selected)} tasks available in {split}; requested {count}")
    tasks = []
    for row in selected:
        expr = kernel.decode(row["expression_cbor"])
        outputs = []
        for strategy in ("b0", "b1", "b2"):
            result = simplify(expr, budget=budget, strategy=strategy)
            document = result.to_dict()
            if replay(document) != result.value:
                raise ValueError("baseline failed replay")
            outputs.append({"strategy": strategy, "fullform": kernel.fullform(result.value), "result": document})
        tasks.append({"id": row["id"], "family_id": row["family_id"], "generator": row["generator"],
                      "input_fullform": kernel.fullform(expr), "input_digest": row["digest"],
                      "conditions": row["conditions"], "module_outputs": outputs})
    suite = {"schema": "mathematica-suite/1", "purpose": "evaluation_only",
             "dataset_id": audit["dataset_id"], "kernel": kernel.provenance(),
             "config": {"split": split, "time_limits": list(time_limits), "cache_modes": list(cache_modes),
                        "operations": list(OPERATIONS), "module_budget": asdict(budget),
                        "module_cache_mode": "single_process_reused_kernel",
                        "memory_limit_mb": 512, "verification_seconds": 5},
             "tasks": tasks}
    suite["suite_id"] = suite_identity(suite)
    output.mkdir(parents=True)
    (output / "suite.json").write_text(json.dumps(suite, indent=2, allow_nan=False) + "\n", encoding="utf-8")
    (output / "runner.wl").write_text(files("wolfsymb_neural.eval").joinpath("runner.wl").read_text(), encoding="utf-8")
    path = str(output.resolve())
    invocation = (f'Get[{json.dumps(path + "/runner.wl")}];\n'
                  f'WolfSymbNeuralBenchmark`RunSuite[{json.dumps(path + "/suite.json")}, '
                  f'{json.dumps(path + "/mathematica.json")} ]\n')
    (output / "run.wl").write_text(invocation, encoding="utf-8")
    return suite


def summarize_benchmark(suite_path, report_path, *, module_strategies=("b0", "b1", "b2"), baseline_strategy="b2"):
    if not module_strategies or len(set(module_strategies)) != len(module_strategies) or baseline_strategy not in module_strategies:
        raise ValueError("distinct module strategies including the baseline are required")
    suite, report = load_json(suite_path), load_json(report_path)
    if suite["schema"] != "mathematica-suite/1" or suite["purpose"] != "evaluation_only":
        raise ValueError("invalid evaluation suite")
    if suite["suite_id"] != suite_identity(suite):
        raise ValueError("suite identity mismatch")
    suite_hash = hashlib.sha256(Path(suite_path).read_bytes()).hexdigest()
    if (report["schema"] != "mathematica-report/1" or report["purpose"] != "evaluation_only"
            or report["suite_id"] != suite["suite_id"] or report["suite_sha256"] != suite_hash):
        raise ValueError("Mathematica report does not match frozen suite")
    if report["runner_sha256"] != hashlib.sha256(Path(suite_path).with_name("runner.wl").read_bytes()).hexdigest():
        raise ValueError("Mathematica report does not match runner source")
    tasks = {task["id"]: task for task in suite["tasks"]}
    if len(tasks) != len(suite["tasks"]):
        raise ValueError("duplicate suite task")
    module_counts = {}
    expected_modules = {(task_id, strategy) for task_id in tasks for strategy in module_strategies}
    for row in report["module_checks"]:
        key = (row["task_id"], row["strategy"])
        if key not in expected_modules or key in module_counts or row["equivalent"] is not True:
            raise ValueError("module output failed or duplicated Mathematica checking")
        count = row["leaf_count"]
        if type(count) is not int or count < 1:
            raise ValueError("invalid imported module leaf count")
        module_counts[key] = count
    if module_counts.keys() != expected_modules:
        raise ValueError("missing imported module checks")
    expected = {(task_id, operation, limit, mode) for task_id in tasks
                for operation in suite["config"]["operations"] for limit in suite["config"]["time_limits"]
                for mode in suite["config"]["cache_modes"]}
    seen, grouped = set(), {}
    for row in report["runs"]:
        key = (row["task_id"], row["operation"], row["time_limit"], row["cache_mode"])
        if key not in expected or key in seen:
            raise ValueError("unexpected or duplicate benchmark observation")
        seen.add(key)
        seconds = row["seconds"]
        if isinstance(seconds, bool) or not isinstance(seconds, (int, float)) or not math.isfinite(seconds) or seconds < 0:
            raise ValueError("invalid operation timing")
        if row["status"] not in {"ok", "timeout", "memory_limit", "error"}:
            raise ValueError("invalid benchmark status")
        if row["status"] == "ok":
            if row["equivalent"] is not True or type(row["leaf_count"]) is not int or row["leaf_count"] < 1:
                raise ValueError("Mathematica returned an unchecked result")
        grouped.setdefault(key[1:], []).append(row)
    if seen != expected:
        raise ValueError("benchmark report is incomplete")
    summaries = []
    for (operation, limit, mode), rows in sorted(grouped.items()):
        completed = [row for row in rows if row["status"] == "ok"]
        wins = sum(module_counts[(row["task_id"], baseline_strategy)] < row["leaf_count"] for row in completed)
        ties = sum(module_counts[(row["task_id"], baseline_strategy)] == row["leaf_count"] for row in completed)
        summaries.append({"operation": operation, "time_limit": limit, "cache_mode": mode,
                          "completed": len(completed), "timeouts": sum(row["status"] == "timeout" for row in rows),
                          "other_failures": sum(row["status"] in {"error", "memory_limit"} for row in rows),
                          "b2_quality_win": wins, "tie": ties, "b2_quality_loss": len(completed)-wins-ties,
                          "median_reference_seconds": statistics.median(row["seconds"] for row in rows)})
    return {"schema": "mathematica-summary/1", "purpose": "evaluation_only", "suite_id": suite["suite_id"],
            "tasks": len(tasks), "observations": len(seen), "module_checks": len(module_counts),
            "wolfram_version": report["wolfram_version"], "all_returned_results_checked": True,
            "baseline_strategy": baseline_strategy,
            "groups": summaries, "gate_decision": "not_evaluated",
            "comparison_scope": "engineering smoke; unequal cache regimes; no speedup or generalization claim"}
