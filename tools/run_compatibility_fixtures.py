#!/usr/bin/env python3
"""Run reviewed compatibility tasks in fresh, budgeted processes; never execute archive notebooks.

Usage: .venv/bin/python tools/run_compatibility_fixtures.py --output report.json
Exit 0 means every declared expectation holds, NOT that every task computes.
"""
from __future__ import annotations

import argparse
from collections import Counter
import hashlib
import json
import math
import os
from pathlib import Path
import resource
import signal
import subprocess
import sys
import time

ROOT = Path(__file__).resolve().parents[1]
MANIFEST = ROOT / "tests/fixtures/compatibility/cases.json"


def sha(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def worker(case, budgets):
    cpu = math.ceil(budgets["cpu_seconds"])
    resource.setrlimit(resource.RLIMIT_CPU, (cpu, cpu + 1))
    if sys.platform.startswith("linux"):
        memory = budgets["memory_mb"] * 1024 * 1024
        resource.setrlimit(resource.RLIMIT_AS, (memory, memory))
    from wolfsymb.convert import convert_report
    from wolfsymb.mathematica import parse_program
    from wolfsymb.mathematica_bridge import Session
    from wolfsymb import _core
    result = {"id": case["id"], "expectation": case["expectation"],
              "parsing": "not_run", "conversion": "not_run", "execution": "not_run",
              "mathematical_validation": "not_run", "expectation_met": False,
              "extension_sha256": sha(_core.__file__)}
    try:
        parse_program(case["source"])
        result["parsing"] = "passed"
        report = convert_report(case["source"], source=case["id"])
        result["conversion"] = report["status"]
        result["compatibility"] = report
        session = Session()
        reply = session.eval(case["source"])
        result["execution"] = ("succeeded" if reply["ok"] else
                               "rejected_before_execution" if not report["executable"] else "failed")
        result["reply"] = reply
        expected = case["expect"]
        if case["expectation"] in ("rejected", "known_failure"):
            error = reply.get("error", {})
            matches = not reply["ok"] and error.get("code") == expected["error"]
            if "reason" in expected:
                matches = matches and error.get("data", {}).get("reason") == expected["reason"]
            if "message_contains" in expected:
                matches = matches and expected["message_contains"] in error.get("message", "")
            result["expectation_met"] = matches
            result["mathematical_validation"] = "not_applicable" if case["expectation"] == "rejected" else "unavailable"
        elif reply["ok"]:
            output = reply["output"]
            checks = {}
            for key in ("output", "prefix", "contains"):
                if key in expected:
                    checks[key] = (output == expected[key] if key == "output" else
                                   output.startswith(expected[key]) if key == "prefix" else expected[key] in output)
            if "residual" in expected:
                residual = session.eval(expected["residual"])
                result["residual"] = residual
                checks["zero_residual"] = residual["ok"] and residual["output"] == "0"
            if "points" in expected:
                point_checks = []
                for point in expected["points"]:
                    got = session.eval(point["input"])
                    point_checks.append({"input": point["input"], "expected": point["output"],
                                         "actual": got.get("output"), "passed": got["ok"] and got["output"] == point["output"]})
                result["independent_points"] = point_checks
                checks["independent_points"] = all(p["passed"] for p in point_checks)
            if expected.get("retained_domain"):
                checks["retained_domain"] = any(not d["discharged"] for d in reply.get("compatibility", {}).get("domains", []))
            result["validation_checks"] = checks
            result["expectation_met"] = bool(checks) and all(checks.values())
            result["mathematical_validation"] = "passed" if result["expectation_met"] else "failed"
    except Exception as ex:
        result["exception"] = f"{type(ex).__name__}: {ex}"
        if result["parsing"] == "not_run":
            result["parsing"] = "failed"
    usage = resource.getrusage(resource.RUSAGE_SELF)
    result["peak_rss_mb"] = usage.ru_maxrss / (1024 * 1024 if sys.platform == "darwin" else 1024)
    result["cpu_seconds"] = usage.ru_utime + usage.ru_stime
    return result


def isolated(index, case, budgets, manifest_path=MANIFEST):
    start = time.monotonic()
    process = subprocess.Popen([sys.executable, str(Path(__file__).resolve()), "--worker", str(index), "--manifest", str(manifest_path)],
                               stdout=subprocess.PIPE, stderr=subprocess.PIPE, text=True,
                               cwd=ROOT, start_new_session=True)
    reason = None
    while True:
        try:
            stdout, stderr = process.communicate(timeout=0.1)
            break
        except subprocess.TimeoutExpired:
            if time.monotonic() - start > budgets["wall_seconds"]:
                reason = "wall_timeout"
            # macOS does not enforce RLIMIT_AS reliably: monitor resident memory.
            rss = subprocess.run(["ps", "-o", "rss=", "-p", str(process.pid)], capture_output=True, text=True)
            if rss.stdout.strip() and int(rss.stdout.strip()) > budgets["memory_mb"] * 1024:
                reason = "memory_limit"
            if reason:
                os.killpg(process.pid, signal.SIGKILL)
                stdout, stderr = process.communicate()
                break
    try:
        result = json.loads(stdout) if not reason and process.returncode == 0 else None
    except json.JSONDecodeError:
        result = None
    if result is None:
        result = {"id": case["id"], "expectation": case["expectation"], "expectation_met": False,
                  "parsing": "unknown", "conversion": "unknown", "execution": reason or "worker_failed",
                  "mathematical_validation": "unavailable", "returncode": process.returncode,
                  "stderr": stderr[-4000:]}
    # Include fast allocations that could complete between memory-monitor samples.
    if result.get("peak_rss_mb", 0) > budgets["memory_mb"]:
        result["expectation_met"] = False
        result["budget_violation"] = "memory_limit"
    result["wall_seconds"] = time.monotonic() - start
    return result


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--worker", type=int, help=argparse.SUPPRESS)
    parser.add_argument("--output", type=Path)
    parser.add_argument("--manifest", type=Path, default=MANIFEST)
    args = parser.parse_args()
    manifest_path = args.manifest.resolve()
    manifest = json.loads(manifest_path.read_text())
    if args.worker is not None:
        print(json.dumps(worker(manifest["cases"][args.worker], manifest["budgets"])))
        return 0
    from wolfsymb import _core
    results = [isolated(i, case, manifest["budgets"], manifest_path) for i, case in enumerate(manifest["cases"])]
    sources = ["convert.py", "mathematica.py", "mathematica_compat.py", "patterns.py", "script.py",
               "mathematica_bridge.py", "_mathematica_system_symbols.json", "errors.py", "diagnostics.py",
               "assumptions.py", "api.py", "calculus.py", "solve.py", "definite.py", "risch.py", "matrices.py"]
    extension_hash = sha(_core.__file__)
    binary_consistent = all(r.get("extension_sha256") == extension_hash for r in results)
    report = {"schema": "wolfsymb-compatibility-run/1", "python": sys.version, "platform": sys.platform,
              "extension": str(_core.__file__), "extension_sha256": extension_hash,
              "source_sha256": {f"python/wolfsymb/{s}": sha(ROOT / "python/wolfsymb" / s) for s in sources},
              "native_source_sha256": {p: sha(ROOT / p) for p in ("cpp/linear/solve.cpp", "cpp/linear/solve.hpp",
                  "cpp/numeric/relation.cpp", "cpp/numeric/relation.hpp", "bindings/algebra.cpp")},
              "manifest": str(manifest_path), "manifest_sha256": sha(manifest_path), "runner_sha256": sha(__file__),
              "provenance_sha256": sha(manifest_path.with_name(manifest.get("provenance_file", "physics_source.json"))),
              "budgets": manifest["budgets"],
              "budget_enforcement": "wall timeout, CPU rlimit, RSS sampled every 0.1s and checked at exit; Linux also RLIMIT_AS",
              "summary": {"total": len(results), "expectations_met": sum(r["expectation_met"] for r in results),
                          "binary_consistent": binary_consistent,
                          "mathematical_validation": dict(Counter(r["mathematical_validation"] for r in results)),
                          "expectations": dict(Counter(r["expectation"] for r in results))},
              "results": results}
    if args.output:
        args.output.write_text(json.dumps(report, indent=2) + "\n")
    print(json.dumps(report["summary"], indent=2))
    for r in results:
        if not r["expectation_met"]:
            print(json.dumps(r, indent=2), file=sys.stderr)
    return 0 if binary_consistent and all(r["expectation_met"] for r in results) else 1


if __name__ == "__main__":
    sys.exit(main())
