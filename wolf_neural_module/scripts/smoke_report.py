"""Small engineering smoke run, not D1-dev and not a neural benchmark."""

import hashlib
import json
import subprocess
import sys
from dataclasses import asdict
from pathlib import Path

from wolfsymb_neural import Budget, kernel, simplify
from wolfsymb_neural.check import replay
from wolfsymb_neural.diagnostics import system_report

ROOT = Path(__file__).resolve().parents[1]
SOURCES = [
    "docs/NEURAL_SIMPLIFIER_PLAN_V2.md",
    "docs/IMPLEMENTATION_PLAN.md",
    "docs/WolfSymb_Neural_Module_Development_Plan.md",
    "../docs/docs/README.md", "../docs/docs/v1-plan.md", "../docs/docs/eta-module.md",
    "../docs/docs/plan-v4.md", "../docs/docs/tl-1.md",
    "../docs_external/semantics.md", "../python/wolfsymb/api.py", "../bindings/module.cpp",
]
TASKS = [
    "(x^2 - 1)/(x - 1)",
    "x^4 - 2*x^2 + 1",
    "1/(x + 1) + 1/(x - 1)",
    "x^3 + 3*x^2*y + 3*x*y^2 + y^3",
    "(x+y)^3/(x+y)",
    "(x^2 + 2*x + 1)/(x + 1)^2",
    "(x+y)^4 - (x-y)^4",
    "1/(x+y+1) + 1/(x+y-1)",
]


def main():
    budget = Budget(seconds=5, max_actions=48)
    rows = []
    for index, source in enumerate(TASKS):
        expr = kernel.parse(source)
        for strategy in ("b0", "b1", "b2"):
            result = simplify(expr, budget=budget, strategy=strategy)
            assert replay(result.to_dict()) == result.value
            rows.append({"task": index, "input": source, "strategy": strategy,
                         "output": kernel.text(result.value),
                         "complexity_before": result.complexity_before,
                         "complexity_after": result.complexity_after,
                         "accepted": result.check.accepted,
                         "replayed": True, "stop_reason": result.stop_reason,
                         "stats": asdict(result.stats)})
    revision = subprocess.run(["git", "rev-parse", "--verify", "HEAD"], cwd=ROOT,
                              text=True, capture_output=True)
    provenance = {
        "schema": "implementation-provenance/1",
        "plan": "NS-2", "date": "2026-10-22", "parent_revision": revision.stdout.strip() or None,
        "source_sha256": {name: hashlib.sha256((ROOT / name).read_bytes()).hexdigest() for name in SOURCES},
        "system": system_report(),
        "python_executable": sys.executable,
    }
    report = {"schema": "baseline-smoke/1", "purpose": "engineering_smoke_only",
              "budget": asdict(budget), "tasks": len(TASKS), "runs": rows,
              "all_checked_and_replayed": all(row["accepted"] and row["replayed"] for row in rows)}
    for name, value in (("provenance.json", provenance), ("baseline_smoke.json", report)):
        path = ROOT / "reports" / name
        path.parent.mkdir(parents=True, exist_ok=True)
        path.write_text(json.dumps(value, indent=2, allow_nan=False) + "\n", encoding="utf-8")
        print(path)


if __name__ == "__main__":
    main()
