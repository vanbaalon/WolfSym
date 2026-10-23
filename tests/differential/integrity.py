"""Integrity of the recorded Mathematica results (audit A8).

A results file is stamped with the SHA-256 of the cases file it answers and the
oracle version:

    {"cases_sha256": "...", "oracle": "Mathematica 15.0.1 ...", "results": [{"id", "output"}, ...]}

load_results() refuses results whose stamp does not match the current cases (they
are stale: regenerate them) and results that miss a case (instead of silently
skipping it).

    python -m tests.differential.integrity stamp "<oracle version>"   # after regenerating results
"""

from __future__ import annotations

import hashlib
import json
import sys
from pathlib import Path

HERE = Path(__file__).parent

PAIRS = [("cases.json", "mathematica_results.json"), ("series_cases.json", "series_results.json"),
         ("tools_cases.json", "tools_results.json"), ("algebra_cases.json", "algebra_results.json"),
         ("gaussian_cases.json", "gaussian_results.json"), ("asymptotic_cases.json", "asymptotic_results.json"),
         ("linear_cases.json", "linear_results.json")]


class StaleResults(RuntimeError):
    pass


def sha256(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def load_results(results_path: Path, cases_path: Path) -> list:
    raw = json.loads(results_path.read_text())
    if not isinstance(raw, dict) or "cases_sha256" not in raw:
        raise StaleResults(f"{results_path.name} has no stamp: regenerate it and run `python -m tests.differential.integrity stamp`")
    if raw["cases_sha256"] != sha256(cases_path):
        raise StaleResults(f"{results_path.name} answers a different {cases_path.name}: regenerate the Mathematica results")
    results = raw["results"]
    ids = {r["id"] for r in results}
    missing = [c["id"] for c in json.loads(cases_path.read_text()) if c["id"] not in ids]
    if missing:
        raise StaleResults(f"{results_path.name} misses {len(missing)} case(s), e.g. id {missing[0]}")
    return results


def stamp(oracle: str) -> None:
    for cases_name, results_name in PAIRS:
        rp, cp = HERE / results_name, HERE / cases_name
        raw = json.loads(rp.read_text())
        results = raw["results"] if isinstance(raw, dict) else raw
        ids = {r["id"] for r in results}
        cases = json.loads(cp.read_text())
        missing = [c["id"] for c in cases if c["id"] not in ids]
        if missing:
            raise SystemExit(f"{results_name}: {len(missing)} cases have no result; regenerate before stamping")
        rp.write_text(json.dumps({"cases_sha256": sha256(cp), "oracle": oracle, "results": results}))
        print(f"stamped {results_name} ({len(results)} results)")


if __name__ == "__main__":
    if sys.argv[1] == "stamp":
        stamp(sys.argv[2])
