#!/usr/bin/env python
"""Corpus 2 runner: the corpus-1 harness (../simplify/run.py: worker protocol, classification, report) pointed at this
directory's cases.json and mathematica_raw.json.  Usage: .venv/bin/python tests/differential/simplify2/run.py [--only ids]
[--timeout s] [--workers n]. Statuses are defined in ../simplify/run.py."""
import importlib.util
import pathlib
import sys

HERE = pathlib.Path(__file__).parent
SIM1 = HERE.parent / "simplify"
sys.path.insert(0, str(SIM1))
spec = importlib.util.spec_from_file_location("sim1_run", SIM1 / "run.py")
R = importlib.util.module_from_spec(spec)
spec.loader.exec_module(R)
R.HERE = HERE            # cases.json, mathematica_raw.json, results-*.json and report-*.md live here

if __name__ == "__main__":
    sys.exit(R.main())
