"""The stored rule head index (python/wolfsymb/simprules_index.py) equals the one computed from the rule text."""
import importlib.util
import pathlib

ROOT = pathlib.Path(__file__).resolve().parents[2]


def test_index_is_fresh():
    spec = importlib.util.spec_from_file_location("gen_simprules_index", ROOT / "tools" / "gen_simprules_index.py")
    gen = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(gen)
    assert gen.OUT.read_text() == gen.render(), "run: .venv/bin/python tools/gen_simprules_index.py"


def test_index_matches_computed():
    from wolfsymb import simprules, simprules_index as m
    d = simprules.compute_index()
    for k in ("TRIGGERS", "RULES", "EXPANDING", "MOVES", "NAMES", "TABLE", "LHS"):
        assert getattr(m, k) == d[k], k
