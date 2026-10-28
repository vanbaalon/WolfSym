"""The exact-value probe (cpp/simplify/valueprobe.cpp, W10-7) is conservative: when it says a stage cannot match, the
Python stage (specialvalues.special_values / trig.exact_values) returns its input unchanged."""
import importlib.util
from pathlib import Path

import pytest

import wolfsymb as w
from wolfsymb import simppipe

if not simppipe.active():
    pytest.skip("the C++ simplify pipeline is off", allow_module_level=True)

_SPEC = importlib.util.spec_from_file_location(
    "probe_fuzz", Path(__file__).resolve().parents[1] / "differential" / "simppipe" / "probe_fuzz.py")
probe_fuzz = importlib.util.module_from_spec(_SPEC)
_SPEC.loader.exec_module(probe_fuzz)


@pytest.mark.parametrize("text, sv, ex", [
    ("sin(x) + cos(y)", False, False),
    ("sin(2*x + y) * tan(t)", False, False),
    ("sin(pi/5)", True, True),
    ("cos(x + pi)", True, True),
    ("Gamma(1/3) + x", True, False),
    ("atan(2 - sqrt(3))", False, True),
    ("polygamma(1, 1/4)", True, True),
])
def test_probe_answers(text, sv, ex):
    got = simppipe.values_possible(w.parse(text))
    assert got == (sv, ex)
    # a probe may only err on the safe side: never False where the stage would change the expression
    e = w.parse(text)
    if not got[0]:
        assert w.specialvalues.special_values(e) == e
    if not got[1]:
        assert w.trig.exact_values(e) == e


def test_unstable_rebuild_is_possible():
    # sqrt(pi*Gamma(E))^x is not stable under rebuild: the walk of exact_values rewrites it, so the probe must not skip
    e = w.parse("(sqrt(pi*Gamma(E)))^x")
    assert simppipe.values_possible(e) == (True, True)


@pytest.mark.parametrize("seed", [1, 91, 7])
def test_probe_fuzz(seed, capsys):
    probe_fuzz.main(seed, 1500)
    assert " 0 violations" in capsys.readouterr().out
