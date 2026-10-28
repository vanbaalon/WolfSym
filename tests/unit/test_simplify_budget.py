"""Size bounds of the simplify search (W10-18, W10-18b): a move whose target or result is too large is refused or
dropped, the work budgets end the search with its best state (status "budget"), the factor move is refused on
numerators with many generators, the trigonometric stage is bounded.

The limits are read from WOLFSYMB_SIMPLIFY_LIMITS once per process (a test and calibration knob: a comma list in the
order of SizeLimits' fields in cpp/tools/simplify.cpp, empty fields keep the default), so the small-limit cases run
in a subprocess. Field positions: 1 factor_leaves, 2 together_leaves, 3 expand_terms, 4 result_abs, 5 result_growth,
6 work_abs, 7 work_per_leaf, 8 stored_abs, 9 stored_per_leaf, 10 session_work, 11 factor_cost, 12 factor_gens."""
import json
import os
import subprocess
import sys

import pytest

import wolfsymb as w
from wolfsymb import api, calculus

x, y = w.symbol("x"), w.symbol("y")

_CHILD = r"""
import json, sys
import wolfsymb as w
from wolfsymb import _core, simppipe
e = w.parse(sys.argv[1])
simppipe.session(True)          # the work budget shared by the searches of one call (api._simplify_impl opens it)
r = _core.simplify(e, None, None, "leaf_count", 20.0, 200, 64, 200)
print(json.dumps({"status": r["status"], "value": str(r["value"]), "states": r["states"],
                  "same": w.equivalent(r["value"], e) is True}))
"""


def _child(expr, limits):
    env = dict(os.environ, WOLFSYMB_SIMPLIFY_LIMITS=limits)
    out = subprocess.run([sys.executable, "-c", _CHILD, expr], env=env, capture_output=True, text=True, timeout=120)
    assert out.returncode == 0, out.stderr
    return json.loads(out.stdout.strip().splitlines()[-1])


EXPR = "(x^2 - 1)/(x - 1) + x"     # a complete search (16 states), value 2 x + 1


def test_default_limits_do_not_change_a_small_search():
    r = _child(EXPR, "")
    assert r["status"] != "budget" and r["same"]
    assert r["value"] == str(api._simplify_search(w.parse(EXPR)))


@pytest.mark.parametrize("limits", ["1", ",1", ",,1", ",,,1,1", ",,,,,1,1", ",,,,,,,1", ",,,,,,,,,1", ",,,,,,,,,,1,0"])
def test_tiny_limits_return_an_equivalent_form(limits):
    # every limit, one at a time, far below the size of the input: the search ends or skips moves, never raises
    r = _child(EXPR, limits)
    assert r["same"]


def test_work_budget_returns_best_so_far():
    r = _child(EXPR, ",,,,,100,0,100,0,100")
    assert r["status"] == "budget" and r["same"]


def test_session_budget_stops_the_search_and_keeps_the_input_valid():
    r = _child(EXPR, ",,,,,,,,,1")
    assert r["status"] == "budget" and r["same"]


def test_factor_cost_refuses_the_factor_move():
    # (x + 1)^3 written out: only the factor move shortens it. With factor_cost 1 and every target counted
    # (factor_gens 0) the move is refused: the search ends with an equivalent, longer form.
    cube = "x^3 + 3*x^2 + 3*x + 1"
    assert _child(cube, "")["value"] == "(x + 1)^3"
    refused = _child(cube, ",,,,,,,,,,1,0")
    assert refused["same"] and refused["value"] != "(x + 1)^3"


def test_trig_stage_skips_large_inputs(monkeypatch):
    t = w.parse("sin(2*x + 1)^2 + cos(2*x + 1)^2 + x")
    monkeypatch.setattr(api, "_TRIG_STAGE_LEAVES", 3)
    assert api._trig_stage(t, 60.0) is t


def test_trig_stage_term_budget_keeps_the_value(monkeypatch):
    # the expansion of sin(2x + 3y + 1)^3 has more than 10 terms: the candidate is dropped, the input kept
    t = w.parse("sin(2*x + 3*y + 1)^3 + x")
    monkeypatch.setattr(api, "_TRIG_STAGE_TERMS", 10)
    assert api._trig_stage(t, 60.0) == t
    assert w.leaf_count(api._trig_stage(t, 60.0)) > 0


def test_trig_stage_unbounded_state_is_restored(monkeypatch):
    from wolfsymb import trig
    api._trig_stage(w.parse("sin(2*x + 1)^2 + x"), 60.0)
    assert trig._TERM_CAP[0] is None
    monkeypatch.setattr(trig, "_TERM_CAP", [7])      # a nested stage restores the outer cap, not None
    api._trig_stage(w.parse("sin(2*x + 1)^2 + x"), 60.0)
    assert trig._TERM_CAP[0] == 7


def test_nested_trig_difference_is_bounded():
    # nested trigonometric arguments: trig_expand of sin(sin(sin(2x - 2)) + ..) sums reached 1.5 GB before the bound
    e = w.parse("sin(sin(sin(2*(x - 1)) + cos(3*x + 1)) + tan(sin(2*x - 2)) + 1)^3 * cos(sin(cos(2*x + y)) + x)^2")
    v = api._simplify_search(e)
    assert w.equivalent(v, e) is True


def test_session_budget_is_nested_and_reset():
    from wolfsymb import simppipe
    simppipe.session(True)
    simppipe.session(True)
    simppipe.session(False)
    simppipe.session(False)
    simppipe.session(False)      # closing without an open session is harmless
    assert calculus.is_zero(w.parse("(x + 1)^2 - x^2 - 2*x - 1"))


# The zero test of F' - f for the raw complex-form Risch antiderivative F (docs/agents/w10-15/zerotest_repro.py):
# a 1031-leaf difference whose simplify search reached 1.5 GB and more than a minute before W10-18b (a factor move on a
# numerator with 15-25 generators, one uninterruptible fmpz_mpoly_factor). The difference is NOT zero: at x = 0.91 and
# x = 1.2 it is 4 pi x (a branch of the complex-form antiderivative), so "False" is the right verdict, and simplify's
# result must agree with the difference at every point.
_REPRO = r"""
import json, resource, sys, time
import wolfsymb as w
x = w.symbol("x")
f = w.parse("4 * x * atan(cos(2 * x + 1)) - 4 * sin(2 * x + 1) * (x^2 + 1) / (cos(2 * x + 1)^2 + 1) - 3 * exp(-(x + 1)) / cos(exp(-(x + 1)))^2")
st, F = w.risch.risch_integrate(f, x)
d = w.diff(F, x) - f
t = time.time()
if sys.argv[1] == "zero":
    r = w.parse("0"); verdict = str(w.calculus.is_zero(d, positive=True))
else:
    r = w.simplify(d); verdict = str(w.leaf_count(r))
sec = time.time() - t
mags = []
for k in (37, 91, 154):
    pt = w.rational(k, 100)
    diff = w.evaluate(w.substitute(d - r, {x: pt}), backend="arb", digits=30)
    mags.append(max(abs(float(diff.real)), abs(float(diff.imag))))
print(json.dumps({"verdict": verdict, "sec": sec, "mb": resource.getrusage(resource.RUSAGE_SELF).ru_maxrss / (2**20 if sys.platform == "darwin" else 2**10),
                  "mags": mags}))
"""


@pytest.mark.skipif(not os.environ.get("WOLFSYMB_SLOW"), reason="slow: set WOLFSYMB_SLOW=1")
@pytest.mark.parametrize("mode", ["zero", "simplify"])
def test_w1015_zero_test_reproducer_is_bounded(mode):
    out = subprocess.run([sys.executable, "-c", _REPRO, mode], capture_output=True, text=True, timeout=300)
    assert out.returncode == 0, out.stderr[-2000:]
    r = json.loads(out.stdout.strip().splitlines()[-1])
    assert r["mb"] < 500, r
    assert r["sec"] < 120, r
    if mode == "zero":
        assert r["verdict"] == "False"
        assert max(r["mags"]) > 1, r            # d is not zero: the witness at x = 0.91 is 11.4
    else:
        assert all(m < 1e-20 for m in r["mags"]), r   # simplify's result equals the difference at three points, 30 digits
