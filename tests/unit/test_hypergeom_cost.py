"""Planner cost-model regression check (gap 7): predicted execution costs against measured times on a subset of the
calibration cases of tests/benchmarks/hypergeom_bench.py (h_cost; the full table in docs_external/hypergeometric.md).

Timings vary with the machine and its load, so the check is relative: every ratio predicted / measured, divided by
the median ratio of the subset, must lie within a factor 3.5 (the calibration reached 0.48 .. 2.24 absolute on all 33
cases; before it, 1000-step recurrences were off by x40 including planning and 3F2 transport near z = 1 by x2.4-2.9)."""

from fractions import Fraction as R
from statistics import median

import pytest

from tests.benchmarks.hypergeom_bench import cost_cases, h_cost
from wolfsymb import hyper_plan, hypergeometric2F1

SUBSET = ("2F1 Euler anchor 80d", "2F1 c-10 reduction 41d", "U a-shifts 50d", "2F1 forward recurrence 100 steps",
          "2F1 minimal recurrence 100 steps", "2F1 transport z=9/10", "3F2 transport z=99/100", "3F2 transport z=2",
          "1F1 transport z=10", "3F2 arb z=99/100", "3F2 unit argument z=999/1000", "2F1 transformation z=3+i")


def test_cost_model_against_measurements():
    cases = [c for c in cost_cases() if c[0] in SUBSET]
    assert len(cases) == len(SUBSET)
    res = h_cost(cases, repeat=3, verbose=False)
    ratios = {r["case"]: r["ratio"] for r in res["cases"]}
    m = median(ratios.values())
    off = {k: round(v / m, 2) for k, v in ratios.items() if not 1 / 3.5 <= v / m <= 3.5}
    assert not off, f"cost model off (ratio / median {m:.2f}): {off}"


def test_long_shift_anchors_are_pruned_while_planning():
    """The anchor search skips anchors whose lower bound cannot win (it used to build 1000-step exact reductions for
    rejected anchors: 0.8 s of planning for a 46 ms evaluation)."""
    F = hypergeometric2F1(R(1, 3), R(1, 2), R(3, 4) - 1000, R(1, 2))
    plan = hyper_plan(F, digits=30, method="parameter_shifts")
    assert plan.chosen.params["mode"] == "recurrence" and "pruned by their lower bound" in plan.chosen.reason
    assert plan.planning_us is not None and plan.estimated_cost < 2e5
    # the minimal solution beyond 3000 digits of loss falls back to Arb at the target: its cost is Arb's
    G = hypergeometric2F1(R(1, 3), R(1, 2), R(3, 4) + 1000, R(1, 10))
    pg = hyper_plan(G, digits=30, method="parameter_shifts", anchor=(0, 0, -1000))
    assert pg.chosen.params["direction"] == "fallback" and pg.estimated_cost < 5000


@pytest.mark.parametrize("n", [300])
def test_minimal_recurrence_keeps_the_rigorous_enclosure(n):
    """The interval product is a rigorous enclosure; an mpmath Olver value outside it is reported, not fatal."""
    from wolfsymb import evaluate, hyper_eval
    F = hypergeometric2F1(R(1, 3), R(1, 2), R(3, 4) + n, R(1, 10))
    r = hyper_eval(F, digits=30, method="parameter_shifts", anchor=(0, 0, -n))
    assert r.agrees_with(hyper_eval(F, digits=40), 28)
    assert abs(complex(r.value) - complex(evaluate(F, backend="arb", digits=30))) < 1e-25
