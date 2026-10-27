"""Exact powers too large for memory raise a coded budget error instead of killing the process (W7-4).

(2^n + 3^n)^n at n = 10^6 used to abort inside GMP (SIGFPE) from substitute and evaluate. The calls run in a
subprocess, so a regression shows as a dead child rather than a dead test run."""
import subprocess
import sys

import pytest

import wolfsymb as w
from wolfsymb.errors import ExpansionBudgetExceeded

CHILD = r"""
import wolfsymb as w
from wolfsymb.errors import ExpansionBudgetExceeded
n = w.symbols("n")[0]
e = w.parse("(2^n + 3^n)^n")
for f in (lambda: w.substitute(e, {n: w.number(10**6)}), lambda: w.evaluate(w.substitute(e, {n: 10**6}))):
    try:
        f()
        print("no error")
    except ExpansionBudgetExceeded as ex:
        print(ex.code)
"""


def test_huge_power_survives_in_a_subprocess():
    proc = subprocess.run([sys.executable, "-c", CHILD], capture_output=True, text=True, timeout=300)
    assert proc.returncode == 0, proc.stderr[-2000:]
    assert proc.stdout.split() == ["E_BUDGET_EXPANSION", "E_BUDGET_EXPANSION"]


@pytest.mark.parametrize("text", ["2^(10^12)", "(3/7)^(10^11)", "(1 + I)^(10^10)"])
def test_huge_power_raises(text):
    with pytest.raises(ExpansionBudgetExceeded):
        w.parse(text)


def test_powers_of_units_and_moderate_powers_stay_exact():
    assert str(w.parse("(-1)^(10^12)")) == "1"
    assert str(w.parse("I^(10^12 + 1)")) == "I"
    assert w.parse("3^100000").kind == "number"
