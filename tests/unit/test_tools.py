"""Kernel tools for search and learning (wolf_neural_module upstream requests)."""

import threading
import time

import pytest

import wolfsymb as ws
from wolfsymb.errors import TimeBudgetExceeded, UnsupportedDomainError

x, y, z, a, b = ws.symbols("x y z a b")


def test_paths_and_rebuild():
    e = 3 + 2 * x * y + ws.sin(x) ** 2
    assert ws.rebuild(e, e.args) == e
    for i, arg in enumerate(e.args):
        assert ws.subexpr(e, [i]) == arg
    shared = ws.sin(x) + ws.sin(x) ** 2
    i = shared.args.index(ws.sin(x))
    assert ws.replace_at(shared, [i], y) == y + ws.sin(x) ** 2       # one occurrence only
    assert ws.replace(shared, ws.sin(x), y) == y + y**2               # every occurrence
    with pytest.raises(UnsupportedDomainError):
        ws.subexpr(e, [9])


def test_stats_and_poly_info():
    s = ws.stats(x**2 + 3 * x * y - 1 / (z + 1))
    assert s["term_count"] == 3 and s["rational_in_symbols"] and not s["polynomial"]
    assert s["leaf_count"] == ws.leaf_count(x**2 + 3 * x * y - 1 / (z + 1))
    p = ws.poly_info((2 * x + 4 * y) ** 3)
    assert p["degrees"] == [3, 3] and p["total_degree"] == 3 and p["term_count"] == 4
    assert p["content"] == 8 and p["numeric_coefficients"]
    assert ws.poly_info(a * x**2 + x, [x])["numeric_coefficients"] is False


def test_digest_is_stable_across_processes():
    import subprocess
    import sys

    code = "import wolfsymb as ws; x, y = ws.symbols('x y'); print(ws.digest((x + y)**2 / (x - 1)))"
    outs = {subprocess.run([sys.executable, "-c", code], capture_output=True, text=True,
                           env={"PYTHONHASHSEED": s}, check=True).stdout.strip() for s in ("0", "7")}
    assert len(outs) == 1
    assert outs.pop() == ws.digest((x + y) ** 2 / (x - 1))
    assert ws.digest(x + y) != ws.digest(ws.symbol("x", positive=True) + y)


def test_leaf_count():
    assert ws.leaf_count(x) == 1
    assert ws.leaf_count(x - y) == 5
    assert ws.leaf_count(x / 2) == 5
    assert ws.leaf_count(1 / (x + 1) ** 2) == 5
    assert ws.leaf_count(ws.exp(x)) == 3
    assert ws.leaf_count(ws.I * x) == 5


def test_transformations():
    assert ws.numerator(x / 2 + 1 / y) == x * y + 2
    assert ws.denominator(x / 2 + 1 / y) == 2 * y
    assert ws.factor_terms(6 * x**2 + 4 * x) == 2 * x * (3 * x + 2)
    assert ws.collect(a * x + b * x + 1, x) == (a + b) * x + 1
    assert ws.collect(x / (a + 1) + x / (a - 1), x, "together") == 2 * a * x / (a**2 - 1)
    assert ws.apart(1 / (x * (x + 1)), x) == 1 / x - 1 / (x + 1)
    assert ws.apart(1 / ((x - a) * (x - b)), x) == 1 / ((a - b) * (x - a)) - 1 / ((a - b) * (x - b))
    with pytest.raises(ValueError):
        ws.collect(x, x, "simplify")


def test_merge_terms():
    e = 1 / x + 1 / (x + 1) + y
    i, j = e.args.index(1 / x), e.args.index(1 / (x + 1))
    assert ws.merge_terms(e, [i, j]) == (2 * x + 1) / (x**2 + x) + y
    f = x / (x**2 - 1) + 1 + y
    pick = [f.args.index(x / (x**2 - 1)), f.args.index(ws.number(1))]
    assert ws.merge_terms(f, pick, "apart", x) == ws.apart(x / (x**2 - 1) + 1, x) + y
    with pytest.raises(UnsupportedDomainError):
        ws.merge_terms(e, [i])


def test_predicates():
    assert ws.is_expanded(x**2 + 2 * x + 1) and not ws.is_expanded((x + 1) ** 2)
    assert ws.is_together((x + 1) / x) and not ws.is_together(1 + 1 / x)
    assert ws.is_factored((x - 1) * (x + 1)) and not ws.is_factored(x**2 - 1)
    assert ws.is_apart(1 / x - 1 / (x + 1), x) and not ws.is_apart(1 / (x * (x + 1)), x)
    assert ws.is_collected((a + b) * x + 1, x)


def test_evaluate_mod():
    p = 1000003
    r = ws.evaluate_mod(x**2 - 1 / (y + 1), [x, y], [[2, 3], [1, p - 1]], p)
    assert r[0] == (4 - pow(4, -1, p)) % p and r[1] is None
    q = 1000033  # = 1 mod 4: I exists
    assert ws.evaluate_mod((x + ws.I) * (x - ws.I) - x**2, [x], [[5]], q) == [1]


def test_time_limits():
    big = (1 + x + y + a) ** 14 * ((1 + x + y + a) ** 14 + 1) / (x + y + 3) ** 5
    with pytest.raises(TimeBudgetExceeded):
        ws.together(big, budget=ws.budget(seconds=1e-9))
    with pytest.raises(TimeBudgetExceeded):
        with ws.time_limit(1e-9):
            ws.factor(x**4 - y**4)
    assert ws.factor(x**2 - 1) == (x - 1) * (x + 1)  # limits are restored afterwards
    with ws.time_limit(30):
        with ws.time_limit(60):
            assert 0 < ws._core.deadline_remaining() <= 30  # nested limits only shorten


def test_interrupt_from_another_thread():
    s = ws.symbol("s")
    done = {}

    def work():
        try:
            with ws.time_limit(60):
                ws.series(ws.exp(ws.exp(s) * ws.function("q1", 1)(s + 3)), s, 0, 30)
            done["result"] = "finished"
        except TimeBudgetExceeded:
            done["result"] = "interrupted"

    t = threading.Thread(target=work)
    t.start()
    time.sleep(0.2)
    ws.interrupt_all()
    t.join(30)
    assert done.get("result") == "interrupted"


def test_capabilities():
    c = ws.capabilities()
    assert c["digest_scheme"] == "wolfsymb-digest-v1"
    assert all(c["functions"].values()), [k for k, v in c["functions"].items() if not v]
