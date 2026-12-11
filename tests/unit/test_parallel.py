"""E1 of the open-items plan: parallelTable, parallelSum and parallelMap in worker processes (wolfsymb.parallel)."""

import io

import pytest

from wolfsymb import parallel
from wolfsymb.errors import ScriptError
from wolfsymb.script import Interpreter


@pytest.fixture(scope="module", autouse=True)
def pool():
    parallel.set_workers(3)
    yield
    parallel.shutdown()
    parallel._POOL["n"] = None


def run(text, it=None):
    it = it or Interpreter(io.StringIO())
    it.run(text, "<test>")
    return it


def test_parallel_table_equals_table_and_sees_definitions():
    it = run("work(n) := expand((a + b + n)^(5 + n))\nc := 7\n"
             "seq := table[n : 1 .. 12](work(n) + c)\npar := parallelTable[n : 1 .. 12](work(n) + c)\n")
    assert it.env["par"] == it.env["seq"]
    it = run("nested := parallelTable[i : 1 .. 3](table[j : 1 .. 2](i*10 + j))\n", it)
    assert [[int(str(x)) for x in r] for r in it.env["nested"]] == [[11, 12], [21, 22], [31, 32]]
    it = run("over := parallelTable[x : list(a, b^2, 3)](x^2)\n", it)
    assert [str(v) for v in it.env["over"]] == ["a^2", "b^4", "9"]


def test_parallel_sum_and_map():
    it = run("s := parallelSum[k : 1 .. 200](k^3)\npm := parallelMap(n |-> n^2 + 1, list(1, 2, 3, 4, 5))\n"
             "sq(x) := x^2\npm2 := parallelMap(sq, list(4, 5, 6))\n")
    assert str(it.env["s"]) == str((200 * 201 // 2) ** 2)
    assert [str(v) for v in it.env["pm"]] == ["2", "5", "10", "17", "26"]
    assert [str(v) for v in it.env["pm2"]] == ["16", "25", "36"]


def test_memo_values_from_workers_reach_the_session():
    it = run("f(n) := setCase(f(n), n^3 + 1)\nr := parallelTable[n : 1 .. 9](f(n))\n")   # f[n_] := f[n] = ...
    cases = it.env["f"].cases
    assert len(cases) == 9 and str(it.env["r"][4]) == "126"


def test_errors_in_workers_are_reported():
    with pytest.raises(ScriptError):
        run("bad := parallelTable[n : 1 .. 6](1/(n - 3))\n")


def test_one_worker_or_one_value_runs_sequentially():
    parallel.set_workers(1)
    try:
        assert str(run("one := parallelTable[n : 1 .. 3](n^2)\n").env["one"][2]) == "9"
    finally:
        parallel.set_workers(3)
    assert parallel.evaluate_chunks(Interpreter(io.StringIO()), {}, "n", [1], {"atom": "int", "value": "1"}) is None
