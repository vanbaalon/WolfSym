"""Interpreter shutdown: the process must exit with its own status, never a segfault.

Root cause of the old crash (reproduced 2026-10-26, see docs/implementation-log.md): kernel caches held in
function-local statics (the polylog MZV cache, the MZV reduction tables, the eta word caches, the context registry,
the tensor group table) were destroyed by exit() while a thread that had released the GIL -- a daemon thread, or the
pool workers it feeds -- was still inside the kernel using them (SIGSEGV in exit(), in 60% of runs of the hammer
below). They are now immortal. The hammer is probabilistic, so it runs in several processes at once; the other
cases are smoke tests of the paths that were reported (uncaught exceptions, hpl in script runs, live pools)."""

import os
import signal
import subprocess
import sys
import textwrap
from pathlib import Path

import pytest

ROOT = Path(__file__).resolve().parents[2]


def _env():
    env = dict(os.environ)
    env["PYTHONPATH"] = os.pathsep.join([str(ROOT)] + ([env["PYTHONPATH"]] if env.get("PYTHONPATH") else []))
    return env


def _spawn(code: str, *args: str):
    return subprocess.Popen([sys.executable, "-X", "faulthandler", "-c", textwrap.dedent(code), *args],
                            stdout=subprocess.PIPE, stderr=subprocess.PIPE, text=True, env=_env(), cwd=str(ROOT))


def _finish(p, timeout=120):
    try:
        out, err = p.communicate(timeout=timeout)
    except subprocess.TimeoutExpired:
        p.kill()
        out, err = p.communicate()
        pytest.fail(f"subprocess hung at exit:\n{err[-2000:]}")
    return p.returncode, out, err


def _assert_clean(rc, err, expected):
    assert rc != -signal.SIGSEGV and rc != -signal.SIGABRT and rc != -signal.SIGBUS, f"crashed ({rc}):\n{err[-3000:]}"
    assert "Fatal Python error" not in err and "Segmentation fault" not in err, err[-3000:]
    assert rc == expected, f"exit status {rc}, expected {expected}:\n{err[-3000:]}"


HAMMER = """
    import itertools, sys, threading, time
    from wolfsymb import _core

    ws = [list(w) for k in range(2, 11) for w in itertools.product([1, 2, 3], repeat=k) if w[0] >= 2][:20000]
    _core.polylog_mzv(ws, 15, 0)                  # fill the MZV cache (20,000 entries)
    big = ws * 20

    def hammer():                                 # daemon threads looking the cache up, GIL released, at exit
        while True:
            _core.polylog_mzv(big, 15, 0)

    for _ in range(int(sys.argv[1])):
        threading.Thread(target=hammer, daemon=True).start()
    time.sleep(float(sys.argv[2]))
    if sys.argv[3] == "raise":
        raise RuntimeError("uncaught on purpose")
"""


def test_exit_while_daemon_threads_are_inside_the_kernel():
    # before the fix 37 of 60 such processes died with SIGSEGV in exit(): four of them catch it almost surely
    runs = [("4", "0.7", "exit"), ("4", "0.9", "raise"), ("4", "1.1", "exit"), ("3", "0.8", "exit")]
    procs = [(_spawn(HAMMER, *r), r) for r in runs]
    for p, r in procs:
        rc, _, err = _finish(p)
        _assert_clean(rc, err, 1 if r[2] == "raise" else 0)


HEAVY = """
    import sys, threading
    import numpy as np
    import wolfsymb as w
    from wolfsymb import api, polylog
    from wolfsymb.hypergeom.fast import hyper_fast

    x = w.symbols("x")[0]
    r = w.rational
    w.evaluate(w.hpl(r(1, 2), 0, 1, 1), backend="arb")
    polylog.mzv_batch([(5, 3), (3, 2, 2), (2, 1, 1, 2)], digits=60)
    polylog.hpl_batch([(0, 1, 1), (1, 0, 1, 1)], r(1, 3), digits=40)
    w.evaluate_batch([w.hpl(x, 0, 1, 1) * w.exp(x)], [x], [[r(k, 41)] for k in range(1, 60)], digits=40)
    w.evaluate_batch([w.hpl(x, 0, 1, 1)], [x], [[r(k, 7)] for k in range(1, 4000)], digits=30, time_limit=0.02)
    z = np.random.default_rng(1).uniform(-30, 30, 20000) * (1 + 1j)
    hyper_fast("u", (1 / 3, 0.5), z, threads=None)
    hyper_fast("2f1", (1 / 3, 0.5, 1.25), z, threads=None)
    try:
        with api.time_limit(0.01):
            w.evaluate(w.hpl(r(1, 3), 0, 1, 1, 0, 1, 1, 0, 1), backend="arb", digits=3000)
    except Exception:
        pass
    keep = [w.hpl(x, 0, 1) + k for k in range(100)]       # live expressions released at finalization
    if sys.argv[1] == "raise":
        raise RuntimeError("uncaught on purpose")
"""


@pytest.mark.parametrize("mode,status", [("exit", 0), ("raise", 1)])
def test_exit_after_numerics_pools_and_uncaught_exception(mode, status):
    rc, _, err = _finish(_spawn(HEAVY, mode))
    _assert_clean(rc, err, status)
    if mode == "raise":
        assert "RuntimeError: uncaught on purpose" in err


def test_script_runs_with_hpl_and_failing_statements(tmp_path):
    script = tmp_path / "shutdown.ws"
    script.write_text("h := hpl(1/2, 0, 1, 1)\n"
                      "show(N(hpl(1/3, 0, 1, 1, 0, 1)))\n"
                      "s := series[x -> 0](hpl(x, 0, 1, 1)) @ need(order(6))\n"
                      "show(s)\n"
                      "b := 1/0\n"
                      "zz := list(1, 2)[7]\n", encoding="utf-8")
    runs = [([], 2), (["--keep-going"], 1), (["--json"], 1)]
    procs = [(subprocess.Popen([sys.executable, "-X", "faulthandler", "-m", "wolfsymb", "run", *flags, str(script)],
                               stdout=subprocess.PIPE, stderr=subprocess.PIPE, text=True, env=_env(),
                               cwd=str(ROOT)), status) for flags, status in runs]
    for p, status in procs:
        rc, _, err = _finish(p)
        _assert_clean(rc, err, status)
