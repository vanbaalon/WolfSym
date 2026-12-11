"""E2 of the open-items plan: pausing inside a long kernel loop (C++ cancellation points), resuming it, and
aborting it while paused."""

import threading
import time

import pytest

from wolfsymb import _core, api, script
from wolfsymb.errors import OperationAborted

BIG = "(" + " + ".join(f"b{i}" for i in range(130)) + ")^4"   # term streams, 12.5 million terms, ~10 s


def _wait(pred, timeout=20):
    end = time.monotonic() + timeout
    while time.monotonic() < end:
        if pred():
            return True
        time.sleep(0.01)
    return False


def test_pause_freezes_and_resume_continues_a_kernel_loop():
    e = api.parse("(" + " + ".join(f"c{i}" for i in range(130)) + ")^3")      # ~1 s
    out = {}
    t = threading.Thread(target=lambda: out.setdefault("r", api.expand(e)))
    t.start()
    try:
        assert _wait(lambda: _core.progress()["active"] and _core.progress()["done"] > 0)
        script.pause(True)
        assert _wait(lambda: _core.pause_state()["paused_threads"] >= 1)
        a = _core.progress()["done"]
        time.sleep(0.3)
        assert _core.progress()["done"] == a                    # nothing moves while paused
    finally:
        script.pause(False)
        t.join(60)
    assert _core.term_count(out["r"]) == 132 * 131 * 130 // 6
    assert _core.pause_state() == {"requested": False, "paused_threads": 0}


def test_abort_stops_a_paused_kernel_loop():
    e = api.parse(BIG)
    c = api.AbortController()
    err = {}

    def run():
        try:
            with api.abort_scope(c):
                api.expand(e)
        except OperationAborted as ex:
            err["e"] = ex

    t = threading.Thread(target=run)
    t.start()
    try:
        assert _wait(lambda: _core.progress()["active"] and _core.progress()["done"] > 0)
        script.pause(True)
        assert _wait(lambda: _core.pause_state()["paused_threads"] >= 1)
        t0 = time.monotonic()
        c.abort()
        t.join(10)
        assert not t.is_alive() and "e" in err and time.monotonic() - t0 < 2
    finally:
        script.pause(False)
        t.join(30)
