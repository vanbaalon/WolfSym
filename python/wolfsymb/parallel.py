"""Parallel evaluation in a session (open-items plan E1): parallelTable, parallelSum, parallelMap.

    parallelTable[n : 1 .. 6](rho(26, n, 6))        Mathematica: ParallelTable[rho[26, n, 6], {n, 1, 6}]
    parallelSum[k : 1 .. 100](term(k))               ParallelSum[term[k], {k, 1, 100}]
    parallelMap(f, list(...))                        ParallelMap[f, {...}]

The values of the outermost iterator are split into chunks and evaluated by worker processes. Each worker restores
the session's state (bindings, user functions with their memo tables, assumptions: the checkpoint format) once per
state and keeps it between chunks, so the bodies see the same definitions as the session. Results come back in
order, so a parallel table equals the sequential one. Memo values a worker stores (f[n] = ...) are merged back into
the session's functions, as if the session had computed them. Output printed by a worker is lost.

Workers are separate processes (python -m wolfsymb.parallel, fed pickled tasks on their standard input; not forked,
since the session runs threads) and are reused across calls; the first call pays their start-up (about a second). Their number is min(cores, 8) by default, set with set_workers(n) or the environment
variable WOLFSYMB_PARALLEL_WORKERS; 1 makes every parallel form sequential. Inside a worker, and for fewer than two
values, the forms run sequentially. An abort of the calling scope stops the workers.
"""

from __future__ import annotations

import hashlib
import os
import pickle
import threading

__all__ = ["set_workers", "workers", "shutdown", "evaluate_chunks"]

_LOCK = threading.Lock()
_POOL = {"executor": None, "n": None}
_STATE_KEYS = ("env", "assumed", "generators", "index_ranges", "default_range", "defined_at")
IN_WORKER = False


def workers() -> int:
    n = _POOL["n"]
    if n is None:
        n = int(os.environ.get("WOLFSYMB_PARALLEL_WORKERS") or min(os.cpu_count() or 1, 8))
    return max(1, n)


def set_workers(n: int) -> int:
    """The number of worker processes for later parallel forms (1: sequential); restarts the pool."""
    shutdown()
    _POOL["n"] = max(1, int(n))
    return _POOL["n"]


def shutdown():
    with _LOCK:
        procs = _POOL.get("procs") or []
        _POOL["procs"] = None
    for w in procs:
        w.kill()
    for old in _POOL.pop("files", []):
        try:
            os.remove(old)
        except OSError:
            pass


class _Worker:
    """One worker process (python -m wolfsymb.parallel), fed length-prefixed pickles on its stdin."""

    def __init__(self):
        import subprocess
        import sys
        self.p = subprocess.Popen([sys.executable, "-m", "wolfsymb.parallel"], stdin=subprocess.PIPE,
                                  stdout=subprocess.PIPE, stderr=subprocess.DEVNULL, start_new_session=True)
        self.lock = threading.Lock()

    def call(self, task):
        data = pickle.dumps(task, protocol=pickle.HIGHEST_PROTOCOL)
        with self.lock:
            self.p.stdin.write(len(data).to_bytes(8, "little") + data)
            self.p.stdin.flush()
            head = self.p.stdout.read(8)
            if len(head) < 8:
                raise RuntimeError("a parallel worker exited")
            body = self.p.stdout.read(int.from_bytes(head, "little"))
        ok, value = pickle.loads(body)
        if not ok:
            raise value
        return value

    def alive(self):
        return self.p.poll() is None

    def kill(self):
        try:
            self.p.kill()
            self.p.wait(5)
        except Exception:  # noqa: BLE001
            pass


def _workers():
    with _LOCK:
        procs = _POOL.get("procs")
        if not procs or any(not w.alive() for w in procs):
            for w in procs or []:
                w.kill()
            procs = _POOL["procs"] = [_Worker() for _ in range(workers())]
            if not _POOL.get("atexit"):
                import atexit
                atexit.register(shutdown)
                _POOL["atexit"] = True
        return procs


def _serve():
    """The worker loop: read a task, run it, write (ok, value)."""
    import sys
    import wolfsymb.parallel as lib       # this file runs as __main__: mark the library module
    lib.IN_WORKER = True
    import wolfsymb.script  # noqa: F401
    inp, out = sys.stdin.buffer, sys.stdout.buffer
    sys.stdout = sys.stderr            # printed output of the bodies must not corrupt the channel
    while True:
        head = inp.read(8)
        if len(head) < 8:
            return
        task = pickle.loads(inp.read(int.from_bytes(head, "little")))
        try:
            res = (True, _run_chunk(*task))
        except BaseException as ex:  # noqa: BLE001 - reported to the session
            try:
                pickle.dumps(ex)
                res = (False, ex)
            except Exception:  # noqa: BLE001
                res = (False, RuntimeError(f"{type(ex).__name__}: {ex}"))
        data = pickle.dumps(res, protocol=pickle.HIGHEST_PROTOCOL)
        out.write(len(data).to_bytes(8, "little") + data)
        out.flush()


# ---------------------------------------------------------------- the worker side

_W = {"digest": None, "it": None}


def _restore(digest, path):
    if _W["digest"] == digest:
        return _W["it"]
    import io
    from .script import Interpreter
    with open(path, "rb") as fh:
        state = pickle.load(fh)
    it = Interpreter(io.StringIO(), keep_going=False)
    for k, v in state.items():
        if isinstance(v, dict) and isinstance(getattr(it, k, None), dict):
            getattr(it, k).clear()
            getattr(it, k).update(v)
        else:
            setattr(it, k, v)
    _W["digest"], _W["it"] = digest, it
    return it


def _memo_sizes(env):
    from .script import UserFunction
    out = {}
    for name, f in env.items():
        if isinstance(f, UserFunction):
            out[name] = {"": len(f.cases), **{str(k): len(g.cases) for k, g in f.others.items()}}
    return out


def _new_memo(env, before):
    """Memo entries (f[n] = ...) added since `before`, per function and arity."""
    from .script import UserFunction
    out = {}
    for name, f in env.items():
        if not isinstance(f, UserFunction):
            continue
        b = before.get(name, {})
        for key, g in [("", f)] + [(str(k), g) for k, g in f.others.items()]:
            if len(g.cases) > b.get(key, 0):
                items = list(g.cases.items())[b.get(key, 0):]
                out.setdefault(name, {})[key] = items
    return out


def _run_chunk(digest, path, local, body, name, values, mode):
    from . import script
    from .script import Scope
    it = _restore(digest, path)
    before = _memo_sizes(it.env)
    out = []
    outer, script._CURRENT = script._CURRENT, it      # function values apply through the current interpreter
    try:
        for v in values:
            env = Scope(None, dict(local, **{name: v}))
            out.append(it.eval(body, env))
    finally:
        script._CURRENT = outer
    if mode == "sum":
        from .script import _broadcast
        from . import api
        total = api.number(0)
        for r in out:
            total = _broadcast("+", total, r)
        out = [total]
    return out, _new_memo(it.env, before)


# ---------------------------------------------------------------- the session side

def _state(it):
    state = {k: getattr(it, k) for k in _STATE_KEYS if hasattr(it, k)}
    state = {k: (dict(v) if isinstance(v, dict) else v) for k, v in state.items()}
    state["env"] = {k: v for k, v in state["env"].items() if k != "previousResult"}
    blob = pickle.dumps(state, protocol=pickle.HIGHEST_PROTOCOL)
    return hashlib.sha256(blob).hexdigest(), blob


def _locals(env):
    """The local bindings of a scope chain (innermost wins), or None for a sealed scope."""
    from .script import Scope
    chain = []
    s = env if isinstance(env, Scope) else None
    while s is not None:
        if s.sealed:
            return None
        chain.append(dict(s))
        s = s.parent
    out = {}
    for d in reversed(chain):
        out.update(d)
    return out


def _merge_memo(it, memo):
    from .script import UserFunction
    for name, per in memo.items():
        f = it.env.get(name)
        if not isinstance(f, UserFunction):
            continue
        for key, items in per.items():
            g = f if key == "" else f.others.get(int(key))
            if g is None:
                continue
            for k, v in items:
                g.cases.setdefault(k, v)


def evaluate_chunks(it, env, name, values, body, mode="table"):
    """The body for each value of `name`, in worker processes; None when the call should run sequentially
    (inside a worker, one worker, fewer than two values, a sealed scope or state that cannot be pickled)."""
    from . import api
    values = list(values)
    n = workers()
    if IN_WORKER or n < 2 or len(values) < 2:
        return None
    local = _locals(env)
    if local is None:
        return None
    try:
        digest, blob = _state(it)
        pickle.dumps((local, body, values), protocol=pickle.HIGHEST_PROTOCOL)
    except Exception:  # noqa: BLE001 - a value that does not pickle: run sequentially
        return None
    import tempfile
    path = os.path.join(tempfile.gettempdir(), f"wolfsymb-parallel-{os.getpid()}-{digest[:16]}.pkl")
    if not os.path.exists(path):          # the state once, in a file the workers read once per state
        for old in _POOL.setdefault("files", []):
            try:
                os.remove(old)
            except OSError:
                pass
        _POOL["files"] = [path]
        with open(path + ".tmp", "wb") as fh:
            fh.write(blob)
        os.replace(path + ".tmp", path)
    procs = _workers()
    k = min(len(values), len(procs) * 4)        # several chunks per worker evens out unequal costs
    chunks = [values[i * len(values) // k:(i + 1) * len(values) // k] for i in range(k)]
    tasks = [(digest, path, local, body, name, c, mode) for c in chunks if c]
    results: list = [None] * len(tasks)
    errors: list = []
    nxt = [0]

    def feed(w):
        while not errors:
            with _LOCK:
                i = nxt[0]
                nxt[0] += 1
            if i >= len(tasks):
                return
            try:
                results[i] = w.call(tasks[i])
            except BaseException as ex:  # noqa: BLE001
                errors.append(ex)
                return

    threads = [threading.Thread(target=feed, args=(w,), daemon=True) for w in procs]
    for t in threads:
        t.start()
    try:
        while any(t.is_alive() for t in threads):
            for t in threads:
                t.join(0.05)
            api.check_abort()
    except BaseException:
        errors.append(None)
        shutdown()                               # running chunks cannot be cancelled: stop the workers
        raise
    if errors:
        e = errors[0]
        from .errors import ScriptError, WolfSymbError
        if isinstance(e, WolfSymbError):
            raise e
        raise ScriptError(f"parallel evaluation failed in a worker: {e}") from None
    out = []
    for vals, memo in results:
        _merge_memo(it, memo)
        out.extend(vals)
    return out


if __name__ == "__main__":
    import wolfsymb.parallel
    wolfsymb.parallel._serve()
