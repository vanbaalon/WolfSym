"""The side channel of a WolfSymb session (PLAN-V4 §9: observable, interruptible jobs; tools for agents).

A `wolfsymb mathematica-server` (the session behind the Mathematica package) listens on a Unix socket
<control dir>/<pid>.sock and watches <pid>.cmd, so that an agent, a shell or a second program can work with the
session while its own client (a Mathematica kernel) is blocked in a long call:

    wolfsymb session list                           running sessions, busy or idle, and where they are
    wolfsymb session PID where                      statement, user functions, operations, C++ call
    wolfsymb session PID pause | resume | cancel    pause at the next function call; cancel keeps the session
    wolfsymb session PID profile on                 sample a profile from now on (also of the running call)
    wolfsymb session PID memo rho                   which arguments of rho are already computed, with sizes
    wolfsymb session PID describe 'QmackRules[26]'  size, kind, terms, symbols of a value, without moving it
    wolfsymb session PID terms 'kernelSeries[26, 6, tsubL[26]][[3]]' --offset 0 --limit 5
    wolfsymb session PID eval 'Length[QmackRules[26]]'   evaluate beside the running call (sees its definitions)
    wolfsymb session PID checkpoint /path/state.pkl  save definitions and memo values now, while it runs
    wolfsymb session PID ops                        every operation with its arguments

Each request is one JSON object per line on the socket, {"op": ..., ...}; each answer one JSON object
{"ok": true, "output": ...} or {"ok": false, "error": {...}}. The same operations are the MCP tool `session`
(wolfsymb.agent) and, from Mathematica between calls, WolfSymbSession[op, args].

Side evaluations run in the socket thread with the session's definitions and values (they may add memo values; they
do not pause). Read-only by intent: they must not redefine what the running call uses.
"""

from __future__ import annotations

import json
import os
import socket
import threading

__all__ = ["OPS", "dispatch", "serve_socket", "request", "list_sessions", "main"]

OPS = {
    "where": "where the running call is: statement, user functions, operations, library frames, C++ call",
    "stats": "elapsed, CPU, memory, requests served, definitions",
    "pause": "pause the running call at its next statement or user-function call",
    "resume": "resume a paused call",
    "cancel": "stop the running call at its next check; the session keeps its definitions and memo values",
    "profile": "{on: true|false, interval_ms}: sampled profile from now on (also of the running call)",
    "monitor": "{interval, profile}: rewrite <control dir>/<pid>.status.json every interval seconds",
    "definitions": "the session's definitions: name, kind, rules, memo values",
    "memo": "{name, limit}: the arguments already computed for a function, with the size of each value",
    "describe": "{expr}: a value of the session (Mathematica text: a name, QmackRules[26], ...) summarised: kind, "
                "head, terms, leaf count, bytes, symbols, preview",
    "terms": "{expr, offset, limit}: the terms of a sum (or the elements of a list), as text, a page at a time",
    "value": "{expr, max_chars}: the value as Mathematica text, truncated",
    "compare": "{a, b}: terms only in a, only in b, and whether a - b is zero",
    "eval": "{input, seconds, max_chars}: evaluate Mathematica input beside the running call",
    "checkpoint": "{path}: save the definitions, values and memo values now (WolfSymbRestore reads it)",
    "tool": "{name, arguments}: an agent tool: search, spec, check, explain, run",
    "ops": "this list",
    "configure": "{status_file, status_interval, profile, profile_interval_ms}: as the server's configure request",
}


# ---------------------------------------------------------------- evaluation helpers

def isolated_env(env: dict) -> dict:
    """A copy of the session bindings for a side evaluation (open-items plan E3): new names, memo values
    (f[n] = ...), cached calls and redefinitions stay in the copy. User functions are cloned with their own memo
    tables, and a function whose definitions refer to the session's bindings refers to the copy instead (so a call
    from one user function to another reaches the clone). Values themselves are immutable and shared."""
    from .script import UserFunction
    side: dict = {}
    seen: dict = {}

    def remap(x):
        return side if x is env else x

    def clone(f):
        c = seen.get(id(f))
        if c is not None:
            return c
        c = UserFunction.__new__(UserFunction)
        seen[id(f)] = c
        c.__dict__.update(f.__dict__)
        c.cache = dict(f.cache)
        c.cases = dict(f.cases)
        c.env = remap(f.env)
        c.clauses = {k: tuple(remap(x) for x in v) if isinstance(v, tuple) else v for k, v in f.clauses.items()}
        c.var_clauses = [tuple(remap(x) for x in v) if isinstance(v, tuple) else v for v in f.var_clauses]
        c.others = {k: clone(v) for k, v in f.others.items()}
        return c

    for k, v in env.items():
        side[k] = clone(v) if isinstance(v, UserFunction) else v
    return side


def _side_value(server, text: str, seconds: float = 60.0):
    """The value of Mathematica input evaluated beside the running call, read-only for the session: it runs on
    isolated_env, so nothing it binds, memoizes or redefines reaches the session."""
    from . import api, script
    from .convert import convert_report
    from .errors import CompatibilityError
    script.pause_exempt()
    rep = convert_report(text, source="<side>")
    if not rep["executable"]:
        issue = next(d for d in rep["diagnostics"] if d["status"] == "unsupported")
        raise CompatibilityError(issue["message"], where=issue["where"])
    it0 = server.session.it
    it = script.Interpreter(server.session.out.__class__(), echo=False)
    it.echo_source = False
    it.mathematica_globals = True
    it.mathematica_heads = True
    it.env = isolated_env(it0.env)
    for k in ("assumed", "generators", "index_ranges", "default_range"):
        if hasattr(it0, k):
            v = getattr(it0, k)
            setattr(it, k, type(v)(v) if isinstance(v, (dict, set, list)) else v)
    lines = [ln for ln in rep["script"].strip().splitlines() if ln.strip() and not ln.startswith("# Converted")]
    controller = api.AbortController()
    timer = threading.Timer(seconds, controller.abort)
    timer.daemon = True
    timer.start()
    try:
        with api.abort_scope(controller):
            it.run("\n".join(lines) + "\n", "<side>")
    finally:
        timer.cancel()
    return it.env.get("previousResult")


def _text(v, limit: int):
    from .mathematica_bridge import to_mathematica_text
    t = to_mathematica_text(v)
    return (t[:limit], len(t) > limit, len(t))


def _summary(v, preview: int = 300) -> dict:
    from . import _core, api
    from .mmacompat import byte_count, leaf_count
    out = {"type": type(v).__name__}
    if isinstance(v, api.Expr):
        out["kind"] = v.kind
        if v.kind == "call":
            out["head"] = v.name
        if v.kind == "add":
            out["terms"] = _core.term_count(v)
        out["leaf_count"] = leaf_count(v)
        out["bytes"] = byte_count(v)
        syms = set()
        stack = [v]
        while stack and len(syms) < 64:
            e = stack.pop()
            if e.kind == "symbol":
                syms.add(e.name)
            elif e.kind not in ("number", "constant"):
                stack.extend(e.children)
        out["symbols"] = sorted(syms)
    elif isinstance(v, (list, tuple)):
        out["length"] = len(v)
        out["element_types"] = sorted({type(x).__name__ for x in v[:1000]})
        out["leaf_count"] = leaf_count(list(v))
    elif type(v).__name__ == "Association":
        out["length"] = len(v)
        out["keys"] = [_text(k, 80)[0] for k in v.keys()[:20]]
    text, cut, n = _text(v, preview)
    out["preview"] = text + ("…" if cut else "")
    out["text_length"] = n
    return out


def _pieces(v):
    from . import api
    if isinstance(v, api.Expr) and v.kind == "add":
        return list(v.args)                 # args include the constant term (children do not)
    if isinstance(v, (list, tuple)):
        return list(v)
    if type(v).__name__ == "Association":
        from .script import Rule
        return [Rule((k, x)) for k, x in v.items()]
    return [v]


# ---------------------------------------------------------------- the dispatcher

def dispatch(server, req: dict) -> dict:
    """One side-channel request -> its answer."""
    from .errors import UsageError, error_payload
    op = req.get("op", "where")
    try:
        if op not in OPS:
            import difflib
            raise UsageError(f"unknown side-channel op {op!r}", did_you_mean=difflib.get_close_matches(op, list(OPS), n=2))
        out = _run(server, op, req)
        return {"ok": True, "op": op, "output": out}
    except BaseException as ex:  # noqa: BLE001 - OperationAborted of a side evaluation too
        return {"ok": False, "op": op, "error": error_payload(ex)}


def _run(server, op, req):
    from . import script
    if op == "ops":
        return OPS
    if op in ("where", "stats", "cancel"):
        return server.control({"op": op, "target": req.get("target")})["output"]
    if op == "configure":
        return server.configure({k: v for k, v in req.items() if k != "op"})
    if op == "pause":
        from . import _core
        script.pause(True)     # statements, user functions and (E2) kernel loops at their next check
        import time
        time.sleep(0.05)
        return {"paused": True, "busy": server.current["id"] if server.current else None,
                "kernel": _core.pause_state()}
    if op == "resume":
        script.pause(False)
        return {"paused": False}
    if op == "profile":
        on = req.get("on", True)
        cfg = {"profile": bool(on)}
        if "interval_ms" in req:
            cfg["profile_interval_ms"] = req["interval_ms"]
        return server.configure(cfg)
    if op == "monitor":
        cfg = {"status_file": req.get("status_file") or (server._control or os.path.join(_dir(), str(os.getpid()))) +
               ".status.json", "status_interval": req.get("interval", server.status_interval)}
        if "profile" in req:
            cfg["profile"] = req["profile"]
        return server.configure(cfg)
    if op == "definitions":
        return server.session.definitions()
    if op == "memo":
        return _memo(server, str(req["name"]), int(req.get("limit", 50)))
    if op == "describe":
        return _summary(_side_value(server, str(req["expr"])))
    if op == "terms":
        from . import _core, api
        v = _side_value(server, str(req["expr"]))
        off, lim = int(req.get("offset", 0)), int(req.get("limit", 20))
        width = int(req.get("max_chars", 2000))
        if isinstance(v, api.Expr) and v.kind == "add":          # a page without listing every term
            return {"total": _core.term_count(v), "offset": off,
                    "items": [_text(x, width)[0] for x in _core.term_slice(v, off, lim)]}
        pieces = _pieces(v)
        return {"total": len(pieces), "offset": off,
                "items": [_text(x, width)[0] for x in pieces[off:off + lim]]}
    if op == "value":
        text, cut, n = _text(_side_value(server, str(req["expr"])), int(req.get("max_chars", 4000)))
        return {"text": text, "truncated": cut, "length": n}
    if op == "compare":
        return _compare(server, str(req["a"]), str(req["b"]), int(req.get("limit", 20)))
    if op == "eval":
        v = _side_value(server, str(req["input"]), float(req.get("seconds", 60)))
        text, cut, n = _text(v, int(req.get("max_chars", 4000)))
        return {"text": text, "truncated": cut, "length": n}
    if op == "checkpoint":
        return _checkpoint(server, str(req["path"]))
    if op == "tool":
        from .agent import call_tool
        return call_tool(str(req["name"]), req.get("arguments") or {})
    return None


def _memo(server, name: str, limit: int) -> dict:
    from .errors import UsageError
    from .mathematica_bridge import UserFunctionType
    f = server.session.it.env.get(name)
    if not isinstance(f, UserFunctionType()):
        raise UsageError(f"{name} is not a function of the session")
    fs = [f] + list(f.others.values())
    rows = []
    for g in fs:
        for key, v in list(g.cases.items()):
            rows.append(("stored", key, v))
        stored = set(g.cases)
        for (fp, key), v in list(g.cache.items()):
            if key not in stored:
                rows.append(("cached", key, v))
    out = []
    for kind, key, v in rows[:limit]:
        args = ", ".join(_text(k if not isinstance(k, tuple) or not k or k[0] != "list" else list(k[1:]), 60)[0]
                         for k in key)
        s = _summary(v, preview=0)
        s.pop("preview", None)
        out.append({"args": f"{name}[{args}]", "kind": kind, **{k: s[k] for k in ("type", "leaf_count", "terms",
                                                                                   "length", "text_length") if k in s}})
    return {"name": name, "entries": len(rows), "shown": out}


def _compare(server, a: str, b: str, limit: int) -> dict:
    from . import api
    va, vb = _side_value(server, a), _side_value(server, b)
    pa, pb = _pieces(va), _pieces(vb)
    sa, sb = set(map(str, pa)), set(map(str, pb))
    only_a = [x for x in pa if str(x) not in sb]
    only_b = [x for x in pb if str(x) not in sa]
    out = {"terms_a": len(pa), "terms_b": len(pb), "only_in_a": len(only_a), "only_in_b": len(only_b),
           "sample_only_in_a": [_text(x, 300)[0] for x in only_a[:limit]],
           "sample_only_in_b": [_text(x, 300)[0] for x in only_b[:limit]]}
    if isinstance(va, api.Expr) and isinstance(vb, api.Expr):
        try:
            out["difference_is_zero"] = api.together(va - vb) == 0
        except Exception as ex:  # noqa: BLE001
            out["difference_is_zero"] = f"undecided: {ex}"[:200]
    return out


def _checkpoint(server, path: str) -> dict:
    """Save while the call runs: the bindings are copied first (a dictionary may change during pickling: retried)."""
    import pickle
    import time
    from . import __version__
    it = server.session.it
    last = None
    for _ in range(5):
        try:
            state = {k: getattr(it, k) for k in server.session._STATE if hasattr(it, k)}
            state = {k: (dict(v) if isinstance(v, dict) else v) for k, v in state.items()}
            state["env"] = {k: v for k, v in state["env"].items() if k != "previousResult"}
            data = pickle.dumps({"format": "wolfsymb-session/1", "version": __version__, "state": state},
                                protocol=pickle.HIGHEST_PROTOCOL)
            tmp = path + ".tmp"
            with open(tmp, "wb") as fh:
                fh.write(data)
            os.replace(tmp, path)
            return {"path": path, "bytes": len(data), "definitions": len(state["env"]),
                    "busy": server.current["id"] if server.current else None}
        except RuntimeError as ex:      # "dictionary changed size during iteration"
            last = ex
            time.sleep(0.05)
    raise last


# ---------------------------------------------------------------- the socket

def _dir() -> str:
    from .mathematica_bridge import control_dir
    return control_dir()


def serve_socket(server, path: str) -> None:
    """Accept side-channel connections on a Unix socket (one thread per connection)."""
    try:
        os.unlink(path)
    except OSError:
        pass
    sock = socket.socket(socket.AF_UNIX, socket.SOCK_STREAM)
    sock.bind(path)
    os.chmod(path, 0o600)
    sock.listen(8)

    def handle(conn):
        with conn, conn.makefile("rwb") as f:
            for line in f:
                line = line.strip()
                if not line:
                    continue
                try:
                    req = json.loads(line)
                except ValueError as ex:
                    ans = {"ok": False, "error": {"code": "E_PARSE", "message": str(ex)}}
                else:
                    ans = dispatch(server, req if isinstance(req, dict) else {"op": str(req)})
                f.write((json.dumps(ans, ensure_ascii=False, default=str) + "\n").encode())
                f.flush()

    def loop():
        while True:
            try:
                conn, _ = sock.accept()
            except OSError:
                return
            threading.Thread(target=handle, args=(conn,), name="wolfsymb-side", daemon=True).start()

    threading.Thread(target=loop, name="wolfsymb-side-accept", daemon=True).start()


# ---------------------------------------------------------------- client

def list_sessions() -> list:
    """[{pid, started, cwd, socket}] of the registered sessions that are alive (stale entries are removed)."""
    d = _dir()
    out = []
    for name in sorted(os.listdir(d)):
        if not (name.endswith(".json") and name[:-5].isdigit()):
            continue
        pid = int(name[:-5])
        try:
            os.kill(pid, 0)
        except OSError:
            for ext in (".json", ".cmd", ".reply.json", ".status.json", ".sock"):
                try:
                    os.remove(os.path.join(d, f"{pid}{ext}"))
                except OSError:
                    pass
            continue
        try:
            info = json.load(open(os.path.join(d, name)))
        except (OSError, ValueError):
            info = {"pid": pid}
        info["socket"] = os.path.join(d, f"{pid}.sock")
        out.append(info)
    return out


def request(pid: int, req: dict, timeout: float = 120.0) -> dict:
    """Send one side-channel request to the session with this pid and return its answer (through its socket, or
    through a command file for a session without one)."""
    path = os.path.join(_dir(), f"{pid}.sock")
    if not os.path.exists(path):
        return _file_request(pid, req, timeout)
    with socket.socket(socket.AF_UNIX, socket.SOCK_STREAM) as s:
        s.settimeout(timeout)
        s.connect(path)
        s.sendall((json.dumps(req) + "\n").encode())
        buf = b""
        while not buf.endswith(b"\n"):
            chunk = s.recv(1 << 16)
            if not chunk:
                break
            buf += chunk
    return json.loads(buf)


def _file_request(pid: int, req: dict, timeout: float) -> dict:
    import time
    base = os.path.join(_dir(), str(pid))
    reply = base + ".reply.json"
    before = os.path.getmtime(reply) if os.path.exists(reply) else 0
    with open(base + ".cmd.tmp", "w") as f:
        json.dump(req, f)
    os.replace(base + ".cmd.tmp", base + ".cmd")
    end = time.time() + timeout
    while time.time() < end:
        if os.path.exists(reply) and os.path.getmtime(reply) > before:
            try:
                return json.load(open(reply))
            except ValueError:
                pass
        time.sleep(0.1)
    raise TimeoutError(f"session {pid} did not answer within {timeout} s")


def main(argv=None) -> int:
    """wolfsymb session: see the module docstring."""
    import argparse
    ap = argparse.ArgumentParser(prog="wolfsymb session", description="side channel of running WolfSymb sessions")
    ap.add_argument("target", help="'list' or a session pid")
    ap.add_argument("op", nargs="?", default="where", help=", ".join(OPS))
    ap.add_argument("arg", nargs="*", help="the op's main argument (expr, name, input, path, on/off)")
    ap.add_argument("--offset", type=int)
    ap.add_argument("--limit", type=int)
    ap.add_argument("--max-chars", type=int)
    ap.add_argument("--seconds", type=float)
    ap.add_argument("--interval", type=float)
    ap.add_argument("--json", action="store_true", help="print the raw answer")
    a = ap.parse_args(argv)
    if a.target == "list":
        rows = list_sessions()
        if not rows:
            print(f"no WolfSymb sessions in {_dir()}")
        for info in rows:
            try:
                w = request(info["pid"], {"op": "where"}, timeout=5).get("output")
                st = request(info["pid"], {"op": "stats"}, timeout=5).get("output") or {}
            except (OSError, TimeoutError, KeyError, ValueError) as ex:
                print(f"{info['pid']}: no answer ({ex})")
                continue
            if st.get("busy"):
                line = (f"{info['pid']}: busy {st.get('elapsed', 0):.0f} s, {st.get('rss', 0) / 2**30:.2f} GB  "
                        + " » ".join((w or {}).get("functions") or []))
                if (w or {}).get("operations"):
                    line += "  in " + " » ".join(w["operations"])
                if (w or {}).get("native"):
                    line += f"  [{w['native']}]"
            else:
                line = f"{info['pid']}: idle, {st.get('requests', 0)} requests, {st.get('definitions', 0)} definitions"
            print(line)
        return 0
    pid = int(a.target)
    req = {"op": a.op}
    main_arg = " ".join(a.arg) if a.arg else None
    key = {"describe": "expr", "terms": "expr", "value": "expr", "eval": "input", "memo": "name",
           "checkpoint": "path", "tool": "name"}.get(a.op)
    if key and main_arg is not None:
        req[key] = main_arg if a.op != "checkpoint" else os.path.abspath(main_arg)
    if a.op == "compare" and len(a.arg) >= 2:
        req["a"], req["b"] = a.arg[0], a.arg[1]
    if a.op == "profile":
        req["on"] = (main_arg or "on") != "off"
    if a.op == "tool" and a.arg:                 # tool NAME key=value ...
        req["name"] = a.arg[0]
        args = {}
        for kv in a.arg[1:]:
            k, _, v = kv.partition("=")
            try:
                args[k] = json.loads(v)
            except ValueError:
                args[k] = v
        req["arguments"] = args
    for k in ("offset", "limit", "max_chars", "seconds", "interval"):
        if getattr(a, k) is not None:
            req[k] = getattr(a, k)
    ans = request(pid, req)
    if a.json or not ans.get("ok"):
        print(json.dumps(ans, indent=1, ensure_ascii=False))
        return 0 if ans.get("ok") else 1
    out = ans["output"]
    print(out if isinstance(out, str) else json.dumps(out, indent=1, ensure_ascii=False))
    return 0
