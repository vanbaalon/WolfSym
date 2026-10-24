"""Script modules (scoping plan S4): other .ws files as namespaces.

    mech := module("mech.ws")          # a namespace: mech::T(v), mech::g
    import("mech.ws", T, E)            # binds only T and E here

A module runs once per importing run, in its own interpreter: its top-level names never leak into the
importer, and its checks must pass (a failing check is an import error). Exported values are snapshots
in the sense of isolated definitions (S2): an exported function brings the module values it depends on,
out of sight of the importer. ``export(T, E)`` in the module restricts what it exports (by default every
top-level name). Paths are relative to the importing file's directory (else the working directory);
circular imports are errors. Symbols are shared: x in a module is the importer's x.
"""

from __future__ import annotations

import io
import os

__all__ = ["Module"]


class Module:
    """The exported names of a script module (a namespace value)."""

    def __init__(self, path, names, doc=""):
        self.path, self.names, self.doc = path, names, doc

    def get(self, name):
        if name not in self.names:
            from .script import ScriptError
            raise ScriptError(f"module {os.path.basename(self.path)} does not export {name} "
                              f"(exports: {', '.join(sorted(self.names)) or 'nothing'})")
        return self.names[name]

    def __getattr__(self, name):              # Python access: mech.T
        if name.startswith("_") or name in ("path", "names", "doc"):
            raise AttributeError(name)
        try:
            return self.get(name)
        except Exception as ex:  # noqa: BLE001
            raise AttributeError(str(ex)) from None

    def __repr__(self):
        return f"module {os.path.basename(self.path)} ({', '.join(sorted(self.names))})"


def _resolve(it, path):
    if os.path.isabs(path):
        return path
    base = os.path.dirname(it.name) if it.name and os.path.exists(it.name) else os.getcwd()
    return os.path.normpath(os.path.join(base, path))


def load(it, path):
    """The module at path for interpreter it (run once per importing run, cached)."""
    from .script import Interpreter, ScriptError
    if not isinstance(path, str):
        raise ScriptError('module("file.ws") needs a file name')
    full = _resolve(it, path)
    cache = it.__dict__.setdefault("modules", {})
    if full in cache:
        return cache[full]
    top = [os.path.abspath(it.name)] if it.name and os.path.exists(it.name) else []
    stack = it.__dict__.setdefault("importing", top)
    if full in stack:
        raise ScriptError("circular import: " + " -> ".join(os.path.basename(p) for p in stack + [full]))
    if not os.path.exists(full):
        raise ScriptError(f"module {path} not found (looked for {full})")
    with open(full, encoding="utf-8") as fh:
        text = fh.read()
    child = Interpreter(io.StringIO(), echo=False, strict=it.strict)
    child.modules, child.importing = cache, stack + [full]
    child.run(text, full)
    if child.failed:
        raise ScriptError(f"module {path}: {len(child.failed)} check(s) failed, first: {child.failed[0]}")
    exports = getattr(child, "exports", None)
    names = list(exports) if exports is not None else [n for n in child.env if n != "previousResult"]
    memo, captured, out = {}, [], {}
    for n in names:
        if n not in child.env:
            raise ScriptError(f"module {path} exports {n}, which it does not define")
        out[n] = child.snapshot(child.env[n], memo, captured, n)
    mod = Module(full, out)
    cache[full] = mod
    return mod


def sp_module(it, args, env, attrs):
    """module("file.ws"): the module as a namespace."""
    if len(args) != 1:
        from .script import ScriptError
        raise ScriptError('module("file.ws")')
    return load(it, it.eval(args[0], env))


def sp_import(it, args, env, attrs):
    """import("file.ws", a, b): binds the module's a and b here (names, not values: a stays a)."""
    from .script import ScriptError, _assign
    if not args:
        raise ScriptError('import("file.ws", name, ...)')
    mod = load(it, it.eval(args[0], env))
    names = []
    for a in args[1:]:
        if a.get("atom") != "sym":
            raise ScriptError("import: the names to bind must be identifiers")
        names.append(a["value"])
    for n in names or sorted(mod.names):
        _assign(it, n, mod.get(n), env)
    return None


def sp_export(it, args, env, attrs):
    """export(a, b): the names this file exports when imported as a module."""
    from .script import ScriptError
    for a in args:
        if a.get("atom") != "sym":
            raise ScriptError("export takes names")
    it.exports = [a["value"] for a in args]
    return None
