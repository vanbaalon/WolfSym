"""Native objects for scripts (scoping plan S6).

A class is a value made by ``class(...)``; its objects are immutable values::

    Pair := class("Two numbers.",
      fields(a, b := 1),
      require(b != 0, "b must not be zero"),
      ratio := a / b,                      # a property: computed on first use, cached
      scaled(k) := k * ratio,              # a method: memoised per argument values
      alias(quotient, ratio, deprecated),
      show := stringJoin("Pair(", toString(a), ", ", toString(b), ")"))
    p := Pair(a := 3, b := 4)
    p::ratio      p::scaled(2)      ratio(p)      q := p with (b := 5)

- Members are isolated: a body sees the object's fields and members by name, ``self``, its parameters,
  built-ins and the names imported with ``@ uses(...)`` (a snapshot taken when the class is defined, as
  for isolated functions). Nothing else from the script leaks in.
- Caches are exact. Each member depends on the fields its body mentions, directly or through other
  members (``self`` means all fields). ``p with (b := 5)`` keeps every cached member that depends on no
  changed field. Objects of one class with equal fields share one memo; redefining a class starts a
  new memo.
- Uniform call syntax: ``m(p, x...)`` is ``p::m(x...)`` when no function ``m`` is defined.
- ``call(x) := ...`` makes the object callable: ``p(x)``.
- Introspection: ``fields(p)``, ``members(Pair)``, ``cached(p)``, ``deps(p::ratio)``, ``help(Pair)``.
- Persistence: ``save(p, "file")`` stores the fields and cached members as JSON with expressions in
  canonical CBOR; ``load("file")`` needs the class defined under the same name. If its definition
  changed, the fields are kept and the caches dropped.
- From Python: ``p.ratio``, ``p.scaled(2)``, ``p.with_(b=5)``. A dataclass decorated with
  ``@wolfsymb.script_class`` can be constructed in scripts, and its fields and methods read with ``::``.
"""

from __future__ import annotations

import base64
import dataclasses
import hashlib
import json

from . import api
from ._core import Expr

__all__ = ["ScriptClass", "ScriptObject", "script_class", "SCRIPT_CLASSES"]

SCRIPT_CLASSES: dict = {}       # name -> Python class registered with @script_class

_MEMBER = object()               # placeholder for a member in an object scope
_VERSION = [0]


def script_class(cls):
    """Makes a Python class (usually a dataclass) constructible from scripts by its name:
    ``Point(x := 1, y := 2)``. Fields and methods are read with ``::``; ``with`` uses
    dataclasses.replace."""
    SCRIPT_CLASSES[cls.__name__] = cls
    return cls


def freeze(v):
    """A hashable key for a field value (lists and rules by content)."""
    from .script import Rule
    if isinstance(v, Rule):
        return ("rule", freeze(v[0]), freeze(v[1]))
    if isinstance(v, (list, tuple)):
        return ("list", tuple(freeze(x) for x in v))
    if isinstance(v, dict):
        return ("dict", tuple(sorted(((repr(freeze(k)), freeze(x)) for k, x in v.items()), key=lambda p: p[0])))
    try:
        hash(v)
        return v
    except TypeError:
        return ("id", id(v))


class Member:
    def __init__(self, name, params, body):
        self.name, self.params, self.body = name, params, body   # params None: a property

    @property
    def is_method(self):
        return self.params is not None


class ScriptClass:
    """A class defined in a script (see the module docstring)."""

    def __init__(self, it, doc, fields, requires, members, aliases, imports, fingerprint):
        self.it, self.doc, self.name = it, doc, "class"
        self.fields = fields                 # [(name, default tree or None)]
        self.field_names = [f for f, _ in fields]
        self.requires = requires             # [(condition tree, message)]
        self.members = members               # name -> Member
        self.aliases = aliases               # alias -> (target, deprecated)
        self.imports = imports               # name -> snapshot value
        self.fingerprint = fingerprint
        _VERSION[0] += 1
        self.version = _VERSION[0]
        self.memo = {}                       # frozen fields -> {(member, args): value}
        self.deps = self._dependencies()

    def _dependencies(self):
        """member -> the fields it reads, through other members too (self: all fields)."""
        from .script import _free_names
        direct, uses = {}, {}
        names = set(self.members) | set(self.aliases)
        for m in self.members.values():
            free = _free_names(m.body, set(m.params or ()))
            if "self" in free:
                direct[m.name] = set(self.field_names)
            else:
                direct[m.name] = free & set(self.field_names)
            uses[m.name] = {self.aliases[n][0] if n in self.aliases else n for n in free & names}
        out = {}

        def close(n, stack):
            if n in out:
                return out[n]
            if n in stack:
                return set(direct[n])         # a cycle is reported when evaluated
            acc = set(direct[n])
            for u in uses[n]:
                if u in self.members:
                    acc |= close(u, stack | {n})
            out[n] = frozenset(acc)
            return out[n]

        for n in self.members:
            close(n, frozenset())
        return out

    def resolve(self, name):
        if name in self.aliases:
            target, deprecated = self.aliases[name]
            if deprecated:
                self.it.warn(f"{self.name}::{name} is deprecated: use {self.name}::{target}", "W_DEPRECATED")
            name = target
        m = self.members.get(name)
        if m is None:
            raise _error(f"{self.name} has no member {name}")
        return m

    def construct(self, positional, named):
        """An object from field values (named, or positional in field order); defaults fill the rest."""
        if len(positional) > len(self.fields):
            raise _error(f"{self.name} has {len(self.fields)} fields, {len(positional)} values were given")
        values = dict(zip(self.field_names, positional))
        for k, v in named.items():
            if k not in self.field_names:
                raise _error(f"{self.name} has no field {k} (fields: {', '.join(self.field_names)})")
            if k in values:
                raise _error(f"{self.name}: field {k} is given twice")
            values[k] = v
        return self._make(values)

    def _make(self, values):
        from .script import Scope
        out = {}
        for name, default in self.fields:
            if name in values:
                out[name] = values[name]
            elif default is not None:
                scope = Scope(None, sealed=True)
                dict.update(scope, self.imports)
                dict.update(scope, out)
                out[name] = self.it.eval(default, scope)
            else:
                raise _error(f"{self.name} needs the field {name}")
        obj = ScriptObject(self, out)
        for cond, message in self.requires:
            ok, _ = self.it.truth(self.it.eval(cond, obj.scope()))
            if not ok:
                raise _error(f"{self.name}: {message}")
        return obj

    def __call__(self, *args, **kwargs):          # from Python: Pair(3, b=4)
        return self.construct([api._as_expr(a) if isinstance(a, int) else a for a in args], kwargs)

    def help_text(self):
        lines = [f"{self.name}: {self.doc}" if self.doc else self.name,
                 "  fields: " + ", ".join(f if d is None else f"{f} (default)" for f, d in self.fields)]
        for m in self.members.values():
            sig = f"{m.name}({', '.join(m.params)})" if m.is_method else m.name
            deps = sorted(self.deps.get(m.name, ()))
            lines.append(f"  {sig}" + (f"   depends on {', '.join(deps)}" if deps else ""))
        for a, (t, dep) in self.aliases.items():
            lines.append(f"  {a} -> {t}" + (" (deprecated)" if dep else ""))
        return "\n".join(lines)

    def __repr__(self):
        return f"class {self.name}({', '.join(self.field_names)})"


_SCOPE_CLASS = []


def _object_scope(obj):
    """The scope class is built on first use: it derives from script.Scope, and script imports this
    module."""
    if not _SCOPE_CLASS:
        _SCOPE_CLASS.append(_make_object_scope())
    return _SCOPE_CLASS[0](obj)


def _make_object_scope():
    from .script import Scope

    class _ObjectScope(Scope):
        """What a member body sees: fields, members (computed on use), self and the class imports.
        Sealed: other script names are symbols here."""

        def __init__(self, obj):
            super().__init__(None, sealed=True)
            cls = obj.cls
            dict.update(self, cls.imports)
            dict.__setitem__(self, cls.name, cls)       # the class by its own name (sub-objects)
            for n in list(cls.members) + list(cls.aliases):
                dict.__setitem__(self, n, _MEMBER)
            dict.update(self, obj.values)
            dict.__setitem__(self, "self", obj)
            self.obj = obj

        def __getitem__(self, name):
            v = dict.__getitem__(self, name)
            if v is _MEMBER:
                m = self.obj.cls.resolve(name)
                return BoundMethod(self.obj, m.name) if m.is_method else self.obj.member(m.name)
            return v

        def get(self, name, default=None):
            return self[name] if dict.__contains__(self, name) else default

        def __setitem__(self, name, value):
            raise _error(f"{name} belongs to the object: fields are immutable (make a copy with "
                         f"`with ({name} := ...)`)")

    return _ObjectScope


class BoundMethod:
    """obj::m without arguments for a method m: callable later with the arguments."""

    def __init__(self, obj, name):
        self.obj, self.name = obj, name

    def __call__(self, *args):
        return self.obj.member(self.name, args)

    def __repr__(self):
        return f"{self.obj.cls.name}::{self.name}"


class ScriptObject:
    """An immutable object of a script class (see the module docstring)."""

    def __init__(self, cls, values):
        self.cls, self.values = cls, values
        self.key = tuple(freeze(values[f]) for f in cls.field_names)
        self.cache = cls.memo.setdefault(self.key, {})
        self._scope = None
        self._active = set()

    def scope(self):
        if self._scope is None:
            self._scope = _object_scope(self)
        return self._scope

    def member(self, name, args=()):
        """The value of a member (cached; methods per argument values)."""
        from .script import Scope, ScriptError, _num
        m = self.cls.resolve(name)
        args = tuple(_num(a) for a in args)          # Python ints and expressions share cache entries
        if m.is_method:
            if len(args) != len(m.params):
                raise _error(f"{self.cls.name}::{m.name} takes {len(m.params)} arguments")
        elif args:
            return self.cls.it.apply(self.member(m.name), list(args), m.name)
        try:
            key = (m.name, tuple(freeze(a) for a in args))
            hash(key)
        except TypeError:
            key = None
        if key is not None and key in self.cache:
            return self.cache[key]
        if m.name in self._active:
            raise _error(f"{self.cls.name}::{m.name} depends on itself")
        self._active.add(m.name)
        try:
            env = Scope(self.scope(), zip(m.params or (), args)) if m.is_method else self.scope()
            value = self.cls.it.eval(m.body, env)
        except ScriptError as ex:
            raise ScriptError(f"in {self.cls.name}::{m.name}: {ex}") from None
        finally:
            self._active.discard(m.name)
        if key is not None:
            self.cache[key] = value
        return value

    def with_fields(self, changes):
        """A copy with some fields replaced; cached members that read none of them carry over."""
        for k in changes:
            if k not in self.cls.field_names:
                raise _error(f"{self.cls.name} has no field {k}")
        values = dict(self.values)
        values.update(changes)
        new = self.cls._make(values)
        changed = {k for k, v in changes.items() if freeze(v) != freeze(self.values[k])}
        if new.cache is not self.cache:
            for (name, args), v in list(self.cache.items()):
                if not (self.cls.deps.get(name, frozenset()) & changed):
                    new.cache.setdefault((name, args), v)
        return new

    def cached_members(self):
        out = []
        for name, args in self.cache:
            out.append(name if not args else f"{name}({', '.join(_text(a) for a in args)})")
        return out

    # Python access
    def __getattr__(self, name):
        if name.startswith("_") or name in ("cls", "values", "key", "cache"):
            raise AttributeError(name)
        if name in self.values:
            return self.values[name]
        try:
            m = self.cls.resolve(name)
        except Exception as ex:  # noqa: BLE001
            raise AttributeError(str(ex)) from None
        return BoundMethod(self, m.name) if m.is_method else self.member(m.name)

    def with_(self, **changes):
        return self.with_fields(changes)

    def __call__(self, *args):
        if "call" not in self.cls.members:
            raise _error(f"{self.cls.name} objects are not callable (define call(...) := ...)")
        return self.member("call", args)

    def __eq__(self, other):
        return isinstance(other, ScriptObject) and other.cls is self.cls and other.key == self.key

    def __hash__(self):
        return hash((self.cls.version, self.key))

    def __str__(self):
        if "show" in self.cls.members:
            v = self.member("show")
            return v if isinstance(v, str) else _text(v)
        parts = [f"{f}: {_abbrev(self.values[f])}" for f in self.cls.field_names]
        return f"{self.cls.name}({', '.join(parts)})"

    __repr__ = __str__


def _text(v):
    from .script import _show
    return _show(v)


def _abbrev(v):
    if isinstance(v, list):
        return f"<list, {len(v)} items>" if len(v) > 6 else _text(v)
    if isinstance(v, dict):
        return f"<assoc, {len(v)} keys>"
    if isinstance(v, Expr) and api.leaf_count(v) > 40:
        return f"<expression, {api.leaf_count(v)} leaves>"
    return _text(v)


def _error(message):
    from .script import ScriptError
    return ScriptError(message)


# ---------------------------------------------------------------- script special forms

def sp_class(it, args, env, attrs):
    """class("doc", fields(...), require(cond, "msg"), uses(names), member := body, m(x) := body,
    alias(new, old[, deprecated]), show := ..., call(x) := ...)."""
    from .script import _free_names, _bound
    doc, fields, requires, members, aliases, uses = "", [], [], {}, {}, []
    for k, a in enumerate(args):
        if a.get("atom") == "str" and k == 0:
            doc = a["value"]
        elif a.get("head") == "fields":
            for f in a["args"]:
                if f.get("atom") == "sym":
                    fields.append((f["value"], None))
                elif f.get("head") == ":=" and f["args"][0].get("atom") == "sym":
                    fields.append((f["args"][0]["value"], f["args"][1]))
                else:
                    raise _error("fields(...) takes names and name := default")
        elif a.get("head") == "require":
            if len(a["args"]) != 2 or a["args"][1].get("atom") != "str":
                raise _error('require(condition, "message")')
            requires.append((a["args"][0], a["args"][1]["value"]))
        elif a.get("head") == "uses":
            uses += [u["value"] for u in a["args"] if u.get("atom") == "sym"]
        elif a.get("head") == "alias":
            names = [x.get("value") for x in a["args"]]
            if len(names) not in (2, 3) or (len(names) == 3 and names[2] != "deprecated"):
                raise _error("alias(new, existing) or alias(new, existing, deprecated)")
            aliases[names[0]] = (names[1], len(names) == 3)
        elif a.get("head") == ":=":
            lhs, body = a["args"]
            u = (a.get("attrs") or {}).get("uses")
            if u is not None:
                uses += [x["value"] for x in (u if isinstance(u, list) else [u])]
            if lhs.get("atom") == "sym":
                members[lhs["value"]] = Member(lhs["value"], None, body)
            elif "head" in lhs and all(p.get("atom") == "sym" for p in lhs["args"]):
                members[lhs["head"]] = Member(lhs["head"], [p["value"] for p in lhs["args"]], body)
            else:
                raise _error("a member is name := body or name(x, ...) := body")
        else:
            raise _error("class(...) takes a docstring, fields(...), require(...), uses(...), alias(...) "
                         "and member definitions")
    field_names = {f for f, _ in fields}
    for n in list(members) + list(aliases):
        if n in field_names:
            raise _error(f"{n} is both a field and a member")
    for a, (t, _) in aliases.items():
        if t not in members:
            raise _error(f"alias {a} refers to {t}, which is not a member")
    memo, captured, imports = {}, [], {}
    for n in uses:
        if not (_bound(env, n) or n in it.env):
            raise _error(f"the class uses {n}, which is not defined (a symbol needs no import)")
        imports[n] = it.snapshot(it.lookup(n, env), memo, captured, n)
    known = field_names | set(members) | set(aliases) | set(imports) | {"self"}
    for m in members.values():
        free = _free_names(m.body, set(m.params or ()))
        for n in sorted(free - known):
            if n in it.env and not isinstance(it.env[n], api.Ball):
                it.warn(f"member {m.name} does not import {n}: inside the class it is the symbol {n} "
                        f"(add uses({n}))", "W_NOT_IMPORTED")
    fingerprint = hashlib.sha256(json.dumps(args, sort_keys=True).encode()).hexdigest()[:16]
    return ScriptClass(it, doc, fields, requires, members, aliases, imports, fingerprint)


def sp_member(it, args, env, attrs):
    """obj::m and obj::m(x, ...): a member of a script object, or a field, attribute or method of a
    Python object (names starting with _ are not reachable)."""
    obj = it.eval(args[0], env)
    m = args[1]
    name = m["value"] if m.get("atom") == "sym" else m["head"]
    vals = None if m.get("atom") == "sym" else [it.eval(a, env) for a in m["args"]]
    if isinstance(obj, ScriptObject):
        if name in obj.values and vals is None:
            return obj.values[name]
        mem = obj.cls.resolve(name)
        if vals is None:
            return BoundMethod(obj, mem.name) if mem.is_method else obj.member(mem.name)
        return obj.member(mem.name, vals)
    from .modules import Module
    if isinstance(obj, Module):                     # mech::T(v): a name exported by a module
        v = obj.get(name)
        if vals is None:
            return v
        if isinstance(v, ScriptClass):
            return construct(it, v, m["args"], env)
        return it.apply(v, vals, name)
    if name.startswith("_") or obj is None or isinstance(obj, (Expr, str, list, int)):
        raise _error(f"{_text(obj)[:40]} has no member {name}")
    try:
        v = getattr(obj, name)
    except AttributeError:
        raise _error(f"{type(obj).__name__} has no member {name}") from None
    return v(*vals) if vals is not None else v


def sp_with(it, args, env, attrs):
    """obj with (k := v, ...)."""
    obj = it.eval(args[0], env)
    changes = {a["args"][0]["value"]: it.eval(a["args"][1], env) for a in args[1:]}
    if isinstance(obj, ScriptObject):
        return obj.with_fields(changes)
    if dataclasses.is_dataclass(obj) and not isinstance(obj, type):
        return dataclasses.replace(obj, **changes)
    raise _error("with needs an object")


def construct(it, cls, args, env):
    """Class(f := v, ...) or Class(v1, v2, ...): named and positional field values."""
    positional, named = [], {}
    for a in args:
        if a.get("head") == ":=" and a["args"][0].get("atom") == "sym":
            named[a["args"][0]["value"]] = it.eval(a["args"][1], env)
        elif named:
            raise _error(f"{getattr(cls, 'name', cls.__name__)}: positional values must come first")
        else:
            positional.append(it.eval(a, env))
    if isinstance(cls, ScriptClass):
        return cls.construct(positional, named)
    return cls(*positional, **named)


def object_member_call(obj, name, rest):
    """Uniform call syntax: m(obj, x...) for a member m (None when obj has no such member)."""
    if isinstance(obj, ScriptObject) and (name in obj.cls.members or name in obj.cls.aliases):
        return (obj.member(obj.cls.resolve(name).name, rest),)
    if isinstance(obj, ScriptObject) and name in obj.values and not rest:
        return (obj.values[name],)
    return None


def fields_of(obj):
    from .script import Rule
    if isinstance(obj, ScriptObject):
        return [Rule((api.symbol(f), obj.values[f])) for f in obj.cls.field_names]
    if dataclasses.is_dataclass(obj):
        return [Rule((api.symbol(f.name), getattr(obj, f.name))) for f in dataclasses.fields(obj)]
    raise _error("fields needs an object")


def members_of(c):
    from .modules import Module
    if isinstance(c, Module):
        return [api.symbol(n) for n in sorted(c.names)]
    cls = c.cls if isinstance(c, ScriptObject) else c
    if not isinstance(cls, ScriptClass):
        raise _error("members needs a class or an object")
    return [api.symbol(n) for n in cls.members]


def cached_of(obj):
    if not isinstance(obj, ScriptObject):
        raise _error("cached needs an object")
    return obj.cached_members()


def help_of(c):
    cls = c.cls if isinstance(c, ScriptObject) else c
    if not isinstance(cls, ScriptClass):
        raise _error("help needs a class or an object")
    return cls.help_text()


def deps_of_member(it, tree, env):
    """deps(obj::m): the fields m depends on."""
    obj = it.eval(tree["args"][0], env)
    m = tree["args"][1]
    name = m["value"] if m.get("atom") == "sym" else m["head"]
    if not isinstance(obj, ScriptObject):
        raise _error("deps(obj::m) needs an object")
    return [api.symbol(f) for f in sorted(obj.cls.deps.get(obj.cls.resolve(name).name, ()))]


# ---------------------------------------------------------------- persistence

def _encode(v):
    from .script import Rule
    if isinstance(v, Expr):
        return {"expr": base64.b64encode(api.serialize(v)).decode()}
    if isinstance(v, Rule):
        return {"rule": [_encode(v[0]), _encode(v[1])]}
    if isinstance(v, (list, tuple)):
        return {"list": [_encode(x) for x in v]}
    if isinstance(v, str):
        return {"str": v}
    if isinstance(v, bool):
        return {"bool": v}
    if isinstance(v, int):
        return {"expr": base64.b64encode(api.serialize(api.number(v))).decode()}
    if isinstance(v, ScriptObject):
        return {"object": _object_record(v)}
    raise _error(f"save: a value of type {type(v).__name__} cannot be stored")


def _decode(it, d):
    from .script import Rule
    if "expr" in d:
        return api.deserialize(base64.b64decode(d["expr"]))
    if "rule" in d:
        return Rule((_decode(it, d["rule"][0]), _decode(it, d["rule"][1])))
    if "list" in d:
        return [_decode(it, x) for x in d["list"]]
    if "str" in d:
        return d["str"]
    if "bool" in d:
        return d["bool"]
    if "object" in d:
        return _object_from(it, d["object"])
    raise _error("load: unknown record")


def _object_record(obj):
    cache = []
    for (name, args), v in obj.cache.items():
        try:
            cache.append({"member": name, "args": [_encode(a) for a in args], "value": _encode(v)})
        except Exception:  # noqa: BLE001 - values that cannot be stored are recomputed after load
            continue
    return {"class": obj.cls.name, "fingerprint": obj.cls.fingerprint,
            "fields": {f: _encode(obj.values[f]) for f in obj.cls.field_names}, "cache": cache}


def _object_from(it, rec):
    cls = it.env.get(rec["class"])
    if not isinstance(cls, ScriptClass):
        raise _error(f"load: the class {rec['class']} is not defined")
    obj = cls.construct([], {f: _decode(it, v) for f, v in rec["fields"].items()})
    if rec["fingerprint"] == cls.fingerprint:
        for c in rec["cache"]:
            key = (c["member"], tuple(freeze(_decode(it, a)) for a in c["args"]))
            obj.cache.setdefault(key, _decode(it, c["value"]))
    else:
        it.warn(f"load: the class {cls.name} changed since the object was saved; cached members are recomputed", "W_CLASS_CHANGED")
    return obj


def save(obj, path):
    if not isinstance(obj, ScriptObject):
        raise _error("save needs an object")
    with open(str(path), "w", encoding="utf-8") as fh:
        json.dump(_object_record(obj), fh, sort_keys=True, indent=1)
    return None


def load(it, path):
    with open(str(path), encoding="utf-8") as fh:
        return _object_from(it, json.load(fh))

