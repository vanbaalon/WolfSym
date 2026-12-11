"""WolfSymb scripts (``.ws``): derivations written as FacetIR Surface statements.

    wolfsymb run derivation.ws        (or: python -m wolfsymb derivation.ws)

A script is a sequence of statements, one per line (a statement continues while brackets are
open or the line ends with an operator or a comma); ``#`` starts a comment.

    "text"                  narration, printed as it is
    name := expr            binds a value (an expression, list, metric, algebra, ...)
    f(x, y) := expr         defines a function (the body is evaluated at each call)
    expr                    evaluated and printed
    check(lhs = rhs)        verified: the difference must simplify to zero (a failure is
                            reported and makes the run fail); check(cond) for true/false
    show(a, b, ...)         prints values

Expressions use the FacetIR Surface syntax (amended 24 October 2026): juxtaposition multiplies
(``2 x^2 - 3x``); prefix minus binds below ``^`` (``-x^2`` is ``-(x^2)``); ``e /. x -> 1`` substitutes and binds
tighter than ``=``, ``:=`` and ``|->``; ``e // f`` applies f; ``u'(x)``, ``diff[x : 2](f)``,
``integrate[x : 0 .. inf](f)``, ``sum[k : 1 .. 4](f)``, ``table[k : 0 .. 3](f)``,
``series[x -> 0](f) @ need(order(4))``, ``lim[x -> 0](f)``, ``(x, y) |-> x y``, ``L[0, 1]`` (indices from 0),
``list(a, b)``, ``a, b := list(1, 2)``. A name that is not bound is a symbol; an unbound name applied to
arguments, like ``A(r)``, is an unknown function (identified by name and arity). Identifiers have no
underscores (FacetIR reads ``a_k`` as a subscript), so built-in functions are written in camel case
(``eulerLagrange``, ``ricciScalar``).

Component lists use Einstein summation in assignments, checks and printed expressions:
``Fup[a, b] := gi[a, c] gi[b, d] F[c, d]`` sums the repeated ``c, d`` over each term containing them; ranges
come from the lists indexed, from ``epsilon``'s arity, from ``T[i : 3] := ...`` or from ``indexRange``.

``wolfsymb.script.BUILTINS`` lists the vocabulary; ``wolfsymb help`` prints it.
"""

from __future__ import annotations

import io
import json
import sys
import time

from . import _core, api, calculus, geometry, modules, objects, tensor, trig, matrices
from ._core import Expr, FunctionHead
from .algebra import Algebra, NCElement, anticommutator, commutator
from .calculus import Equation, is_zero, simplify_full
from .errors import UnsupportedDomainError, WolfSymbError

__all__ = ["run_script", "run_text", "main", "BUILTINS", "ScriptError"]


from .errors import ScriptError, UnknownFunctionError   # noqa: E402 - WolfSymbError subclasses (plan H3)


class Rule(tuple):
    """lhs -> rhs."""

    def __repr__(self):
        return f"{_show(self[0])} -> {_show(self[1])}"


class Scope(dict):
    """A local scope: its own bindings plus a parent scope (None: the script's globals). A sealed
    scope (an isolated definition's private environment) ends the chain: names not found there are
    symbols, never the script's globals."""

    def __init__(self, parent=None, bindings=(), sealed=False):
        super().__init__(bindings)
        self.parent = parent if isinstance(parent, Scope) else None
        self.sealed = sealed

    def owner(self, name):
        s = self
        while s is not None:
            if dict.__contains__(s, name):
                return s
            s = s.parent
        return None


class UserFunction:
    def __init__(self, name, params, body, env):
        self.name, self.params, self.body, self.env = name, params, body, env
        self.cache, self.generation = {}, -1
        self.cases = {}           # f(0) := 1: values for literal arguments
        self.clauses = {}         # signature -> (specs, body, env): f(0, x) := ..., f(list(r, s)) := ...
        self.others = {}          # arity -> UserFunction: f(x) and f(x, y) defined side by side
        self.var_clauses = []     # (argument patterns, body, env, guard): f(?x...) := ... (any arity)
        self.placeholder = False  # carries only other arities or sequence clauses

    def __repr__(self):
        return f"{self.name}({', '.join(self.params)})"


class PatternValue:
    """A pattern used as a value (stored in a variable, passed to matchQ or cases)."""

    def __init__(self, tree, env):
        self.tree, self.env = tree, env

    def __repr__(self):
        return "pattern"


class Operator:
    """A linear operator acting on expressions (``op(f |-> ...)``): sums, scalar multiples,
    composition (``A * B`` applies B first), integer powers, commutators and application ``A(f)``."""

    def __init__(self, fn, name="op"):
        self.fn, self.name = fn, name

    def __call__(self, f):
        return self.fn(f)

    def __add__(self, other):
        if isinstance(other, Operator):
            return Operator(lambda f: _num(self(f)) + _num(other(f)), f"({self.name} + {other.name})")
        return NotImplemented

    def __sub__(self, other):
        if isinstance(other, Operator):
            return Operator(lambda f: _num(self(f)) - _num(other(f)), f"({self.name} - {other.name})")
        return NotImplemented

    def __neg__(self):
        return Operator(lambda f: -_num(self(f)), f"-{self.name}")

    def __mul__(self, other):
        if isinstance(other, Operator):
            return Operator(lambda f: self(other(f)), f"{self.name} {other.name}")
        c = _num(other)
        return Operator(lambda f: _num(self(f)) * c, f"{self.name} {c}")

    def __rmul__(self, other):
        c = _num(other)
        return Operator(lambda f: c * _num(self(f)), f"{c} {self.name}")

    def __truediv__(self, other):
        c = _num(other)
        return Operator(lambda f: _num(self(f)) / c, f"{self.name}/{c}")

    def __pow__(self, k):
        k = _int(k)
        if k < 0:
            raise ScriptError("negative powers of operators are not defined")
        out = Operator(lambda f: f, "1")
        for _ in range(k):
            out = out * self
        return out

    def __repr__(self):
        return f"op({self.name})"


# ---------------------------------------------------------------- statements

def _statements(text: str):
    """(line number, statement text) pairs: a statement continues while brackets are open or
    the line ends with an operator or a comma."""
    out, buf, start, depth = [], [], 0, 0
    for lineno, raw in enumerate(text.splitlines(), 1):
        line, in_str, i = [], False, 0
        while i < len(raw):
            ch = raw[i]
            if ch == '"' and (i == 0 or raw[i - 1] != "\\"):
                in_str = not in_str
            if ch == "#" and not in_str:
                break
            if not in_str:
                depth += ch in "([{"
                depth -= ch in ")]}"
            line.append(ch)
            i += 1
        line = "".join(line).rstrip()
        if not line.strip() and not buf:
            continue
        if not buf:
            start = lineno
        buf.append(line)
        cont = depth > 0 or line.endswith(("+", "-", "*", "/", "^", "=", ",", ":=", "|->", "@", "(", "["))
        if not cont:
            stmt = " ".join(s.strip() for s in buf).strip()
            if stmt:
                out.append((start, stmt))
            buf, depth = [], 0
    if buf:
        out.append((start, " ".join(s.strip() for s in buf).strip()))
    return out


# ---------------------------------------------------------------- values

def _ref():
    from . import reference
    return reference


def _builtin_name(v):
    """The script name of a builtin value (lambdas have no useful __name__)."""
    if isinstance(v, str):
        return None
    for k, f in BUILTINS.items():
        if f is v:
            return k
    return None


def _script_help(x=None, full=False):
    """help(f) in scripts: the usage card of a builtin (or its full page with help(f, true)); for a script
    class or object, its fields and members; help("*pat*") lists matching names."""
    if isinstance(x, (objects.ScriptClass, objects.ScriptObject)):
        return objects.help_of(x)
    return _ref().help_text(x, bool(full), name=_builtin_name(x))


def _show(v) -> str:
    if isinstance(v, str):
        return v
    if isinstance(v, bool):
        return "true" if v else "false"
    if isinstance(v, (list, tuple)) and not isinstance(v, Rule):
        return "{" + ", ".join(_show(x) for x in v) + "}"
    if isinstance(v, dict):
        return "{" + ", ".join(f"{_show(k)}: {_show(x)}" for k, x in v.items()) + "}"
    return str(v)


def _int(v) -> int:
    if isinstance(v, bool):
        raise ScriptError("expected an integer")
    if isinstance(v, int):
        return v
    if isinstance(v, Expr) and v.is_number():
        s = str(v)
        if s.lstrip("-").isdigit():
            return int(s)
    raise ScriptError(f"expected an integer, got {_show(v)}")


def _num(v):
    """Python ints become exact expressions; a numerical value (a ball from N) used in further
    computation becomes the exact rational of its midpoint, as decimals in converted notebooks do."""
    if isinstance(v, bool):
        return v
    if isinstance(v, int):
        return api.number(v)
    if isinstance(v, api.Ball):
        from fractions import Fraction
        re_, im = Fraction(v.real), Fraction(v.imag) if v.imag else Fraction(0)
        return api.rational(re_.numerator, re_.denominator) + api.I * api.rational(im.numerator, im.denominator)
    return v


def _broadcast(op, a, b):
    if isinstance(a, matrices.SparseArray) or isinstance(b, matrices.SparseArray):
        if op == "+":
            return matrices._array(a) + b
        if op == "-":
            return matrices._array(a) - b
        if op == "*" and not isinstance(a, (list, matrices.SparseArray)):
            return b * a
        if op == "*" and not isinstance(b, (list, matrices.SparseArray)):
            return a * b
        if op == "/" and isinstance(a, matrices.SparseArray) and not isinstance(b, (list, matrices.SparseArray)):
            return a * (1 / _num(b))
        raise UnsupportedDomainError("unsupported sparse arithmetic; use dot for contraction or normal for bounded dense form")
    if isinstance(a, list) and isinstance(b, list):
        if len(a) != len(b):
            raise ScriptError("lists of different lengths")
        return [_broadcast(op, x, y) for x, y in zip(a, b)]
    if isinstance(a, list):
        return [_broadcast(op, x, b) for x in a]
    if isinstance(b, list):
        return [_broadcast(op, a, y) for y in b]
    a, b = _num(a), _num(b)
    if isinstance(a, Operator) or isinstance(b, Operator):
        # operators add to operators; a literal 0 (the start of a sum) is the zero operator
        if op in ("+", "-"):
            if isinstance(a, Expr) and a == 0:
                return b if op == "+" else -b
            if isinstance(b, Expr) and b == 0:
                return a
            if not (isinstance(a, Operator) and isinstance(b, Operator)):
                raise ScriptError("an operator plus a non-operator: write c*op(f |-> f) for a multiple of the identity")
    if op == "+":
        return a + b
    if op == "-":
        return a - b
    if op == "*":
        return a * b
    if op == "/":
        return a / b
    if op == "^":
        if isinstance(a, (Expr,)) or not isinstance(b, Expr):
            return a ** b
        return a ** _int(b)
    raise ScriptError(f"unknown operator {op}")


# a script identifier: ASCII letters and digits, Greek and Latin-1/Latin Extended-A letters (π is pi)
_NAME_RE = r"[A-Za-zÀ-ÖØ-öø-ſΑ-ΡΣ-Ωα-ορ-ωϐ-ϵ][A-Za-z0-9À-ÖØ-öø-ſΑ-ΡΣ-Ωα-ορ-ωϐ-ϵ]*"


def _destructuring(stmt: str):
    """(names, right-hand side) for "a, b := expr", else (None, None)."""
    import re
    m = re.match(rf"^\s*({_NAME_RE}(?:\s*,\s*{_NAME_RE})+)\s*:=(.*)$", stmt)
    if not m:
        return None, None
    return [n.strip() for n in m.group(1).split(",")], m.group(2)


def _spec_signature(specs):
    return tuple(("lit", str(sp[1])) if sp[0] == "lit" else ("list", _spec_signature(sp[1])) if sp[0] == "list"
                 else ("pattern", json.dumps(sp[1], sort_keys=True)) if sp[0] == "pattern"
                 else ("var", sp[1]) for sp in specs)


def _specificity(specs):
    return sum(2 if sp[0] in ("lit", "pattern") else 1 + _specificity(sp[1]) if sp[0] == "list" else 0
               for sp in specs)


def _bind_spec(sp, v, binds):
    if sp[0] == "pattern":
        from .patterns import Matcher, PatternRule
        rule = PatternRule(sp[1], None, sp[2], _CURRENT.eval)
        hits = Matcher(rule).match(sp[1], _num(v) if not isinstance(v, list) else v, dict(binds))
        if not hits:
            return False
        binds.update(hits[0])
        return True
    if sp[0] == "var":
        if sp[1] in binds:
            return _same(binds[sp[1]], v)
        binds[sp[1]] = v
        return True
    if sp[0] == "lit":
        return _same(sp[1], v)
    if not isinstance(v, list) or len(v) != len(sp[1]):
        return False
    return all(_bind_spec(x, y, binds) for x, y in zip(sp[1], v))


def _splice(vals):
    """Sequence values (from sequence pattern variables) become several arguments."""
    from .patterns import Sequence
    if not any(isinstance(v, Sequence) for v in vals):
        return vals
    out = []
    for v in vals:
        out.extend(v) if isinstance(v, Sequence) else out.append(v)
    return out


def _additive_terms(t, sign=1):
    """(sign, tree) for the top-level terms of a sum (through +, binary -, neg)."""
    h = t.get("head") if isinstance(t, dict) else None
    if h == "+":
        return [x for a in t["args"] for x in _additive_terms(a, sign)]
    if h == "-" and len(t["args"]) == 2:
        return _additive_terms(t["args"][0], sign) + _additive_terms(t["args"][1], -sign)
    if h == "neg" or (h == "-" and len(t["args"]) == 1):
        return _additive_terms(t["args"][0], -sign)
    return [(sign, t)]


def _index_annotations(stmt: str):
    """T[i : 3, j : 0 .. 3] := body -> ("T[i, j] := body", {"i": 3, "j": 4})."""
    import re
    m = re.match(rf"^(\s*{_NAME_RE})\[([^\[\]]*)\](\s*:=.*)$", stmt)
    if not m or ":" not in m.group(2):
        return stmt, {}
    names, ranges = [], {}
    for item in m.group(2).split(","):
        if ":" in item:
            nm, dom = (x.strip() for x in item.split(":", 1))
            if ".." in dom:
                lo, hi = (x.strip() for x in dom.split(".."))
                if lo != "0":
                    raise ScriptError("index ranges start at 0 (list positions); write the count, e.g. T[i : 3]")
                ranges[nm] = int(hi) + 1
            else:
                ranges[nm] = int(dom)
        else:
            nm = item.strip()
        names.append(nm)
    return f"{m.group(1)}[{', '.join(names)}]{m.group(3)}", ranges


def _length_at(v, depth):
    """The length of the nested list v at the given depth (None when it is not a list there)."""
    for _ in range(depth):
        if not isinstance(v, list) or not v:
            return None
        v = v[0]
    return len(v) if isinstance(v, list) else None


def _is_inf(v) -> bool:
    return not isinstance(v, Expr) and str(v) in ("oo", "-oo")


def _isolation_attrs(t):
    """f(x) := body @ uses(a, g) / @ isolated: the isolation markers become attributes of the :=
    node; other attributes of a := node (a := e @ need(order(4))) belong to its right side."""
    lhs, rhs = t["args"]
    attrs = dict(t.get("attrs") or {})
    iso = {k: attrs.pop(k) for k in ("uses", "isolated") if k in attrs}
    while rhs.get("head") == "@" and len(rhs["args"]) == 2:
        mark = rhs["args"][1]
        if mark.get("atom") == "sym" and mark["value"] == "isolated":
            iso["isolated"] = True
        elif mark.get("head") == "uses":
            iso["uses"] = list(mark["args"])
        else:
            break
        rhs = rhs["args"][0]
    rhs_attrs = dict(rhs.get("attrs") or {})
    while rhs.get("head") != "@" and "uses" in rhs_attrs or "isolated" in rhs_attrs:
        if "uses" in rhs_attrs:
            iso["uses"] = rhs_attrs.pop("uses")
        if "isolated" in rhs_attrs:
            iso["isolated"] = rhs_attrs.pop("isolated")
    if attrs:
        rhs_attrs.update(attrs)
    if "head" in rhs:
        rhs = {**rhs, **({"attrs": rhs_attrs} if rhs_attrs else {})}
        if not rhs_attrs:
            rhs.pop("attrs", None)
    out = {"head": ":=", "args": [lhs, rhs]}
    if iso:
        out["attrs"] = iso
    return out


def _reassociate(t):
    """``@`` binds more loosely than ``:=``, ``=`` and ``|->`` in FacetIR, so ``a := e @ subst(...)``
    reads as ``(a := e) @ subst(...)``, ``e @ subst(...) = 0`` as ``e @ (subst(...) = 0)`` and
    ``s |-> e @ subst(s)`` as ``(s |-> e) @ subst(s)``. Scripts mean the substitution to apply to
    the expression next to it: these trees are rearranged."""
    if not isinstance(t, dict) or "head" not in t:
        return t
    head, args = t["head"], t["args"]
    if head == ":=" and len(args) == 2:
        t = _isolation_attrs(t)
        head, args = t["head"], t["args"]
    if head == "//" and len(args) == 2 and args[0].get("head") == ":=":
        # a := e // f  is  a := (e // f)
        inner = args[0]
        return _reassociate({"head": ":=", "args": [inner["args"][0], {"head": "//", "args": [inner["args"][1], args[1]]}]})
    if head == "@" and len(args) == 2:
        left, right = args
        if left.get("head") in (":=", "=", "->"):
            # (a := e) @ ctx  ->  a := (e @ ctx)
            return _reassociate({"head": left["head"], "args": [left["args"][0],
                                                                {"head": "@", "args": [left["args"][1], right]}]})
        if right.get("head") == "assume" and right.get("args") and isinstance(left, dict) and "head" in left:
            cond = right["args"][0] if len(right["args"]) == 1 else {"head": "&&", "args": right["args"]}
            return _reassociate({**left, "attrs": {**(left.get("attrs") or {}), "assume": cond}})
        rotated = _rotate(left, right)
        if rotated is not None:
            return _reassociate(rotated)
    t = {**t, "args": [_reassociate(a) for a in args]}
    args = t["args"]
    if head == "subst" and args and args[0].get("head") == "lam":
        lam = args[0]
        return {"head": "lam", "args": [lam["args"][0],
                                        _reassociate({"head": "subst", "args": [lam["args"][1]] + args[1:]})]}
    if head == "subst" and args and args[0].get("head") in (":=", "=", "->"):
        inner = args[0]
        return {"head": inner["head"], "args": [inner["args"][0],
                                                _reassociate({"head": "subst", "args": [inner["args"][1]] + args[1:]})]}
    return t


_OPERATORS = ("+", "-", "*", "/", "^", "=", "->", ":=")


def _rotate(e, r):
    """e @ (subst(rules) op x ...): the context belongs to e, the leftmost operand."""
    if r.get("head") == "subst":
        return {"head": "subst", "args": [e] + r["args"]}
    if r.get("head") in _OPERATORS and r.get("args"):
        inner = _rotate(e, r["args"][0])
        if inner is not None:
            return {**r, "args": [inner] + r["args"][1:]}
    return None


# ---------------------------------------------------------------- the interpreter

# Pause point of the session side channel (wolfsymb.mathematica_bridge): when PAUSED is set, the interpreter waits
# at the next user-function call or statement. Checking a module flag costs a few nanoseconds per call.
PAUSED = False
_RESUME = None


def pause(on: bool = True) -> None:
    """Pause (on) or resume the interpreters of this process at their next statement or user-function call, and
    kernel (C++) loops at their next cancellation point (an abort still stops a paused loop)."""
    global PAUSED, _RESUME
    import threading
    if _RESUME is None:
        _RESUME = threading.Event()
    if on:
        _RESUME.clear()
        PAUSED = True
    else:
        PAUSED = False
        _RESUME.set()
    if hasattr(_core, "set_pause"):      # kernel loops pause at their next cancellation point too (E2)
        _core.set_pause(bool(on))


_EXEMPT = None


def pause_exempt():
    """Mark the calling thread as never paused (the side channel's own evaluations)."""
    global _EXEMPT
    import threading
    if _EXEMPT is None:
        _EXEMPT = threading.local()
    _EXEMPT.on = True


def _pause_wait() -> None:
    if _EXEMPT is not None and getattr(_EXEMPT, "on", False):
        return
    while PAUSED and _RESUME is not None:
        _RESUME.wait(0.5)       # releases the GIL; side-channel threads keep working


class Interpreter:
    def __init__(self, out=None, echo: bool = True, trace: bool = False, keep_going: bool = False,
                 strict: bool = False):
        self.out = out if out is not None else sys.stdout
        self.echo = echo
        self.trace = trace
        self.keep_going = keep_going
        self.strict = strict      # name clashes are errors; definitions declare their imports
        self.symbol_uses = {}     # name -> (value name, line): the name occurs as a symbol in that value
        self.late_reads = {}      # name -> [(function, line)]: read late by a function defined while bound
        self.defined_at = {}      # name -> line of its latest global binding
        self.errors = []          # (line, message) with keep_going
        self.env = {}
        self.figures = []        # portable figures generated by this script
        self.assumed = {}
        self.generators = set()
        self.index_ranges = {}    # index name -> number of values (indexRange)
        self.default_range = None
        self.passed = 0
        self.heuristic = 0
        self._heuristic = False   # set by zero tests (if, while and check conditions)
        self.sown = []            # reap(...) collectors, innermost last
        self.failed = []
        self.warnings = []
        self.warning_payloads = []
        self._source_lines = []
        self._seen = None         # the messages of the running statement (wolfsymb.messages.collect)
        self.records = None       # a list: one JSON record per statement (wolfsymb run --json)
        self.spell_checked = set()
        self.report = []          # (kind, payload) for the markdown report
        self.generation = 0       # bumped on every global binding (invalidates memoised calls)
        self.name, self.lineno = "<script>", 0
        self.failed_names = {}    # name -> line of its failed assignment (keep_going)
        self.echo_source = True   # print "» statement" before a result (the REPL prints results only)

    def emit(self, text: str = ""):
        print(text, file=self.out)

    def warn(self, message: str, code: str = "W_SCRIPT"):
        """A coded message (wolfsymb.messages): collected per statement and printed once, with its code."""
        from . import messages
        w = messages.message(code, message, where={"file": self.name, "line": self.lineno})
        if w is not None and self._seen is None:
            self._print_warning(w)          # outside a statement (object loading): at once

    def _print_warning(self, w):
        text = f"warning: {self.name}:{w.where.get('line', self.lineno)}: {w.code}: {w.text}"
        self.warnings.append(text)
        self.warning_payloads.append(w.to_dict())
        if self.records is None:
            print(text, file=sys.stderr)

    def clash(self, message: str, code: str = "W_SYMBOL_CAPTURE"):
        """A name clash: an error in strict mode, else a warning."""
        if self.strict:
            raise ScriptError(f"strict: {message}")
        self.warn(message, code)

    def track(self, name: str, value):
        """Name diagnostics for a new global binding (scoping plan S3)."""
        line = getattr(self, "lineno", 0)
        if name in self.symbol_uses and self.symbol_uses[name][0] != name:
            holder, at = self.symbol_uses.pop(name)
            self.clash(f"{name} is a symbol in {holder} (line {at}); {holder} keeps the symbol, "
                       f"later uses of {name} mean the new value")
        if name in self.late_reads and name in self.env:
            for fname, at in self.late_reads.pop(name):
                self.clash(f"{fname} (line {at}) reads {name} when called: it now sees the new value "
                           f"(define {fname} with @ uses({name}) to keep the value it had)", "W_LATE_BINDING")
        stack, seen = [value], 0
        while stack and seen < 64:
            v = stack.pop()
            seen += 1
            if isinstance(v, list):
                stack.extend(v[:16])
            elif isinstance(v, Expr) and not v.is_number():
                for sym in api.free_symbols(v):
                    if sym.name != name:
                        self.symbol_uses.setdefault(sym.name, (name, line))
        self.defined_at[name] = line

    def bind(self, name: str, value):
        """A global binding, with a warning when it hides a built-in, a constant or a generator."""
        if not isinstance(value, UserFunction):
            self.track(name, value)
        if name in BUILTINS or name in SPECIAL:
            self.warn(f"'{name}' hides the built-in function of that name", "W_SHADOW")
        elif name in CONSTANTS:
            self.warn(f"'{name}' hides the constant {name}", "W_SHADOW")
        elif name in self.generators and not isinstance(value, NCElement):
            self.warn(f"'{name}' hides an algebra generator", "W_SHADOW")
        self.env[name] = value
        self.generation += 1

    # ------------------------------------------------------------ running

    def run(self, text: str, name: str = "<script>"):
        # Builtins that call back into the script (select, map, apply) use _CURRENT; a nested run
        # (a module import) hands it back to the outer interpreter afterwards.
        global _CURRENT
        outer, _CURRENT = _CURRENT, self
        try:
            # A script is an abortable evaluation even without a notebook host.
            # An outer host token remains visible through this nested scope.
            if hasattr(_core, "AbortController"):
                with api.abort_scope():
                    return self._run_unscoped(text, name)
            return self._run_unscoped(text, name)
        finally:
            if outer is not None:
                _CURRENT = outer

    def _run_unscoped(self, text: str, name: str):
        started = time.perf_counter()
        self.name = name
        self._source_lines = text.splitlines()
        if text.lstrip().startswith("# strict"):
            self.strict = True
        for lineno, stmt in _statements(text):
            if hasattr(_core, "check_abort"):
                api.check_abort()
            self.lineno = lineno
            t0 = time.perf_counter()
            if self.records is not None:
                saved_out, self.out = self.out, io.StringIO()
            from . import messages
            error = None
            with messages.collect() as seen:
                self._seen = seen
                try:
                    tree = self._execute(stmt, name, lineno)
                except ScriptError as ex:
                    error, tree = ex, getattr(ex, "tree", None)
                finally:
                    self._seen = None
            shown = set()
            for w in seen:                      # each message once per statement, with its code
                if (w.code, w.text) not in shown:
                    shown.add((w.code, w.text))
                    self._print_warning(w)
            if self.records is not None:
                captured, self.out = self.out.getvalue(), saved_out
                self.records.append(_statement_record(lineno, stmt, captured, error, seen))
            if error is not None:
                if self.keep_going or self.records is not None:
                    self.errors.append((lineno, error.message))
                    self._mark_failed(tree, stmt)
                    if self.records is None:
                        self.emit(f"  ! {str(error).splitlines()[0]}")
                    continue
                raise error
            if self.trace:
                print(f"trace: {name}:{lineno}: {time.perf_counter() - t0:.3f} s  {stmt[:70]}", file=sys.stderr)
        self.elapsed = time.perf_counter() - started
        return self

    def _locate_in_source(self, err):
        """The payload's line and column in the source file (the caret stays under the statement)."""
        col = err.where.get("column")
        if col is not None and self._source_lines:
            err.where["offset"] = col
            err.where["line"], err.where["column"] = _source_position(self._source_lines, err.where["line"], col)
        return err

    def _execute(self, stmt: str, name: str, lineno: int):
        """Parses and runs one statement; every failure becomes a ScriptError with the payload."""
        names, rhs_text = _destructuring(stmt)
        try:
            stmt_parsed, self.local_ranges = _index_annotations(stmt) if not names else (stmt, {})
        except ScriptError as ex:
            raise self._locate_in_source(_located(ex, name, lineno, stmt)) from None
        source = rhs_text if names else stmt_parsed
        try:
            tree = _reassociate(json.loads(_core.facet_convert(source, "surface", "object")))
        except Exception as ex:
            err = ScriptError(f"cannot parse: {stmt}\n  {ex}", code="E_PARSE")
            offset = _parse_offset(str(ex))
            if offset is not None and source == stmt:
                err.where = {"column": offset + 1}
            raise self._locate_in_source(_located(err, name, lineno, stmt)) from None
        try:
            if names:
                self.destructure(names, tree)
            else:
                self.statement(tree, stmt)
        except (ScriptError, Exception) as ex:  # noqa: BLE001 - reported with the statement
            err = self._locate_in_source(_located(ex, name, lineno, stmt))
            err.tree = tree
            raise err from None
        return tree

    def _mark_failed(self, tree, stmt):
        tree = tree if tree is not None else None
        names, _ = _destructuring(stmt)
        lhs = tree.get("args", [{}])[0] if isinstance(tree, dict) and tree.get("head") == ":=" else {}
        if lhs.get("head") == "cond":
            lhs = lhs["args"][0]
        target = lhs.get("value") if lhs.get("atom") == "sym" else lhs.get("head")
        for n in (names or ([target] if target else [])):
            self.failed_names[n] = self.lineno      # its statement failed: n stays unbound

    def destructure(self, names, tree):
        value = self.eval(tree, self.env)
        if not isinstance(value, list) or len(value) != len(names):
            raise ScriptError(f"{', '.join(names)} := ... needs a list of {len(names)} values")
        for n, v in zip(names, value):
            self.bind(n, v)

    def names_report(self) -> str:
        """--names: every global name, what it is, where it was bound and how it is used."""
        rows = []
        for n in sorted(set(self.env) - {"previousResult"}):
            v = self.env[n]
            kind = ("isolated function" if isinstance(v, UserFunction) and isinstance(v.env, Scope) and v.env.sealed
                    else "function" if isinstance(v, UserFunction) else "list" if isinstance(v, list) else "value")
            notes = []
            if n in self.symbol_uses:
                notes.append(f"symbol in {self.symbol_uses[n][0]} (line {self.symbol_uses[n][1]})")
            if n in self.late_reads:
                notes.append("read late by " + ", ".join(f for f, _ in self.late_reads[n]))
            rows.append(f"  {n:20s} {kind:18s} line {self.defined_at.get(n, '?')!s:5s} {'; '.join(notes)}")
        free = sorted(set(self.symbol_uses) - set(self.env))
        if free:
            rows.append("  symbols: " + ", ".join(free))
        return "\n".join(["names:"] + rows)

    def statement(self, t, src: str):
        if PAUSED:
            _pause_wait()
        if "atom" in t and t["atom"] == "str":
            self.emit(t["value"])
            self.report.append(("text", t["value"]))
            return
        head = t.get("head")
        if head == ":=":
            self.assign(t["args"][0], t["args"][1], t.get("attrs") or {})
            lhs = t["args"][0]
            if lhs.get("atom") == "sym" and lhs["value"] in self.env:
                self.env["previousResult"] = self.env[lhs["value"]]
            return
        if head == "check":
            self.check(t, src)
            return
        v = self.eval_contracted(t)
        if v is not None:
            self.env["previousResult"] = v      # Mathematica's % (the converter writes % so)
        if head in ("show", "print", "mmaPrint", "assume", "declare", "indices", "algebra", "indexRange", "setCase", "setPart", "do", "while") or v is None:
            return
        if self.echo:
            if self.echo_source:
                self.emit(f"  » {src}")
            self.emit(f"    {_show(v)}" if self.echo_source else _show(v))
        self.report.append(("result", (src, v)))

    def assign(self, lhs, rhs, attrs=None):
        if lhs.get("atom") == "sym":
            if self.contracted(rhs):
                # s := A[i, j] B[i, j]: a full contraction (Einstein summation, no free index)
                self.bind(lhs["value"], self.indexed({"head": "at", "args": [lhs]}, rhs))
            else:
                value = self.eval(rhs, self.env)
                if isinstance(value, objects.ScriptClass) and value.name == "class":
                    value.name = lhs["value"]           # C := class(...): the class is named C
                self.bind(lhs["value"], value)
            return
        if lhs.get("head") == "at" and lhs["args"][0].get("atom") == "sym" and \
                all(a.get("atom") == "sym" for a in lhs["args"][1:]):
            self.bind(lhs["args"][0]["value"], self.indexed(lhs, rhs))
            return
        if "head" in lhs:
            self.define(lhs, rhs, None, attrs)
            return
        raise ScriptError("the left side of := must be a name, f(x, ...) or T[i, j]")

    def define(self, lhs, rhs, scope, attrs=None):
        """f(x, y) := body (the general definition), f(0) := v (a value for literal arguments), or a
        clause mixing names, literal values and list patterns: f(0, x) := ..., f(list(r, s)) := ...
        Clauses are tried before the general definition, the most specific first. In a block the
        function is local to it."""
        guard = None
        if lhs.get("head") == "cond":
            lhs, guard = lhs["args"][0], lhs["args"][1]
        name = lhs["head"]
        home = scope if scope is not None else self.env
        existing = home.get(name)
        if attrs and ("uses" in attrs or "isolated" in attrs):
            home = self.isolated_home(name, lhs, rhs, guard, attrs, scope)
        elif scope is None:
            if self.strict:
                raise ScriptError(f"strict: {name} must declare what it uses: {name}(...) := ... @ uses(names) "
                                  f"or @ isolated")
            params = _free_names(lhs, set())
            reads = _free_names(rhs, set()) | (_free_names(guard, set()) if guard is not None else set())
            for n in reads - params - {name}:
                if n in self.env and not isinstance(self.env[n], UserFunction):
                    self.late_reads.setdefault(n, []).append((name, getattr(self, "lineno", 0)))
            self.defined_at[name] = getattr(self, "lineno", 0)
        base = existing if isinstance(existing, UserFunction) and existing.name == name else None
        from .patterns import _kind
        if any(a.get("head") == "meta" and _kind(a) in ("seq", "seq?") for a in lhs["args"]):
            # a sequence parameter: the clause takes calls of any arity
            if base is None:
                base = UserFunction(name, [], None, home)
                base.placeholder = True
            pats = [{"head": "meta", "args": [a]} if a.get("atom") == "sym" and a["value"] not in CONSTANTS else a
                    for a in lhs["args"]]          # plain names are pattern variables here
            base.var_clauses.append((pats, rhs, home, guard))
            base.cache = {}
            self._bind_function(scope, name, base)
            return
        n = len(lhs["args"])
        f = base if base is not None and len(base.params) == n and not base.placeholder else \
            base.others.get(n) if base is not None else None
        from .patterns import has_meta
        literal_names = any(has_meta(a) for a in lhs["args"])     # f(?x, n): n is a literal symbol
        specs = [self.arg_spec(a, home, literal_names) for a in lhs["args"]]
        if guard is not None:
            if f is None:
                f = UserFunction(name, [f"_{k}" for k in range(len(specs))], None, home)
            f.clauses[(_spec_signature(specs), json.dumps(guard, sort_keys=True))] = (specs, rhs, home, guard)
            f.cache = {}
        elif all(sp[0] == "var" for sp in specs):
            g = UserFunction(name, [sp[1] for sp in specs], rhs, home)
            if f is not None:
                g.cases, g.clauses = f.cases, f.clauses
            f = g
        else:
            if f is None:
                f = UserFunction(name, [f"_{k}" for k in range(len(specs))], None, home)
            if all(sp[0] == "lit" for sp in specs):
                f.cases[tuple(sp[1] for sp in specs)] = self.eval(rhs, home)
            else:
                f.clauses[_spec_signature(specs)] = (specs, rhs, home, None)
            f.cache = {}
        if base is None or base is f or (len(base.params) == n and not base.placeholder):
            if base is not None and base is not f:     # a new general definition of the same arity
                f.others, f.var_clauses = base.others, base.var_clauses
            self._bind_function(scope, name, f)
        else:
            base.others[n] = f      # another arity of the bound function
            base.cache = {}
            self._bind_function(scope, name, base)

    def _bind_function(self, scope, name, f):
        if scope is not None:
            dict.__setitem__(scope, name, f)
        else:
            self.bind(name, f)
        pending = getattr(self, "_pending_seal", None)
        if pending is not None and pending[1] == name:
            dict.__setitem__(pending[0], name, f)     # the isolated body may call f itself
            self._pending_seal = None

    # ------------------------------------------------------------ isolated definitions

    def isolated_home(self, name, lhs, rhs, guard, attrs, scope):
        """The private, sealed environment of f(x) := body @ uses(a, g) (or @ isolated): the
        imported names, each a snapshot taken now; an imported function comes with the snapshot of
        everything it depends on, kept out of sight of f's body (scoping plan S2)."""
        uses = attrs.get("uses")
        names = [] if uses is None else [u["value"] for u in (uses if isinstance(uses, list) else [uses])]
        outer = scope if scope is not None else self.env
        home = Scope(None, sealed=True)
        memo, captured = {}, []
        for n in names:
            if not (_bound(outer, n) or n in self.env):
                if n in self.failed_names and not self.strict:
                    # a cascade, not a typo: the statement that should have bound n failed
                    self.warn(f"{name} uses {n}, whose statement failed (line {self.failed_names[n]}); "
                              f"inside {name} it is the symbol {n}", "W_FAILED_DEPENDENCY")
                    continue
                raise ScriptError(f"{name} uses {n}, which is not defined (a symbol needs no import)")
            dict.__setitem__(home, n, self.snapshot(self.lookup(n, outer), memo, captured, n))
        params = _free_names(lhs, set())
        free = _free_names(rhs, set()) | (_free_names(guard, set()) if guard is not None else set())
        for n in sorted(free - params - set(names) - {name}):
            if n in self.env and not isinstance(self.env[n], api.Ball):
                self.warn(f"{name} does not import {n}: inside {name} it is the symbol {n} "
                          f"(add it to uses(...) to use its value)", "W_NOT_IMPORTED")
        home.imports = names
        home.captured = captured
        self._pending_seal = (home, name)
        return home

    def snapshot(self, v, memo, captured, label):
        """v as an isolated definition sees it: values as they are now (they are immutable); a
        function copied with its own sealed environment holding snapshots of the globals it reads."""
        if isinstance(v, list):
            return [self.snapshot(x, memo, captured, label) for x in v]
        if not isinstance(v, UserFunction):
            return v
        if id(v) in memo:
            return memo[id(v)]
        g = UserFunction(v.name, list(v.params), v.body, v.env)
        memo[id(v)] = g
        g.cases, g.placeholder = dict(v.cases), v.placeholder
        sealed = isinstance(v.env, Scope) and v.env.sealed
        env = v.env if sealed else Scope(None, sealed=True)
        if not sealed:
            # a late-binding function: freeze the globals it reads, transitively
            reads = set()
            for body in [v.body] + [c[1] for c in v.clauses.values()] + [c[1] for c in v.var_clauses]:
                if body is not None:
                    reads |= _free_names(body, set())
            for c in list(v.clauses.values()) + v.var_clauses:
                if c[3] is not None:
                    reads |= _free_names(c[3], set())
            reads -= set(v.params)
            for n in sorted(reads):
                if n == v.name:
                    dict.__setitem__(env, n, g)
                elif n in self.env:
                    dict.__setitem__(env, n, self.snapshot(self.env[n], memo, captured, f"{label}.{n}"))
                    captured.append(f"{label}.{n}")
            g.env = env
        home_of = (lambda h: env if (h is self.env and not sealed) else h)
        g.clauses = {k: (sp, body, home_of(h), gd) for k, (sp, body, h, gd) in v.clauses.items()}
        g.var_clauses = [(pats, body, home_of(h), gd) for pats, body, h, gd in v.var_clauses]
        g.others = {k: self.snapshot(o, memo, captured, label) for k, o in v.others.items()}
        return g

    def apply_sequence_clauses(self, f, vals):
        """The first sequence clause f(?x..., ...) matching vals, evaluated; None when none matches."""
        from .patterns import Matcher, PatternRule
        for pats, body, home, guard in f.var_clauses:
            rule = PatternRule({"head": "list", "args": pats}, None, home, self.eval)
            for binds in Matcher(rule).match_seq(pats, list(vals), {}):
                local = Scope(home if home is not self.env else None, binds)
                if guard is not None and not self.truth(self.eval(guard, local))[0]:
                    continue
                return (self.eval(body, local),)
        return None

    def arg_spec(self, a, env, literal_names=False):
        from .patterns import has_meta
        if a.get("atom") == "sym" and a["value"] not in CONSTANTS and not literal_names:
            return ("var", a["value"])
        if has_meta(a):
            return ("pattern", a, env)
        if a.get("head") == "list":
            return ("list", [self.arg_spec(x, env) for x in a["args"]])
        return ("lit", _num(self.eval(a, env)))

    def eval_contracted(self, t):
        """Evaluates a statement-level expression, summing Einstein dummies when there are any."""
        if self.contracted(t):
            return self.indexed({"head": "at", "args": [{"atom": "sym", "value": "_"}]}, t)
        return self.eval(t, self.env)

    def contracted(self, t) -> bool:
        """True when some list is indexed by an unbound name (an Einstein dummy)."""
        if not isinstance(t, dict) or "head" not in t:
            return False
        if t["head"] in ("lam", "table", "sum", "product", "integrate", "diff", "parallelTable", "parallelSum") and t["args"] and \
                t["args"][0].get("head") == "binder":
            return False
        if t["head"] in ("at", "epsilon") or (t["head"] == "delta" and len(t["args"]) == 2):
            for a in t["args"][1:] if t["head"] == "at" else t["args"]:
                if a.get("atom") == "sym" and a["value"] not in self.env and a["value"] not in CONSTANTS:
                    return True
        return any(self.contracted(a) for a in t["args"])

    def indexed(self, lhs, rhs):
        """T[i, j] := body with Einstein summation. An index name in the body that is not on the left
        (and not bound) is a dummy: it must occur at least twice and is summed at the lowest node
        containing all its occurrences; when that node is a sum, separately in each of its terms
        that contains it (a[i] b[i] + c[i] d[i] sums each product). Ranges come from the lengths of
        the lists the indices address."""
        free = [a["value"] for a in lhs["args"][1:]]
        ranges, occ = {}, {}

        def is_index(nm):
            return nm in free or (nm not in self.env and nm not in CONSTANTS)

        def note(nm, path, size):
            occ.setdefault(nm, []).append(path)
            if size is not None:
                if ranges.get(nm, size) != size:
                    raise ScriptError(f"index {nm} runs over ranges of different lengths")
                ranges[nm] = size

        def symbols_in(t):
            if t.get("atom") == "sym":
                return [t["value"]]
            return [n for a in t.get("args", []) for n in symbols_in(a)]

        def scan(t, path):
            if not isinstance(t, dict) or "head" not in t:
                return
            if t["head"] == "at":
                container = None
                for depth, a in enumerate(t["args"][1:]):
                    if a.get("atom") == "sym":
                        if not is_index(a["value"]):
                            continue
                        if container is None:
                            try:
                                container = self.eval(t["args"][0], {})
                            except Exception:
                                container = False
                        note(a["value"], path, _length_at(container, depth))
                    else:
                        # an index expression such as i + 1: an occurrence, the range comes from elsewhere
                        for nm in symbols_in(a):
                            if is_index(nm) and nm not in ("I", "pi"):
                                note(nm, path, None)
                scan(t["args"][0], path + (0,))
                return
            if t["head"] == "epsilon":
                # the n-dimensional Levi-Civita symbol: each index runs over 0 .. n-1
                for a in t["args"]:
                    if a.get("atom") == "sym" and is_index(a["value"]):
                        note(a["value"], path, len(t["args"]))
                return
            if t["head"] == "delta" and len(t["args"]) == 2:
                for a in t["args"]:
                    if a.get("atom") == "sym" and is_index(a["value"]):
                        note(a["value"], path, None)
                return
            for k, a in enumerate(t["args"]):
                scan(a, path + (k,))
        scan(rhs, ())
        placements = {}   # path -> [dummy names summed there]

        def place(name, paths, node, prefix):
            # lowest common ancestor of the occurrences, pushed through sums
            lca = paths[0]
            for q in paths[1:]:
                n = 0
                while n < min(len(lca), len(q)) and lca[n] == q[n]:
                    n += 1
                lca = lca[:n]
            sub = node
            for k in lca[len(prefix):]:
                sub = sub["args"][k]
            if sub.get("head") in ("+", "-", "neg", "=", "!=", "<", ">", "<=", ">=", "&&", "||", "list", "->"):
                # sums, the sides of equations and list entries are separate summation scopes
                for k in range(len(sub["args"])):
                    group = [q for q in paths if len(q) > len(lca) and q[len(lca)] == k]
                    if group:
                        place(name, group, sub["args"][k], lca + (k,))
                return
            if len(paths) < 2:
                raise ScriptError(f"index {name} occurs once in a term: free indices must appear on the left")
            placements.setdefault(lca, []).append(name)

        for name, paths in occ.items():
            if name not in free:
                place(name, paths, rhs, ())
        declared = {**self.index_ranges, **getattr(self, "local_ranges", {})}
        for n in set(free) | {d for ds in placements.values() for d in ds}:
            if n in declared:
                if n in ranges and ranges[n] != declared[n]:
                    raise ScriptError(f"index {n} is declared with {declared[n]} values but runs over {ranges[n]} here")
                ranges[n] = declared[n]
            elif n not in ranges:
                if self.default_range is None:
                    raise ScriptError(f"the range of index {n} is not known: it must index a list or epsilon on the "
                                      f"right, or be declared with {n} : count on the left or indexRange(count, {n})")
                ranges[n] = self.default_range

        def rewrite(t, path):
            if isinstance(t, dict) and "head" in t:
                t = {**t, "args": [rewrite(a, path + (k,)) for k, a in enumerate(t["args"])]}
            for name in placements.get(path, []):
                t = {"head": "sum", "args": [{"head": "binder", "args": [{"atom": "sym", "value": name},
                     {"head": "range", "args": [{"atom": "int", "value": "0"},
                                                {"atom": "int", "value": str(ranges[name] - 1)}]}]}, t]}
            return t
        body = rewrite(rhs, ())

        def build(prefix):
            if len(prefix) == len(free):
                return self.eval(body, Scope(None, zip(free, (api.number(v) for v in prefix))))
            return [build(prefix + (k,)) for k in range(ranges[free[len(prefix)]])]
        return build(())

    def check(self, t, src):
        args = t["args"]
        if len(args) != 1:
            raise ScriptError("check takes one equation or condition")
        self._heuristic = False
        ok, detail = self.truth(self.eval_contracted(args[0]))
        if ok:
            self.passed += 1
            mark = "✓~" if self._heuristic else "✓"
            self.heuristic += self._heuristic
            self.emit(f"  {mark} {src}" + ("   (by the simplify search)" if self._heuristic else ""))
            self.report.append(("check", (src, True, self._heuristic)))
        else:
            self.failed.append(src)
            self.emit(f"  ✗ {src}" + (f"   (difference: {_show(detail)})" if detail is not None else ""))
            self.report.append(("check", (src, False, False)))

    def truth(self, v):
        if isinstance(v, bool):
            return v, None
        if isinstance(v, Equation):
            return self.equal(v.lhs, v.rhs)
        if isinstance(v, list):
            for x in v:
                ok, d = self.truth(x)
                if not ok:
                    return ok, d
            return True, None
        if _is_predicate(v):
            t = api.truth(v)
            if t is True or t is False:
                return t, None if t else f"{_show(v)} is false"
            return False, f"{_show(v)} is not decided"
        if isinstance(v, Expr):
            return self.zero(v)
        raise ScriptError(f"check: cannot decide {_show(v)}")

    def zero(self, d):
        ok, trust = calculus.zero_test(d)
        if ok:
            self._heuristic = self._heuristic or trust == "heuristic"
            return True, None
        return False, calculus.canonical(d)

    def equal(self, a, b):
        if isinstance(a, list) or isinstance(b, list):
            if not (isinstance(a, list) and isinstance(b, list)):
                b = [b] * len(a) if isinstance(a, list) else b
                a = [a] * len(b) if isinstance(b, list) and not isinstance(a, list) else a
            if len(a) != len(b):
                return False, "lists of different lengths"
            for x, y in zip(a, b):
                ok, d = self.equal(x, y)
                if not ok:
                    return ok, d
            return True, None
        if isinstance(a, Rule) and isinstance(b, Rule):
            ok1, d1 = self.equal(a[0], b[0])
            ok2, d2 = self.equal(a[1], b[1])
            return ok1 and ok2, d1 if not ok1 else d2
        a, b = _num(a), _num(b)
        if isinstance(a, tensor.TensorExpr) or isinstance(b, tensor.TensorExpr):
            d = a - b
            z = tensor.canonicalize_indices(d) if isinstance(d, tensor.TensorExpr) else d
            ok = (not z.terms) if isinstance(z, tensor.TensorExpr) else z == 0
            return ok, None if ok else z
        if isinstance(a, Expr) and isinstance(b, Expr):
            return self.zero(a - b)
        if isinstance(a, Operator) or isinstance(b, Operator):
            raise ScriptError("operators are compared by applying them: check(A(F) = B(F))")
        ok = a == b
        return bool(ok), None if ok else f"{_show(a)} != {_show(b)}"

    # ------------------------------------------------------------ evaluation

    def variable(self, t, env, where="here", numbers=False):
        """A variable position (diff and solve variables, the left side of a rule, ...): a bare name
        means its symbol even when it has a value, unless the value is a symbol or a list of symbols
        (vars := {x, y}); a set-aside value is reported."""
        if t.get("atom") != "sym" or t["value"] in CONSTANTS:
            return self.eval(t, env)
        name = t["value"]
        if not (_bound(env, name) or _global(self, env, name) or (name in self.assumed and not _sealed(env))):
            return self.value_of(name, env)
        v = self.lookup(name, env)
        if isinstance(v, Expr) and v.kind == "symbol":
            return v
        if isinstance(v, list) and v and all(isinstance(x, Expr) and x.kind == "symbol" for x in v):
            return v
        if isinstance(v, (UserFunction, PatternValue)) or callable(v):
            return self.value_of(name, env)
        if numbers and isinstance(v, Expr) and v.is_number():
            return v          # diff(f, x, n) with n := 2: an order
        self.clash(f"{name} has the value {_show(v)[:40]}; {where} uses the symbol {name}", "W_RULE_SYMBOL")
        return api.symbol(name)

    def value_of(self, name, env):
        """A name in value position: a named function definition f(x) := ... stands for the symbol f
        (Mathematica lets a symbol carry definitions and still appear in expressions)."""
        v = self.lookup(name, env)
        if isinstance(v, UserFunction) and v.name != "lambda" and v.name == name and \
                not (isinstance(env, Scope) and env.owner(name) is not None):
            return api.symbol(name)     # a global definition: the symbol (a local or imported one stays the function)
        return v

    def lookup(self, name, env):
        sealed = False
        if isinstance(env, Scope):
            o = env.owner(name)
            if o is not None:
                return o[name]
            sealed = _sealed(env)
        elif name in env:
            return env[name]
        if name in self.env and not sealed:
            return self.env[name]
        if name in CONSTANTS:
            return CONSTANTS[name]()
        if name in self.assumed and not sealed:
            return self.assumed[name]
        return api.symbol(name)

    def eval(self, t, env):
        from .assumptions import current_assumptions, assuming, refine_value
        facts = getattr(self, "assumption_facts", None)
        if facts is not None and not set(facts.fingerprint) <= set(current_assumptions().fingerprint):
            with assuming(facts):
                return refine_value(self._eval(t, env))
        return self._eval(t, env)

    def _eval(self, t, env):
        if PAUSED:
            _pause_wait()
        if hasattr(_core, "check_abort"):
            api.check_abort()
        if "atom" in t:
            kind, value = t["atom"], t["value"]
            if kind == "int":
                return api.number(int(value))
            if kind == "rat":
                p, q = value.split("/")
                return api.rational(int(p), int(q))
            if kind == "str":
                return value
            if kind == "real":
                raise ScriptError(f"inexact number {value}: write it as a fraction")
            return self.value_of(value, env)
        head, args = t["head"], t["args"]
        attrs = t.get("attrs", {})
        if "assume" in attrs:
            return self.eval_assuming(t, env)
        special = SPECIAL.get(head)
        if special is not None:
            return special(self, args, env, attrs)
        if _bound(env, head) or _global(self, env, head):
            f = self.lookup(head, env)
            if isinstance(f, objects.ScriptClass):
                return objects.construct(self, f, args, env)       # C(field := value, ...)
            return self.apply(f, _splice([self.eval(a, env) for a in args]), head)
        if head in objects.SCRIPT_CLASSES and head not in BUILTINS:
            return objects.construct(self, objects.SCRIPT_CLASSES[head], args, env)
        if head in BUILTINS:
            where = _VARIABLE_POSITIONS.get(head, ())
            vals = _splice([self.variable(a, env, head) if k in where else self.eval(a, env)
                            for k, a in enumerate(args)])
            try:
                return _listable(head, vals)
            except TypeError:
                from .diagnostics import check_call, usage_hint
                usage = check_call(BUILTINS[head], head, vals, {})
                if usage is None:
                    raise
                forms = usage_hint(head)
                raise ScriptError(f"{head}: {usage.message.split(': ', 1)[-1]}", code="E_ARITY",
                                  where={"function": head}, hint=f"forms: {forms}" if forms else None) from None
        if head == "meta":
            return PatternValue(t, env)
        vals = _splice([self.eval(a, env) for a in args])
        if any(isinstance(v, PatternValue) for v in vals):
            return PatternValue(t, env)          # G(?a...) is a pattern (cases, matchQ, rules)
        if vals:
            hit = objects.object_member_call(vals[0], head, vals[1:])    # m(obj, x) is obj::m(x)
            if hit is not None:
                return hit[0]
        if all(isinstance(v, (Expr, int)) for v in vals):
            if head in _MMA_LOWERED and len(vals) == 1:
                return _RECIPROCAL_INVERSES[_MMA_LOWERED[head]](vals[0])
            self.spell_check(head, env)
            return api.function(head, len(vals))(*[_sym_arg(v) for v in vals])
        if getattr(self, "mathematica_heads", False) and all(_listy_expr(v) for v in vals):
            # Mathematica's f[{1, 2}] for an undefined f: the list becomes a List call (printed {1, 2} back)
            return api.function(head, len(vals))(*[_list_call(v) for v in vals])
        from .diagnostics import suggest
        raise UnknownFunctionError(f"unknown function {head}", where={"function": head},
                                   did_you_mean=suggest(head, extra=list(BUILTINS) + list(self.env)),
                                   hint=_PYTHON_ONLY.get(head), data={"name": head})

    def spell_check(self, head: str, env):
        """W_SPELL once per name: an undefined function name that is a Mathematica spelling of a built-in
        (Integrate) or within one or two letters of a built-in name (integrat); the call stays symbolic."""
        if head in self.spell_checked:
            return
        if getattr(self, "mathematica_heads", False) and len(head) < 5:
            return      # Mathematica input: short undefined heads (f, g, av) are ordinary placeholders
        self.spell_checked.add(head)
        import difflib
        from .reference import _aliases
        alias = _aliases().get(head.lower())
        near = [alias] if alias and alias != head and alias in BUILTINS else []
        if not near and len(head) >= 5:
            near = _close_builtin(head)
        if near:
            self.warn(f"{head} is not defined, so {head}(...) stays a symbolic function; did you mean {near[0]}?",
                      "W_SPELL")

    def eval_assuming(self, t, env):
        """Evaluate an attributed expression under scoped facts resolved in its lexical environment."""
        cond = t["attrs"]["assume"]
        inner = {**t, "attrs": {k: v for k, v in t["attrs"].items() if k != "assume"}}
        if not inner["attrs"]:
            inner.pop("attrs")
        return _sp_assuming(self, [cond, inner], env, {})

    def apply(self, f, vals, name="function"):
        if PAUSED:
            _pause_wait()
        if isinstance(f, UserFunction):
            if len(vals) != len(f.params) or f.placeholder:
                if len(vals) in f.others:
                    return self.apply(f.others[len(vals)], vals, name)
                hit = self.apply_sequence_clauses(f, vals) if f.var_clauses else None
                if hit is not None:
                    return hit[0]
                if f.var_clauses or f.placeholder or f.others:
                    if all(isinstance(v, (Expr, int)) for v in vals):
                        return api.function(f.name, len(vals))(*[_num(v) for v in vals])
                    raise ScriptError(f"{f.name} has no definition for these arguments")
                n = len(f.params)
                if 0 < n < len(vals) and f.body is not None:
                    # f(a, b, c) for f(a, b) returning a function or an association: Mathematica's f[a, b][c]
                    head = self.apply(f, vals[:n], name)
                    if isinstance(head, UserFunction) or (callable(head) and not isinstance(head, Expr)):
                        return self.apply(head, vals[n:], name)
                raise ScriptError(f"{f.name} takes {len(f.params)} argument{'s' if len(f.params) != 1 else ''}, "
                                  f"got {len(vals)}", code="E_ARITY", where={"function": f.name},
                                  hint=f"{f.name}({', '.join(f.params)})")
            key = None
            if f.env is self.env:
                try:
                    from .assumptions import current_assumptions
                    key = (current_assumptions().fingerprint, tuple(_memo_key(v) for v in vals))
                    hash(key)
                except (TypeError, ValueError, ScriptError):
                    key = None
            if key is not None:
                if f.generation != self.generation:
                    f.cache, f.generation = {}, self.generation
                if key in f.cache:
                    return f.cache[key]
            if f.cases:
                try:
                    hit = f.cases.get(tuple(_case_key(v) for v in vals))
                except TypeError:
                    hit = None
                if hit is not None:
                    return hit
            if f.clauses:
                for specs, body, home, guard in sorted(f.clauses.values(),
                                                       key=lambda c: -(_specificity(c[0]) + (c[3] is not None))):
                    binds = {}
                    if all(_bind_spec(sp, v, binds) for sp, v in zip(specs, vals)):
                        local = Scope(home if home is not self.env else None, binds)
                        if guard is not None and not self.truth(self.eval(guard, local))[0]:
                            continue
                        out = self.eval(body, local)
                        if key is not None:
                            f.cache[key] = out
                        return out
            if f.body is None:
                hit = self.apply_sequence_clauses(f, vals) if f.var_clauses else None
                if hit is not None:
                    return hit[0]
                if f.name != "lambda" and all(isinstance(v, (Expr, int)) for v in vals):
                    return api.function(f.name, len(vals))(*[_num(v) for v in vals])
                raise ScriptError(f"{f.name} has no definition for these arguments")
            local = Scope(f.env if f.env is not self.env else None, zip(f.params, vals))
            out = self.eval(f.body, local)
            if key is not None:
                f.cache[key] = out
            return out
        if callable(f):
            return f(*vals)
        if isinstance(f, Expr) and f.kind == "symbol":
            defined = self.env.get(f.name, BUILTINS.get(f.name))
            if isinstance(defined, UserFunction) or (callable(defined) and not isinstance(defined, Expr)):
                return self.apply(defined, vals, f.name)
            if getattr(self, "mathematica_heads", False) and all(_listy_expr(v) for v in vals):
                return api.function(f.name, len(vals))(*[_list_call(v) for v in vals])
            return api.function(f.name, len(vals))(*[_num(v) for v in vals])
        raise ScriptError(f"{name} is not a function")


# ---------------------------------------------------------------- special forms

def _binder(t):
    """(variable name, domain tree) of a FacetIR binder."""
    if t.get("head") != "binder":
        raise ScriptError("expected a binder such as [x : a .. b] or [x -> a]")
    return t["args"][0]["value"], t["args"][1]


def _sp_arith(op):
    def f(it, args, env, attrs):
        vals = [it.eval(a, env) for a in args]
        if op == "neg":
            return _negate(vals[0])
        out = vals[0]
        for v in vals[1:]:
            out = _broadcast(op, out, v)
        return out
    return f


def _deep(f, v):
    """f applied to every expression in nested lists (and both sides of equations)."""
    if isinstance(v, list):
        return [_deep(f, x) for x in v]
    if isinstance(v, Equation):
        return Equation(_deep(f, v.lhs), _deep(f, v.rhs))
    return f(_num(v))


def _negate(v):
    return [_negate(x) for x in v] if isinstance(v, list) else -_num(v)


def _sp_equation(it, args, env, attrs):
    return Equation(it.eval(args[0], env), it.eval(args[1], env))


# built-ins whose arguments at these positions are variables (bare names mean symbols)
_VARIABLE_POSITIONS = {"solve": (1,), "solveFor": (1,), "coefficient": (1,), "collect": (1,), "exponent": (1,),
                       "coefficientList": (1,), "seriesCoefficient": (1,), "residue": (1,), "eliminate": (1,),
                       "dsolve": (), "apart": (1,), "factorTerms": (1,)}


def _sp_rule(it, args, env, attrs):
    from .patterns import PatternRule, has_meta
    if args[0].get("atom") == "sym":
        bound = it.lookup(args[0]["value"], env) if (_bound(env, args[0]["value"]) or _global(it, env, args[0]["value"])) else None
        if isinstance(bound, PatternValue):
            return PatternRule(bound.tree, args[1], env, it.eval)
    if has_meta(args[0]):
        # a pattern rule: both sides stay unevaluated until a match supplies the variables
        return PatternRule(args[0], args[1], env, it.eval)
    return Rule((it.variable(args[0], env, "the rule"), it.eval(args[1], env)))


def _sp_list(it, args, env, attrs):
    return list(_splice([it.eval(a, env) for a in args]))


def _sp_at(it, args, env, attrs):
    v = it.eval(args[0], env)
    for a in args[1:]:
        v = v[_int(it.eval(a, env))]
    return v


def _sp_lambda(it, args, env, attrs):
    from .patterns import PatternRule, has_meta
    params = [b["args"][0] if b.get("head") == "binder" else b for b in args[:-1]]
    if len(params) == 1 and params[0].get("atom") != "sym" and has_meta(params[0]):
        # f(?x) |-> x^2: a delayed pattern rule (Mathematica's :>), as in cases(l, f(?x) |-> x^2)
        return PatternRule(params[0], args[-1], env, it.eval)
    if any(q.get("atom") != "sym" for q in params):
        raise ScriptError("a |-> parameter must be a name, (x, y) or a pattern such as f(?x)")
    names = [_binder(b)[0] for b in args[:-1]]
    body = args[-1]
    return UserFunction("lambda", names, body, env if isinstance(env, Scope) else it.env)


def _sp_thread(it, args, env, attrs):
    """thread(f({a, b}, {c, d})) is {f(a, c), f(b, d)}; non-list arguments are repeated; equations and
    rules of lists thread too: thread({a, b} = {1, 2}) is {a = 1, b = 2} (Mathematica's Thread)."""
    if len(args) != 1:
        raise ScriptError("thread(f(args))")
    t = args[0]
    if t.get("head") in (None, "=", "->", "list"):
        return _thread_value(it.eval(t, env))
    vals = [it.eval(a, env) for a in t["args"]]
    n = _thread_length(vals)
    if n is None:
        return it.eval(t, env)
    names = [f"thread·{k}" for k in range(len(vals))]
    call = {"head": t["head"], "args": [{"atom": "sym", "value": q} for q in names]}
    return [it.eval(call, Scope(env, {q: (v[j] if isinstance(v, list) else v) for q, v in zip(names, vals)}))
            for j in range(n)]


def _thread_length(vals):
    ns = {len(v) for v in vals if isinstance(v, list)}
    if len(ns) > 1:
        raise ScriptError("thread: lists of different lengths")
    return ns.pop() if ns else None


def _thread_value(v):
    if isinstance(v, Equation):
        n = _thread_length([v.lhs, v.rhs])
        pick = lambda x, j: x[j] if isinstance(x, list) else x
        return v if n is None else [Equation(pick(v.lhs, j), pick(v.rhs, j)) for j in range(n)]
    if isinstance(v, Rule):
        n = _thread_length([v[0], v[1]])
        pick = lambda x, j: x[j] if isinstance(x, list) else x
        return v if n is None else [Rule((pick(v[0], j), pick(v[1], j))) for j in range(n)]
    return v


def _sp_replace_all(it, args, env, attrs):
    """e /. rule, e /. list(rules): substitution (FacetIR §5.4.10.2)."""
    e = it.eval(args[0], env)
    r = it.eval(args[1], env)
    return _substitute(e, r if isinstance(r, list) and not isinstance(r, Rule) else [r])


def _sp_pipe(it, args, env, attrs):
    """e // f is f(e); e // f(a, b) is f(e, a, b)."""
    f = args[1]
    if f.get("atom") == "sym":
        return it.eval({"head": f["value"], "args": [args[0]]}, env)
    if "head" in f:
        return it.eval({"head": f["head"], "args": [args[0]] + f["args"], **({"attrs": f["attrs"]} if f.get("attrs") else {})}, env)
    raise ScriptError("// needs a function on its right")


def _sp_logic(is_and):
    """&& and ||: short-circuit on decided values; symbolic predicates combine into and(...)/or(...)."""
    def f(it, args, env, attrs):
        parts, eqs = [], []
        for a in args:
            v = it.eval(a, env)
            if is_and and isinstance(v, Equation):
                eqs.append(v)          # a == 0 && b == 0: a system of equations (Solve[a == 0 && b == 0])
                continue
            if is_and and isinstance(v, list) and v and all(isinstance(e, Equation) for e in v):
                eqs.extend(v)
                continue
            if _is_predicate(v):
                t = api.truth(v)
                if t is True or t is False:
                    v = t
            if isinstance(v, bool) or not _is_predicate(v):
                ok = v if isinstance(v, bool) else it.truth(v)[0]
                if ok != is_and:
                    return ok          # decided by this part
                continue
            parts.append(v)
        if eqs:
            if parts:
                raise ScriptError("&& mixes equations with conditions")
            return eqs
        if not parts:
            return is_and
        return (api.and_ if is_and else api.or_)(*parts)
    return f


_sp_and = _sp_logic(True)
_sp_or = _sp_logic(False)


def _sp_subst(it, args, env, attrs):
    e = it.eval(args[0], env)
    rules = [it.eval(a, env) for a in args[1:]]
    return _substitute(e, rules)


def _substitute(e, rules):
    from .patterns import PatternRule, replace_all
    if len(rules) == 1 and isinstance(rules[0], list) and rules[0] and \
            all(isinstance(r, list) and not isinstance(r, Rule) for r in rules[0]):
        rules = rules[0]
    if len(rules) > 0 and all(isinstance(r, list) and not isinstance(r, Rule) for r in rules) and \
            any(r and isinstance(r[0], Rule) for r in rules):
        # e /. list(list(x -> 1), list(x -> 2)): one result per list of rules (as Mathematica)
        return [_substitute(e, list(sub)) for sub in rules]
    if isinstance(e, (str, bool)) or e is None:
        return e
    if isinstance(e, Rule):
        return Rule((_substitute(e[0], rules), _substitute(e[1], rules)))
    flat = []
    for r in rules:
        flat.extend(r if isinstance(r, list) and not isinstance(r, Rule) else [r])
    if any(isinstance(r, PatternRule) for r in flat):
        def rhs(rule, bindings):
            return rule.evaluate(rule.rhs, Scope(rule.env, bindings))
        return replace_all(_num(e) if not isinstance(e, list) else e, flat, rhs)
    if isinstance(e, list):
        return [_substitute(x, rules) for x in e]
    if isinstance(e, Equation):
        return Equation(_substitute(e.lhs, rules), _substitute(e.rhs, rules))
    from .numerics.ode import ODEComponent
    from .numerics.ode_script import ODEExpression, substitute_ode
    if isinstance(e,ODEExpression) or any(isinstance(r,Rule) and isinstance(r[1],ODEComponent) for r in flat):
        return substitute_ode(e,flat)
    from .numerics.values import NumericValue
    if any(isinstance(r, Rule) and isinstance(r[1], NumericValue) for r in flat):
        from .numerics.script import numeric_substitute
        return numeric_substitute(e, flat)
    e = _num(e)
    plain = {}
    for r in rules:
        if isinstance(r, list):  # a list of rules (e.g. a solution)
            e = _substitute(e, r)
            continue
        if not isinstance(r, Rule):
            raise ScriptError("subst takes rules lhs -> rhs")
        lhs, rhs = _num(r[0]), r[1]
        if isinstance(lhs, Expr) and lhs.kind == "symbol":
            if isinstance(rhs, (UserFunction, Operator)) or (callable(rhs) and not isinstance(rhs, Expr)):
                # A -> (r |-> ...): every A(...) and its derivatives (Mathematica's head replacement)
                it = _CURRENT
                e = calculus.substitute_function(e, lhs, lambda *a, f=rhs: _num(it.apply(f, list(a))))
                continue
            plain[lhs] = _num(rhs)
        elif isinstance(lhs, Expr) and lhs.kind == "call" and not lhs.head.is_builtin and not any(lhs.head.orders or []):
            e = calculus.substitute_function(e, lhs, _num(rhs))
        else:
            e = api.replace(e, lhs, _num(rhs))
    if plain:
        if isinstance(e, Expr):
            e = api.substitute(e, plain)
        elif not isinstance(e, (str, bool)):
            raise ScriptError(f"cannot substitute into {_show(e)}")
    return e


def _sp_diff(it, args, env, attrs):
    """diff(f, x), diff(f, x, n), diff(f, x, y, ...) and diff[x, y](f): a number after a
    variable is its order (0 leaves f unchanged)."""
    out = it.eval(args[0], env)
    plan = []
    for a in args[1:]:
        v = it.variable(a, env, "diff", numbers=bool(plan))     # after a variable, n := 2 is an order
        if isinstance(v, (int, Expr)) and (isinstance(v, int) or v.is_number()):
            if not plan:
                raise ScriptError("diff: an order must follow a variable")
            plan[-1][1] = _int(v)
        else:
            plan.append([v, 1])
    for var, k in plan:
        for _ in range(k):
            out = _diff(out, var)
    return out


def _diff(f, x):
    if isinstance(x, list):
        # D[f, {x1, x2, ...}]: the gradient (list of derivatives)
        flat = x[0] if len(x) == 1 and isinstance(x[0], list) else x
        return [_diff(f, v) for v in flat]
    if isinstance(f, list):
        return [_diff(g, x) for g in f]
    if isinstance(f, Equation):
        return Equation(_diff(f.lhs, x), _diff(f.rhs, x))
    if isinstance(x, Expr) and x.kind != "symbol":
        return _partial(f, x)      # d/d u(x) or another subexpression
    return api.diff(_num(f), x)


def _range(it, dom, env):
    if dom.get("head") != "range":
        raise ScriptError("expected a range a .. b")
    return it.eval(dom["args"][0], env), it.eval(dom["args"][1], env)


def _sp_integrate(it, args, env, attrs):
    if args and args[0].get("head") == "binder":
        name, dom = _binder(args[0])
        x = api.symbol(name)
        body = it.eval(args[1], Scope(env, {name: x}))
        if dom.get("head") == "range":
            a, b = _range(it, dom, env)
            return calculus.integrate(body, x, a, b)
        return calculus.integrate(body, x)
    vals = [it.eval(a, env) for a in args]
    return calculus.integrate(*vals)


def _iterate(it, args, env):
    """Values of the body for name over a .. b, or over the elements of a list domain."""
    name, dom = _binder(args[0])
    if dom.get("head") == "range":
        a, b = _range(it, dom, env)
        if isinstance(b, list) and len(dom["args"]) == 2 and _num(a) == 1:
            values = b      # Mathematica's {i, list} when the list is computed: its elements
        else:
            values = (api.number(k) for k in range(_ceil_int(a), _floor_int(b) + 1))
    else:
        values = it.eval(dom, env)
        if not isinstance(values, list):
            raise ScriptError("an iterator domain must be a .. b or a list")
    for v in values:
        yield it.eval(args[1], Scope(env, {name: v}))


def _is_number(v):
    return isinstance(v, int) or (isinstance(v, Expr) and v.is_number())


def _floor_int(v):
    """An iterator bound: integers as they are, other numbers rounded down (as Mathematica's Sum)."""
    try:
        return _int(v)
    except ScriptError:
        from math import floor
        return floor(_bound_value(v))


def _ceil_int(v):
    try:
        return _int(v)
    except ScriptError:
        from math import ceil
        return ceil(_bound_value(v))


def _bound_value(v):
    v = _num(v)
    if not isinstance(v, Expr) or not v.is_number():
        raise ScriptError(f"an iterator bound must be a number, got {_show(v)}")
    from fractions import Fraction
    t = str(api.together(v))
    try:
        return Fraction(t)
    except ValueError:
        return Fraction(float(api.evaluate(v, backend="arb", digits=30).real))


def _listy_expr(v):
    return isinstance(v, (Expr, int)) and not isinstance(v, bool) or \
        (isinstance(v, list) and all(_listy_expr(x) for x in v))


def _list_call(v):
    """A nested list of expressions as List(...) calls (an argument of an undefined Mathematica head)."""
    if isinstance(v, list):
        return api.function("List", len(v))(*[_list_call(x) for x in v])
    return _sym_arg(v)


def _memo_key(v):
    """An argument as a key of the automatic cache of calls: lists become tagged tuples (f[{a, b}, n]
    is cached too); other values are their own key."""
    if isinstance(v, list):
        return ("list",) + tuple(_memo_key(x) for x in v)
    return v


def _case_key(v):
    """An argument as a key of f's literal cases: lists (f[{1, 0}] = v) become tagged tuples."""
    if isinstance(v, list):
        return ("list",) + tuple(_case_key(x) for x in v)
    return _num(v)


def _sp_set_case(it, args, env, attrs):
    """setCase(f(a, b), value): f at the evaluated arguments (a, b) is the evaluated value
    (Mathematica's f[a] = value with non-pattern arguments)."""
    lhs, rhs = args
    if "head" not in lhs:
        raise ScriptError("setCase(f(args), value)")
    name = lhs["head"]
    key = tuple(_case_key(it.eval(a, env)) for a in lhs["args"])
    value = it.eval(rhs, env)
    owner = env.owner(name) if isinstance(env, Scope) else None
    table = owner if owner is not None else it.env
    f = table.get(name)
    if not isinstance(f, UserFunction):
        f = UserFunction(name, [f"_{k}" for k in range(len(key))], None, it.env)
        if owner is not None:
            dict.__setitem__(owner, name, f)
        else:
            it.bind(name, f)
    if (len(f.params) != len(key) or f.placeholder) and len(key) in f.others:
        f = f.others[len(key)]           # the definition of this arity (apply looks there)
    f.cases[key] = value
    f.cache = {}
    it.generation += 1
    return value


def _closed_form(it, args, env, kind):
    """sum or product with a symbolic or infinite bound in closed form (wolfsymb/summation.py)."""
    name, dom = _binder(args[0])
    if dom.get("head") != "range":
        return None
    a, b = _range(it, dom, env)
    if isinstance(b, list) or (_is_number(a) and _is_number(b) and not (_is_inf(a) or _is_inf(b))):
        return None     # a list bound ({i, list} from Mathematica) is iterated element by element
    from . import summation
    k = api.symbol(name)
    f = _num(it.eval(args[1], Scope(env, {name: k})))
    try:
        return (summation.closed_sum if kind == "sum" else summation.closed_product)(f, k, _num(a), _num(b))
    except UnsupportedDomainError as ex:
        raise ScriptError(f"{kind}: {ex}") from None


def _sp_sum(it, args, env, attrs):
    closed = _closed_form(it, args, env, "sum")
    if closed is not None:
        return closed
    total = api.number(0)
    for v in _iterate(it, args, env):
        total = _broadcast("+", total, v)
    return total


def _sp_product(it, args, env, attrs):
    closed = _closed_form(it, args, env, "product")
    if closed is not None:
        return closed
    total = api.number(1)
    for v in _iterate(it, args, env):
        total = _broadcast("*", total, v)
    return total


def _sp_table(it, args, env, attrs):
    return list(_iterate(it, args, env))


def _iterator_values(it, args, env):
    """(name, the iterator's values) of a binder [name : a .. b] or [name : list]."""
    name, dom = _binder(args[0])
    if dom.get("head") == "range":
        a, b = _range(it, dom, env)
        if isinstance(b, list) and len(dom["args"]) == 2 and _num(a) == 1:
            return name, list(b)
        return name, [api.number(k) for k in range(_ceil_int(a), _floor_int(b) + 1)]
    values = it.eval(dom, env)
    if not isinstance(values, list):
        raise ScriptError("an iterator domain must be a .. b or a list")
    return name, values


def _sp_parallel_table(it, args, env, attrs):
    """parallelTable[k : a .. b](body): table with the outer iterator's values split over worker processes
    (wolfsymb.parallel); sequential inside a worker or with one worker."""
    from . import parallel
    name, values = _iterator_values(it, args, env)
    out = parallel.evaluate_chunks(it, env, name, values, args[1])
    if out is None:
        return [it.eval(args[1], Scope(env, {name: v})) for v in values]
    return out


def _sp_parallel_sum(it, args, env, attrs):
    from . import parallel
    name, values = _iterator_values(it, args, env)
    parts = parallel.evaluate_chunks(it, env, name, values, args[1], mode="sum")
    if parts is None:
        return _sp_sum(it, args, env, attrs)
    total = api.number(0)
    for v in parts:
        total = _broadcast("+", total, v)
    return total


def _sp_parallel_map(it, args, env, attrs):
    """parallelMap(f, list): map in worker processes."""
    from . import parallel
    if len(args) != 2:
        raise ScriptError("parallelMap(f, list)", code="E_ARITY")
    values = it.eval(args[1], env)
    if not isinstance(values, list):
        raise ScriptError("parallelMap: the second argument must be a list")
    body = {"head": "map", "args": [args[0], {"head": "list", "args": [{"atom": "sym", "value": "wsParallelItem"}]}]}
    out = parallel.evaluate_chunks(it, env, "wsParallelItem", values, body)
    if out is None:
        return it.eval({"head": "map", "args": [args[0], args[1]]}, env)
    return [r[0] for r in out]


def _approach(it, dom, env):
    if dom.get("head") != "approach":
        raise ScriptError("expected x -> a")
    return it.eval(dom["args"][0], env)


def _expansion_variable(it, t, env):
    """series[x -> a](body), lim[...]: (variable symbol, local bindings, the expression it stands for or
    None, domain). The variable may be an expression, Mathematica's series[f(1) -> 0]: a fresh symbol
    stands for it during the expansion."""
    if t.get("head") != "binder":
        raise ScriptError("expected a binder such as [x -> a]")
    v, dom = t["args"]
    if v.get("atom") == "sym":
        x = api.symbol(v["value"])
        return x, {v["value"]: x}, None, dom
    target = _num(it.eval(v, env))
    if not isinstance(target, Expr):
        raise ScriptError("the expansion variable must be a name or an expression")
    return api.symbol("wsExpansionVar"), {}, target, dom


def _expansion_body(it, body_tree, env, binds, x, target):
    body = it.eval(body_tree, Scope(env, binds))
    if hasattr(body, "truncate") and not isinstance(body, Expr):
        body = _normal(body)                 # series of a series: expand its normal form
    body = _num(body)
    return api.replace(body, target, x) if target is not None else body


def _sp_series(it, args, env, attrs):
    # The reference's ordinary call and the script binder share the same core
    # series engine. Keep the binder unevaluated; it establishes local symbols.
    if not args or args[0].get("head") != "binder":
        if not 2 <= len(args) <= 4:
            raise ScriptError("series expects series(f, x[, a[, n]]) or series[x -> a](f)", code="E_ARITY")
        x = it.variable(args[1], env, "series")
        if not isinstance(x, Expr) or x.kind != "symbol":
            raise ScriptError("series: the expansion variable must be a symbol")
        binds = {args[1]["value"]: x} if args[1].get("atom") == "sym" else {}
        point = it.eval(args[2], env) if len(args) >= 3 else 0
        order = it.eval(args[3], env) if len(args) == 4 else 6
        need = attrs.get("need")
        if need is not None and need.get("head") == "order":
            order = it.eval(need["args"][0], env)
        return api.series(_expansion_body(it, args[0], env, binds, x, None), x, point, _num(order))
    if len(args) != 2:
        raise ScriptError("series[x -> a] expects one expression", code="E_ARITY")
    x, binds, target, dom = _expansion_variable(it, args[0], env)
    point = _approach(it, dom, env)
    order = 6
    need = attrs.get("need")
    if need is not None and need.get("head") == "order":
        order = _int(it.eval(need["args"][0], env))
    s = api.series(_expansion_body(it, args[1], env, binds, x, target), x, point, order)
    if target is not None:
        return api.substitute(_normal(s), {x: target})   # the series in the expression: its normal form
    return s


def _sp_lim(it, args, env, attrs):
    x, binds, target, dom = _expansion_variable(it, args[0], env)
    point = _approach(it, dom, env)
    return api.limit(_expansion_body(it, args[1], env, binds, x, target), x, point)


def _sp_show(it, args, env, attrs):
    for a in args:
        v = it.eval(a, env)
        it.emit(f"    {_show(v)}")
    return None


def _sp_mma_print(it, args, env, attrs):
    """mmaPrint(a, b, ...) is Mathematica's Print[a, b, ...]: the values side by side on one line."""
    it.emit("".join(_show(it.eval(a, env)) for a in args))
    return None


def _sp_assume(it, args, env, attrs):
    """assume(r > 0, x < 0, element(n, integers)): the names become symbols with those assumptions."""
    from .assumptions import Assumptions, condition_from_tree
    facts = Assumptions(getattr(it, "assumption_facts", None),
                        [condition_from_tree(a) for a in args])
    it.assumption_facts = facts
    for s in facts.facts:
        it.assumed[s.name] = s
        it.env.pop(s.name, None)
    it.generation += 1
    return None


def _sp_algebra(it, args, env, attrs):
    """algebra(list(gens...), relations): a noncommutative algebra; the generator names become
    bound to its generators. The relations are a list of equations, written out or generated
    (``table``, ``flatten``): while they are evaluated the generator names are plain symbols and
    ``comm(a, b)`` stays symbolic."""
    if len(args) != 2:
        raise ScriptError("algebra(list(generators), relations)")
    if args[0].get("head") == "list" and all(g.get("atom") == "sym" for g in args[0]["args"]):
        names = [g["value"] for g in args[0]["args"]]
    else:
        gens = it.eval(args[0], env)
        if not isinstance(gens, list) or not all(isinstance(g, Expr) and g.kind == "symbol" for g in gens):
            raise ScriptError("algebra: the generators must be a list of names")
        names = [g.name for g in gens]
    plain = {n: api.symbol(n) for n in names}
    rels = []

    def collect(v):
        if isinstance(v, list):
            for x in v:
                collect(x)
        elif isinstance(v, Equation):
            rels.append(f"{_surface(v.lhs)} = {_surface(v.rhs)}")
        elif v is True:
            pass  # an identity that L0 already decided, e.g. comm(a, a) = 0
        else:
            raise ScriptError(f"algebra: a relation must be an equation, got {_show(v)}")
    collect(it.eval(args[1], Scope(env, plain)))
    alg = Algebra(names, rels, dialect="surface")
    for n in names:
        it.generators.add(n)
        it.env[n] = alg.gen(n)
    it.generation += 1
    return alg


def _surface(v):
    return _core.to_text(_num(v), "surface") if isinstance(v, (Expr, int)) else str(v)


def _sp_indices(it, args, env, attrs):
    """indices(L, a, b, c): binds the names to index labels of the space L."""
    space = it.eval(args[0], env)
    for a in args[1:]:
        name = a["value"]
        it.env[name] = space.indices(name)
    return None


def _sp_index_range(it, args, env, attrs):
    """indexRange(n, i, j, ...): the index names run over 0 .. n-1 in Einstein sums;
    indexRange(n) alone sets the range of every index that is not otherwise determined.
    n may also be written 0 .. n-1."""
    if not args:
        raise ScriptError("indexRange(count, names...)")
    n = _range_count(it.eval(args[0], env) if args[0].get("head") != "range" else args[0], it, env)
    names = []
    for a in args[1:]:
        if a.get("atom") != "sym":
            raise ScriptError("indexRange: index names must be identifiers")
        names.append(a["value"])
    if names:
        for nm in names:
            it.index_ranges[nm] = n
    else:
        it.default_range = n
    return None


def _range_count(v, it, env):
    if isinstance(v, dict):  # an unevaluated a .. b
        lo, hi = _int(it.eval(v["args"][0], env)), _int(it.eval(v["args"][1], env))
        if lo != 0:
            raise ScriptError("index ranges start at 0 (list positions); write the count, e.g. indexRange(3, i)")
        return hi + 1
    n = _int(v)
    if n <= 0:
        raise ScriptError("an index range needs a positive count")
    return n


def _bound(env, name):
    return (env.owner(name) is not None) if isinstance(env, Scope) else (name in env)


_BINDER_HEADS = {"lam", "table", "sum", "product", "integrate", "series", "lim", "do", "parallelTable", "parallelSum"}


def _free_names(t, bound):
    """Names a tree reads that it does not bind itself: symbols and called heads, without binder
    variables, pattern variables, local(...) names and built-ins (an over-approximation is
    harmless: it only decides what an import snapshot carries)."""
    out = set()

    def metas(x, acc):
        if isinstance(x, dict) and "head" in x:
            if x["head"] == "meta" and x["args"] and x["args"][0].get("atom") == "sym":
                acc.add(x["args"][0]["value"])
            for a in x["args"]:
                metas(a, acc)
        return acc

    def go(x, bound):
        if not isinstance(x, dict):
            return
        if x.get("atom") == "sym":
            n = x["value"]
            if n not in bound and n not in CONSTANTS and n not in BUILTINS and n not in SPECIAL:
                out.add(n)
            return
        if "head" not in x:
            return
        head, args = x["head"], x["args"]
        if head == "meta":
            return
        if head == "::":                  # obj::m(x): the member name is not a read
            go(args[0], bound)
            if "head" in args[1]:
                for a in args[1]["args"]:
                    go(a, bound)
            return
        if head == "with":                # obj with (k := v): the field names are not reads
            go(args[0], bound)
            for a in args[1:]:
                go(a["args"][1], bound)
            return
        if head in _BINDER_HEADS and args and args[0].get("head") == "binder":
            inner = set(bound)
            for b in args[:-1]:
                if b.get("head") == "binder":
                    inner.add(b["args"][0].get("value"))
                    go(b["args"][1], bound)
            go(args[-1], inner)
            return
        if head == "block":
            inner = set(bound)
            for a in args:
                if a.get("head") == "local":
                    for d in a["args"]:
                        nm = d if d.get("atom") == "sym" else d["args"][0] if d.get("head") == ":=" else None
                        if nm is not None and nm.get("atom") == "sym":
                            inner.add(nm["value"])
                if a.get("head") == ":=" and a["args"][0].get("atom") == "sym":
                    inner.add(a["args"][0]["value"])
            for a in args:
                go(a, inner)
            return
        if head == "->" and args:
            inner = metas(args[0], set(bound))
            go(args[0], inner)
            go(args[1], inner)
            return
        if head not in BUILTINS and head not in SPECIAL and head not in bound and \
                head not in ("binder", "local", "cond", "at", "check", "list", "set", "neg", "approach"):
            out.add(head)
        for a in args:
            go(a, bound)

    go(t, set(bound) | metas(t, set()))
    return out


def _sealed(env) -> bool:
    """True inside an isolated definition (the scope chain ends in a sealed scope)."""
    s = env if isinstance(env, Scope) else None
    while s is not None:
        if s.sealed:
            return True
        s = s.parent
    return False


def _global(it, env, name) -> bool:
    """name is a script global visible from env."""
    return name in it.env and not _sealed(env)


def _sp_set(it, args, env, attrs):
    """name := value inside an expression (blocks, loops): updates the nearest scope that binds the
    name, else the script's globals when it is bound there, else the innermost local scope.
    f(x) := body defines a function there; f(0) := v adds a value for literal arguments."""
    lhs, rhs = args
    if lhs.get("atom") == "sym":
        return _assign(it, lhs["value"], it.eval(rhs, env), env)
    if lhs.get("head") == "at":
        raise ScriptError("indexed assignment T[i] := ... is a statement, not an expression")
    if "head" in lhs:
        target = env if isinstance(env, Scope) else None
        if target is not None and getattr(it, "mathematica_globals", False) and target.owner(lhs["head"]) is None:
            target = None       # Mathematica: f[x_] := ... inside Do/If defines the global f
        it.define(lhs, rhs, target, attrs)
        return None
    raise ScriptError("the left side of := must be a name or f(x, ...)")


def _assign(it, name, value, env):
    owner = env.owner(name) if isinstance(env, Scope) else None
    if owner is not None:
        owner[name] = value
    elif _global(it, env, name) or not isinstance(env, Scope) or \
            (getattr(it, "mathematica_globals", False) and not _sealed(env)):
        it.bind(name, value)      # Mathematica semantics: a name no Module/With/iterator binds is global
    else:
        env[name] = value
    return value


_NOT_LISTABLE = {"solve", "solveFor", "dsolve", "eliminate", "groebner",
                 # structural: a list argument is the object itself, and an error must not be threaded
                 "part", "first", "last", "flatten", "map", "apply", "get", "det", "dot", "inverse", "matrix",
                 "eigenvalues", "matrixExp", "linearSolve", "matrixRank", "rowReduce", "nullSpace",
                 "coefficientArrays", "sparseArray", "matrixPower", "latticeReduce",
                 "chineseRemainder", "extendedGCD", "fromContinuedFraction", "convergents",
                 "transpose", "trace", "diag", "metric", "components", "listPlot", "gridPlot", "overlayPlot",
                 "savePlot", "publishPlot", "expressionGraph", "tensorNetwork"}
_FIRST_LISTABLE = {"seriesCoefficient", "coefficient", "coefficientList", "exponent", "taylorCoefficient"}


def _sym_arg(v):
    """A value as an argument of a symbolic call: Python booleans become the typed true/false."""
    if isinstance(v, bool):
        return api.true if v else api.false
    return _num(v)


def _numeric_aware(f):
    """A projection (re, abs, ...) that also takes numerical values (balls from N): the exact midpoint,
    then N again."""
    def g(x):
        if isinstance(x, list):
            return [g(v) for v in x]          # listable, as Mathematica's Abs and Re
        if isinstance(x, api.Ball):
            return api.evaluate(f(_num(x)), backend="arb", digits=20)
        return f(x)
    return g


def _listable(head, vals):
    """A built-in applied to lists threads over them, as Mathematica's Listable functions do
    (together(list(a, b)) is list(together(a), together(b))); list functions take lists whole."""
    f = BUILTINS[head]
    if head in _FIRST_LISTABLE and vals and isinstance(vals[0], list):
        return [_listable(head, [x] + list(vals[1:])) for x in vals[0]]   # specs after the first argument stay whole
    if head in LIBRARY or head in _NOT_LISTABLE or not any(isinstance(v, list) for v in vals):
        return f(*vals)       # systems take their lists whole: an error is not threaded into a wrong answer
    try:
        return f(*vals)
    except (TypeError, ScriptError, WolfSymbError):
        n = {len(v) for v in vals if isinstance(v, list)}
        if len(n) != 1:
            raise
        k = n.pop()
        return [_listable(head, [v[j] if isinstance(v, list) else v for v in vals]) for j in range(k)]


def _sp_assuming(it, args, env, attrs):
    """Evaluate under intersected scoped facts, then refine; always restore the parent scope."""
    from .assumptions import assuming, condition_from_tree, refine_value
    if len(args) != 2:
        raise ScriptError("assuming requires conditions and a body")
    cond = condition_from_tree(args[0], lambda n: it.value_of(n, env))
    with assuming(cond) as facts:
        if hasattr(it, "compatibility_assumptions"):
            it.compatibility_assumptions.append(facts.to_json())
        if facts.residual:
            it.warn("assumptions retained outside interval inference: " + " && ".join(map(str, facts.residual)), "W_REGION")
        value = it.eval(args[1], env)
        refined = refine_value(value)
        if isinstance(args[1], dict) and args[1].get("head") in ("simplify", "fullSimplify") and \
                isinstance(value, Expr) and isinstance(refined, Expr) and api.leaf_count(refined) > api.leaf_count(value):
            return value    # the simplifier's choice by leaf count stands (log(x y) is not split, abs(x) stays)
        return refined


def _sp_set_part(it, args, env, attrs):
    """setPart(m, i, j, v): m with its part (i, j) replaced by v, assigned back to m
    (Mathematica's m[[i, j]] = v); indices as in part(...)."""
    if args[0].get("atom") != "sym":
        raise ScriptError("setPart: the first argument must be a name")
    name = args[0]["value"]
    idx = [it.eval(a, env) for a in args[1:-1]]
    value = it.eval(args[-1], env)
    return _assign(it, name, _set_part(it.eval(args[0], env), idx, value), env) and value


def _set_part(v, idx, new):
    if not idx:
        return new
    i, rest = idx[0], idx[1:]
    if not isinstance(v, list):
        raise ScriptError(f"setPart: {_show(v)} is not a list")
    out = list(v)
    if isinstance(i, Expr) and i.kind == "symbol" and i.name == "All":
        ks = range(1, len(out) + 1)
    elif isinstance(i, Expr) and i.kind == "call" and i.name == "Span":
        a = _int(i.args[0]) if i.args[0].is_number() else 1
        b = _int(i.args[1]) if i.args[1].is_number() else len(out)
        ks = range(a if a > 0 else len(out) + a + 1, (b if b > 0 else len(out) + b + 1) + 1)
    elif isinstance(i, list):
        ks = [_int(k) for k in i]
    else:
        ks = [_int(i)]
    for k in ks:
        if k == 0 or abs(k) > len(out):
            raise ScriptError(f"setPart: index {k} out of range 1 .. {len(out)}")
        j = k - 1 if k > 0 else len(out) + k
        out[j] = _set_part(out[j], rest, new)
    return out


def _sp_block(it, args, env, attrs):
    """block(s1, s2, ..., result): the statements in order in a new local scope; the last value."""
    scope = Scope(env)
    out = None
    for a in args:
        out = it.eval(a, scope)
    return out


_UNBOUND = object()


def _sp_dynamic_block(it, args, env, attrs):
    """dynamicBlock(local(x := v, y), body...): Mathematica's Block. While the body runs the globals
    x and y have the given values (y none: the symbol), so functions that read x when called see v;
    the old bindings come back afterwards, also after an error. The values are evaluated first."""
    if not args or args[0].get("head") != "local":
        raise ScriptError("dynamicBlock(local(x := v, ...), body)")
    news = []
    for d in args[0]["args"]:
        if d.get("atom") == "sym":
            news.append((d["value"], _UNBOUND))
        elif d.get("head") == ":=" and d["args"][0].get("atom") == "sym":
            news.append((d["args"][0]["value"], it.eval(d["args"][1], env)))
        else:
            raise ScriptError("dynamicBlock: local takes names and name := value")
    saved = {n: it.env.get(n, _UNBOUND) for n, _ in news}
    try:
        for n, v in news:
            if v is _UNBOUND:
                it.env.pop(n, None)
            else:
                it.env[n] = v
        it.generation += 1                   # memoised calls must see the new bindings
        out = None
        for a in args[1:]:
            out = it.eval(a, env)
        return out
    finally:
        for n, v in saved.items():
            if v is _UNBOUND:
                it.env.pop(n, None)
            else:
                it.env[n] = v
        it.generation += 1


def _sp_local(it, args, env, attrs):
    """local(a, b := 1): names local to the enclosing block."""
    if not isinstance(env, Scope):
        raise ScriptError("local(...) belongs inside block(...)")
    for a in args:
        if a.get("atom") == "sym":
            dict.__setitem__(env, a["value"], api.symbol(a["value"]))
        elif a.get("head") == ":=" and a["args"][0].get("atom") == "sym":
            dict.__setitem__(env, a["args"][0]["value"], it.eval(a["args"][1], env))
        else:
            raise ScriptError("local takes names or name := value")
    return None


def _sp_do(it, args, env, attrs):
    """do[i : a .. b](body): evaluates body for each value (a list domain iterates its elements)."""
    for _ in _iterate(it, args, env):
        pass
    return None


def _sp_while(it, args, env, attrs):
    """while(condition, body)."""
    count = 0
    while it.truth(it.eval(args[0], env))[0]:
        it.eval(args[1], env) if len(args) > 1 else None
        count += 1
        if count > 10_000_000:
            raise ScriptError("while: too many iterations")
    return None


def _sp_void(it, args, env, attrs):
    for a in args:
        it.eval(a, env)
    return None


def _sp_deps(it, args, env, attrs):
    """deps(f): {imports, captured} of an isolated definition: the names f imports and the names
    snapshotted with them (g.h: h as read by the imported g)."""
    if args and args[0].get("head") == "::":
        return objects.deps_of_member(it, args[0], env)       # deps(obj::m): the fields m reads
    f = it.lookup(args[0]["value"], env) if args and args[0].get("atom") == "sym" else None
    homes = []
    if isinstance(f, UserFunction):
        homes = [f.env] + [c[2] for c in f.clauses.values()] + [c[2] for c in f.var_clauses]
    imports, captured = [], []
    for h in homes:
        for n in getattr(h, "imports", []):
            if n not in imports:
                imports.append(n)
        for n in getattr(h, "captured", []):
            if n not in captured:
                captured.append(n)
    return [[api.symbol(n) for n in imports], captured]


def _sp_clear(it, args, env, attrs):
    """clear(x, f, ...): the names lose their values and definitions and are symbols again
    (a local name stays local)."""
    for a in args:
        if a.get("atom") != "sym":
            continue          # patterns such as "Global`*" are ignored
        name = a["value"]
        owner = env.owner(name) if isinstance(env, Scope) else None
        if owner is not None:
            dict.__setitem__(owner, name, api.symbol(name))
        elif _global(it, env, name):
            del it.env[name]
            it.generation += 1
    return None


_PREDICATE_HEADS = frozenset(("lt", "le", "eq", "ne", "not", "and", "or", "true", "false"))


def _is_predicate(v) -> bool:
    return isinstance(v, Expr) and v.kind == "call" and v.name in _PREDICATE_HEADS


def _as_condition(v):
    """A script truth value as a predicate expression (Python booleans become true/false)."""
    if isinstance(v, bool):
        return api.true if v else api.false
    if _is_predicate(v):
        return v
    raise ScriptError(f"{_show(v)} is not a condition")


def _sp_if(it, args, env, attrs):
    """if(c, a, b): a or b by the truth of c; an undecided symbolic condition gives
    piecewise(a, c, b) (Mathematica keeps If[c, a, b] unevaluated)."""
    cond = it.eval(args[0], env)
    if _is_predicate(cond):
        t = api.truth(cond)
        if t is not True and t is not False:
            a = _num(it.eval(args[1], env))
            b = _num(it.eval(args[2], env)) if len(args) > 2 else api.symbol("Null")
            if isinstance(a, Expr) and isinstance(b, Expr):
                return api.piecewise([(a, cond)], default=b)
            raise ScriptError(f"if: the condition {_show(cond)} is not decided")
        ok = t
    else:
        ok, _ = it.truth(cond)
    return it.eval(args[1], env) if ok else (it.eval(args[2], env) if len(args) > 2 else None)


def _compare(op):
    def f(it, args, env, attrs):
        a, b = _num(it.eval(args[0], env)), _num(it.eval(args[1], env))
        if op == "!=":
            return not it.equal(a, b)[0]
        d = simplify_full(a - b)
        if not d.is_number():
            if isinstance(a, Expr) and isinstance(b, Expr):
                # decided by certified numerics when closed; otherwise the predicate itself (x > 0
                # stays x > 0, for if(...) and piecewise)
                pred = {"<": api.lt, ">": api.gt, "<=": api.le, ">=": api.ge}[op](a, b)
                t = api.truth(pred)
                if t is True or t is False:
                    return t
                if api.free_symbols(a) or api.free_symbols(b):
                    return pred
            raise ScriptError(f"cannot compare {_show(a)} and {_show(b)}")
        v = float(api.evaluate(d, backend="arb", digits=20).real) if "I" not in str(d) else None
        if v is None:
            raise ScriptError("cannot compare complex numbers")
        return {"<": v < 0, ">": v > 0, "<=": v <= 0, ">=": v >= 0}[op]
    return f


from .viz.script_api import (
    compose as _viz_compose, diagram as _viz_diagram, list_plot as _viz_list_plot,
    plotting, publish_plot as _publish_plot, save_plot as _save_plot, slider as _viz_slider,
)
from .mathematica_compat import SPECIAL as _MMA_SPECIAL
from .assumptions import script_refine as _sp_refine, script_complex_expand as _sp_complex_expand, script_domain as _sp_domain

SPECIAL = {
    **_MMA_SPECIAL,
    **{name: plotting(name) for name in ("plot", "plot3d", "densityPlot", "contourPlot", "parametricPlot", "samplePlot", "enclosurePlot")},
    "/.": _sp_replace_all, "//": _sp_pipe, "&&": _sp_and, "||": _sp_or,
    "+": _sp_arith("+"), "-": _sp_arith("-"), "*": _sp_arith("*"), "/": _sp_arith("/"), "^": _sp_arith("^"),
    "neg": _sp_arith("neg"), "=": _sp_equation, "->": _sp_rule, "list": _sp_list, "set": _sp_list, "at": _sp_at,
    "lam": _sp_lambda, "thread": _sp_thread, "subst": _sp_subst, "diff": _sp_diff, "integrate": _sp_integrate, "sum": _sp_sum,
    "product": _sp_product, "table": _sp_table, "parallelTable": _sp_parallel_table, "parallelSum": _sp_parallel_sum,
    "parallelMap": _sp_parallel_map, "series": _sp_series, "lim": _sp_lim, "show": _sp_show,
    "print": _sp_show, "mmaPrint": _sp_mma_print, "assume": _sp_assume, "algebra": _sp_algebra, "indices": _sp_indices, "if": _sp_if,
    "indexRange": _sp_index_range, ":=": _sp_set, "setCase": _sp_set_case,
    "cond": lambda it, args, env, attrs: PatternValue({"head": "cond", "args": args}, env), "block": _sp_block, "local": _sp_local, "do": _sp_do,
    "while": _sp_while, "void": _sp_void, "clear": _sp_clear, "setPart": _sp_set_part, "deps": _sp_deps,
    "assuming": _sp_assuming,
    "refine": _sp_refine, "complexExpand": _sp_complex_expand,
    "withDomain": _sp_domain,
    "<": _compare("<"), ">": _compare(">"), "<=": _compare("<="), ">=": _compare(">="), "!=": _compare("!="),
}


# ---------------------------------------------------------------- the vocabulary

def _builtin(name):
    f = getattr(api, name)
    return lambda *a: f(*[_num(x) for x in a])


def _lhs(eq):
    if isinstance(eq, Rule):
        return eq[0]
    return eq.lhs if isinstance(eq, Equation) else eq


def _rhs(eq):
    if isinstance(eq, Rule):
        return eq[1]
    return eq.rhs if isinstance(eq, Equation) else eq


def _factor_call(e, extra):
    """factor(e, ...): GaussianIntegers -> True is supported, Extension -> ... is a coded error (C1c)."""
    from .algebraic import factor_args
    pos, kw = factor_args(extra)
    return _deep(lambda x: api.factor(x, *pos, **kw), e)


def _canon_solution(v, radicals=True):
    """A solution value as an expression: the solver's AlgebraicNumber (irreducible factors of degree >= 3) becomes
    radicals (degree 3-4, radicals=True) or a root(...) object (core plan C1a)."""
    from .solve import AlgebraicNumber
    if isinstance(v, AlgebraicNumber):
        from .algebraic import algebraic_number_to_expr
        v = algebraic_number_to_expr(v, radicals)
    return calculus.canonical(v)


def _solve(eqs, unknowns, *opts):
    from .assumptions import current_assumptions, filter_solutions
    from .domain import domain_info
    facts = current_assumptions()
    required = []
    equations = eqs if isinstance(eqs, list) else [eqs]
    variables = unknowns if isinstance(unknowns, list) else [unknowns]
    for equation in equations:
        form = calculus._as_zero_form(equation)
        required.extend(domain_info(form).conditions())
        if len(variables) == 1 and variables[0].kind == "symbol":
            try:
                cs = api.coefficients(api.numerator(api.together(form)), variables[0])
                leading = cs[max(cs)] if cs else api.number(0)
                if api.free_symbols(leading):
                    required.append(api.ne(leading, 0))
            except UnsupportedDomainError:
                pass  # nonpolynomial solver paths keep their existing contract
    if any(facts.ask(p) is False for p in required):
        raise UnsupportedDomainError("assumptions select an excluded or nongeneric solve domain; specialize the equations first")
    radicals = not any(isinstance(o, tuple) and len(o) == 2 and str(o[0]).lower() == "radicals"
                       and str(o[1]).lower() in ("false", "0") for o in opts)
    result = _solve_unconditional(eqs, unknowns, radicals, _transsolve_options(opts))
    rows, conditions = filter_solutions([dict(row) for row in result], facts, required)
    if _CURRENT is not None and hasattr(_CURRENT, "compatibility_domains"):
        _CURRENT.compatibility_domains.extend({"condition": str(p), "discharged": False,
                                               "provenance": "solution", "branch": k}
                                              for k, ps in enumerate(conditions) for p in ps)
    if _CURRENT is not None and any(conditions):
        _CURRENT.warn("solution candidates retain conditions: " + "; ".join(" && ".join(map(str, ps)) for ps in conditions if ps), "W_REGION")
    return [[Rule((s, v)) for s, v in row.items()] for row in rows]


def _transsolve_options(opts):
    """domain -> reals|complexes|positives|integers and principal -> true for non-polynomial solve (C5a)."""
    out = {}
    for o in opts:
        if isinstance(o, tuple) and len(o) == 2 and str(o[0]).lower() in ("domain", "principal"):
            v = str(o[1]).strip('"').lower()
            out[str(o[0]).lower()] = v if str(o[0]).lower() == "domain" else v in ("true", "1")
    return out


def _solve_unconditional(eqs, unknowns, radicals=True, transopts=None):
    """Solutions as a list of lists of rules (one list per solution)."""
    eqs = eqs if isinstance(eqs, list) else [eqs]
    unknowns = unknowns if isinstance(unknowns, list) else [unknowns]
    forms = [calculus._as_zero_form(e) for e in eqs]
    if len(forms) == 1 and len(unknowns) == 1:
        u = unknowns[0]
        if u.kind == "call":
            s = api.symbol("wsSolveUnknown")
            roots = calculus._solve_for(api.replace(forms[0], u, s), s)
        else:
            try:
                roots = calculus._solve_for(forms[0], u)
            except UnsupportedDomainError:
                roots = None
            if roots is None or (transopts and "domain" in transopts):
                from . import transsolve
                if transsolve.is_nonpolynomial([forms[0]], [u]) or (transopts and "domain" in transopts):
                    S = transsolve.solve_nonpolynomial([forms[0]], [u], **(transopts or {}))
                    if _CURRENT is not None and not S.complete:
                        _CURRENT.warn("solve: the solution list may be incomplete: " + "; ".join(S.messages), "W_REGION")
                    return [[Rule((u, v[u]))] for v in S.exact()]
        if roots is not None:
            return [[Rule((u, simplify_full(r)))] for r in roots]
    # systems: replace applied functions by symbols, try the linear solver, then the polynomial
    # (Groebner, possibly parametric) solver
    syms = [api.symbol(f"wsUnknown{k}") if u.kind == "call" else u for k, u in enumerate(unknowns)]
    forms = [_replace_all(f, unknowns, syms) for f in forms]
    from .algebra import solve_linear
    try:
        lin = solve_linear(forms, syms)
        return [[Rule((u, calculus.canonical(lin[s]))) for u, s in zip(unknowns, syms)]]
    except Exception:
        pass
    from .solve import solve as poly_solve
    nums = [api.numerator(api.together(f)) for f in forms]
    result = poly_solve(nums, syms).exact()
    return [[Rule((u, _canon_solution(sol[s], radicals))) for u, s in zip(unknowns, syms)] for sol in result]


def _replace_all(e, olds, news):
    for o, n in zip(olds, news):
        if o is not n:
            e = api.replace(e, o, n)
    return e


def _delta(*a):
    """delta(L): the Kronecker head of an index space; delta(i, j): 1 if i = j else 0 (integers)."""
    if len(a) == 1:
        return a[0].delta
    if len(a) == 2:
        return api.number(int(_int(a[0]) == _int(a[1])))
    raise ScriptError("delta(L) or delta(i, j)")


_MMA_CONSTANTS = {"pi": "Pi", "EulerGamma": "EulerGamma", "Catalan": "Catalan"}


def _mma_base_key(b):
    """Mathematica's order of bases: numbers, then symbols (names compared case-insensitively, a
    lowercase letter before its capital: a < A < b), then calls (by head name, then arguments)."""
    if b.kind == "number":
        return (0, float(b.to_python().real) if isinstance(b.to_python(), complex) else float(b.to_python()), ())
    if b.kind in ("symbol", "constant"):
        name = _MMA_CONSTANTS.get(str(b), "E" if str(b) == "E" else str(b))
        return (1, (name.lower(), name.swapcase()), ())
    if b.kind == "call" and b.name == "exp" and b.args[0] == 1:
        return (1, ("e", "e"), ())
    if b.kind == "call":
        name = b.name[0].upper() + b.name[1:]
        return (2, (name.lower(), name.swapcase()), tuple(_mma_term_key(a) for a in b.args))
    return (3, (str(b), str(b)), ())


def _mma_factors(t):
    """A term as (base, exponent) factors in Mathematica's order (the numeric coefficient dropped)."""
    out = []
    for f in (t.args if t.kind == "mul" else [t]):
        if f.kind == "number":
            continue
        if f.kind == "call" and f.name == "exp":            # E^x: base E
            out.append((api.E, f.args[0]))
        elif f.kind == "pow":
            out.append((f.args[0], f.args[1]))
        else:
            out.append((f, api.number(1)))
    return sorted(out, key=lambda be: (_mma_base_key(be[0]), _mma_exp_key(be[1])))


def _mma_exp_key(e):
    if e.kind == "number":
        v = e.to_python()
        return (0, float(v.real) if isinstance(v, complex) else float(v), "")
    return (1, 0.0, str(e))


def _mma_term_key(t):
    """Mathematica's canonical order of the terms of a sum: factor lists compared from the last
    factor backwards (base, then exponent); a shorter list first when the tails agree. Measured
    against Mathematica 14 (1 + x + x^2; x^2 y + 3 x y^2 + z; a < A < b; symbols before calls)."""
    fs = _mma_factors(t)
    return tuple((_mma_base_key(b), _mma_exp_key(e)) for b, e in reversed(fs)), len(fs)


def _mma_args(e):
    """The arguments of e in Mathematica's order (Plus and Times; others as stored)."""
    if e.kind == "add":
        return sorted(e.args, key=_mma_plus_key)
    if e.kind == "mul":
        nums = [a for a in e.args if a.kind == "number"]
        rest = [a for a in e.args if a.kind != "number"]
        return nums + sorted(rest, key=lambda f: (_mma_base_key(_mma_factors(f)[0][0]) if _mma_factors(f) else (9,),
                                                  _mma_exp_key(_mma_factors(f)[0][1]) if _mma_factors(f) else (9,)))
    return list(e.args)


def _mma_plus_key(t):
    if t.kind == "number":
        return (0, ())
    rev, _ = _mma_term_key(t)
    return (1, rev)            # tuples: a list with the same tail but fewer factors comes first


def _part(v, idx):
    """part(m, i, j): 1-based indexing (negative counts from the end), as Mathematica's Part;
    an index may be a list of indices, all, or a span a ;; b; on a sum or product it addresses the
    terms or factors in Mathematica's canonical order (1 + x + x^2: x is part 2)."""
    if not idx:
        return v
    if isinstance(v, matrices.PackedMatrix):
        return _part(v.normal(), idx)
    if isinstance(v, matrices.SparseArray):
        if len(idx) > len(v.shape):
            raise UnsupportedDomainError("Part has too many sparse indices")
        indices = []
        for i, n in zip(idx, v.shape):
            k = _int(i)
            if not k or abs(k) > n:
                raise UnsupportedDomainError("Part sparse index outside shape")
            indices.append(k-1 if k > 0 else n+k)
        return v[tuple(indices)]
    i, rest = idx[0], idx[1:]
    if isinstance(v, Expr):
        v = _mma_args(v) if v.args else v
    if isinstance(v, Rule):
        v = [v[0], v[1]]
    if not isinstance(v, list):
        raise ScriptError(f"part: {_show(v)} has no parts")
    if isinstance(i, Expr) and i.kind == "symbol" and i.name == "All":
        return [_part(x, rest) for x in v]
    if isinstance(i, Expr) and i.kind == "call" and i.name == "Span":
        a = _int(i.args[0]) if i.args[0].is_number() else 1
        b = _int(i.args[1]) if i.args[1].is_number() else len(v)
        a = a if a > 0 else len(v) + a + 1
        b = b if b > 0 else len(v) + b + 1
        return [_part(x, rest) for x in v[a - 1:b]]
    if isinstance(i, list):
        return [_part(v, [k] + list(rest)) for k in i]
    k = _int(i)
    if k == 0 or abs(k) > len(v):
        raise ScriptError(f"part: index {k} out of range 1 .. {len(v)}")
    return _part(v[k - 1] if k > 0 else v[k], rest)


# ---------------------------------------------------------------- list and number library
# (Mathematica-style functions used by converted notebooks; lists are Python lists)

def _call(f, *args):
    if isinstance(f, Expr) and f.kind == "symbol" and any(isinstance(a, list) for a in args) \
            and not (_CURRENT is not None and (f.name in _CURRENT.env or f.name in BUILTINS
                                               or getattr(_CURRENT, "mathematica_heads", False))):
        # an undeclared function applied to lists threads over them: map(f, {{1}, {2}}) is {{f(1)}, {f(2)}}
        n = {len(a) for a in args if isinstance(a, list)}
        if len(n) == 1:
            k = n.pop()
            return [_call(f, *[a[j] if isinstance(a, list) else a for a in args]) for j in range(k)]
    if _CURRENT is not None:
        return _CURRENT.apply(f, list(args))
    if callable(f):
        return f(*args)
    if isinstance(f, Expr) and f.kind == "symbol":
        return api.function(f.name, len(args))(*[_num(a) for a in args])
    raise ScriptError(f"{_show(f)} is not a function")


def _seq(v):
    if isinstance(v, list):
        return v
    if isinstance(v, Expr) and v.args:
        return _mma_args(v)        # the parts of a sum or product in Mathematica's order (first, map, ...)
    raise ScriptError(f"expected a list, got {_show(v)}")


def _range_list(*a):
    if not 1 <= len(a) <= 3:
        raise ScriptError(f"range takes 1 to 3 arguments, got {len(a)}", code="E_ARITY", where={"function": "range"},
                          hint="forms: range(n) · range(a, b) · range(a, b, step)")
    vals = [_num(x) for x in a]
    if len(vals) == 1:
        lo, hi, step = api.number(1), vals[0], api.number(1)
    elif len(vals) == 2:
        (lo, hi), step = vals, api.number(1)
    else:
        lo, hi, step = vals
    if calculus.zero_test(step)[0]:
        raise ScriptError("range: the step must not be 0")
    down = _less_eq(step, api.number(0))
    out, x = [], lo
    n = 0
    while calculus.zero_test(x - hi)[0] or (_less_eq(hi, x) if down else _less_eq(x, hi)):
        out.append(x)
        x = x + step
        n += 1
        if n > 10_000_000:
            raise ScriptError("range: too many elements")
    return out


def _less_eq(a, b):
    d = together(_num(b) - _num(a))
    if not d.is_number():
        raise ScriptError(f"range bounds must be numbers, got {_show(a)} and {_show(b)}")
    return float(api.evaluate(d, backend="arb", digits=20).real) >= 0


def together(e):
    return api.together(e)


def _truthy(v):
    return _CURRENT.truth(v)[0] if not isinstance(v, bool) else v


def _sort_key(v):
    try:
        if isinstance(v, Expr) and v.is_number() and "I" not in str(v):
            return (0, float(api.evaluate(v, backend="arb", digits=20).real), str(v))
    except Exception:
        pass
    return (1, 0.0, _show(v))


def _sort(xs, f=None):
    xs = list(_seq(xs))
    if f is None:
        return sorted(xs, key=_sort_key)
    import functools
    return sorted(xs, key=functools.cmp_to_key(lambda a, b: -1 if _truthy(_call(f, a, b)) else 1))


def _flatten(v, depth=None):
    d = None if depth is None else _int(depth)

    def go(x, level):
        if isinstance(x, list) and (d is None or level <= d):
            return [y for z in x for y in go(z, level + 1)]
        return [x]
    return [y for z in v for y in go(z, 1)] if isinstance(v, list) else [v]


def _subsets(xs, n=None):
    from itertools import combinations
    xs = _seq(xs)
    if n is None:
        return [list(c) for k in range(len(xs) + 1) for c in combinations(xs, k)]
    if isinstance(n, list):
        ks = [_int(n[0])] if len(n) == 1 else list(range(_int(n[0]), _int(n[1]) + 1))
    else:
        ks = list(range(0, _int(n) + 1))
    return [list(c) for k in ks for c in combinations(xs, k)]


def _key(v):
    """A hashable key with _same's equality: expressions are interned (equal ones are the same
    node), lists compare elementwise; anything else falls back to its identity."""
    if isinstance(v, bool):
        return ("b", v)
    if isinstance(v, int):
        return api.number(v)
    if isinstance(v, Expr):
        return v
    if isinstance(v, list):
        return ("l", tuple(_key(x) for x in v))
    if isinstance(v, str):
        return ("s", v)
    if isinstance(v, Rule):
        return ("r", _key(v[0]), _key(v[1]))
    return ("id", id(v))


def _permutations(xs, n=None):
    """Distinct permutations, in Mathematica's order (permutations of positions in lexicographic
    order, repeats dropped): repeated values are skipped at each level, so a multiset's
    permutations are generated once each instead of all n! orderings."""
    items = list(_seq(xs))
    keys = [_key(x) for x in items]
    k = len(items) if n is None else _int(n[0] if isinstance(n, list) else n)
    out, used, cur = [], [False] * len(items), []

    def go():
        if len(cur) == k:
            out.append([items[j] for j in cur])
            return
        tried = set()
        for j in range(len(items)):
            if used[j] or keys[j] in tried:
                continue
            tried.add(keys[j])
            used[j] = True
            cur.append(j)
            go()
            cur.pop()
            used[j] = False
    go()
    return out


def _same(a, b):
    if isinstance(a, list) and isinstance(b, list):
        return len(a) == len(b) and all(_same(x, y) for x, y in zip(a, b))
    try:
        return bool(_num(a) == _num(b)) if not (isinstance(a, list) or isinstance(b, list)) else False
    except Exception:
        return a is b


def _member(xs, x):
    return any(_matches(y, x) for y in _seq(xs))


def _dedup(xs):
    out, seen = [], set()
    for x in _seq(xs):
        k = _key(x)
        if k not in seen:
            seen.add(k)
            out.append(x)
    return out


def _union(*ls):
    return _sort(_dedup([x for l in ls for x in _seq(l)]))


def _complement(a, *others):
    drop = {_key(y) for o in others for y in _seq(o)}
    return _sort(_dedup([x for x in _seq(a) if _key(x) not in drop]))


def _intersection(a, *others):
    sets = [{_key(y) for y in _seq(o)} for o in others]
    return _sort(_dedup([x for x in _seq(a) if all(_key(x) in s for s in sets)]))


def _tuples(xs, n=None):
    from itertools import product
    if n is None:
        return [list(t) for t in product(*[_seq(l) for l in xs])]
    return [list(t) for t in product(_seq(xs), repeat=_int(n))]


def _matches(y, x):
    """y is x, or matches x when x is a pattern."""
    from .patterns import PatternRule
    if isinstance(x, (PatternValue, PatternRule)):
        return _match_q(y, x)
    return _key(y) == _key(x)


def _parts(v):
    if isinstance(v, list):
        return v
    if isinstance(v, Expr) and v.args:
        return _mma_args(v)
    if isinstance(v, (Rule, Equation)):
        return [v[0], v[1]] if isinstance(v, Rule) else [v.lhs, v.rhs]
    return []


def _position(xs, x):
    """The positions of the parts matching x at every level, children first (Mathematica's order)."""
    out = []

    def walk(v, pos):
        for k, y in enumerate(_parts(v)):
            walk(y, pos + [api.number(k + 1)])
        if _matches(v, x):
            out.append(pos)
    walk(xs, [])
    return out


def _free_q(e, x):
    """No part of e at any level is x (or matches the pattern x)."""
    if isinstance(e, Expr) and isinstance(x, Expr) and x.kind == "symbol":
        return x not in api.free_symbols(e) and x.name not in _core.function_names(e)    # heads count
    return not _matches(e, x) and all(_free_q(y, x) for y in _parts(e))


def _dimensions(v):
    if isinstance(v, (matrices.SparseArray, matrices.PackedMatrix)):
        return [api.number(n) for n in v.shape]
    out = []
    while isinstance(v, list):
        out.append(api.number(len(v)))
        if not v or not all(isinstance(r, list) and len(r) == len(v[0]) for r in v) and isinstance(v[0], list):
            break
        v = v[0] if v else None
    return out


def _constant_array(c, dims):
    dims = [_int(d) for d in (dims if isinstance(dims, list) else [dims])]

    def build(k):
        return c if k == len(dims) else [build(k + 1) for _ in range(dims[k])]
    return build(0)


def _array(f, n):
    dims = [_int(d) for d in (n if isinstance(n, list) else [n])]
    from itertools import product

    def build(prefix):
        if len(prefix) == len(dims):
            return _call(f, *[api.number(k) for k in prefix])
        return [build(prefix + (k,)) for k in range(1, dims[len(prefix)] + 1)]
    return build(())


def _fold(f, x, xs=None):
    if xs is None:
        xs = _seq(x)
        x, xs = xs[0], xs[1:]
    for y in _seq(xs):
        x = _call(f, x, y)
    return x


def _nest_list(f, x, n):
    out = [x]
    for _ in range(_int(n)):
        x = _call(f, x)
        out.append(x)
    return out


def _accumulate(xs):
    out, acc = [], api.number(0)
    for x in _seq(xs):
        acc = _broadcast("+", acc, x)
        out.append(acc)
    return out


def _partition(xs, n, d=None):
    xs, n = _seq(xs), _int(n)
    d = n if d is None else _int(d)
    return [xs[k:k + n] for k in range(0, len(xs) - n + 1, d)]


def _outer(f, *ls):
    """outer(f, l1, l2, ...): nested lists, one level per list (Mathematica's Outer)."""
    def go(done, rest):
        if not rest:
            return _call(f, *done)
        return [go(done + [a], rest[1:]) for a in _seq(rest[0])]
    return go([], list(ls))


def _coefficient_list(e, x):
    from .api import coefficients
    cs = coefficients(api.expand(_num(e)), x)
    if not cs:
        return [api.number(0)]
    if min(cs) < 0:
        raise ScriptError("coefficientList: negative powers")
    return [cs.get(k, api.number(0)) for k in range(max(cs) + 1)]


def _exponent(e, x):
    from .api import coefficients
    cs = coefficients(api.expand(_num(e)), x)
    return api.number(max(cs)) if cs else api.number(0)


def _variables(e):
    return sorted(api.free_symbols(_num(e)), key=str) if isinstance(e, Expr) else \
        sorted({v for x in _seq(e) for v in api.free_symbols(_num(x))}, key=str)


def _numeric_or_symbolic(e, digits=20):
    """N(e): a certified ball for a number; an expression with symbols is returned unchanged."""
    if isinstance(e, list):
        return [_numeric_or_symbolic(x, digits) for x in e]
    e = _num(e)
    if isinstance(e, Expr) and not api.free_symbols(e):
        if "root" in _core.function_names(e):   # exact algebraic numbers (core plan C1a)
            from .algebraic import root_n
            return root_n(e, digits)
        return _numeric(e, digits)
    return e


def _int_fn(f):
    return lambda *a: api.number(f(*[_int(x) for x in a]))


def _is_integer(v) -> bool:
    if isinstance(v, bool):
        return False
    if isinstance(v, int):
        return True
    return isinstance(v, Expr) and v.is_number() and str(v).lstrip("-").isdigit()


def _fraction(v):
    """A rational number as a Fraction, else None."""
    from fractions import Fraction
    if isinstance(v, int) and not isinstance(v, bool):
        return Fraction(v)
    if isinstance(v, Expr) and v.is_number():
        try:
            return Fraction(str(v))
        except ValueError:
            return None             # Gaussian
    return None


def _rational_fn(name, f):
    """An integer/rational function (mod, quotient, gcd, lcm); with a symbolic argument it stays a call."""
    def g(*a):
        fs = [_fraction(x) for x in a]
        if None in fs:
            return api.function(name, len(a))(*[_num(x) for x in a])
        r = f(*fs)
        return api.rational(r.numerator, r.denominator)
    return g


def _gcd_q(*fs):
    from math import gcd, lcm
    from fractions import Fraction
    return Fraction(gcd(*[x.numerator for x in fs]), lcm(*[x.denominator for x in fs]))


def _lcm_q(*fs):
    from math import gcd, lcm
    from fractions import Fraction
    if any(x == 0 for x in fs):
        return Fraction(0)
    return Fraction(lcm(*[x.numerator for x in fs]), gcd(*[x.denominator for x in fs]))


def _factorial(n):
    """n! for integers n >= 0; Gamma(n + 1) for other rationals (closed form at half-integers); a
    symbolic n stays factorial(n)."""
    from fractions import Fraction
    from math import factorial
    q = _fraction(n)
    if q is None:
        return api.function("factorial", 1)(_num(n))
    if q.denominator == 1:
        if q < 0:
            raise ScriptError(f"factorial({q}) is infinite (a pole of Gamma)")
        return api.number(factorial(int(q)))
    if q.denominator == 2:
        m = int(q + Fraction(1, 2))      # n! = Gamma(m + 1/2) with m = n + 1/2
        if m >= 0:
            c = api.rational(factorial(2 * m), 4 ** m * factorial(m))
        else:
            c = api.rational((-4) ** -m * factorial(-m), factorial(-2 * m))
        return c * api.sqrt(api.pi)
    return api.gamma(_num(n) + 1)


def _numeric_value(v):
    return v if isinstance(v, api.Ball) else api.evaluate(_num(v), backend="arb", digits=20)


def _chop(x, tol):
    """Approximate real and imaginary parts smaller than tol become 0; exact values are unchanged."""
    if isinstance(x, list):
        return [_chop(v, tol) for v in x]
    if not isinstance(x, api.Ball):
        return x
    re0, im0 = abs(x._re) < tol, abs(x._im) < tol
    if re0 and im0:
        return api.number(0)
    if im0 or re0:
        return api.Ball(x.real if not re0 else "0", "0" if im0 else x.imag, x.radius,
                        0.0 if re0 else x._re, 0.0 if im0 else x._im, x.certified)
    return x


def _simplest_between(lo, hi):
    """The rational with the smallest denominator in [lo, hi] (continued fractions)."""
    from fractions import Fraction
    from math import floor
    f = floor(lo)
    if f == lo:
        return Fraction(f)
    if f + 1 <= hi:
        return Fraction(f + 1)
    return f + 1 / _simplest_between(1 / (hi - f), 1 / (lo - f))


def _rationalize(x, dx=None):
    """rationalize(x): a rational p/q with |x - p/q| < 10^-4/q^2 if there is one (else x);
    rationalize(x, dx): the rational with the smallest denominator within dx of x; dx = 0: exactly."""
    from fractions import Fraction
    if isinstance(x, list):
        return [_rationalize(v, dx) for v in x]
    if not isinstance(x, api.Ball):
        return x
    if x._im != 0:
        raise ScriptError("rationalize: a real number is needed")
    v = Fraction(x.real)
    if dx is not None:
        d = _fraction(dx)
        if d is None:
            d = Fraction(str(float(_numeric_value(dx))))
        r = v if d == 0 else _simplest_between(v - abs(d), v + abs(d))
        return api.rational(r.numerator, r.denominator)
    a = v
    h0, h1, k0, k1 = 0, 1, 1, 0                     # convergents p/q of v
    for _ in range(64):
        n = a.numerator // a.denominator
        h0, h1, k0, k1 = h1, n * h1 + h0, k1, n * k1 + k0
        if abs(v - Fraction(h1, k1)) < Fraction(1, 10 ** 4) / k1 ** 2:
            return api.rational(h1, k1)
        if a == n or k1 > 10 ** 12:
            break
        a = 1 / (a - n)
    return x


def _nonempty(v, name):
    v = _seq(v)
    if not v:
        raise ScriptError(f"{name}: the list is empty")
    return v


def _diagonal_matrix(v):
    return geometry.diag(*_seq(v))


def _signature(v):
    return api.number(_perm_sign([_int(x) for x in _seq(v)]))


def _pochhammer(a, n):
    """(a)_n = a (a + 1) ... (a + n - 1); for n < 0, 1/((a - 1) (a - 2) ... (a + n)). A symbolic n stays
    pochhammer(a, n)."""
    if not _is_integer(n):
        return api.function("pochhammer", 2)(_num(a), _num(n))
    k = _int(n)
    out = api.number(1)
    for j in range(abs(k)):
        out = out * (_num(a) + j if k > 0 else _num(a) - j - 1)
    return out if k >= 0 else 1 / out


def _binomial(n, k):
    """binomial(n, k) for an integer k (any n: binomial(-3, 2) = 6, binomial(1/2, 2) = -1/8, 0 for
    k < 0 unless n is a negative integer); a symbolic k stays binomial(n, k)."""
    from math import comb, factorial
    if not _is_integer(k):
        return api.function("binomial", 2)(_num(n), _num(k))
    kk = _int(k)
    if _is_integer(n):
        nn = _int(n)
        if nn >= 0:
            return api.number(comb(nn, kk) if kk >= 0 else 0)
        if kk >= 0:
            return api.number((-1) ** kk * comb(kk - nn - 1, kk))
        return api.number((-1) ** (nn - kk) * comb(-kk - 1, nn - kk) if kk <= nn else 0)
    if kk < 0:
        return api.number(0)
    return _pochhammer(_num(n) - kk + 1, k) / api.number(factorial(kk))


def _collect3(e, xs, f=None):
    xs = xs if isinstance(xs, list) else [xs]
    out = api.collect(_num(e), [x for x in xs if isinstance(x, Expr) and x.kind == "symbol"], "together")
    return out if f is None else _call(f, out) if not isinstance(f, Expr) else out


def _total(v):
    out = api.number(0)
    for x in _seq(v):
        out = _broadcast("+", out, x)
    return out


def _compare_numbers(a, b):
    d = together(_num(a) - _num(b))
    if api.free_symbols(d):
        raise ScriptError(f"cannot compare {_show(a)} and {_show(b)}")
    return float(api.evaluate(d, backend="arb", digits=30).real)


def _extreme(sign, a):
    """max (sign 1) or min (sign -1) of numbers and lists: closed values are compared and the extreme
    one kept as it is (max(pi, 3) is pi); with symbols the typed max/min head (GFX-CORE-003)."""
    xs = [_num(x) for v in a for x in (_flatten(v) if isinstance(v, list) else [v])]
    if any(api.free_symbols(x) for x in xs):
        return (api.maximum if sign > 0 else api.minimum)(*xs)
    best = xs[0]
    for x in xs[1:]:
        if sign * _compare_numbers(x, best) > 0:
            best = x
    return best


def _max(*a):
    return _extreme(1, a)


def _min(*a):
    return _extreme(-1, a)


def _scalar(f, integer=True):
    """A typed real helper (GFX-CORE-003); an integer value of a closed argument is decided exactly
    (floor(pi) is 3), symbolic arguments keep the head."""
    def g(x):
        e = f(_num(x))
        if integer and e.kind == "call" and not api.free_symbols(e):
            v = api.evaluate(e, backend="arb", digits=60)
            return api.number(int(__import__("decimal").Decimal(v.real).to_integral_value()))
        return e
    return g


def _as_pattern_rule(p):
    from .patterns import PatternRule
    if isinstance(p, PatternValue):
        return PatternRule(p.tree, {"atom": "sym", "value": "true"}, p.env, _CURRENT.eval)
    if isinstance(p, PatternRule):
        return p
    return PatternRule({"atom": "lit"}, {"atom": "sym", "value": "true"}, None, lambda t, e: p)


def _match_q(e, p):
    from .patterns import Matcher
    r = _as_pattern_rule(p)
    if r.lhs.get("atom") == "lit":
        return _same(e, p)
    return bool(Matcher(r).match(r.lhs, e, {}))


def _cases(xs, p, levels=None):
    """cases(list, pattern) at level 1; cases(e, pattern, {1, inf}) (or a level n) searches the parts of
    lists and expressions at those levels, depth first."""
    from .patterns import Matcher, PatternRule
    out = []
    if levels is not None:
        lv = _seq(levels) if isinstance(levels, list) else [api.number(1), levels]
        lo = _int(lv[0])
        hi = 10 ** 6 if _is_inf(lv[-1]) else _int(lv[-1])
        items = []

        def walk(v, depth):
            if depth > hi:
                return
            kids = v if isinstance(v, list) else (_mma_args(v) if isinstance(v, Expr) and v.args else [])
            for k in kids:
                walk(k, depth + 1)
            if lo <= depth <= hi and depth > 0:
                items.append(v)
        walk(xs, 0)
        return _cases(items, p)
    for x in _seq(xs):
        if isinstance(p, PatternRule):
            hit = Matcher(p).match(p.lhs, x, {})
            if hit:
                out.append(p.evaluate(p.rhs, Scope(p.env, hit[0])))
        elif _match_q(x, p):
            out.append(x)
    return out


def _integer_partitions(n, k=None):
    """IntegerPartitions[n], [n, k] (at most k parts), [n, list(k)] (exactly k parts): decreasing parts,
    in Mathematica's order (reverse lexicographic)."""
    n = _int(n)
    lo, hi = 0, n
    if k is not None:
        if isinstance(k, list):
            lo = hi = _int(k[0]) if len(k) == 1 else None
            if len(k) == 2:
                lo, hi = _int(k[0]), _int(k[1])
        else:
            hi = _int(k)
    out = []

    def go(rest, largest, parts):
        if rest == 0:
            if lo <= len(parts) <= hi:
                out.append([api.number(x) for x in parts])
            return
        if len(parts) >= hi:
            return
        for x in range(min(rest, largest), 0, -1):
            go(rest - x, x, parts + [x])
    go(n, n, [])
    return out


def _sp_reap(it, args, env, attrs):
    """reap(e): e's value and the list of values sow(x) recorded while e ran (Mathematica's Reap:
    list(value, list(list(x1, x2, ...))), or list(value, list()) when nothing was sown)."""
    it.sown.append([])
    try:
        value = it.eval(args[0], env)
    finally:
        got = it.sown.pop()
    return [value if value is not None else api.symbol("Null"), [got] if got else []]


def _sow(x):
    if _CURRENT is not None and _CURRENT.sown:
        _CURRENT.sown[-1].append(x)
    return x


SPECIAL["reap"] = _sp_reap
# native objects (scoping plan S6)
SPECIAL["class"] = objects.sp_class
SPECIAL["::"] = objects.sp_member
SPECIAL["with"] = objects.sp_with
SPECIAL["load"] = lambda it, args, env, attrs: objects.load(it, it.eval(args[0], env))
# modules (scoping plan S4)
SPECIAL["dynamicBlock"] = _sp_dynamic_block


def _sp_fderiv(it, args, env, attrs):
    """fderiv(u, seq(k1, ...), a1, ...): the derivative of the function u at a point (u'(0))."""
    f, orders, points = args[0], args[1], args[2:]
    if f.get("atom") != "sym" or orders.get("head") not in ("seq", "list"):
        raise ScriptError("fderiv(u, seq(orders), points)")
    ks = [_int(it.eval(o, env)) for o in orders["args"]]
    if len(ks) != len(points):
        raise ScriptError("fderiv: one order per argument")
    vals = [_num(it.eval(a, env)) for a in points]
    ts = [api.symbol(f"wsD{k}") for k in range(len(vals))]
    target = it.lookup(f["value"], env)
    u = target if isinstance(target, UserFunction) or callable(target) and not isinstance(target, Expr) else None
    e = it.apply(u, ts, f["value"]) if u is not None else api.function(f["value"], len(ts))(*ts)
    for t, k in zip(ts, ks):
        if k:
            e = api.diff(e, t, k)
    return api.substitute(e, dict(zip(ts, vals)))


SPECIAL["fderiv"] = _sp_fderiv


def _sp_lie_algebra(it, args, env, attrs):
    """lieAlgebra(list(gens...), f): the universal enveloping algebra (PBW order) of the Lie algebra
    with brackets [g_i, g_j] = f(i, j), indices from 0 (pairs i < j are asked; the rest follows by
    antisymmetry). While f runs the generator names are plain symbols. The names become bound to
    the generators, as with algebra(...)."""
    from .algebra import lie_algebra
    if len(args) != 2 or args[0].get("head") != "list" or not all(g.get("atom") == "sym" for g in args[0]["args"]):
        raise ScriptError("lieAlgebra(list(generators), (i, j) |-> bracket)")
    names = [g["value"] for g in args[0]["args"]]
    plain = Scope(env, {n: api.symbol(n) for n in names})
    f = it.eval(args[1], plain)
    brackets = {}
    for i in range(len(names)):
        for j in range(i + 1, len(names)):
            v = _num(it.apply(f, [api.number(i), api.number(j)], "lieAlgebra"))
            if not isinstance(v, Expr):
                raise ScriptError(f"lieAlgebra: the bracket of {names[i]} and {names[j]} must be an expression")
            if v != 0:
                brackets[(names[i], names[j])] = v
    alg = lie_algebra(names, brackets)
    for n in names:
        it.generators.add(n)
        it.env[n] = alg.gen(n)
    it.generation += 1
    return alg


SPECIAL["lieAlgebra"] = _sp_lie_algebra
SPECIAL["module"] = modules.sp_module
SPECIAL["import"] = modules.sp_import
SPECIAL["export"] = modules.sp_export


def _delete_cases(xs, p):
    return [x for x in _seq(xs) if not _match_q(x, p)]


def _delete(xs, *ks):
    """delete(list, k) and delete(list, list(list(k1), list(k2))) (1-based, negative from the end)."""
    xs = list(_seq(xs))
    if len(ks) == 1 and isinstance(ks[0], list):
        idx = [_int(k[0] if isinstance(k, list) else k) for k in ks[0]]
    else:
        idx = [_int(ks[0])]
    drop = {k - 1 if k > 0 else len(xs) + k for k in idx}
    return [x for j, x in enumerate(xs) if j not in drop]


def _pad(side):
    def pad(xs, n, x=None):
        xs, n = list(_seq(xs)), _int(n)
        fill = api.number(0) if x is None else x
        if len(xs) >= n:
            return xs[:n] if side == "right" else xs[len(xs) - n:]
        extra = [fill] * (n - len(xs))
        return xs + extra if side == "right" else extra + xs
    return pad


def _map_at(f, xs, k):
    """mapAt(f, l, i), mapAt(f, l, {i, j}) (the deep position l[[i, j]]), mapAt(f, l, {{i}, {j, k}})."""
    if not isinstance(k, list):
        positions = [[k]]
    elif k and all(isinstance(q, list) for q in k):
        positions = k
    else:
        positions = [k]

    def at(v, pos):
        if not pos:
            return _call(f, v)
        if not isinstance(v, list):
            raise ScriptError(f"mapAt: {_show(v)} has no parts")
        j = _int(pos[0])
        if j == 0 or abs(j) > len(v):
            raise ScriptError(f"mapAt: position {j} out of range 1 .. {len(v)}")
        out = list(v)
        j = j - 1 if j > 0 else len(v) + j
        out[j] = at(out[j], pos[1:])
        return out
    out = list(_seq(xs))
    for pos in positions:
        out = at(out, list(pos))
    return out


def _map_thread(f, lists):
    return [_call(f, *row) for row in zip(*[_seq(l) for l in _seq(lists)])]


def _array_flatten(blocks):
    """A block matrix list(list(A, B), list(C, D)) as one matrix. A scalar block c is the block of the
    size its block row and column give, filled with c (Mathematica's ArrayFlatten)."""
    grid = [list(_seq(r)) for r in _seq(blocks)]
    if len({len(r) for r in grid}) > 1:
        raise ScriptError("arrayFlatten: block rows of different lengths")
    heights = [next((len(b) for b in r if isinstance(b, list)), None) for r in grid]
    widths = [next((len(r[j][0]) for r in grid if isinstance(r[j], list) and r[j]), None)
              for j in range(len(grid[0]) if grid else 0)]
    if None in heights or None in widths:
        raise ScriptError("arrayFlatten: every block row and column needs one matrix block to fix its size")
    rows = []
    for r, h in zip(grid, heights):
        for i in range(h):
            row = []
            for b, w in zip(r, widths):
                if isinstance(b, list):
                    if len(b) != h or len(b[i]) != w:
                        raise ScriptError("arrayFlatten: blocks of incompatible sizes")
                    row += list(b[i])
                else:
                    row += [b] * w
            rows.append(row)
    return rows


def _matrix_exp(m):
    """exp(m) for a square matrix whose characteristic polynomial factors (over Q and the parameters)
    into linear and quadratic factors: Putzer's formula exp(m) = sum_k exp[l1, ..., l(k+1)] P_k with
    P_k = (m - l1) ... (m - lk) and divided differences of exp at the eigenvalues."""
    m = [[_num(x) for x in row] for row in _rows(m)]
    n = len(m)
    if any(len(row) != n for row in m):
        raise ScriptError("matrixExp: a square matrix is needed")
    zero, one = api.number(0), api.number(1)
    from . import linsys                          # rational matrix: exact Jordan form (core plan C7b)
    if all(linsys._rational(x) is not None for row in m for x in row):
        return linsys.matrix_exp(m)
    if all(m[i][j] == 0 for i in range(n) for j in range(n) if i != j):
        return [[api.exp(m[i][i]) if i == j else zero for j in range(n)] for i in range(n)]
    lam = _eigenvalues(m)
    dd = _exp_divided_differences(lam)
    out = [[zero] * n for _ in range(n)]
    p = [[one if i == j else zero for j in range(n)] for i in range(n)]
    for k in range(n):
        out = [[out[i][j] + dd[k] * p[i][j] for j in range(n)] for i in range(n)]
        if k + 1 < n:
            shifted = [[m[i][j] - (lam[k] if i == j else zero) for j in range(n)] for i in range(n)]
            p = [[api.expand(sum((p[i][l] * shifted[l][j] for l in range(n)), zero)) for j in range(n)]
                 for i in range(n)]
    return [[_tidy_exp(x) for x in row] for row in out]


def _eigenvalues(m):
    """The eigenvalues of m with multiplicity, grouped (equal ones adjacent), from the factored
    characteristic polynomial; factors of degree above 2 are unsupported."""
    m = matrices._matrix(m).normal()
    n = len(m)
    if any(len(row) != n for row in m):
        raise UnsupportedDomainError("Eigenvalues requires a square matrix")
    used = {str(v) for row in m for x in row for v in api.free_symbols(x)}
    t = api.symbol(next(f"eig{k}" for k in range(n + 1) if f"eig{k}" not in used))
    cp = api.expand(matrices.matrix_det([[(t if i == j else 0) - m[i][j] for j in range(n)] for i in range(n)])) if n else api.number(1)
    f = api.factor(cp)
    factors = f.args if f.kind == "mul" else [f]
    lam = []
    for fac in factors:
        base, e = (fac.args[0], _int(fac.args[1])) if fac.kind == "pow" and fac.args[1].is_number() else (fac, 1)
        if t not in api.free_symbols(base):
            continue
        d = api.degree(base, t)
        c = [api.coeff(base, t, k) for k in range(d + 1)]
        if d == 1:
            roots = [api.together(-c[0] / c[1])]
        elif d == 2:
            # either square root of the discriminant gives the same two roots; i sqrt(-D) is chosen when
            # -D reads as positive, so that conjugate pairs come out as cos and sin
            disc = api.expand(c[1] ** 2 - 4 * c[2] * c[0])
            root = _square_root_polynomial(disc)
            if root is not None:                 # disc = p^2: the two roots are (-c1 -+ p)/(2 c2), no radical
                r = root
            elif (root := _square_root_polynomial(-disc)) is not None:
                r = api.I * root
            else:
                r = api.I * api.sqrt(-disc) if _looks_negative(disc) else api.sqrt(disc)
            roots = [api.together((-c[1] - r) / (2 * c[2])), api.together((-c[1] + r) / (2 * c[2]))]
        else:
            raise UnsupportedDomainError(f"Eigenvalues: characteristic factor {base} has degree {d}; "
                                         "only linear and quadratic factors are supported")
        for r in roots:
            lam += [r] * e
    return lam


def _groebner_basis():
    from wolfsymb import groebner_basis
    return groebner_basis


def _eliminate(eqs, xs):
    """eliminate(equations, variables): the equations implied by eqs without the variables (Mathematica's
    Eliminate), from a lexicographic Groebner basis with the variables first."""
    polys = [_num(calculus._as_zero_form(e)) if isinstance(e, Equation) else _num(e) for e in _seq(eqs)]
    gone = [_num(v) for v in (_seq(xs) if isinstance(xs, list) else [xs])]
    rest = sorted({s for p in polys for s in api.free_symbols(p)} - set(gone), key=str)
    basis = _groebner_basis()(polys, gone + rest, order="lex")
    kept = [Equation(g, api.number(0)) for g in basis if not (set(gone) & api.free_symbols(g))]
    return kept[0] if len(kept) == 1 else kept


def _residue(f, spec):
    """residue(f, {x, x0}): the coefficient of (x - x0)^-1 in the Laurent expansion at x0."""
    x, x0 = (_seq(spec) + [api.number(0)])[:2] if isinstance(spec, list) else (spec, api.number(0))
    return api.series(_num(f), _num(x), _num(x0), 0).coefficient(-1)


def _square_root_polynomial(d):
    """p with p^2 = d when d is the square of a polynomial times a rational square (4 w^2 -> 2 w), else None."""
    if d == 0:
        return api.number(0)
    f = api.factor(d)
    p = api.number(1)
    for g in (f.args if f.kind == "mul" else [f]):
        if g.is_number():
            q = _fraction(g)
            if q is None or q < 0:
                return None
            from math import isqrt
            if isqrt(q.numerator) ** 2 != q.numerator or isqrt(q.denominator) ** 2 != q.denominator:
                return None
            p = p * api.rational(isqrt(q.numerator), isqrt(q.denominator))
        elif g.kind == "pow" and _is_integer(g.args[1]) and _int(g.args[1]) % 2 == 0:
            p = p * g.args[0] ** (_int(g.args[1]) // 2)
        else:
            return None
    return api.expand(p)


def _looks_negative(d):
    """A negative number, or an expression whose terms all have negative coefficients (-4 w^2)."""
    if not api.free_symbols(d):
        return d.is_number() and calculus.zero_test(d)[0] is False and _less_eq(d, api.number(0))
    terms = d.args if d.kind == "add" else [d]
    return all(str(t).startswith("-") for t in terms)


def _exp_divided_differences(lam):
    """exp[l1], exp[l1, l2], ..., exp[l1, ..., ln] (equal nodes adjacent: derivatives at repeats)."""
    from math import factorial
    memo = {}

    def dd(i, j):
        if (i, j) not in memo:
            if is_zero(lam[j] - lam[i]):         # grouped nodes: all of i..j are equal
                memo[i, j] = api.exp(lam[i]) / factorial(j - i)
            else:
                memo[i, j] = (dd(i + 1, j) - dd(i, j - 1)) / (lam[j] - lam[i])
        return memo[i, j]
    return [dd(0, k) for k in range(len(lam))]


def _tidy_exp(x):
    """A matrixExp entry in its simplest form: complex exponentials become sin and cos."""
    y = simplify_full(x)
    z = simplify_full(trig.exp_to_trig(y))
    return z if len(str(z)) < len(str(y)) else y


def _string_replace(s, rules):
    rules = rules if isinstance(rules, list) else [rules]
    for r in rules:
        s = s.replace(str(r[0]), str(r[1]))
    return s


LIBRARY = {
    "matchQ": _match_q, "cases": _cases, "deleteCases": _delete_cases, "delete": _delete,
    "integerPartitions": _integer_partitions, "sow": _sow,
    "expandNumerator": lambda e: _deep(lambda x: api.expand(api.numerator(x)) / api.denominator(x), e),
    "padRight": _pad("right"), "padLeft": _pad("left"), "mapAt": _map_at, "mapThread": _map_thread,
    "mapApply": lambda f, xs: [_call(f, *_seq(x)) for x in _seq(xs)], "arrayFlatten": _array_flatten,
    "matrixExp": _matrix_exp, "stringReplace": _string_replace,
    "stringRiffle": lambda xs, sep=" ": sep.join(x if isinstance(x, str) else _show(x) for x in _seq(xs)),
    "join": lambda *ls: [x for l in ls for x in _seq(l)], "range": _range_list, "rangeList": _range_list,
    "total": _total, "timesList": lambda v: _fold(lambda a, b: _broadcast("*", a, b), api.number(1), _seq(v)),
    "reverse": lambda v: list(reversed(_seq(v))), "sort": _sort,
    "select": lambda xs, f, n=None: [x for x in _seq(xs) if _truthy(_call(f, x))][: None if n is None else _int(n)],
    "append": lambda v, x: list(_seq(v)) + [x], "prepend": lambda v, x: [x] + list(_seq(v)),
    "take": lambda v, n: _seq(v)[:_int(n)] if _int(n) >= 0 else _seq(v)[_int(n):],
    "drop": lambda v, n: _seq(v)[_int(n):] if _int(n) >= 0 else _seq(v)[:_int(n)],
    "rest": lambda v: _seq(v)[1:], "most": lambda v: _seq(v)[:-1],
    "count": lambda v, x: api.number(sum(1 for y in _seq(v) if _matches(y, x))),
    "memberQ": _member, "freeQ": _free_q,
    "deleteDuplicates": _dedup, "union": _union, "complement": _complement, "intersection": _intersection,
    "subsets": _subsets, "permutations": _permutations, "tuples": _tuples, "position": _position,
    "dimensions": _dimensions, "constantArray": _constant_array, "array": _array, "fold": _fold,
    "nest": lambda f, x, n: _nest_list(f, x, n)[-1], "nestList": _nest_list, "accumulate": _accumulate,
    "differences": lambda v: [_broadcast("-", b, a) for a, b in zip(_seq(v), _seq(v)[1:])],
    "riffle": lambda v, x: [y for a in _seq(v) for y in (a, x)][:-1] if _seq(v) else [],
    "partition": _partition, "outer": _outer,
    "applyList": lambda f, v: _call(f, *_seq(v)),
    "coefficientList": _coefficient_list, "exponent": _exponent, "variables": _variables,
    "binomial": _binomial, "pochhammer": _pochhammer, "signature": _signature,
    "diagonalMatrix": _diagonal_matrix,
    "mod": _rational_fn("mod", lambda a, b: a - b * (a // b)), "quotient": _rational_fn("quotient", lambda a, b: a // b),
    "gcd": _rational_fn("gcd", _gcd_q), "lcm": _rational_fn("lcm", _lcm_q),
    "span": lambda i, j=None: api.function("Span", 2)(_num(i), api.symbol("All") if j is None else _num(j)),
    "polygamma": lambda n, z: api.polygamma(_num(n), _num(z)),
    "integerQ": _is_integer, "numberQ": lambda v: isinstance(v, api.Ball) or (isinstance(v, Expr) and v.is_number()),
    "listQ": lambda v: isinstance(v, list),
    "evenQ": lambda n: _is_integer(n) and _int(n) % 2 == 0,
    "oddQ": lambda n: _is_integer(n) and _int(n) % 2 == 1,
    "max": _max, "min": _min, "not": lambda b: api.not_(b) if _is_predicate(b) else not _truthy(b),
    "piecewise": lambda pairs, default=0: api.piecewise([(_num(p[0]), _as_condition(p[1])) for p in _seq(pairs)],
                                                       default=_num(default)),
    "abs": _numeric_aware(lambda x: _abs(x)),
    "re": _numeric_aware(lambda x: _re_im_part(x, 0)), "im": _numeric_aware(lambda x: _re_im_part(x, 1)),
    "conjugate": _numeric_aware(lambda x: _conj(x)),
    "sign": _scalar(api.sign), "floor": _scalar(api.floor), "ceiling": _scalar(api.ceil), "ceil": _scalar(api.ceil),
    "round": _scalar(api.roundEven), "truncate": _scalar(api.truncate), "unitStep": _scalar(api.unitStep),
    "fractionalPart": _scalar(api.fractionalPart, integer=False),
    "clamp": lambda x, lo, hi: _min(_max(x, lo), hi), "clip": lambda x, b: _min(_max(x, _seq(b)[0]), _seq(b)[1]),
    "stringJoin": lambda *a: "".join(str(x) for x in a), "toString": lambda x: _show(x),
    "chop": lambda x, tol=None: _chop(x, 1e-10 if tol is None else float(_numeric_value(tol))),
    "rationalize": lambda x, dx=None: _rationalize(x, dx),
    "seriesCoefficient": lambda e, spec: _taylor_coefficient(e, spec[0], spec[1], spec[2]),
    "collect": _collect3, "N": lambda e, d=20: _numeric_or_symbolic(e, d),
    "length": lambda v: api.number(len(v) if isinstance(v, (list, matrices.SparseArray)) else len(v.args) if isinstance(v, Expr) else 0),
    "previousResult": None,
    "fields": objects.fields_of, "members": objects.members_of, "cached": objects.cached_of,
    "help": lambda *a: _script_help(*a), "save": objects.save,
    "info": lambda x: _script_help(x, True), "names": lambda pat="*": _ref().names(pat),
    "search": lambda q, n=10: [f"{k}: {v}" for k, v in _ref().search(q, n)],
    "options": lambda x: _ref().options(_builtin_name(x) or x), "guide": lambda g=None: _ref().guide(g),
    "explain": lambda code: _ref().explain(code),
}


_REAL_OF_REAL = {"exp", "sin", "cos", "tan", "sinh", "cosh", "tanh", "atan", "asinh", "sec", "csc", "cot", "sech",
                 "csch", "coth"}


def _real_safe(e) -> bool:
    """e is real when its symbols are (the scripts' convention): built from numbers without I,
    symbols, pi and E, integer powers and exp, sin, cos, ... of such; calls of other functions and
    roots are not decided (they may be complex for real arguments)."""
    if e.is_number():
        return "I" not in str(e)
    if e.kind == "symbol":
        return True
    if e.kind in ("add", "mul"):
        return all(_real_safe(a) for a in e.args)
    if e.kind == "pow":
        ex = e.args[1]
        return ex.is_number() and "/" not in str(ex) and "I" not in str(ex) and _real_safe(e.args[0])
    if e.kind == "call":
        return e.name in _REAL_OF_REAL and all(_real_safe(a) for a in e.args)
    return str(e) in ("pi", "E")


def _re_im_parts(x):
    """(re, im) when every term splits into a Gaussian number times a real factor, else None."""
    e = api.expand(_num(x))
    if "exp" in calculus._names(e) and calculus._has_I(e):
        e = api.expand(_complex_exp_split(e))      # exp(a + I b) = exp(a) (cos b + I sin b)
    terms = e.args if e.kind == "add" else [e]
    for t in terms:
        rest = [f for f in (t.args if t.kind == "mul" else [t]) if not f.is_number()]
        if not all(_real_safe(f) for f in rest):
            return None
    return calculus._re_im(e)


def _complex_exp_split(e):
    """exp(a + I b) with a, b real (by _real_safe) rewritten as exp(a) (cos b + I sin b); other
    nodes unchanged."""
    def visit(n, new):
        n = calculus.rebuild_node(n, new)
        if n.kind == "call" and n.name == "exp" and "I" in str(n.args[0]):
            arg = api.expand(n.args[0])
            terms = arg.args if arg.kind == "add" else [arg]
            if all(_real_safe(f) for t in terms for f in (t.args if t.kind == "mul" else [t]) if not f.is_number()):
                re_, im = calculus._re_im(arg)
                return api.exp(re_) * (api.cos(im) + api.I * api.sin(im))
        return n
    return calculus._walk(e, visit, {})


def _re_im_part(x, k):
    parts = _re_im_parts(x)
    if parts is None:       # undecided: stays re(x) / im(x) (numerical once x is numeric)
        return (api.re if k == 0 else api.im)(_num(x))
    return parts[k]


def _abs(x):
    """|x|: a real number by its sign, otherwise the typed abs (exact on Gaussian numbers and on
    positive or negative symbols, else unevaluated)."""
    x = _num(x)
    if isinstance(x, Expr) and x.kind != "number" and not api.free_symbols(x) and not calculus._has_I(x):
        try:
            return x if _compare_numbers(x, 0) >= 0 else -x
        except Exception:      # noqa: BLE001 - undecided: keep abs(x)
            pass
    return api.modulus(x)


def _conj(x):
    parts = _re_im_parts(x)
    if parts is None:
        return api.conjugate(_num(x))
    re_, im = parts
    return re_ - api.I * im


def _head_q(e, h):
    """Mathematica head tests for patterns x_Integer, x_Symbol, x_List, ..."""
    h = h if isinstance(h, str) else _show(h)
    if h == "List":
        return isinstance(e, list)
    if isinstance(e, int) and not isinstance(e, bool):
        return h in ("Integer",)
    if not isinstance(e, Expr):
        return False
    if h == "Integer":
        return e.is_number() and "/" not in str(e) and "I" not in str(e)
    if h == "Rational":
        return e.is_number() and "/" in str(e) and "I" not in str(e)
    if h == "Complex":
        return e.is_number() and "I" in str(e)
    if h == "Symbol":
        return e.kind == "symbol"
    if h in ("Plus", "Times", "Power"):
        return e.kind == {"Plus": "add", "Times": "mul", "Power": "pow"}[h]
    return e.kind == "call" and e.name == h


def _perm_sign(p):
    """Sign of a sequence of distinct integers as a permutation of its sorted values; 0 with a repeat."""
    if len(set(p)) != len(p):
        return 0
    sign, p = 1, list(p)
    for i in range(len(p)):
        for j in range(i + 1, len(p)):
            if p[i] > p[j]:
                sign = -sign
    return sign


def _partial(e, node):
    """d e / d node for any subexpression (a derivative such as diff[s](t(s)), or a symbol)."""
    if isinstance(e, list):
        return [_partial(x, node) for x in e]
    s = api.symbol("wsPartial")
    return api.substitute(api.diff(api.replace(_num(e), node, s), s), {s: node})


def _numeric(e, digits):
    """A certified numerical enclosure (a ball) of an exact expression."""
    return api.evaluate(_num(e), backend="arb", digits=_int(digits))


def _comm(a, b):
    """[a, b]: algebra elements and operators commute out; plain expressions stay symbolic
    (comm(L1, L2)), so relations for algebra(...) can be generated."""
    if isinstance(a, (Operator, NCElement)) or isinstance(b, (Operator, NCElement)):
        return a * b - b * a
    return api.function("comm", 2)(_num(a), _num(b))


def _anticomm(a, b):
    if isinstance(a, (Operator, NCElement)) or isinstance(b, (Operator, NCElement)):
        return a * b + b * a
    return api.function("anticomm", 2)(_num(a), _num(b))


def _op(f):
    if isinstance(f, Operator):
        return f
    if isinstance(f, UserFunction) or (isinstance(f, Expr) and f.kind == "symbol"):
        it = _CURRENT
        return Operator(lambda v: it.apply(f, [v]), "op")
    if callable(f):
        return Operator(f, getattr(f, "__name__", "op"))
    raise ScriptError("op takes a function f |-> ...")


def _solve_for(eq, u):
    """The solution for u: one value, or a list of values when there are several."""
    sols = _solve(eq, u)
    vals = [r[1] for sol in sols for r in sol if r[0] == u]
    if not vals:
        raise ScriptError("solveFor: no solution")
    return vals[0] if len(vals) == 1 else vals


def _coefficient(e, x, n=None):
    return api.coeff(_num(e), x, None if n is None else _int(n))


def _power_recurrence(eq, f):
    return {api.number(k): v for k, v in calculus.power_recurrence(eq, f).items()}


def _at_key(d, k):
    return d[_num(k)]


def _length(v):
    return api.number(len(v))


def _map(f, xs):
    """map(f, list) and, as Mathematica's Map, map(f, a + b) = f(a) + f(b); an atom is unchanged."""
    if isinstance(xs, Expr):
        if not xs.args or xs.kind in ("number", "symbol"):
            return xs
        from .calculus import rebuild_node
        return rebuild_node(xs, [_num(_call(f, x)) for x in xs.args])
    return [_call(f, x) for x in xs]


def _dot_many(ms):
    if all(isinstance(m, (list, matrices.SparseArray, matrices.PackedMatrix)) for m in ms):
        out = ms[0]
        for m in ms[1:]:
            out = matrices.matrix_dot(out, m)
        return out
    if not all(isinstance(m, list) for m in ms):
        return api.function("dot", len(ms))(*[_num(m) for m in ms]) if all(isinstance(m, (Expr, int)) for m in ms) \
            else _scalar_dot(ms)
    out = ms[0]
    for m in ms[1:]:
        out = _dot(out, m)
    return out


def _scalar_dot(ms):
    """dot with scalars among lists: scalars multiply."""
    out = ms[0]
    for m in ms[1:]:
        out = _dot(out, m) if isinstance(out, list) and isinstance(m, list) else _broadcast("*", out, m)
    return out


def _dot(a, b):
    """Matrix-matrix, matrix-vector or vector-vector product of nested lists."""
    a_mat = bool(a) and isinstance(a[0], list)
    b_mat = bool(b) and isinstance(b[0], list)
    if a_mat and b_mat:
        return [[simplify_full(api.add(*[_num(a[i][k]) * _num(b[k][j]) for k in range(len(b))]))
                 for j in range(len(b[0]))] for i in range(len(a))]
    if a_mat:
        return [simplify_full(api.add(*[_num(a[i][k]) * _num(b[k]) for k in range(len(b))])) for i in range(len(a))]
    if b_mat:
        return [simplify_full(api.add(*[_num(a[k]) * _num(b[k][j]) for k in range(len(a))])) for j in range(len(b[0]))]
    return simplify_full(api.add(*[_num(x) * _num(y) for x, y in zip(a, b)]))


def _metric(g, coords):
    return geometry.Metric(g, coords)


def _rows(m):
    """The matrix of m: a list of rows as is, the components of a metric."""
    return m.g if isinstance(m, geometry.Metric) else m


def _exact_inverse(m):
    m = _rows(m)
    a = matrices._array(m)
    if all(matrices._field(v) for v in a.entries.values()):
        return matrices.matrix_inverse(m)
    return geometry.inverse(a.normal())


def _exact_det(m):
    if isinstance(m, geometry.Metric):
        return m.det()
    a = matrices._array(m)
    if all(matrices._field(v) for v in a.entries.values()):
        return matrices.matrix_det(m)
    return geometry._det(a.normal())


def _matrix(*rows):
    """matrix(row1, row2, ...) or matrix({row1, row2, ...})."""
    if len(rows) == 1 and isinstance(rows[0], list) and rows[0] and all(isinstance(r, list) for r in rows[0]):
        rows = rows[0]
    return geometry.matrix(*rows)


def _change_coordinates(obj, rules, new=None):
    """changeCoordinates(g, {x -> r cos(t), y -> r sin(t)}, {r, t}): a metric in new coordinates;
    for an expression, the substitution (simplified)."""
    rs = [rules] if isinstance(rules, Rule) else list(_seq(rules))
    pairs = [(r[0], r[1]) for r in rs]
    if isinstance(obj, geometry.Metric):
        if new is None:
            raise ScriptError("changeCoordinates(g, rules, newCoordinates)")
        return obj.change_coordinates(pairs, _seq(new))
    return _deep(lambda e: simplify_full(api.substitute(_num(e), dict(pairs))), obj)


def _taylor_coefficient(e, x, a, n):
    return api.series(_num(e), x, _num(a), _int(n)).coefficient(_int(n))


def _normal(s):
    if isinstance(s, list):
        return [_normal(v) for v in s]
    return matrices.normal(s)


def _hg():
    """The hypergeometric engine (imported on first use)."""
    import wolfsymb.hypergeom as hg
    return hg


def _hg_ball(cball, digits):
    from wolfsymb.hypergeom.planner import cball_to_ball
    return cball_to_ball(cball, digits)


def _hg_matrix(M, digits):
    return [[_hg_ball(M[i, j], digits) for j in range(M.cols)] for i in range(M.rows)]


def _hg_viz():
    from wolfsymb.viz import hypergeometric as hv
    return hv


def _hg_path(path):
    return None if path is None else _hg().ContinuationPath([_num(p) for p in _seq(path)])


def _hg_around(around):
    if around is None or isinstance(around, str):
        return around
    return _num(around)


def _hg_xy(rng):
    """hyperPlot(F, {x1, x2}, {y1, y2}): the rectangle."""
    out = {}
    for key, r in zip(("x", "y"), rng):
        lo, hi = _seq(r)
        out[key] = (_cplx(lo).real, _cplx(hi).real)
    return out


def _cplx(v) -> complex:
    from wolfsymb.hypergeom.continuation import qqi
    q = qqi(_num(v))
    if q is not None:
        return complex(q)
    b = api.evaluate(_num(v), backend="arb", digits=17)
    return complex(float(b.real), float(b.imag) if b.imag not in ("", "0") else 0.0)


def _hg_fast(e, zs=None):
    """hyperFast(F) at its numeric argument, hyperFast(F, {z1, z2, ...}) at the points (FP64 values, the error
    estimates in the FastResult; Arb where the estimate is too large)."""
    from wolfsymb.hypergeom.fast import hyper_fast_eval
    if zs is None:
        r = hyper_fast_eval(_num(e))
        import numpy as np
        v = complex(np.asarray(r.values).reshape(-1)[0])
        return v.real if v.imag == 0 else v
    if not isinstance(zs, list):            # one point (lists may arrive threaded, point by point)
        r = hyper_fast_eval(_num(e), [_cplx(zs)])
        import numpy as np
        v = complex(np.asarray(r.values).reshape(-1)[0])
        return v.real if v.imag == 0 else v
    vals = [_cplx(z) for z in _seq(zs)]
    r = hyper_fast_eval(_num(e), vals)
    import numpy as np
    return [(complex(v).real if complex(v).imag == 0 else complex(v)) for v in np.asarray(r.values).reshape(-1)]


def _rules_dict(rules):
    items = [rules] if isinstance(rules, Rule) else list(_seq(rules))
    return {r[0]: _num(r[1]) for r in items}


def _tensor_head(name, slots, symmetry=None):
    return tensor.tensor_head(name, slots, symmetry)


def _space(name, dim=None):
    return tensor.index_space(name, dim)


BUILTINS = {
    "abort": api.abort,
    "slider": _viz_slider, "gridPlot": _viz_compose("grid"), "overlayPlot": _viz_compose("overlay"),
    "expressionGraph": _viz_diagram("expression"), "tensorNetwork": _viz_diagram("tensor"),
    "listPlot": _viz_list_plot, "savePlot": _save_plot, "publishPlot": _publish_plot,
    **{k: v for k, v in LIBRARY.items() if v is not None},
    # elementary functions
    "sin": api.sin, "cos": api.cos, "tan": api.tan, "exp": api.exp, "log": api.log, "sqrt": api.sqrt,
    "sinh": api.sinh, "cosh": api.cosh, "tanh": api.tanh, "asin": api.asin, "acos": api.acos, "atan": api.atan,
    "asinh": api.asinh, "acosh": api.acosh, "atanh": api.atanh, "hpl": api.hpl, "mpl": api.mpl,
    "sec": api.sec, "csc": api.csc, "cot": api.cot, "sech": api.sech, "csch": api.csch, "coth": api.coth,
    "arg": _numeric_aware(lambda z: api.arg(_num(z))), "atan2": lambda y, x: api.atan2(_num(y), _num(x)),
    "gamma": api.gamma, "zeta": api.zeta,
    **{name: (lambda f: lambda *a: f(*[_num(v) for v in a]))(getattr(api, name))
       for name in ("erf", "erfc", "besselJ", "besselY", "besselI", "besselK", "airyAi", "airyBi", "airyAiPrime",
                    "airyBiPrime", "ellipticK", "ellipticE", "expIntegralEi", "expIntegralE", "ellipticF",
                    "ellipticPi", "carlsonRF", "carlsonRD", "carlsonRJ", "carlsonRC", "carlsonRG", "jacobiSN",
                    "jacobiCN", "jacobiDN", "jacobiAmplitude", "weierstrassP", "weierstrassPPrime",
                    "weierstrassZeta", "weierstrassSigma", "sinIntegral", "cosIntegral", "sinhIntegral",
                    "coshIntegral", "logIntegral", "erfi", "fresnelS", "fresnelC", "polyLog",
                    "hypergeometric0F1", "hypergeometric0F1Regularized", "hypergeometric1F1",
                    "hypergeometric1F1Regularized", "hypergeometricU", "hypergeometric2F1",
                    "hypergeometric2F1Regularized", "appellF1", "appellF2", "appellF3", "appellF4")},
    **{name: (lambda f: lambda *a: f(*[_num(v) for v in a]))(getattr(api, name)) for name in ("legendreP", "legendreQ")},
    "hypergeometricPFQ": lambda a, b, z: api.hypergeometricPFQ([_num(v) for v in a], [_num(v) for v in b], _num(z)),
    "hypergeometricPFQRegularized": lambda a, b, z: api.hypergeometricPFQRegularized(
        [_num(v) for v in a], [_num(v) for v in b], _num(z)),
    # the hypergeometric engine (wolfsymb.hypergeom, HG-01..HG-03)
    "hyper": lambda a, b, z, regularized=False: __import__("wolfsymb.hypergeom", fromlist=["hyper"]).hyper(
        [_num(v) for v in a], [_num(v) for v in b], _num(z), regularized=bool(regularized)),
    "hyperSimplify": lambda e, *a: __import__("wolfsymb.hypergeom", fromlist=["hyper_simplify"]).hyper_simplify(_num(e), *a),
    "hyperEval": lambda e, digits=30: __import__("wolfsymb.hypergeom", fromlist=["hyper_eval"]).hyper_eval(
        _num(e), digits=int(digits)).value,
    "hypergeometricPFQDerivative": lambda mu, nu, a, b, z: _hg().pfq_derivative_node(
        [_int(m) for m in _seq(mu)], [_int(n) for n in _seq(nu)], [_num(v) for v in _seq(a)],
        [_num(v) for v in _seq(b)], _num(z)),
    "hyperPlan": lambda e, digits=30, method="auto": _hg().hyper_plan(_num(e), digits=int(digits),
                                                                       method=str(method)).explain(),
    "hyperGerm": lambda e, at=None, digits=30: _hg_ball(_hg().hyper_germ(
        _num(e), at=None if at is None else _num(at), digits=int(digits)).value, int(digits)),
    "hyperContinue": lambda e, path, digits=30: _hg_ball(_hg().hyper_continue(
        _num(e), _hg().ContinuationPath([_num(p) for p in _seq(path)]), digits=int(digits)).value, int(digits)),
    "hyperMonodromy": lambda e, around=1, digits=30: _hg_matrix(_hg().hyper_monodromy(
        _num(e), around=around if isinstance(around, str) else _num(around), digits=int(digits)).matrix, int(digits)),
    "hyperAsymptotic": lambda e, x, limit="infinity", terms=8: _hg().hyper_asymptotic(
        _num(e), x, limit=limit if isinstance(limit, str) else _num(limit), terms=_int(terms)).formal_series,
    "hyperEpsilonExpand": lambda e, eps, order=2: _hg().hyper_epsilon_expand(_num(e), eps, _int(order)).series(),
    "hyperParameterLimit": lambda e, rules: _hg().hyper_parameter_limit(_num(e), _rules_dict(rules)).value,
    "hyperPoles": lambda e, wrt: repr(_hg().hyper_poles(_num(e), wrt)),
    "hyperLaurent": lambda e, parameter, around, order=2: _hg().hyper_laurent(
        _num(e), parameter, _num(around), _int(order)).truncate(),
    "contiguousRelation": lambda e: _hg().contiguous_relation(_num(e)).expr(),
    "hyperShiftReduce": lambda e, shift: _hg().hyper_shift_reduce(_num(e), tuple(_int(k) for k in _seq(shift))).expr(),
    "annihilator": lambda e: _hg().annihilator(_num(e)).to_expr(),
    # HG6: the fast FP64 path and the visual analysis of germs (wolfsymb.hypergeom.fast, wolfsymb.viz.hypergeometric)
    "hyperFast": lambda e, zs=None: _hg_fast(e, zs),
    "hyperPlot": lambda e, *rng: _hg_viz().hyper_complex_plot(_num(e), **_hg_xy(rng)),
    "hyperPlane": lambda e, path=None: _hg_viz().hyper_plane(_num(e), _hg_path(path)),
    "hyperPathPlot": lambda e, path=None: list(_hg_viz().hyper_path_values(_hg_viz().hyper_path(_num(e),
                                                                                               _hg_path(path)))),
    "hyperSheets": lambda e, around=None: _hg_viz().hyper_sheets(_num(e), around=_hg_around(around)),
    "hyperMonodromyPlot": lambda e, around=None: _hg_viz().hyper_monodromy_figure(_num(e), around=_hg_around(around)),
    "hyperRiemann": lambda e, around=None: _hg_viz().hyper_riemann(_num(e), around=_hg_around(around)),
    "hyperExplorer": lambda e, path=None: _hg_viz().hyper_explorer(_num(e), _hg_path(path)),
    "appellF1Slice": lambda a, b1, b2, c, y0=None: _hg_viz().appell_f1_slice(
        *[_cplx(v) if _cplx(v).imag else _cplx(v).real for v in (a, b1, b2, c)],
        **({} if y0 is None else {"y0": _cplx(y0).real})),
    "rootSum": lambda p, form, t: __import__("wolfsymb.rootsum", fromlist=["root_sum"]).root_sum(_num(p), _num(form), t),
    # algebra
    "expand": lambda e, *a: _deep(lambda x: api.expand(x, *a), e), "together": lambda e, *a: _deep(lambda x: api.together(x, *a), e), "cancel": lambda e, *a: _deep(lambda x: api.cancel(x, *a), e),
    "factor": lambda e, *a: _factor_call(e, a), "apart": lambda e, x=None: api.apart(_num(e), x) if x is not None else api.apart(_num(e)),
    "simplify": lambda e: _deep(api.simplify, e),
    "fullSimplify": lambda e: _deep(__import__("wolfsymb.simpsearch", fromlist=["full_simplify"]).full_simplify, e),
    "mmaRe": lambda e: _deep(api.re, e), "mmaIm": lambda e: _deep(api.im, e),
    "mmaConjugate": lambda e: _deep(api.conjugate, e),
    "numerator": _builtin("numerator"), "denominator": _builtin("denominator"),
    "coefficient": _coefficient,
    "groebnerBasis": lambda ps, xs, order="degrevlex": _groebner_basis()(
        [_num(calculus._as_zero_form(p)) if isinstance(p, Equation) else _num(p) for p in _seq(ps)],
        [_num(v) for v in _seq(xs)], order=order),
    "eliminate": _eliminate, "eigenvalues": lambda m: _eigenvalues(_rows(m)),
    "linearSolve": matrices.linear_solve, "matrixRank": matrices.matrix_rank,
    "rowReduce": matrices.row_reduce, "nullSpace": matrices.null_space,
    "coefficientArrays": matrices.coefficient_arrays, "sparseArray": matrices.script_sparse,
    "packedMatrix": matrices.packed_matrix,
    "matrixPower": matrices.matrix_power, "latticeReduce": matrices.lattice_reduce,
    **__import__("wolfsymb.numbertheory", fromlist=["SCRIPT_FUNCTIONS"]).SCRIPT_FUNCTIONS,   # C8 number theory
    **__import__("wolfsymb.rsolve", fromlist=["SCRIPT_FUNCTIONS"]).SCRIPT_FUNCTIONS,   # C7 rsolve, generatingFunction
    **__import__("wolfsymb.linsys", fromlist=["SCRIPT_FUNCTIONS"]).SCRIPT_FUNCTIONS,   # C7b jordanForm
    **__import__("wolfsymb.transforms", fromlist=["SCRIPT_FUNCTIONS"]).SCRIPT_FUNCTIONS,   # C7 integral transforms
    **__import__("wolfsymb.transsolve", fromlist=["SCRIPT_FUNCTIONS"]).SCRIPT_FUNCTIONS,   # C5a productLog
    **__import__("wolfsymb.algebraic", fromlist=["SCRIPT_FUNCTIONS"]).SCRIPT_FUNCTIONS,   # C1a root, roots, minimalPolynomial, rootReduce
    **__import__("wolfsymb.denest", fromlist=["SCRIPT_FUNCTIONS"]).SCRIPT_FUNCTIONS,   # denest, rationalizeDenominator
    **__import__("wolfsymb.toradicals", fromlist=["SCRIPT_FUNCTIONS"]).SCRIPT_FUNCTIONS,   # toRadicals (C1b)
    **__import__("wolfsymb.galois", fromlist=["SCRIPT_FUNCTIONS"]).SCRIPT_FUNCTIONS,   # galoisGroup, transitiveGroup (C1b)
    **__import__("wolfsymb.cad", fromlist=["SCRIPT_FUNCTIONS"]).SCRIPT_FUNCTIONS,   # cylindricalDecomposition, resolve, solveAlways (C5b)
    **__import__("wolfsymb.dataio.script", fromlist=["SCRIPT_FUNCTIONS"]).SCRIPT_FUNCTIONS,   # readData, writeData, ... (IO1)
    **__import__("wolfsymb.dirac", fromlist=["SCRIPT_FUNCTIONS"]).SCRIPT_FUNCTIONS,   # gammaTrace (flagship F2)
    **__import__("wolfsymb.manybody", fromlist=["SCRIPT_FUNCTIONS"]).SCRIPT_FUNCTIONS,   # ccEquations (flagship F4)
    **__import__("wolfsymb.guardrails", fromlist=["SCRIPT_FUNCTIONS"]).SCRIPT_FUNCTIONS,   # checkSteps (track C5)
    **__import__("wolfsymb.gammasimp", fromlist=["SCRIPT_FUNCTIONS"]).SCRIPT_FUNCTIONS,   # gammaSimplify
    **__import__("wolfsymb.modsimp", fromlist=["SCRIPT_FUNCTIONS"]).SCRIPT_FUNCTIONS,   # simplifyModulo
    **__import__("wolfsymb.numberfield", fromlist=["SCRIPT_FUNCTIONS"]).SCRIPT_FUNCTIONS,   # numberField, primitiveElement, splittingField
    **__import__("wolfsymb.zerotest", fromlist=["SCRIPT_FUNCTIONS"]).SCRIPT_FUNCTIONS,   # isZero, equivalent
    **__import__("wolfsymb.powsimp", fromlist=["SCRIPT_FUNCTIONS"]).SCRIPT_FUNCTIONS,   # powerSimplify
    "residue": _residue, "nsolve": lambda eqs, xs: [[Rule((r[0], _numeric_or_symbolic(r[1]))) for r in sol] for sol in _solve(eqs, xs)],
    "solve": _solve, "solveFor": _solve_for, "lhs": _lhs, "rhs": _rhs, "zeroForm": lambda eq: calculus._as_zero_form(eq),
    # calculus
    "dsolve": lambda eq, f, *conds: calculus.dsolve(eq, f, *conds),
    "frobenius": lambda eq, f, n=6: calculus.frobenius(eq, f, _int(n)),
    "epsilon": lambda *idx: api.number(_perm_sign([_int(i) for i in idx])), "eulerLagrange": lambda L, *fs: calculus.euler_lagrange(
        L, fs[0] if len(fs) == 1 else list(fs)),
    "powerRecurrence": _power_recurrence, "limit": lambda e, x, a, d="both": api.limit(_num(e), x, a, d),
    "taylorCoefficient": _taylor_coefficient, "normal": _normal,
    "powerExpand": lambda e: _deep(calculus.power_expand, e),
    "partial": lambda e, node: _partial(e, node),
    "headQ": lambda e, h: _head_q(e, h),
    "factorial": _factorial,
    # trigonometry
    "trigReduce": lambda e: trig.trig_reduce(_num(e)), "trigExpand": lambda e: trig.trig_expand(_num(e)),
    "trigFactor": lambda e: trig.trig_factor(_num(e)),
    "trigSimplify": lambda e: trig.trig_simplify(_num(e)), "trigToExp": lambda e: trig.trig_to_exp(_num(e)),
    "expToTrig": lambda e: trig.exp_to_trig(_num(e)),
    "specialValues": lambda e: __import__("wolfsymb.specialvalues", fromlist=["special_values"]).special_values(_num(e)),
    # metrics in components
    "metric": _metric, "diag": geometry.diag, "matrix": _matrix, "inverse": _exact_inverse,
    "det": _exact_det,
    "christoffel": lambda g: g.christoffel(), "riemann": lambda g: g.riemann(), "ricci": lambda g: g.ricci(),
    "ricciScalar": lambda g: g.ricci_scalar(), "einstein": lambda g: g.einstein(),
    "kretschmann": lambda g: g.kretschmann(), "laplacian": lambda g, f: g.laplacian(f),
    "sqrtDet": lambda g: g.sqrt_det(), "geodesics": lambda g, curve: g.geodesic_equations(curve),
    "components": lambda g: g.g,
    "lower": lambda g, T, *slots: g.lower_index(T, [_int(k) for k in slots] or None),
    "raise": lambda g, T, *slots: g.raise_index(T, [_int(k) for k in slots] or None),
    "mixed": lambda g, T: g.mixed(T),
    "changeCoordinates": lambda obj, rules, new=None: _change_coordinates(obj, rules, new),
    # noncommutative algebra
    "comm": _comm, "anticomm": _anticomm, "op": _op,
    "apply": lambda A, f: A(f) if not isinstance(A, UserFunction) else _CURRENT.apply(A, [f]),
    # indexed tensors
    "indexSpace": _space, "tensorHead": _tensor_head,
    "symmetric": lambda n, slots=None: tensor.symmetric(_int(n), None if slots is None else [_int(k) for k in slots]),
    "antisymmetric": lambda n, slots=None: tensor.antisymmetric(_int(n), None if slots is None else [_int(k) for k in slots]),
    "riemannSymmetry": tensor.riemann_symmetry,
    "riemannTensor": lambda L, name="R": tensor.riemann_tensor(L, name),
    "nabla": tensor.covariant_derivative, "covariantDerivative": tensor.covariant_derivative,
    "tensorReduce": lambda e: tensor.tensor_reduce(e), "canonicalize": tensor.canonicalize_indices,
    "metricTensor": lambda L: L.g if isinstance(L, geometry.Metric) else L.metric, "delta": lambda *a: _delta(*a),
    "leviCivita": lambda L, s: tensor.levi_civita(L, _int(s)),
    "tensorBasis": lambda heads, **kw: tensor.tensor_basis(heads),
    # matrices (lists of rows)
    "dot": lambda *ms: _dot_many(ms), "transpose": lambda m: matrices.matrix_transpose(m) if isinstance(m, matrices.SparseArray) else [list(r) for r in zip(*_rows(m))],
    "trace": lambda m: api.add(*[_rows(m)[i][i] for i in range(len(_rows(m)))]) if _rows(m) else api.number(0),
    "identity": lambda n: geometry.diag(*([1] * _int(n))),
    # lists
    "part": lambda v, *idx: _part(v, idx),
    "map": lambda f, xs: _map(f, xs), "get": _at_key, "first": lambda v: _nonempty(v, "first")[0],
    "last": lambda v: _nonempty(v, "last")[-1], "flatten": lambda v, n=None: _flatten(v, n),
}
from .polytools import SCRIPT_VARIABLE_POSITIONS as _POLYTOOLS_VARS, script_builtins as _polytools_script   # core plan C2
# The reciprocal inverse functions (maintenance queue: ArcCoth, ArcSec, ArcCsc, ArcSech, ArcCsch), as Mathematica
# defines them on the principal branches: ArcSec[z] = ArcCos[1/z] and so on; written in those forms they
# differentiate, integrate and simplify with the existing machinery (ArcCot is read as atan(1/z) the same way).
def _recip(f):
    return lambda z: f(api.number(1) / _num(z))


_RECIPROCAL_INVERSES = {
    "acoth": _recip(api.atanh), "asec": _recip(api.acos), "acsc": _recip(api.asin), "asech": _recip(api.acosh),
    "acsch": _recip(api.asinh), "acot": _recip(api.atan),
}
BUILTINS.update(_RECIPROCAL_INVERSES)
# Mathematica's names, met as undefined heads in converted input (not built-ins: the converter renames notebook
# names that collide with built-ins)
_MMA_LOWERED = {"ArcCoth": "acoth", "ArcSec": "asec", "ArcCsc": "acsc", "ArcSech": "asech", "ArcCsch": "acsch"}
BUILTINS.update(_polytools_script())
_VARIABLE_POSITIONS.update(_POLYTOOLS_VARS)
from .rewrite import script_builtins as _rewrite_script   # core plan C9
LIBRARY.update(_rewrite_script())   # library functions take their lists whole (no listable threading)
BUILTINS.update(_rewrite_script())

from .physics_special import SCRIPT_FUNCTIONS as _PHYSICS_SPECIAL
BUILTINS.update(_PHYSICS_SPECIAL)
from .numerics.script import SCRIPT_FUNCTIONS as _NUMERIC_WORKFLOWS
BUILTINS.update(_NUMERIC_WORKFLOWS)
from .numerics.spectral_script import SCRIPT_FUNCTIONS as _NUMERIC_SPECTRA
BUILTINS.update(_NUMERIC_SPECTRA)
from .live.script_api import SCRIPT_FUNCTIONS as _LIVE_OUTPUT
BUILTINS.update(_LIVE_OUTPUT)
_NOT_LISTABLE.update(_LIVE_OUTPUT)
from .numerics.ode_script import SCRIPT_FUNCTIONS as _NUMERIC_ODES
BUILTINS.update(_NUMERIC_ODES)
from .numerics.quadrature_script import SCRIPT_FUNCTIONS as _NUMERIC_QUADRATURE
BUILTINS.update(_NUMERIC_QUADRATURE)
from .constraints_script import SPECIAL_FUNCTIONS as _CONSTRAINT_SPECIAL, SCRIPT_FUNCTIONS as _CONSTRAINT_FUNCTIONS
SPECIAL.update(_CONSTRAINT_SPECIAL)
BUILTINS.update(_CONSTRAINT_FUNCTIONS)
_NOT_LISTABLE.update(_CONSTRAINT_FUNCTIONS)
_VARIABLE_POSITIONS['multistartMinimum'] = (1,)
from .numerics.quadrature_script import held_nintegrate
SPECIAL["nintegrate"]=held_nintegrate
_NOT_LISTABLE.update(_NUMERIC_QUADRATURE)
_NOT_LISTABLE.update(_NUMERIC_ODES)
_NOT_LISTABLE.update(_NUMERIC_SPECTRA)
_NOT_LISTABLE.update(_NUMERIC_WORKFLOWS)
_VARIABLE_POSITIONS.update({'findRoot': (1,), 'findRootReport': (1,), 'bracketRoot': (1,), 'numericFunction': (1,)})

CONSTANTS = {"I": lambda: api.I, "pi": lambda: api.pi, "inf": lambda: api.oo, "EulerGamma": lambda: api.EulerGamma,
             "Catalan": lambda: api.Catalan,
             "All": lambda: api.symbol("All"),
             "oo": lambda: api.oo, "true": lambda: True, "false": lambda: False}

_CURRENT = None


# ---------------------------------------------------------------- error payloads (plan H3)

def _source_position(lines, start: int, column: int):
    """(line, column) in the source of a 1-based column of the statement starting at line `start`:
    statements join their lines with single spaces after stripping them (_statements)."""
    pos, line = column - 1, start
    while line <= len(lines):
        raw = lines[line - 1].split("#", 1)[0] if '"' not in lines[line - 1] else lines[line - 1]
        piece = raw.strip()
        if not piece:
            line += 1
            continue
        if pos <= len(piece):
            return line, len(raw) - len(raw.lstrip()) + pos + 1
        pos -= len(piece) + 1
        line += 1
    return start, column


def _parse_offset(text: str):
    import re
    m = re.search(r"at offset (\d+)", text)
    return int(m.group(1)) if m else None


def _located(ex, name: str, lineno: int, stmt: str) -> ScriptError:
    """ex as a ScriptError with where (file, line, column, statement), a caret line under the column,
    did-you-mean and hint lines; the code of a WolfSymb error is kept, other exceptions are E_PYTHON."""
    from .errors import WolfSymbError
    if isinstance(ex, ScriptError) and ex.where.get("line") is not None:
        return ex                                   # already located (a nested run, a module)
    msg = str(ex.args[0]) if isinstance(ex, ScriptError) and ex.args else (
        f"{type(ex).__name__}: {ex.args[0] if isinstance(ex, WolfSymbError) and ex.args else ex}")
    code = getattr(ex, "code", None) if isinstance(ex, WolfSymbError) else "E_PYTHON"
    where = dict(getattr(ex, "where", None) or {})
    hint = getattr(ex, "hint", None)
    near = list(getattr(ex, "did_you_mean", None) or [])
    if code == "E_ARITY" and not where.get("function"):
        import re
        named = re.search(r"'(\w+)' takes", msg)          # a head's arity error from the core names the head
        if named:
            where["function"] = named.group(1)
    if hint is None and code in ("E_ARITY", "E_USAGE") and where.get("function"):
        from .diagnostics import usage_hint
        forms = usage_hint(where["function"])
        hint = f"forms: {forms}" if forms else None
    column = where.get("column")
    if column is None:
        target = where.get("function")
        if target:
            i = stmt.find(target + "(")
            column = i + 1 if i >= 0 else None
    where.update({"file": name, "line": lineno, "column": column, "statement": stmt})
    text = f"{name}:{lineno}: {msg}\n  in: {stmt}"
    if column is not None and "\n" not in stmt[:column]:
        text += "\n" + " " * (5 + column) + "^"
    if near:
        text += f"\n  did you mean {' or '.join(near)}?"
    if hint:
        text += f"\n  hint: {hint}"
    cls = UnknownFunctionError if code == "E_UNKNOWN_FUNCTION" else ScriptError
    out = cls(msg, code=code, where=where, hint=hint, did_you_mean=near, data=dict(getattr(ex, "data", None) or {}))
    out.display = text
    return out


# Python constructors that scripts express differently (hints for E_UNKNOWN_FUNCTION).
_PYTHON_ONLY = {
    "function": "in scripts an undefined name is already a symbolic function: write f(x); define one with "
                "f(x) := ... (patterns: f(?x) := ...)",
    "symbol": "in scripts every undefined name is a symbol: write x directly",
    "symbols": "in scripts every undefined name is a symbol: write x, y directly",
    "rational": "write the fraction directly: 1/3",
    "number": "write the number directly",
}


def _close_builtin(name: str) -> list:
    """The built-in within a letter or two of name, ignoring case (Integrat, integrat -> integrate)."""
    import difflib
    lower = {k.lower(): k for k in list(BUILTINS) + list(SPECIAL) if k[:1].isalpha()}
    hit = difflib.get_close_matches(name.lower(), list(lower), n=1, cutoff=0.85)
    return [lower[hit[0]]] if hit and lower[hit[0]] != name else []


def check_text(text: str, name: str = "<script>") -> list:
    """Diagnostics of a script without running it (wolfsymb check, the VS Code extension): parse errors
    (E_PARSE with line and column) and W_SPELL for undefined names close to built-ins. Each item:
    severity, code, message, line, column, end_column, hint, did_you_mean."""
    import difflib
    from .reference import _aliases
    lines = text.splitlines()
    out, trees = [], []
    for lineno, stmt in _statements(text):
        names, rhs = _destructuring(stmt)
        try:
            src = rhs if names else _index_annotations(stmt)[0]
            trees.append((lineno, stmt, json.loads(_core.facet_convert(src, "surface", "object"))))
        except Exception as ex:   # noqa: BLE001 - every parse failure is a diagnostic
            offset = _parse_offset(str(ex))
            line, col = _source_position(lines, lineno, offset + 1) if offset is not None else (lineno, 1)
            out.append({"severity": "error", "code": "E_PARSE", "message": str(ex), "line": line, "column": col,
                        "end_column": col + 1, "hint": None, "did_you_mean": []})
    defined = set()
    for _, _, t in trees:
        if t.get("head") == ":=":
            lhs = t["args"][0]
            lhs = lhs["args"][0] if lhs.get("head") == "cond" else lhs
            defined.add(lhs.get("value") or lhs.get("head"))
    known = set(BUILTINS) | set(SPECIAL) | defined | set(CONSTANTS)
    aliases = _aliases()
    warned = set()

    def heads(t):
        if isinstance(t, dict) and "head" in t:
            yield t["head"]
            for a in t.get("args", []):
                yield from heads(a)
            for a in (t.get("attrs") or {}).values():
                yield from heads(a)
    for lineno, stmt, t in trees:
        for h in heads(t):
            if h in known or h in warned or not isinstance(h, str) or not h[:1].isalpha():
                continue
            alias = aliases.get(h.lower())
            near = [alias] if alias and alias != h and alias in BUILTINS else (_close_builtin(h) if len(h) >= 5 else [])
            if near:
                warned.add(h)
                i = stmt.find(h + "(")
                line, col = _source_position(lines, lineno, i + 1) if i >= 0 else (lineno, 1)
                out.append({"severity": "warning", "code": "W_SPELL",
                            "message": f"{h} is not defined, so {h}(...) stays a symbolic function; did you mean {near[0]}?",
                            "line": line, "column": col, "end_column": col + len(h), "hint": None, "did_you_mean": near})
    return sorted(out, key=lambda d: (d["line"], d["column"]))


def _statement_record(lineno: int, stmt: str, captured: str, error, seen) -> dict:
    """One JSON line of wolfsymb run --json: the statement, its printed output (without the echo),
    its messages and its error payload."""
    lines = [ln[4:] if ln.startswith("    ") else ln for ln in captured.splitlines()
             if not ln.lstrip().startswith("»")]
    out = {"line": lineno, "statement": stmt, "ok": error is None, "output": "\n".join(lines)}
    if seen:
        out["messages"] = [w.to_dict() for w in seen]
    if error is not None:
        out["error"] = error.to_dict()
    return out


# ---------------------------------------------------------------- entry points

def run_text(text: str, out=None, name: str = "<script>", echo: bool = True, trace: bool = False) -> Interpreter:
    """Runs script text; returns the interpreter (``passed``, ``failed``, ``env``). Unknown
    functions are declared in the default context, as with ``function()``: scripts run in one
    process share those declarations (the command line runs each file in its own process)."""
    return Interpreter(out, echo, trace).run(text, name)


def run_script(path: str, out=None, echo: bool = True) -> Interpreter:
    """Runs a ``.ws`` file."""
    with open(path, encoding="utf-8") as fh:
        return run_text(fh.read(), out, path, echo)


def _latex(v) -> str:
    if isinstance(v, bool):
        return r"\mathrm{true}" if v else r"\mathrm{false}"
    if isinstance(v, Rule):
        return f"{_latex(v[0])} \\to {_latex(v[1])}"
    if isinstance(v, Equation):
        return f"{_latex(v.lhs)} = {_latex(v.rhs)}"
    if isinstance(v, list):
        if v and all(isinstance(r, list) and r and not isinstance(r[0], list) for r in v) and \
                len({len(r) for r in v}) == 1:
            rows = " \\\\ ".join(" & ".join(_latex(x) for x in r) for r in v)
            return r"\begin{pmatrix}" + rows + r"\end{pmatrix}"
        return r"\left(" + r",\; ".join(_latex(x) for x in v) + r"\right)"
    if isinstance(v, (Expr, int)):
        return api.latex(_num(v))
    return r"\texttt{" + str(v).replace("_", r"\_").replace("{", r"\{").replace("}", r"\}") + "}"


def write_markdown(it: Interpreter, path: str, title: str):
    """The run as a document: narration as text, results as display math, checks as a list."""
    lines = [f"# {title}", ""]
    for kind, payload in it.report:
        if kind == "text":
            lines += [payload, ""]
        elif kind == "result":
            src, v = payload
            from .viz import Figure
            if isinstance(v, Figure):
                from pathlib import Path
                folder=Path(path).with_suffix("").with_name(Path(path).stem+"-figures")/f"result-{len(lines)}"
                v.publish(folder)
                rel=folder.relative_to(Path(path).parent)
                lines += [f"`{src}`", "", f"![WolfSymb figure]({rel}/figure.svg)", "", f"[Interactive figure]({rel}/figure.html)", ""]
            else:
                lines += [f"`{src}`", "", "$$", _latex(v), "$$", ""]
        else:
            src, ok, heuristic = payload
            mark = "✓" if ok and not heuristic else ("✓ (simplify search)" if ok else "✗ FAILED")
            lines += [f"- {mark} `{src}`", ""]
    lines += [f"*{it.passed} checks passed" + (f", {len(it.failed)} failed" if it.failed else "") + "*", ""]
    with open(path, "w", encoding="utf-8") as fh:
        fh.write("\n".join(lines))


def help_main(argv) -> int:
    """wolfsymb help NAME [--full] [--json] | help 'PATTERN*' | help --search WORDS [--json]."""
    import json
    from . import reference as R
    as_json = "--json" in argv
    words = [a for a in argv if not a.startswith("--")]
    if "--search" in argv:
        hits = R.search(" ".join(words))
        print(json.dumps([{"name": n, "summary": s} for n, s in hits], ensure_ascii=False) if as_json else
              "\n".join(f"{n:28s} {s}" for n, s in hits) or "nothing found")
        return 0 if hits else 1
    if not words:
        print(help_main.__doc__)
        return 2
    name = words[0]
    if any(c in name for c in "*?"):
        hits = R.names(name)
        if as_json:
            fns = R.help_index()["functions"]
            print(json.dumps([{"name": n, "summary": (R.help_record(n) or {}).get("summary", "")} for n in hits], ensure_ascii=False))
        else:
            print(R.help_text(name))
        return 0 if hits else 1
    r = R.help_record(name)
    if r is None:
        print(R._unknown(name), file=sys.stderr)
        return 1
    print(json.dumps(r, ensure_ascii=False, indent=1) if as_json else R.help_text(name, "--full" in argv))
    return 0


def main(argv=None) -> int:
    """wolfsymb run [--md] [--trace] file.ws ...: --md writes file.md next to each script (a
    document with typeset results), --trace prints the time of every statement."""
    argv = list(sys.argv[1:] if argv is None else argv)
    if argv and argv[0] == "repl":
        from .repl import main as repl_main
        return repl_main(argv[1:])
    if argv and argv[0] == "convert":
        from .convert import main as convert_main
        return convert_main(argv[1:])
    if argv and argv[0] == "help" and len(argv) > 1:
        return help_main(argv[1:])
    if argv and argv[0] == "explain" and len(argv) > 1:
        from .diagnostics import explain_text, ERRORS
        try:
            if "--json" in argv:
                code = next(a for a in argv[1:] if not a.startswith("--"))
                print(json.dumps({"code": code, "text": explain_text(code), **ERRORS.get(code, {})}))
            else:
                print(explain_text(argv[1]))
            return 0
        except KeyError as ex:
            print(ex.args[0], file=sys.stderr)
            return 1
    if argv and argv[0] == "check":
        return check_main(argv[1:])
    if argv and argv[0] == "zeta-tables":
        from .zeta_tables import main as tables_main
        return tables_main(argv[1:])
    if argv and argv[0] == "mathematica-server":
        from .mathematica_bridge import main as bridge_main
        return bridge_main(argv[1:])
    if argv and argv[0] == "monitor":
        from .mathematica_bridge import monitor_main
        return monitor_main(argv[1:])
    if argv and argv[0] == "session":
        from .session_channel import main as session_main
        return session_main(argv[1:])
    if argv and argv[0] == "job":
        from .jobs import main as jobs_main
        return jobs_main(argv[1:])
    if argv and argv[0] == "job-worker":
        from .jobs import run_worker
        return run_worker(argv[1])
    if argv and argv[0] in ("describe-api", "digest", "mcp"):
        from .agent import main as agent_main
        return agent_main(argv)
    if argv and argv[0] == "run":
        argv = argv[1:]
    flags = [a for a in argv if a.startswith("--")]
    paths = [a for a in argv if not a.startswith("--")]
    unknown = set(flags) - {"--md", "--trace", "--help", "--keep-going", "--strict", "--names", "--figures", "--json"}
    if unknown:
        print(f"unknown option {sorted(unknown)[0]}", file=sys.stderr)
        return 2
    if not paths or "--help" in flags or paths[0] in ("-h", "help"):
        print(__doc__)
        print("Options: --figures (publish generated plots beside the script), --md (write a markdown report next to each script), --trace (time per statement),")
        print("  --keep-going (continue past failing statements), --names (table of names and clashes),")
        print("  --json (one JSON record per statement: output, messages, error payload; then a summary)")
        print("wolfsymb check [--json] file.ws: parse errors and likely typos without running the script")
        print("  --strict (name clashes are errors; definitions declare @ uses(...) or @ isolated; or start with # strict)")
        print("Built-in functions:", ", ".join(sorted(set(BUILTINS) | set(SPECIAL) - set("+-*/^"))))
        return 0
    if len(paths) > 1:
        # Function declarations live in the process's default context, so independent scripts
        # run in separate processes.
        import subprocess
        status = 0
        for path in paths:
            sys.stdout.flush()
            code = subprocess.call([sys.executable, "-m", "wolfsymb", *flags, path])
            status = max(status, code)
        return status
    path = paths[0]
    if "--json" in flags:
        return _run_json(path, flags)
    try:
        with open(path, encoding="utf-8") as fh:
            text = fh.read()
        it = Interpreter(trace="--trace" in flags, keep_going="--keep-going" in flags, strict="--strict" in flags)
        it.run(text, path)
        if "--names" in flags:
            print(it.names_report())
    except ScriptError as ex:
        sys.stdout.flush()
        print(f"error: {ex}", file=sys.stderr)
        return 2
    if "--figures" in flags:
        from pathlib import Path
        from .viz.script_api import write_figures
        destination = Path(path).with_suffix("").with_name(Path(path).stem + "-figures")
        print(f"wrote {write_figures(it, destination)}")
    if "--md" in flags:
        import os
        md = os.path.splitext(path)[0] + ".md"
        write_markdown(it, md, os.path.basename(path))
        print(f"wrote {md}")
    summary = f"== {path}: {it.passed} checks passed"
    if it.heuristic:
        summary += f" ({it.heuristic} by the simplify search)"
    status = 0
    if it.failed:
        summary += f", {len(it.failed)} FAILED"
        status = 1
    if it.warnings:
        summary += f", {len(it.warnings)} warnings"
    if it.errors:
        summary += f", {len(it.errors)} statements failed"
        status = max(status, 1)
    print(summary + f" ({it.elapsed:.1f} s)")
    return status


def _run_json(path: str, flags) -> int:
    """wolfsymb run --json: one JSON line per statement, then {"summary": ...}; a failing statement does
    not stop the run (its record has the error payload)."""
    with open(path, encoding="utf-8") as fh:
        text = fh.read()
    it = Interpreter(io.StringIO(), strict="--strict" in flags)
    it.records = []
    it.run(text, path)
    for r in it.records:
        print(json.dumps(r, ensure_ascii=False))
    summary = {"file": path, "statements": len(it.records), "checks_passed": it.passed,
               "checks_failed": len(it.failed), "errors": len(it.errors), "messages": len(it.warning_payloads),
               "seconds": round(it.elapsed, 3)}
    print(json.dumps({"summary": summary}))
    return 1 if it.failed or it.errors else 0


def check_main(argv) -> int:
    """wolfsymb check [--json] file.ws ... (- reads the script from stdin)"""
    paths = [a for a in argv if not a.startswith("--")]
    if not paths:
        print("usage: wolfsymb check [--json] file.ws ...", file=sys.stderr)
        return 2
    status = 0
    for path in paths:
        if path == "-":                      # the text on stdin (editors check unsaved buffers so)
            diags = check_text(sys.stdin.read(), "<stdin>")
        else:
            with open(path, encoding="utf-8") as fh:
                diags = check_text(fh.read(), path)
        for d in diags:
            if "--json" in argv:
                print(json.dumps({"file": path, **d}, ensure_ascii=False))
            else:
                print(f"{path}:{d['line']}:{d['column']}: {d['severity']} {d['code']}: {d['message']}")
        status = max(status, 1 if any(d["severity"] == "error" for d in diags) else 0)
    return status


if __name__ == "__main__":
    sys.exit(main())

from .hypergeom.system_equations import SCRIPT_FUNCTIONS as _LINEAR_SYSTEM_FUNCTIONS
BUILTINS.update(_LINEAR_SYSTEM_FUNCTIONS)

from .mmacompat import install as _mmacompat_install   # Mathematica compatibility (A3 bootstrap request)
_mmacompat_install(BUILTINS, SPECIAL, LIBRARY, _NOT_LISTABLE)
