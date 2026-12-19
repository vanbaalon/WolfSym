"""The WolfSymb side of the Mathematica package (mathematica/WolfSymb.wl).

    wolfsymb mathematica-server          (started by the package; JSON lines on stdin/stdout)

Each request {"id": n, "op": "eval", "input": "<Mathematica InputForm>"} is translated by the
Mathematica-to-.ws converter (wolfsymb.convert), evaluated in one persistent script interpreter (so
definitions made in Mathematica, f[x_] := ..., stay available) and answered with
{"id": n, "ok": true, "output": "<InputForm>", "messages": [...], "printed": "..."}; failures answer
{"ok": false, "error": <payload>} with the code, message, hint and suggestions of wolfsymb.errors.
Figures are published into a temporary folder and returned as WolfSymb`Private`figure["dir"].

An eval reply also lists "heads": the calls in the result whose head is not a kernel built-in, and
"undefined": those of them the session has no definition for (the client warns when Mathematica would
evaluate one of them with its own definitions: WolfSymb::uneval).

Session state: {"op": "definitions"} (name, kind, rules, memo entries of every global binding),
{"op": "defined", "names": [...]}, {"op": "save", "path": p} and {"op": "restore", "path": p} (definitions,
values and memo tables in a pickle file), {"op": "check", "input": text} (the conversion report of input, not
evaluated), {"op": "convert", "input": text} (the .ws script of Mathematica input with the same report),
{"op": "analog", "names": [...], "system": [bool, ...]} (the WolfSymb counterpart of each Mathematica symbol, see
analog).

Long requests (see Server): "heartbeat": s adds progress and print lines while the request runs;
{"op": "stats"}, {"op": "where"} and {"op": "cancel"} are answered at once, also during a request; a cancelled
request answers E_ABORTED and the session keeps its definitions and memo tables. "where" (also in stats and
heartbeats) says where the computation is: statement, user functions, script operations, library frames and the
C++ operation, read from the frames on request (no cost while computing). {"op": "configure", "status_file": path,
"status_interval": s, "profile": true, "profile_interval_ms": 10} writes that snapshot to a file every s seconds
(for agents that cannot query a busy client) and samples a profile of each request (in the reply as "profile";
under 0.1% overhead at 10 ms, measured; WOLFSYMB_STATUS_FILE sets the file at start).

Other ops: {"op": "help", "name": "Integrate"} (the usage card), {"op": "names"} (the W-functions),
{"op": "ping"}, {"op": "quit"}, and the eta/MZV ops (word = [s1, ..., sk] in the eta(u, s1..sk) convention,
s1 on the largest summation index; "output" holds Mathematica InputForm text, MZVs as MZV[s1, ..., sk]):
  {"op": "eta_small", "word": w, "shift": m, "order": n}   Taylor coefficients [u^0..u^n] of eta(u + I m, w)
  {"op": "eta_large", "word": w, "order": n}               large-u series of eta(u, w) (Normal + O[1/u]^n)
  {"op": "zeta_reduce", "words": [w, ...]}                 Data Mine reduction of each zeta(w), as a list
  {"op": "zeta_basis", "weight": w}                        the irreducible MZVs of weight <= w, as a list of words
  {"op": "eta_reflect", "word": w, "form": f}               eta(u, w) via eta(-u, .) (f "minus_u") or eta(-u + I, .)
                                                           (f "minus_u_plus_i"), etaPeriodic[k, u] and MZVs
  {"op": "eta_taylor_array", "items": [[w, m, n], ...]}    Laurent coefficients of eta(u + I m, w) at u = 0 through
                                                           u^n (poles included), one C++ packet per (w, m)
  {"op": "eta_laurent", "expr": e, "order": n}             the Laurent series of e (rational in u, eta, exp, log)
                                                           with the minimal depth per factor and truncated products
  {"op": "eta_plan", "expr": e, "order": n}                that minimal depth per eta(u + I m, w), without computing
  {"op": "eta_zhukovsky", "series": [[v, [c...]], ...], "kmax": K}   [h^k] sum_r h^r f_r(w + h/w)
  {"op": "eta_check", "word": w, "shift": m, "order": n}   exactness self-check of a packet against Arb
  {"op": "zeta_check", "words": [w, ...]}                  numeric check of the reductions
  {"op": "zeta_n", "exprs": [e, ...], "digits": d}         Arb values of MZV packets (MZVs evaluated in one batch)
  {"op": "eta_stats"} / {"op": "eta_stats_reset"}          counters of the MZV/eta layer and of this bridge
  {"op": "zeta_set_max_weight", "weight": w}               the runtime MZV weight cap (one source: the C++ kernel)
  {"op": "zeta_motivic", "fn": f, "expr": e, ...}          single-valued and motivic MZVs (wolfsymb.mzv_motivic): f =
                                                           "expand", "to_sv", "is_sv", "numeric" (digits),
                                                           "derivative" (r), "coaction" (r), "f_alphabet", "from_f"
Every eta/MZV request may carry "index_order": "LargestFirst" (default) or "SmallestFirst" (input words reversed;
output MZVs are always WolfSymb`MZV[s1, ...] with s1 on the largest index), "reduce": false (unreduced MZVs, no
tables needed), "max_weight": c (drop terms of MZV weight > c inside the engine) and "allow_slow": true (permit
building a missing reduction table, minutes to hours). Refusals are errors, never zeros: E_ETA_WEIGHT (above the
cap), E_ETA_TABLES (table not cached and builds not allowed), E_ETA_DIVERGENT, E_ETA_POLE, E_ETA_DEPTH; the
error's data lists every rejected item with its word, shift, depth, weight and the fix. Nothing falls back to
another backend.
"""

from __future__ import annotations

import io
import json
import sys
import tempfile

__all__ = ["Session", "to_mathematica_text", "wfunctions", "main"]

_NOTHING = object()

_ETA_OPS = ("eta_small", "eta_small_batch", "eta_large", "eta_eval", "eta_canonical", "eta_shift", "eta_diff",
            "eta_sigma", "eta_analytic_split", "eta_half_shift_R", "zeta_reduce", "zeta_basis", "eta_taylor_array",
            "eta_laurent", "eta_plan", "eta_zhukovsky", "eta_check", "zeta_check", "zeta_n", "eta_stats",
            "eta_stats_reset", "zeta_set_max_weight", "zeta_motivic", "hep")


def _max_mzv_weight() -> int:
    """The MZV weight cap: read from the C++ kernel (zeta_max_weight), its only source."""
    from . import _core
    return _core.zeta_max_weight()


def _mzv_tables_cached(weight: int) -> bool:
    """Whether a weight-`weight` reduction needs no table build (the C++ kernel decides: loaded, on disk, or < 10)."""
    from . import _core
    return _core.zeta_tables_cached(int(weight))


class _Rejected(Exception):
    """One or more requests refused before any computation; payload has the per-item details."""

    def __init__(self, payload):
        super().__init__(payload["message"])
        self.payload = payload


def _weight_problem(weight: int, allow_slow: bool):
    """(code, reason, fix) when a reduced result of MZV weight `weight` cannot be produced now, else None."""
    cap = _max_mzv_weight()
    if weight > cap:
        return ("E_ETA_WEIGHT", f"MZV weight {weight} exceeds the cap {cap}",
                f'raise the cap (WolfSymbSetMaxWeight[{weight}], then build the tables), pass "Reduce" -> False, '
                f'or a "MaxWeight" <= {cap}')
    if not allow_slow and not _mzv_tables_cached(weight):
        return ("E_ETA_TABLES", f"the reduction tables up to weight {weight} are not cached",
                f"build them once (`wolfsymb zeta-tables build {weight}`, or \"AllowSlow\" -> True), "
                f'or pass "Reduce" -> False')
    return None


def _reject(items) -> dict:
    """The error payload of rejected items [{index, word, shift, depth, weight, code, reason, fix}]."""
    first = items[0]
    codes = sorted({it["code"] for it in items})
    msg = (f"{len(items)} request(s) refused ({', '.join(codes)}); first: word {first.get('word')}, shift "
           f"{first.get('shift')}, depth {first.get('depth')}: {first['reason']}")
    return {"code": first["code"], "message": msg, "hint": first["fix"], "data": {"rejected": items}}


def _words_in(req: dict, words):
    """Input words in the kernel's order (s1 on the largest index)."""
    order = str(req.get("index_order", "LargestFirst"))
    if order not in ("LargestFirst", "SmallestFirst"):
        raise ValueError(f'index_order must be "LargestFirst" or "SmallestFirst", not {order!r}')
    words = [[int(a) for a in w] for w in words]
    return [w[::-1] for w in words] if order == "SmallestFirst" else words


def _mma(e) -> str:
    """Mathematica text with the stable, context-qualified MZV head WolfSymb`MZV (s1 on the largest index)."""
    import re
    from . import api
    text = re.sub(r"(?<![`\w])MZV\[", "WolfSymb`MZV[", api.to_mathematica(e))
    if "SB[" in text:
        text = re.sub(r"(?<![`\w])SB\[", "WolfSymb`SB[", text)
    if "CT[" in text:
        text = re.sub(r"(?<![`\w])CT\[", "WolfSymb`CT[", text)
    if "zetaSV[" in text or "fWord[" in text or "f2" in text:
        text = re.sub(r"(?<![`\w])zetaSV\[", "WolfSymb`ZetaSV[", text)
        text = re.sub(r"(?<![`\w])fWord\[", "WolfSymb`FWord[", text)
        text = re.sub(r"(?<![`\w$])f2(?![\w$])", "WolfSymb`FTwo", text)
    return text


def to_mathematica_fullform(v, figure_dir=None) -> str:
    """The value as Mathematica FullForm text for the WXF transport (data-io plan IO3): the same expression as
    to_mathematica_text, built from FullForm pieces; values with no FullForm builder here travel as
    ToExpression["<InputForm>", InputForm], which stays inert inside the Hold the client deserializes into."""
    from . import api
    from .calculus import Equation
    from .script import Rule
    if v is None or v is _NOTHING:
        return "Null"
    if isinstance(v, bool):
        return "True" if v else "False"
    if isinstance(v, int):
        return str(v)
    if isinstance(v, str):
        return json.dumps(v, ensure_ascii=False)
    if isinstance(v, api.Expr):
        return api.to_mathematica(v, True)
    if isinstance(v, list):
        return "List[" + ", ".join(to_mathematica_fullform(x, figure_dir) for x in v) + "]"
    if isinstance(v, Rule):
        return f"Rule[{to_mathematica_fullform(v[0], figure_dir)}, {to_mathematica_fullform(v[1], figure_dir)}]"
    if isinstance(v, Equation):
        return f"Equal[{to_mathematica_fullform(v.lhs, figure_dir)}, {to_mathematica_fullform(v.rhs, figure_dir)}]"
    text = to_mathematica_text(v, figure_dir)
    return f"ToExpression[{json.dumps(text, ensure_ascii=False)}, InputForm]"


_SYSTEM_NAMES = []     # set once the client has sent Names["System`*"] (configure "system_names")


def _plain_numbers(v, depth=0):
    """A (nested) non-empty list of integers (as Python ints), else None: the shape WXF sends as packed arrays."""
    from . import api
    if depth > 64 or not isinstance(v, list) or not v:
        return None
    out = []
    for x in v:
        if isinstance(x, list):
            y = _plain_numbers(x, depth + 1)
            if y is None:
                return None
            out.append(y)
        elif isinstance(x, int) and not isinstance(x, bool):
            out.append(x)
        elif isinstance(x, api.Expr) and x.kind == "number":
            y = x.to_python()
            if not isinstance(y, int):
                return None
            out.append(y)
        else:
            return None
    return out


def _leaves(v) -> int:
    return sum(_leaves(x) for x in v) if isinstance(v, list) else 1


def wxf_reply(v, figure_dir=None, context="Global`", raw=False):
    """Base64 WXF of a value for the bridge's binary transport, or None before the client has sent its System
    symbol names. Symbols that are not System symbols get the client's context: BinaryDeserialize reads a bare
    symbol name in System`, where the text reply would have put it in $Context."""
    import base64
    from . import _core
    if not _SYSTEM_NAMES:
        return None
    data = _core.wxf_of_fullform(to_mathematica_fullform(v, figure_dir), context)
    return data if raw else base64.b64encode(data).decode("ascii")


def _mma_decimal(s: str, digits=None) -> str:
    """A decimal string ('1.20e-5', '-3.1E+25', '0e-30') as a Mathematica real: mantissa`prec*^exp.
    Mathematica reads '1.2e-5' as 1.2*e - 5, so the exponent must use *^. Without digits the
    precision is the number of significant digits of the mantissa (at least 2)."""
    m, _, e = s.strip().lower().partition("e")
    if digits is None:
        digits = max(len(m.lstrip("+-").replace(".", "").lstrip("0")), 2)
    return f"{m}`{digits}" + (f"*^{int(e)}" if e else "")


def to_mathematica_text(v, figure_dir=None) -> str:
    """A script value as Mathematica InputForm text."""
    from . import api
    from .calculus import Equation
    from .script import Rule
    if v is None or v is _NOTHING:
        return "Null"
    if isinstance(v, bool):
        return "True" if v else "False"
    if isinstance(v, int):
        return str(v)
    if isinstance(v, str):
        return json.dumps(v, ensure_ascii=False)
    if isinstance(v, api.Expr):
        text = api.to_mathematica(v)
        return _list_braces(text) if "List[" in text else text
    if isinstance(v, list):
        return "{" + ", ".join(to_mathematica_text(x, figure_dir) for x in v) + "}"
    if isinstance(v, Rule):
        return f"{to_mathematica_text(v[0], figure_dir)} -> {to_mathematica_text(v[1], figure_dir)}"
    if isinstance(v, Equation):
        return f"{to_mathematica_text(v.lhs, figure_dir)} == {to_mathematica_text(v.rhs, figure_dir)}"
    if isinstance(v, api.Ball):
        re = _mma_decimal(v.real)
        return re if v._im == 0 else f"({re} + {_mma_decimal(v.imag)}*I)"
    if hasattr(v, "mathematica_text"):      # associations, Key[...], verbatim forms (wolfsymb.mmacompat)
        return v.mathematica_text(lambda x: to_mathematica_text(x, figure_dir))
    kind = type(v).__name__
    if kind == 'NumericValue':
        from decimal import Decimal
        def component(s):
            return _mma_decimal(s, v.digits)
        return component(v.real) if Decimal(v.imag)==0 else f'({component(v.real)} + {component(v.imag)}*I)'
    if kind in ('LinearSystemSolution','RationalLinearSystem'):
        system=v.system if kind=='LinearSystemSolution' else v
        return f'WolfSymb`LinearSystemData[{system.dimension}, {to_mathematica_text(system.variable)}, {json.dumps(kind)}]'
    if kind == 'BallMatrix':
        # Preserve exact rectangular enclosures; do not silently discard radii.
        def interval(lo,hi):
            return 'Interval[{' + str(lo.numerator)+'/'+str(lo.denominator)+', '+str(hi.numerator)+'/'+str(hi.denominator)+'}]'
        rows=[]
        for row in v.to_lists():
            cells=[]
            for e in row:
                cells.append('('+interval(e.re-e.radius_exact,e.re+e.radius_exact)+' + I*'+interval(e.im-e.radius_exact,e.im+e.radius_exact)+')')
            rows.append('{'+', '.join(cells)+'}')
        return '{'+', '.join(rows)+'}'
    if kind == "ODEComponent":
        # Display metadata only; live interpolation remains in the bridge session.
        sol=v.solution
        domain=to_mathematica_text(list(sol.domain),figure_dir)
        if v.expression is not None or v.order:
            label=str(v.expression) if v.expression is not None else 'state derivative'
            return f'WolfSymb`ODEOutputData[{domain}, {json.dumps(label)}, {v.order}, {sol.working_digits}, {json.dumps(sol.backend)}]'
        return f'WolfSymb`ODESolutionData[{domain}, {v.index+1}, {sol.working_digits}, {json.dumps(sol.backend)}]'
    if kind == "NumericArray":
        values=iter(v.values)
        def nested(shape):
            return [nested(shape[1:]) for _ in range(shape[0])] if shape else next(values)
        return to_mathematica_text(nested(v.shape),figure_dir)
    if kind == "PackedMatrix":
        return to_mathematica_text(v.normal(), figure_dir)
    if kind == "SparseArray":
        rules = ["{" + ", ".join(str(i+1) for i in k) + "} -> " + to_mathematica_text(x)
                 for k, x in sorted(v.entries.items())]
        return "SparseArray[{" + ", ".join(rules) + "}, {" + ", ".join(map(str, v.shape)) + "}, 0]"
    if kind == "LinearSolveFunction":
        body = f"Dot[{to_mathematica_text(v._inverse)}, Slot[1]]"
        conditions = v.conditions + v.assumptions
        if conditions:
            body = f"ConditionalExpression[{body}, " + " && ".join(to_mathematica_text(c) for c in conditions) + "]"
        return f"Function[{body}]"
    if kind == "Series":
        return _series(v)
    if kind == "Figure":
        folder = tempfile.mkdtemp(prefix="wolfsymb-figure-", dir=figure_dir)
        v.publish(folder)
        return f"WolfSymb`Private`figure[{json.dumps(folder)}]"
    raise TypeError(f"a {kind} has no Mathematica form")


def _list_braces(text: str) -> str:
    """List[a, b] (lists inside calls of undefined heads, f[{1, 2}]) written {a, b}."""
    import re
    out, stack, i = [], [], 0
    while i < len(text):
        m = re.match(r"(?<![\w`$])List\[", text[i:]) if (i == 0 or not (text[i - 1].isalnum() or text[i - 1] in "`$")) else None
        if m:
            out.append("{")
            stack.append("}")
            i += 5
            continue
        c = text[i]
        if c == "[":
            stack.append("]")
        elif c == "]" and stack:
            c = stack.pop()
        elif c == '"':
            j = i + 1
            while j < len(text) and (text[j] != '"' or text[j - 1] == "\\"):
                j += 1
            out.append(text[i:j + 1])
            i = j + 1
            continue
        out.append(c)
        i += 1
    return "".join(out)


def _series(s) -> str:
    """A truncated series as Normal + O[x]^n (Mathematica reads it back as SeriesData)."""
    from fractions import Fraction
    from . import api
    r = s.remainder_exponent
    if r is None:
        return api.to_mathematica(s.normal())
    var = api.to_mathematica(s.var)
    point = api.to_mathematica(s.point) if not getattr(s, "at_infinity", False) else None
    if point is None:
        text = str(s)       # at infinity: O[x]^n in 1/x, as the kernel prints it
        order = text[text.rindex("O(") + 2:].rstrip(")")
        base, _, power = order.partition("^")
        return f"{api.to_mathematica(s.normal())} + O[{base}]^{power or 1}"
    r = Fraction(r)
    o = f"O[{var}]" if point == "0" else f"O[{var}, {point}]"
    return f"{api.to_mathematica(s.normal())} + {o}^({r.numerator}/{r.denominator})" if r.denominator != 1 \
        else f"{api.to_mathematica(s.normal())} + {o}^{r.numerator}"


def _assigned_names(text: str) -> list:
    """Names assigned at top level in Mathematica input (x = ..., x := ..., f[...] := ...), in order."""
    import re
    out = []
    for m in re.finditer(r"(?:^|[;\n(])\s*([A-Za-z$][A-Za-z0-9$]*)\s*(?:\[[^\]=]*\]\s*)?:?=(?![=!])", text):
        if m.group(1) not in out:
            out.append(m.group(1))
    return out


def _mentions(text: str, name: str) -> bool:
    import re
    return re.search(r"(?<![A-Za-z0-9$`])" + re.escape(name) + r"(?![A-Za-z0-9$])", text) is not None


def UserFunctionType():
    from .script import UserFunction
    return UserFunction


def _call_heads(v, limit: int = 200) -> list:
    """Names of the calls in a result whose head is not a kernel built-in (user functions, inert heads
    such as G or HPL, heads the session left unevaluated), sorted; at most `limit` names."""
    from . import api
    seen, stack, nodes = set(), [v], 0
    while stack and len(seen) < limit:
        x = stack.pop()
        if isinstance(x, (list, tuple)):
            stack.extend(x)
        elif isinstance(x, api.Expr):
            todo = [x]
            while todo:
                e = todo.pop()
                nodes += 1
                k = e.kind
                if k in ("number", "symbol", "constant"):
                    continue
                if k == "call" and not e.head.is_builtin and e.name not in ("List", "list"):
                    seen.add(e.name)
                todo.extend(e.children)
        elif hasattr(x, "lhs") and hasattr(x, "rhs"):
            stack.extend([x.lhs, x.rhs])
        elif hasattr(x, "items") and callable(x.items):
            for a, b in x.items():
                stack.extend([a, b])
    return sorted(seen)


def analog(name: str, system: bool | None = None) -> dict:
    """The WolfSymb counterpart of a Mathematica symbol: {"mathematica", "wolfsymb" (the script name or
    None), "status", "summary", "note", "suggestions"}. status: "translated" (the converter maps it to a
    WolfSymb function: the W-function W<name> exists), "structural" (Plus, Table, Module, ...: evaluated by
    the session as in Mathematica), "unsupported" (the converter refuses it, note says why), "missing" (a
    System symbol WolfSymb does not know: it stays an unevaluated head), "unknown" (not a System symbol).
    system: whether name is a Mathematica System symbol (the client knows; default: the converter's list)."""
    from . import convert
    from .reference import _close, help_record
    name = name[7:] if name.startswith("System`") else name
    is_system = (name in convert._SYSTEM) if system is None else bool(system)
    rec = help_record(name)
    out = {"mathematica": name, "wolfsymb": None, "status": "unknown", "summary": "", "note": "", "suggestions": []}
    target, note = None, ""
    x, y = {"atom": "sym", "value": "x"}, {"atom": "sym", "value": "y"}
    spec = {"head": "List", "args": [x, {"atom": "int", "value": "0"}, {"atom": "int", "value": "1"}]}
    for args in ([x], [x, y], [x, spec], [x, {"head": "List", "args": [x, y]}], [{"head": "List", "args": [x, y]}], []):
        try:
            tree = convert.conv({"head": name, "args": args})
        except Exception as ex:  # noqa: BLE001
            note = note or str(ex)
            continue
        head = tree.get("head")
        if head in ("assuming", "withDomain") and len(tree.get("args", [])) == 2:
            head = tree["args"][1].get("head")
        if head == "mmaUnsupported":
            try:
                note = json.loads(tree["args"][1]["value"]).get("message", "") or note
            except Exception:  # noqa: BLE001
                pass
            continue
        if head and head != name:
            target = head
            break
        if head == name and name in convert._SAME:
            target = head
            break
    if name in _NOT_WRAPPED or name in ("Table", "Sum", "Product", "Do", "Module", "Block", "With", "If"):
        out["status"] = "structural"
        out["wolfsymb"] = target
    elif target is not None:
        out["status"], out["wolfsymb"] = "translated", target
    elif note and is_system:
        out["status"], out["note"] = "unsupported", note
    elif is_system:
        out["status"] = "missing"
        out["note"] = "no WolfSymb counterpart: the session keeps " + name + "[...] unevaluated"
    if rec is not None:
        out["summary"] = rec.get("summary", "")
        if out["wolfsymb"] is None and out["status"] != "structural":
            out["wolfsymb"] = rec.get("name")
            if out["status"] in ("missing", "unknown"):
                out["status"] = "translated"
    if out["status"] in ("missing", "unknown", "unsupported"):
        out["suggestions"] = [h for h in _close(name) if h != out["wolfsymb"]]
    return out


class Session:
    """One persistent interpreter fed with Mathematica input."""

    def __init__(self):
        from .script import Interpreter
        self.out = io.StringIO()
        self.it = Interpreter(self.out, echo=False)   # values travel in "output"; printed holds Print output only
        self.it.echo_source = False
        self.it.mathematica_globals = True     # assignments to names no Module/With binds are global
        self.it.mathematica_heads = True       # undefined heads: no W_SPELL; f[{1, 2}] stays f[{1, 2}]
        self.figure_dir = None
        self._streamed = 0                     # characters of self.out already sent as print events
        self._rejected = {}                    # name -> the head that made its assignment's input rejected

    def take_printed(self) -> str:
        """Complete lines printed by the running request and not yet sent (the heartbeat thread sends them;
        the main thread only appends to self.out)."""
        text = self.out.getvalue()
        cut = text.rfind("\n") + 1
        if cut <= self._streamed:
            return ""
        chunk, self._streamed = text[self._streamed:cut], cut
        return chunk

    def eval(self, text: str, req: dict | None = None) -> dict:
        from . import messages
        from .convert import Untranslatable, convert_report
        from .errors import error_payload, CompatibilityError
        self.out = io.StringIO()                # a new buffer: the heartbeat thread may still hold the old one
        self.it.out = self.out
        self._streamed = 0
        self.it.compatibility_domains = []
        self.it.compatibility_assumptions = []
        try:
            compatibility = convert_report(text, source="<mathematica>")
            if not compatibility["executable"]:
                issue = next(d for d in compatibility["diagnostics"] if d["status"] == "unsupported")
                # the whole input is checked first: nothing ran, so its assignments did not happen either
                skipped = _assigned_names(text)
                for n in skipped:
                    self._rejected[n] = issue.get("head") or "an unsupported function"
                what = f"{issue.get('head')}: " if issue.get("head") else ""
                note = (f"; its assignments ({', '.join(skipped)}) were not made") if skipped else ""
                error = CompatibilityError(f"input rejected before evaluation, nothing was executed{note} ({what}"
                                           f"{issue['message']})", where=issue["where"],
                                           data={"diagnostics": compatibility["diagnostics"], "not_assigned": skipped})
                return {"ok": False, "error": error_payload(error), "compatibility": compatibility,
                        "printed": ""}
            ws = compatibility["script"].strip()
        except Exception as ex:  # noqa: BLE001 - reported as a payload
            return {"ok": False, "error": error_payload(ex)}
        lines = [ln for ln in ws.splitlines() if ln.strip() and not ln.startswith("# Converted")]
        self.it.env["previousResult"] = _NOTHING
        before = len(self.it.warning_payloads)
        import contextlib
        with messages.collect() as seen, contextlib.redirect_stderr(io.StringIO()):   # warnings come in the reply
            try:
                self.it.run("\n".join(lines) + "\n", "<mathematica>")
                value = self.it.env.get("previousResult", _NOTHING)
                wxf_bytes = self._wxf_for(value, req)       # the WXF transport decides before any text is made
                output = None if wxf_bytes is not None else to_mathematica_text(value, self.figure_dir)
            except Untranslatable as ex:
                return {"ok": False, "error": error_payload(ex)}
            except BaseException as ex:  # noqa: BLE001 - OperationAborted too: the session survives
                return {"ok": False, "error": error_payload(ex), "messages": self._messages(before, seen),
                        "printed": self.out.getvalue()[self._streamed:].rstrip("\n"), "script": "\n".join(lines)}
        printed = self.out.getvalue()[self._streamed:].rstrip("\n")
        heads = _call_heads(value)
        msgs = self._messages(before, seen)
        for n in [n for n in self._rejected if n in self.it.env]:
            del self._rejected[n]                       # assigned since
        stale = [n for n in self._rejected if _mentions(text, n)]
        if stale:
            msgs.append({"code": "W_REJECTED_ASSIGNMENT", "message":
                         f"{', '.join(stale)} has no value: its assignment was in an input rejected before evaluation "
                         f"(because of {', '.join(sorted({self._rejected[n] for n in stale}))}); the result uses the "
                         f"bare symbol"})
        undefined = [h for h in heads if not isinstance(self.it.env.get(h), UserFunctionType())]
        wxf = wxf_file = None
        if wxf_bytes is not None:
            if len(wxf_bytes) > (1 << 20):         # large: a file beside the session, not base64 in the JSON line
                import os
                import tempfile
                fd, wxf_file = tempfile.mkstemp(suffix=".wxf", prefix="wolfsymb-reply-")
                with os.fdopen(fd, "wb") as fh:
                    fh.write(wxf_bytes)
            else:
                import base64
                wxf = base64.b64encode(wxf_bytes).decode("ascii")
        if wxf is not None or wxf_file is not None:
            return {"ok": True, "output": None, "wxf": wxf, "wxf_file": wxf_file, "messages": msgs,
                    "printed": printed, "heads": heads, "undefined": undefined, "script": "\n".join(lines),
                    "compatibility": {"status": compatibility["status"], "executed": True, "validated": False,
                                      "diagnostics": compatibility["diagnostics"],
                                      "domains": self.it.compatibility_domains,
                                      "assumptions": self.it.compatibility_assumptions}}
        return {"ok": True, "output": output, "messages": msgs, "printed": printed,
                "heads": heads, "undefined": undefined,
                "script": "\n".join(lines), "compatibility": {"status": compatibility["status"],
                "executed": True, "validated": False, "diagnostics": compatibility["diagnostics"],
                "domains": self.it.compatibility_domains, "assumptions": self.it.compatibility_assumptions}}

    def _wxf_for(self, value, req):
        """WXF bytes of the result when the request asks for the WXF transport ("transport": "wxf" always,
        "auto" for numeric arrays of at least wxf_min elements), else None (the text reply)."""
        mode = str((req or {}).get("transport", "text")).lower()
        if mode not in ("wxf", "auto") or not _SYSTEM_NAMES:
            return None
        from . import _core
        plain = _plain_numbers(value)
        try:
            if plain is not None:
                count = _leaves(plain)
                if mode == "auto" and count < int(req.get("wxf_min", 2000)):
                    return None
                return _core.wxf_dump(plain, {}, lambda v: v)     # packed arrays, no FullForm text
            if mode == "auto":
                return None
            return _core.wxf_of_fullform(to_mathematica_fullform(value, self.figure_dir),
                                         str(req.get("context") or "Global`"))
        except Exception:  # noqa: BLE001 - no WXF form: the text reply
            return None

    def _messages(self, before, seen):
        """Messages of this request: the interpreter's per-statement ones and any raised outside it."""
        return self.it.warning_payloads[before:] + [m.to_dict() for m in seen]

    def _count(self, key: str, by: float = 1.0) -> None:
        from . import _core
        _core.zeta_stats_count("bridge_" + key, by)

    def _algebra(self, req: dict):
        from .api import symbol
        from .eta import EtaAlgebra
        var_name = str(req.get("var", "u"))
        u = symbol(var_name)
        conv = str(req.get("convention", "QSCWeakCoupling"))
        if var_name == "u" and conv == "QSCWeakCoupling":
            E = self._eta_algebra = getattr(self, "_eta_algebra", None) or EtaAlgebra(u)
        else:
            E = EtaAlgebra(u, convention=conv)
        return E, u

    def eta_op(self, op: str, req: dict) -> dict:
        """The eta-algebra and MZV ops of the Mathematica package (every computation is in the C++ kernel)."""
        import time
        from . import _core
        allow_slow = bool(req.get("allow_slow"))
        t0 = time.perf_counter()
        self._count("requests_" + op)
        _core.set_zeta_table_builds(allow_slow)
        try:
            out = self._eta_op(op, req, allow_slow)
        except _Rejected as rej:
            out = {"ok": False, "error": rej.payload}
        except Exception as ex:  # noqa: BLE001
            code = getattr(ex, "code", None)
            code = code if isinstance(code, str) and code.startswith("E_") and code != "E_PYTHON" else "E_ETA"
            out = {"ok": False, "error": {"code": code, "message": f"{type(ex).__name__}: {ex}"}}
        finally:
            _core.set_zeta_table_builds(True)
        if not out.get("ok"):
            self._count("refused_" + out["error"]["code"])
        self._count("seconds_" + op, time.perf_counter() - t0)
        return out

    def _eta_op(self, op: str, req: dict, allow_slow: bool) -> dict:
        from decimal import Decimal
        from . import _core, api
        from .api import I, eta, zeta, zeta_reduce
        from .eta import eval_words
        reduce_eta = req.get("reduce", True) is not False
        max_weight = req.get("max_weight")
        mw = -1 if max_weight is None else int(max_weight)

        def check_items(items):  # items: [(index, word, shift, depth, weight)]; reduced requests only
            bad = []
            for idx, w, m, n, weight in items:
                if not reduce_eta:
                    continue
                need = weight if mw < 0 else min(weight, mw)
                problem = _weight_problem(need, allow_slow)
                if problem:
                    bad.append({"index": idx, "word": w, "shift": m, "depth": n, "weight": need, "code": problem[0],
                                "reason": problem[1], "fix": problem[2]})
            if bad:
                raise _Rejected(_reject(bad))

        if op == "eta_stats":
            stats = dict(_core.zeta_stats())
            stats["fallbacks"] = 0  # no op changes backend: refusals are errors
            stats["tables_cached_through"] = max((w for w in range(2, _max_mzv_weight() + 1) if _mzv_tables_cached(w)),
                                                 default=0)
            num = lambda v: str(int(v)) if float(v).is_integer() else f"{float(v):.6f}"
            rules = ", ".join(f'"{k}" -> {num(v)}' for k, v in sorted(stats.items()))
            return {"ok": True, "output": "<|" + rules + "|>"}
        if op == "eta_stats_reset":
            _core.zeta_stats_reset()
            return {"ok": True, "output": "Null"}
        if op == "zeta_set_max_weight":
            _core.set_zeta_max_weight(int(req["weight"]))
            return {"ok": True, "output": str(_core.zeta_max_weight())}
        if op == "zeta_basis":
            from .api import zeta_basis
            w = int(req["weight"])
            check_items([(None, None, None, None, w)])
            return {"ok": True, "output": "{" + ", ".join("{" + ", ".join(map(str, b)) + "}" for b in zeta_basis(w)) + "}"}
        if op == "zeta_reduce":
            words = _words_in(req, req["words"])
            reg = req.get("regularization")
            check_items([(i, w, None, None, sum(map(abs, w))) for i, w in enumerate(words)])
            T = api.from_mathematica(str(req["T"])) if req.get("T") is not None else None
            vals = [_mma(zeta_reduce(zeta(*w), regularization=reg, T=T)) for w in words]
            return {"ok": True, "output": "{" + ", ".join(vals) + "}"}
        if op == "zeta_motivic":
            # single-valued and motivic MZVs (wolfsymb.mzv_motivic; C++ cpp/mzv/svmzv.hpp)
            from . import mzv_motivic as mm
            fn = str(req["fn"])
            expr = api.from_mathematica(str(req["expr"]))
            if fn == "expand":
                return {"ok": True, "output": _mma(mm.zeta_sv_expand(expr))}
            if fn == "to_sv":
                return {"ok": True, "output": _mma(mm.to_zeta_sv(expr))}
            if fn == "is_sv":
                return {"ok": True, "output": "True" if mm.is_single_valued(expr) else "False"}
            if fn == "numeric":
                return {"ok": True, "output": to_mathematica_text(mm.zeta_sv_numeric(expr, int(req.get("digits", 30))))}
            if fn == "derivative":
                return {"ok": True, "output": _mma(mm.zeta_derivative(expr, int(req["r"])))}
            if fn == "coaction":
                pairs = mm.zeta_coaction(expr, int(req["r"]))
                return {"ok": True, "output": "{" + ", ".join("{" + _mma(h) + ", " + _mma(x) + "}" for h, x in pairs) + "}"}
            if fn == "f_alphabet":
                return {"ok": True, "output": _mma(mm.zeta_f_alphabet(expr))}
            if fn == "from_f":
                return {"ok": True, "output": _mma(mm.from_f_alphabet(expr))}
            raise ValueError(f"unknown zeta_motivic function {fn!r}")
        if op == "hep":
            return {"ok": True, "output": self._hep(req)}
        if op == "zeta_check":
            return {"ok": True, "output": repr(_core.zeta_reduce_check(_words_in(req, req["words"]), int(req.get("digits", 30))))}
        if op == "zeta_n":
            digits = int(req.get("digits", 30))
            vals = [api.evaluate(api.from_mathematica(str(x)), backend="arb", digits=digits) for x in req["exprs"]]
            return {"ok": True, "output": "{" + ", ".join(to_mathematica_text(v) for v in vals) + "}"}
        if op == "eta_eval":
            digits = int(req.get("digits", 30))
            words = _words_in(req, req["words"])
            pts = [api.from_mathematica(str(p)) for p in req["points"]]
            mat = eval_words(words, pts, digits=digits)
            def _fmt(s: str) -> str:
                return _mma_decimal(s, digits)
            rows = []
            for row in mat:
                cells = [_fmt(re) if Decimal(im) == 0 else f"({_fmt(re)} + {_fmt(im)}*I)" for re, im, _ in row]
                rows.append("{" + ", ".join(cells) + "}")
            return {"ok": True, "output": "{" + ", ".join(rows) + "}"}
        E, u = self._algebra(req)
        if op in ("eta_small", "eta_small_batch"):
            # Taylor coefficients [u^0..u^n] of eta(u + I m, w), m >= 1, through the C++ packets.
            raw = [[req["word"], req.get("shift", 1), req["order"]]] if op == "eta_small" else req["items"]
            words = _words_in(req, [r[0] for r in raw])
            items = [(i, w, int(r[1]), int(r[2]), sum(map(abs, w)) + int(r[2])) for i, (w, r) in enumerate(zip(words, raw))]
            poles = [{"index": i, "word": w, "shift": m, "depth": n, "weight": wt, "code": "E_ETA_POLE",
                      "reason": f"eta(u + I {m}, ...) has a pole at u = 0; this function returns [u^0..u^n] only",
                      "fix": "use WolfSymbEtaTaylorArray (Laurent coefficients with the valuation)"}
                     for i, w, m, n, wt in items if m < 1]
            if poles:
                raise _Rejected(_reject(poles))
            check_items(items)
            out = []
            for _, w, m, n, _ in items:
                s = E.taylor(w, m, n, reduce=reduce_eta, max_weight=max_weight)
                out.append("{" + ", ".join(_mma(c) for c in s.coefficients()) + "}")
            return {"ok": True, "output": out[0] if op == "eta_small" else "{" + ", ".join(out) + "}"}
        if op == "eta_taylor_array":
            raw = req["items"]
            words = _words_in(req, [r[0] for r in raw])
            items = [(i, w, int(r[1]), int(r[2]), sum(map(abs, w)) + int(r[2])) for i, (w, r) in enumerate(zip(words, raw))]
            check_items(items)
            deepest = {}
            for _, w, m, n, _ in items:  # one packet per (word, shift), at the largest depth asked
                deepest[(tuple(w), m)] = max(n, deepest.get((tuple(w), m), n))
            packets = {k: E.taylor(list(k[0]), k[1], n, reduce=reduce_eta, max_weight=max_weight) for k, n in deepest.items()}
            rows = []
            for _, w, m, n, _ in items:
                s = packets[(tuple(w), m)]
                v = s.valuation
                coeffs = [s.coefficient(k) for k in range(v, n + 1)]
                rows.append("{" + str(v) + ", {" + ", ".join(_mma(c) for c in coeffs) + "}}")
            return {"ok": True, "output": "{" + ", ".join(rows) + "}"}
        if op in ("eta_laurent", "eta_plan"):
            expr = api.from_mathematica(str(req["expr"]))
            order = int(req["order"])
            plan = E.depth_plan(expr, order, max_weight=max_weight)
            if op == "eta_plan":
                def word_text(w):
                    w = list(w)[::-1] if req.get("index_order") == "SmallestFirst" else list(w)
                    return "{" + ", ".join(map(str, w)) + "}"
                ents = ["<|" + f'"Word" -> {word_text(e["word"])}, "Shift" -> {e["shift"]}, "Depth" -> {e["order"]}, '
                        f'"Valuation" -> {e["valuation"]}, "Weight" -> {e["weight"]}, '
                        f'"WeightCapped" -> {"True" if e["weight_capped"] else "False"}' + "|>" for e in plan["entries"]]
                return {"ok": True, "output": "<|" + f'"Entries" -> {{{", ".join(ents)}}}, "Exact" -> '
                        f'{"True" if plan["exact"] else "False"}, "MaxWeightNeeded" -> {plan["max_weight_needed"]}' + "|>"}
            check_items([(i, list(e["word"]), e["shift"], e["order"], e["weight"]) for i, e in enumerate(plan["entries"])])
            s = E.laurent(expr, order, reduce=reduce_eta, max_weight=max_weight)
            return {"ok": True, "output": "{" + str(s.valuation) + ", {" + ", ".join(_mma(c) for c in s.coefficients()) + "}}"}
        if op == "eta_zhukovsky":
            series = [E.from_coefficients(int(v), [api.from_mathematica(str(c)) for c in cs]) for v, cs in req["series"]]
            out = E.zhukovsky(series, int(req["kmax"]), max_weight=max_weight)
            return {"ok": True, "output": "{" + ", ".join("{" + str(s.valuation) + ", {" + ", ".join(_mma(c) for c in s.coefficients()) + "}}" for s in out) + "}"}
        if op == "eta_check":
            w = _words_in(req, [req["word"]])[0]
            m, n = int(req.get("shift", 1)), int(req["order"])
            check_items([(0, w, m, n, sum(map(abs, w)) + n)])
            s = E.taylor(w, m, n, reduce=reduce_eta)
            return {"ok": True, "output": repr(s.check(w, m, int(req.get("digits", 30))))}
        if op in ("eta_canonical", "eta_shift", "eta_diff", "eta_sigma", "eta_analytic_split", "eta_half_shift_R"):
            expr = api.from_mathematica(str(req["expr"]))
            if op == "eta_canonical":
                res = E.canonical(expr)
            elif op == "eta_shift":
                res = E.shift(expr, api.from_mathematica(str(req["delta"])))
            elif op == "eta_diff":
                res = expr
                for _ in range(int(req.get("n", 1))):
                    res = E.diff(res)
            elif op == "eta_sigma":
                res = E.Sigma(expr)
            elif op == "eta_analytic_split":
                line_im = api.from_mathematica(str(req.get("line_im", "0")))
                p, m = E.analytic_split(expr, line_im=line_im)
                return {"ok": True, "output": "{" + _mma(p) + ", " + _mma(m) + "}"}
            else:
                line_im = api.from_mathematica(str(req.get("line_im", "0")))
                res = E.half_shift_R(expr, line_im=line_im)
            return {"ok": True, "output": _mma(res)}
        word = _words_in(req, [req["word"]])[0]
        n = int(req["order"])
        return {"ok": True, "output": _series(E.large_u(eta(u, *word), order=n))}

    def _hep(self, req: dict) -> str:
        """IBP, symbols, intersection numbers and Feynman DEs (C++: cpp/ibp, cpp/symbols, cpp/intersection, cpp/de).
        Arguments travel as Mathematica text (lists as JSON arrays); the reply is Mathematica text."""
        from . import _core, api
        from .errors import ParseError, UnsupportedInterchangeError
        fn = str(req["fn"])
        a = req.get("args", {})

        def E(t):
            text = str(t)
            try:
                return self._svg_unpack(api.from_mathematica(text))
            except (ParseError, UnsupportedInterchangeError) as ex:     # say which argument and show it
                name = next((k for k, v in a.items() if v is t), None)
                shown = text if len(text) <= 80 else text[:80] + "..."
                ex.args = (f"{ex.args[0] if ex.args else ex} in the argument{f' {name!r}' if name else ''}: {shown}",)
                raise

        L = lambda xs: [E(t) for t in xs]
        Mx = lambda rows: [[E(t) for t in r] for r in rows]
        lst = lambda xs: "{" + ", ".join(xs) + "}"
        mat = lambda m: lst([lst([_mma(e) for e in r]) for r in m])
        boolean = lambda b: "True" if b else "False"
        if fn in ("ibp_reduce", "ibp_sector_zero", "ibp_symanzik"):
            fam = (L(a["loop"]), L(a["external"]), L(a["propagators"]),
                   [(int(i), int(j), E(v)) for i, j, v in a["kinematics"]])
            if fn == "ibp_sector_zero":
                return boolean(_core.ibp_sector_is_zero(*fam, int(a["mask"])))
            if fn == "ibp_symanzik":
                U, F = _core.ibp_symanzik(*fam, L(a["x"]))
                return lst([_mma(U), _mma(F)])
            targets = [list(map(int, t)) for t in a["targets"]]
            masters, coeffs, zeros, stats = _core.ibp_reduce(*fam, targets, E(a.get("d", "d")), int(a.get("max_dots", -1)),
                                                             int(a.get("max_numerator", -1)), int(a.get("threads", 0)),
                                                             int(a.get("symmetries", 2)), int(a.get("syzygy_degree", 0)),
                                                             bool(a.get("laporta", True)))
            J = lambda idx: "WolfSymb`WSInt[" + ", ".join(map(str, idx)) + "]"
            rules = []
            for t, row in zip(targets, coeffs):
                terms = [f"({_mma(c)})*{J(m)}" for m, c in zip(masters, row) if str(c) != "0"]
                rules.append(J(t) + " -> " + (" + ".join(terms) if terms else "0"))
            st = ", ".join(f'"{k}" -> {v}' for k, v in sorted(stats.items()))
            return ('<|"Masters" -> ' + lst([J(m) for m in masters]) + ', "Rules" -> ' + lst(rules) +
                    ', "ZeroSectors" -> ' + lst([lst([str((z >> b) & 1) for b in range(len(a["propagators"]))]) for z in zeros]) +
                    ', "Stats" -> <|' + st + "|>|>")
        if fn == "symbol":
            return _mma(_core.symbol_of(E(a["expr"]), bool(a.get("keep_constants", False))))
        if fn == "alphabet":
            return lst([_mma(l) for l in _core.symbol_alphabet(E(a["expr"]))])
        if fn == "integrability_failures":
            return lst([str(p + 1) for p in _core.symbol_integrability_failures(E(a["expr"]))])
        if fn == "symbol_derivative":
            return _mma(_core.symbol_derivative(E(a["expr"]), E(a["x"])))
        if fn == "last_entries":
            return lst([lst([_mma(l), _mma(r)]) for l, r in _core.symbol_last_entries(E(a["expr"]))])
        if fn == "symbol_shuffle":
            return _mma(_core.symbol_shuffle(E(a["a"]), E(a["b"])))
        if fn == "coaction":
            return _mma(_core.mpl_coaction(E(a["expr"]), int(a.get("right_weight", -1))))
        if fn == "lift_symbol":
            return _mma(_core.symbol_lift(E(a["expr"]), L(a["vars"])))
        if fn in ("integrable_dimensions", "integrable_basis"):
            pairs = lambda k: [(E(x), E(y)) for x, y in a.get(k, [])]
            args = (L(a["letters"]), int(a["weight"]), L(a.get("first", [])), L(a.get("last", [])), pairs("steinmann"),
                    pairs("adjacency"))
            if fn == "integrable_dimensions":
                return lst([str(v) for v in _core.symbol_constrained_dimensions(*args)])
            return lst([_mma(b) for b in _core.symbol_integrable_basis(*args, int(a.get("max_terms", 2000000)))])
        if fn == "twisted_dlog":
            return _mma(_core.twisted_dlog(E(a["u"]), E(a["z"])))
        if fn == "intersection_number":
            return _mma(_core.intersection_number(E(a["omega"]), E(a["left"]), E(a["right"]), E(a["z"])))
        if fn == "intersection_matrix":
            return mat(_core.intersection_matrix(E(a["omega"]), L(a["left"]), L(a["right"]), E(a["z"])))
        if fn == "intersection_number_2":
            return _mma(_core.intersection_number_2(E(a["u"]), E(a["left"]), E(a["right"]), E(a["z1"]), E(a["z2"]),
                                                    L(a["inner_left"]), L(a["inner_right"])))
        if fn == "decompose_2":
            return lst([_mma(c) for c in _core.intersection_decompose_2(E(a["u"]), E(a["phi"]), L(a["left"]), L(a["right"]),
                        E(a["z1"]), E(a["z2"]), L(a["inner_left"]), L(a["inner_right"]))])
        if fn == "decompose":
            return lst([_mma(c) for c in _core.intersection_decompose(E(a["omega"]), E(a["phi"]), L(a["left"]), L(a["right"]), E(a["z"]))])
        if fn == "connection_matrix":
            return mat(_core.intersection_connection(E(a["u"]), L(a["left"]), L(a["right"]), E(a["z"]), E(a["x"])))
        if fn == "count_masters":
            return str(_core.intersection_critical_points(E(a["omega"]), E(a["z"])))
        if fn == "gauge_transform":
            return mat(_core.de_gauge_transform(Mx(a["A"]), Mx(a["T"]), E(a["x"])))
        if fn == "singular_points":
            out = []
            for pt, rank, res in _core.de_singular_points(Mx(a["A"]), E(a["x"])):
                where = "Infinity" if isinstance(pt, str) else _mma(pt)
                out.append('<|"Point" -> ' + where + ', "Rank" -> ' + str(rank) + ', "Residue" -> ' + mat(res) + "|>")
            return lst(out)
        if fn == "is_fuchsian":
            return boolean(_core.de_is_fuchsian(Mx(a["A"]), E(a["x"])))
        if fn == "is_epsilon_form":
            return boolean(_core.de_is_epsilon_form(Mx(a["A"]), E(a["eps"])))
        if fn == "epsilon_factor":
            return mat(_core.de_epsilon_factor(Mx(a["A"]), E(a["x"]), E(a["eps"])))
        if fn in ("fuchsify", "normalize", "epsilon_form"):
            args = [Mx(a["A"]), E(a["x"])] + ([E(a["eps"])] if fn != "fuchsify" else [])
            A2, T = getattr(_core, "de_" + fn)(*args)
            return lst([mat(A2), mat(T)])
        if fn == "transport":
            mats = [Mx(m) for m in a["A"]]
            r = _core.de_transport(mats, L(a["vars"]), [L(p) for p in a["path"]], Mx(a.get("initial", [])), int(a.get("digits", 30)))
            import re

            def num(t):  # "[m +/- r] + [m +/- r]*I" -> Mathematica numbers at the shown precision
                parts = re.findall(r"\[([^\]]*)\]", t) or [t]
                mids = []
                for q in parts:
                    m = q.split("+/-")[0].strip()
                    mids.append("0" if m == "" else m.replace("e", "*^") + ("`" + str(len(m.replace("-", "").replace(".", ""))) if "." in m else ""))
                if "*I" not in t:
                    return mids[0]
                return mids[0] + " + (" + mids[-1] + ")*I" if len(mids) > 1 else "(" + mids[0] + ")*I"
            rows, cols = r["rows"], r["cols"]
            return lst([lst([num(r["display"][i * cols + j]) for j in range(cols)]) for i in range(rows)])
        if fn == "block_triangular":
            P, sizes = _core.de_block_triangular(Mx(a["A"]))
            return lst([mat(P), lst([str(k) for k in sizes])])
        if fn == "balance":
            pt = lambda t: (E("0"), True) if str(t) in ("Infinity", "DirectedInfinity[1]", "oo") else (E(t), False)
            (p1, i1), (p2, i2) = pt(a["x1"]), pt(a["x2"])
            return mat(_core.de_balance(Mx(a["P"]), p1, i1, p2, i2, E(a["x"])))
        if fn == "hpl_shuffle":
            return _mma(_core.hpl_shuffle_expand(E(a["expr"])))
        if fn == "hpl_at_one":
            return _mma(_core.hpl_at_one([int(l) for l in a["word"]]))
        if fn == "hpl_transform":
            return _mma(_core.hpl_transform([int(l) for l in a["word"]], E(a["x"]), str(a["kind"])))
        if fn == "hpl_series":
            return _mma(_core.hpl_series([int(l) for l in a["word"]], E(a["x"]), int(a["order"])))
        if fn.startswith("cite_"):
            return self._cite_op(fn, a)
        if fn in ("graph_polynomial", "second_polynomial", "forest_polynomial", "polynomial_reduction",
                  "linear_reducible_orders", "lyndon_decompose", "extract_zeros", "to_classical",
                  "symbol_projector", "symbol_antipode", "symbol_cobracket", "classical_q", "g_to_li", "li_to_g",
                  "coproduct", "hyperint", "fibration_basis", "primitive", "g_series", "find_divergences", "dimreg",
                  "hyperint_eps", "feynman_integral"):
            return self._plt_op(fn, a, E, lst)
        if fn == "phi4_period":
            return _mma(_core.phi4_period([(int(u), int(v)) for u, v in a["edges"]]))
        if fn == "graphical_function":
            from .graphical import graphical_function
            return _mma(graphical_function(a["edges"], E(a["z"]), E(a["zbar"]) if a.get("zbar") else None))
        if fn == "graphical_append":
            from .graphical import graphical_append
            return _mma(graphical_append(E(a["expr"]), E(a["z"]), E(a["zbar"]) if a.get("zbar") else None))
        if fn.startswith("svg_"):
            return self._svg_op(fn, a, E)
        if fn.startswith("ssum_") or fn == "zsum_to_ssum":
            return self._ssum_op(fn, a, E, lst)
        if fn == "svhpl" or fn.startswith("sv_") or fn.startswith("kn_") or fn in ("hpl_coefficient", "zsum_generating", "zsum_stuffle", "zeta_reg"):  # noqa: E501
            return self._sv_op(fn, a, E, lst)
        if fn == "solve_canonical":
            return lst([_mma(c) for c in _core.de_solve_canonical(Mx(a["A"]), E(a["x"]), E(a["eps"]), Mx(a["boundary"]), int(a["order"]))])
        raise ValueError(f"unknown hep function {fn!r}")

    def _plt_op(self, fn: str, a: dict, E, lst) -> str:
        """Feynman-graph polynomials and polynomial reduction (HyperInt-style), word and symbol tools
        (PolyLogTools-style)."""
        from . import feynman_graph as fg, mpl_tools as mt, symbol_calculus as sc
        edges = lambda: [(int(u), int(v)) for u, v in a["edges"]]
        xs = lambda: [E(t) for t in a["x"]] if a.get("x") else None
        if fn == "graph_polynomial":
            return _mma(fg.graph_polynomial(edges(), xs()))
        if fn == "second_polynomial":
            mom = {int(v): E(p) for v, p in a.get("momenta", [])}
            kin = {E(k): E(v) for k, v in a.get("kinematics", [])}
            return _mma(fg.second_polynomial(edges(), xs(), mom, kin, [E(m) for m in a.get("masses", [])] or None))
        if fn == "forest_polynomial":
            return _mma(fg.forest_polynomial(edges(), [[int(v) for v in P] for P in a["parts"]], xs()))
        if fn == "polynomial_reduction":
            red = fg.polynomial_reduction([E(p) for p in a["polys"]], [E(v) for v in a["vars"]], bool(a.get("fubini", True)),
                                          int(a.get("max_size", -1)))
            return "<|" + ", ".join(lst([_mma(v) for v in k]) + " -> " + ("None" if ps is None else lst([_mma(p) for p in ps]))
                                    for k, ps in red.items()) + "|>"
        if fn == "linear_reducible_orders":
            orders = fg.linear_reducible_orders([E(p) for p in a["polys"]], [E(v) for v in a["vars"]], int(a.get("limit", 1)))
            return lst([lst([_mma(v) for v in o]) for o in orders])
        if fn == "lyndon_decompose":
            return _mma(mt.lyndon_decompose(E(a["expr"]), [E(t) for t in a.get("order", [])]))
        if fn == "extract_zeros":
            return _mma(mt.extract_zeros(E(a["expr"])))
        if fn == "to_classical":
            return _mma(mt.to_classical(E(a["expr"])))
        sym = lambda: E(a["expr"]) if "SB[" in a["expr"] else sc.symbol_of(E(a["expr"]))
        if fn == "symbol_projector":
            return _mma(sc.product_projector(sym()))
        if fn == "symbol_antipode":
            return _mma(sc.antipode(sym()))
        if fn == "symbol_cobracket":
            return _mma(sc.cobracket(sym(), int(a["p"])))
        if fn == "classical_q":
            return "True" if not sc.nonclassical_components(sym()) else "False"
        if fn == "g_to_li":
            return _mma(mt.g_to_li(E(a["expr"])))
        if fn == "li_to_g":
            return _mma(mt.li_to_g(E(a["expr"])))
        if fn == "coproduct":
            return _mma(sc.coproduct_component(E(a["expr"]), [int(p) for p in a["parts"]]))
        from . import hyperlog as hl
        if fn == "hyperint":
            return _mma(hl.hyperint(E(a["expr"]), [E(v) for v in a["vars"]], [E(v) for v in a.get("keep", [])],
                                    bool(a.get("allow_divergent", False)), str(a.get("order", "given"))))
        if fn == "fibration_basis":
            return _mma(hl.fibration_basis(E(a["expr"]), [E(v) for v in a["vars"]]))
        if fn == "primitive":
            return _mma(hl.primitive(E(a["expr"]), E(a["x"])))
        if fn == "g_series":
            return _mma(hl.g_series(E(a["expr"]), E(a["x"]), int(a["order"])))
        if fn == "find_divergences":
            vs = [E(v) for v in a["vars"]]
            return lst(["{" + lst([f"{_mma(v)} -> {'0' if sc[str(v)] > 0 else 'Infinity'}" for v in vs if str(v) in sc]) +
                        f", {_mma(d)}}}" for sc, d in hl.find_divergences(E(a["expr"]), vs, E(a["eps"]))])
        if fn == "dimreg":
            return lst(["{" + _mma(p) + ", " + _mma(g) + "}" for p, g in
                        hl.dimreg(E(a["expr"]), [E(v) for v in a["vars"]], E(a["eps"]))])
        if fn == "hyperint_eps":
            return _series(hl.hyperint_eps(E(a["expr"]), [E(v) for v in a["vars"]], E(a["eps"]), int(a["order"]),
                                           [E(v) for v in a.get("keep", [])], str(a.get("var_order", "auto"))))
        if fn == "feynman_integral":
            mom = {int(v): E(p) for v, p in a.get("momenta", [])}
            kin = {E(k): E(v) for k, v in a.get("kinematics", [])}
            return _series(fg.feynman_integral(
                edges(), mom, kin, [E(m) for m in a.get("masses", [])] or None, [E(p) for p in a.get("powers", [])] or None,
                E(a["dim"]), E(a["eps"]), int(a["order"]), E(a["normalization"])))
        raise ValueError(f"unknown hep function {fn!r}")

    def _svg_store(self) -> dict:
        if not hasattr(self, "_svg_vectors"):
            self._svg_vectors, self._svg_count = {}, 0
        return self._svg_vectors

    def _svg_pack(self, e) -> str:
        """Keep e in the session; Mathematica gets SVGVector[id, number of terms] and sends the symbol svgVec<id> back."""
        import os
        store = self._svg_store()
        self._svg_count += 1
        key = f"{os.getpid()}n{self._svg_count}"
        store[f"svgVec{key}"] = e
        n = len(getattr(e, "args", ()) or ()) if str(getattr(e, "kind", "")).lower().endswith("add") else 1
        return f'WolfSymb`SVGVector["{key}", {n}]'

    def _svg_unpack(self, e):
        from . import api
        from .errors import UnsupportedDomainError
        names = {x: str(x) for x in api.free_symbols(e) if str(x).startswith("svgVec")}
        if not names:
            return e
        store = self._svg_store()
        for n in names.values():
            if n not in store:
                raise UnsupportedDomainError(f"SVGVector {n[6:]} is not in this session (released, or the session was restarted)")
        return api.substitute(e, {x: store[n] for x, n in names.items()})

    def _svg_op(self, fn: str, a: dict, E) -> str:
        """Single-valued multiple polylogarithms with arbitrary letters (wolfsymb.sv_mpl)."""
        from . import sv_mpl as sv
        out = self._svg_pack if a.get("packed") else _mma
        if fn == "svg_product":
            return out(sv.sv_product(*[E(x) for x in a["factors"]]))
        if fn == "svg_release":
            store, ids = self._svg_store(), a.get("ids")
            n = len(store)
            for k in list(store) if ids is None else ids:
                store.pop(f"svgVec{k}", None)
            return str(n - len(store))
        e = E(a["expr"])
        zb = E(a["zbar"]) if a.get("zbar") else None
        point = lambda: "oo" if a["point"] == "inf" else E(a["point"])
        if fn == "svg_expand":
            return out(sv.sv_expand(e, zb))
        if fn == "svg_pack":
            return self._svg_pack(e)
        if fn == "svg_unpack":
            return _mma(e)
        if fn == "svg_shuffle":
            return out(sv._core.svg_shuffle(e))
        if fn == "svg_weight":
            return "<|" + ", ".join(f"{w} -> {out(p)}" for w, p in sv.sv_weight(e).items()) + "|>"
        if fn == "svg_map":
            return out(sv.sv_map(e))
        z = E(a["z"])
        if fn == "svg_dz":
            return out(sv.sv_dz(e, z, zb))
        if fn == "svg_dzbar":
            return out(sv.sv_dzbar(e, z, zb))
        if fn == "svg_conjugate":
            return out(sv.sv_conjugate(e, z, zb))
        if fn == "svg_shift":
            return out(sv.sv_shift(e, z, point()))
        if fn == "svg_series":
            return out(sv.sv_series(e, z, point(), int(a["order"]), E(a["L"]), zb))
        if fn == "svg_integrate":
            return out(sv.sv_integrate(e, z, str(a.get("wrt", "z")), zb))
        if fn == "svg_plane_integral":
            reg, coeffs = a.get("regularization") or None, a.get("coefficients") or False
            radii = {("oo" if p == "inf" else E(p)): E(l) for p, l in a.get("log_radii") or []}
            if a.get("external"):
                r = sv.sv_plane_integral_sv(e, z, E(a["external"]), zb, E(a["external_bar"]) if a.get("external_bar") else None,
                                            reg, coeffs, radii)
            else:
                r = sv.sv_plane_integral(e, z, zb, reg, coeffs, radii)
            if isinstance(r, dict):
                return "<|" + ", ".join(("Infinity" if p == "oo" else _mma(p)) + " -> {" + ", ".join(out(c) for c in cs) + "}"
                                        for p, cs in r.items()) + "|>"
            return "{" + ", ".join(out(c) for c in r) + "}" if coeffs else out(r)
        external = E(a["external"]) if a.get("external") else None
        if fn == "svg_regular_value":
            return out(sv.sv_regular_value(e, z, point(), zb, external))
        if fn == "svg_convolve_log":
            radii = {("oo" if p == "inf" else E(p)): E(l) for p, l in a.get("log_radii") or []}
            return out(sv.sv_convolve_log(e, z, E(a["u"]), zb, radii, external))
        if fn == "svg_fibration":
            return out(sv.sv_fibration(e, z, zb))
        raise ValueError(f"unknown hep function {fn!r}")

    def _cite_op(self, fn: str, a: dict) -> str:
        """The citation registry (wolfsymb.citations): scopes, session uses, BibTeX."""
        import json
        from . import _core, citations as C
        q = lambda s: json.dumps(str(s), ensure_ascii=False)
        keys = lambda ks: "{" + ", ".join(q(k) for k in ks) + "}"
        if fn == "cite_begin":
            return str(_core.cite_begin())
        if fn == "cite_end":
            return keys(_core.cite_end(int(a["id"])))
        if fn == "cite_used":
            return "<|" + ", ".join(f"{q(k)} -> {n}" for k, n in C.used().items()) + "|>"
        if fn == "cite_reset":
            C.reset()
            return "Null"
        if fn == "cite_bibtex":
            ks = a.get("keys")
            return q(C.bibtex(None if ks is None else [str(k) for k in ks], foundations=bool(a.get("foundations", True))))
        if fn == "cite_register":
            return keys(C.register(str(a["bibtex"])))
        if fn == "cite_use":
            C.use(str(a["key"]))
            return "Null"
        raise ValueError(f"unknown hep function {fn!r}")

    def _ssum_op(self, fn: str, a: dict, E, lst) -> str:
        """Nested harmonic sums (wolfsymb.harmonic_sums)."""
        from . import harmonic_sums as hs
        if fn == "ssum_series":
            point = "oo" if a["point"] in ("oo", "inf") else E(a["point"])
            s = hs.ssum_series(E(a["expr"]), E(a["n"]), point, int(a["order"]), str(a.get("parity", "even")))
            return _mma(s.truncate())
        if fn == "ssum_continue":
            return _mma(hs.ssum_continue(E(a["expr"]), E(a["n"]), str(a.get("parity", "even"))))
        if fn == "ssum_mellin":
            return lst([_mma(p) for p in hs.ssum_mellin(a["a"], E(a["x"]))])
        if fn == "ssum_stuffle":
            return _mma(hs.ssum_stuffle(E(a["expr"])))
        if fn == "ssum_diff":
            from .api import diff
            return _mma(diff(hs.zsum_to_ssum(E(a["expr"])), E(a["n"])))
        if fn == "zsum_to_ssum":
            return _mma(hs.zsum_to_ssum(E(a["expr"])))
        raise ValueError(f"unknown hep function {fn!r}")

    def _sv_op(self, fn: str, a: dict, E, lst) -> str:
        """Single-valued HPLs, Koba-Nielsen shifts, nested sums and regularised MZVs (wolfsymb.hpl_algebra)."""
        from . import hpl_algebra as sv
        W = lambda k="word": [int(l) for l in a[k]]
        conv = str(a.get("convention", "H"))
        zb = E(a["zbar"]) if a.get("zbar") else None
        word = lambda w: "{" + ", ".join(str(int(l)) for l in w) + "}"
        assoc = lambda d: "<|" + ", ".join(f"{word(k)} -> {_mma(c)}" for k, c in sorted(d.items(), key=lambda kv: (len(kv[0]), kv[0]))) + "|>"
        if fn == "svhpl":
            return _mma(sv.svhpl(W(), E(a["z"]), conv, zb))
        if fn == "sv_reduce":
            return _mma(sv.sv_reduce(E(a["expr"]), E(a["z"]), conv, zb))
        if fn == "sv_coefficients":
            return assoc(sv.sv_coefficients(E(a["expr"]), E(a["z"]), conv, zb))
        if fn == "sv_single_valued":
            return "True" if sv.is_single_valued(E(a["expr"]), E(a["z"]), zb) else "False"
        if fn == "sv_shuffle":
            return _mma(sv.sv_shuffle(E(a["expr"])))
        if fn == "sv_expand":
            return _mma(sv.sv_expand(E(a["expr"])))
        if fn == "sv_transform":
            return _mma(sv.sv_transform(W(), E(a["z"]), str(a["kind"]), conv))
        if fn == "sv_transform_table":
            return assoc(sv.sv_transform_table(W(), str(a["kind"]), conv))
        if fn == "sv_rewrite":
            return _mma(sv.sv_rewrite(E(a["expr"]), E(a["z"]), zb))
        if fn == "sv_at_one":
            return _mma(sv.sv_at_one(W(), conv, str(a.get("basis", "mzv"))))
        if fn == "sv_expansion_at_zero":
            return lst([lst([str(p), word(u), word(v), _mma(c)]) for p, u, v, c in sv.sv_expansion_at_zero(W(), conv)])
        if fn == "sv_series":
            return _mma(sv.sv_series(W(), E(a["z"]), str(a.get("point", "0")), E(a["L"]), conv, zb))
        if fn == "sv_diagonal":
            return _mma(sv.sv_diagonal(W(), E(a["n"]), E(a["L"]), conv))
        if fn == "sv_dz":
            return _mma(sv.sv_dz(E(a["expr"]), E(a["z"]), conv))
        if fn == "sv_dzbar":
            return _mma(sv.sv_dzbar(E(a["expr"]), E(a["z"]), conv))
        if fn == "sv_word_orbit":
            return lst([word(w) for w in sv.word_orbit(W())])
        if fn == "sv_canonical_word":
            return word(sv.canonical_word(W()))
        if fn == "kn_shift":
            return _mma(sv.kn_shift(E(a["expr"]), E(a["z"]), E(a["s"]), E(a["t"]), str(a.get("kind", "z")), conv))
        if fn == "kn_crossing":
            return _mma(sv.kn_crossing(E(a["expr"]), E(a["z"]), E(a["s"]), E(a["t"]), str(a["kind"]), conv))
        if fn == "kn_symmetrize":
            return _mma(sv.kn_symmetrize(E(a["expr"]), E(a["z"]), conv))
        if fn == "hpl_coefficient":
            return _mma(sv.hpl_coefficient(W(), E(a["n"])))
        if fn == "zsum_generating":
            return _mma(sv.zsum_generating(W("b"), E(a["x"])))
        if fn == "zsum_stuffle":
            return _mma(sv.zsum_stuffle(E(a["expr"])))
        if fn == "sv_n":
            from . import api
            return to_mathematica_text(api.evaluate(E(a["expr"]), backend="arb", digits=int(a.get("digits", 20))))
        if fn == "zeta_reg":
            return _mma(sv.zeta_reg(int(a["n"]), W("b"), E(a["eps"])))
        raise ValueError(f"unknown hep function {fn!r}")

    def eta_reflect_op(self, req: dict) -> dict:
        """{"op": "eta_reflect", "word": [s1..sk], "form": "minus_u" | "minus_u_plus_i", "var": "u"}:
        eta(u, word) through eta(-u, w) (or eta(-u + I, w)), etaPeriodic[k, u] and MZVs (wolfsymb.eta_reflect)."""
        from . import api
        from .eta_reflect import eta_reflect
        try:
            word = _words_in(req, [req["word"]])[0]
            weight = sum(map(abs, word))
            problem = _weight_problem(weight, bool(req.get("allow_slow")))
            if problem:
                return {"ok": False, "error": _reject([{"index": 0, "word": word, "shift": 0, "depth": 0,
                        "weight": weight, "code": problem[0], "reason": problem[1], "fix": problem[2]}])}
            res = eta_reflect(word, u=api.symbol(str(req.get("var", "u"))), form=str(req.get("form", "minus_u")))
            return {"ok": True, "output": _mma(res.to_expr())}
        except Exception as ex:  # noqa: BLE001
            code = getattr(ex, "code", None)
            return {"ok": False, "error": {"code": code if isinstance(code, str) and code.startswith("E_ETA") else "E_ETA",
                                           "message": f"{type(ex).__name__}: {ex}"}}

    # ------------------------------------------------------------ session state

    def definitions(self) -> list:
        """[{name, kind, rules, memo}] of the session's global bindings (previousResult excluded): kind
        "function" (rules = general definitions and clauses, memo = values stored for literal arguments,
        f[2] = ... or f[n_] := f[n] = ...) or "value"."""
        out = []
        UF = UserFunctionType()
        for name, v in sorted(self.it.env.items()):
            if name == "previousResult" or v is _NOTHING:
                continue
            if isinstance(v, UF):
                fs = [v] + list(v.others.values())
                rules = sum((f.body is not None) + len(f.clauses) for f in fs) + len(v.var_clauses)
                out.append({"name": name, "kind": "function", "rules": rules, "memo": sum(len(f.cases) for f in fs)})
            else:
                out.append({"name": name, "kind": "value", "rules": 1, "memo": 0})
        return out

    _STATE = ("env", "assumed", "generators", "index_ranges", "default_range", "defined_at")

    def save(self, path: str) -> dict:
        """Write the session's definitions, values and memo tables to path (pickle; the file is written
        next to path and renamed, so an interrupted save keeps the previous file)."""
        import os
        import pickle
        state = {k: getattr(self.it, k) for k in self._STATE if hasattr(self.it, k)}
        state["env"] = {k: v for k, v in state["env"].items() if k != "previousResult"}
        from . import __version__
        tmp = path + ".tmp"
        with open(tmp, "wb") as f:
            pickle.dump({"format": "wolfsymb-session/1", "version": __version__, "state": state}, f,
                        protocol=pickle.HIGHEST_PROTOCOL)
        os.replace(tmp, path)
        return {"path": path, "bytes": os.path.getsize(path), "definitions": len(state["env"])}

    def restore(self, path: str) -> dict:
        """Load a file written by save (only files you wrote: pickle runs code from the file). The saved
        bindings replace those of the same names; other definitions of the session stay."""
        import pickle
        with open(path, "rb") as f:
            data = pickle.load(f)  # noqa: S301 - a session file written by save()
        if not isinstance(data, dict) or data.get("format") != "wolfsymb-session/1":
            raise ValueError(f"{path} is not a WolfSymb session file")
        state = data["state"]
        self.it.env.update(state.pop("env"))
        for k, v in state.items():
            cur = getattr(self.it, k, None)
            if isinstance(cur, dict) and isinstance(v, dict):
                cur.update(v)
            elif isinstance(cur, set) and isinstance(v, set):
                cur |= v
            else:
                setattr(self.it, k, v)
        self.it.generation += 1          # memoised calls see the restored definitions
        return {"path": path, "definitions": len(self.it.env) - ("previousResult" in self.it.env),
                "version": data.get("version")}

    def check(self, text: str) -> dict:
        """Conversion report of Mathematica input, without evaluating it: per head that is not translated
        as is, its status and message, and whether the session defines it."""
        from .convert import convert_report
        rep = convert_report(text, source="<mathematica>")
        UF = UserFunctionType()
        heads = {}
        for d in rep["diagnostics"]:
            h = d.get("head")
            if not h or h in heads:
                continue
            heads[h] = {"head": h, "status": d["status"], "kind": d.get("kind"), "message": d.get("message", ""),
                        "session": isinstance(self.it.env.get(h), UF)}
        return {"status": rep["status"], "executable": rep["executable"], "heads": list(heads.values())}

    def handle(self, req: dict) -> dict:
        op = req.get("op", "eval")
        if op == "eval":
            out = self.eval(req.get("input", ""), req)
        elif op == "definitions":
            out = {"ok": True, "output": self.definitions()}
        elif op == "defined":
            UF = UserFunctionType()
            out = {"ok": True, "output": [isinstance(self.it.env.get(n), UF) or
                                          (n in self.it.env and n != "previousResult") for n in req.get("names", [])]}
        elif op in ("save", "restore", "check", "analog", "convert"):
            try:
                if op == "convert":
                    from .convert import convert_report
                    rep = convert_report(req.get("input", ""), source="<mathematica>")
                    out = {"ok": True, "output": {"script": rep["script"], "executable": rep["executable"],
                                                  "heads": self.check(req.get("input", ""))["heads"]}}
                elif op == "analog":
                    names, system = req.get("names", []), req.get("system") or []
                    out = {"ok": True, "output": [analog(n, system[i] if i < len(system) else None)
                                                  for i, n in enumerate(names)]}
                elif op == "check":
                    out = {"ok": True, "output": self.check(req.get("input", ""))}
                else:
                    out = {"ok": True, "output": getattr(self, op)(str(req["path"]))}
            except Exception as ex:  # noqa: BLE001 - reported as a payload
                from .errors import error_payload
                out = {"ok": False, "error": error_payload(ex)}
        elif op == "help":
            from .reference import help_text
            try:
                out = {"ok": True, "output": help_text(name=req.get("name", ""), full=bool(req.get("full")))}
            except KeyError as ex:
                out = {"ok": False, "error": {"code": "E_UNKNOWN_FUNCTION", "message": ex.args[0]}}
        elif op == "names":
            out = {"ok": True, "output": wfunctions()}
        elif op in _ETA_OPS:
            out = self.eta_op(op, req)
        elif op == "eta_reflect":
            out = self.eta_reflect_op(req)
        elif op == "ping":
            from . import __version__
            out = {"ok": True, "output": __version__}
        else:
            out = {"ok": False, "error": {"code": "E_USAGE", "message": f"unknown op {op!r}"}}
        out["id"] = req.get("id")
        return out


# ---------------------------------------------------------------- the W-functions

# Mathematica heads the package does not wrap: structure, assignment, control flow, display.
_NOT_WRAPPED = {"Plus", "Times", "Power", "Divide", "List", "Equal", "Unequal", "Less", "Greater", "LessEqual",
                "GreaterEqual", "And", "Or", "Rule", "RuleDelayed", "ReplaceAll", "ReplaceRepeated", "SameQ",
                "Set", "SetDelayed", "CompoundExpression", "Module", "Block", "With", "Function", "If", "Which",
                "While", "For", "Do", "AddTo", "SubtractFrom", "TimesBy", "DivideBy", "AppendTo", "PrependTo",
                "Increment", "PreIncrement", "Decrement", "PreDecrement", "Apply", "Part", "Silent", "Subscript",
                "Clear", "ClearAll", "Remove", "Unset", "Complex", "Out", "Condition", "MessageName", "Pattern",
                "Blank", "BlankSequence", "BlankNullSequence", "Return", "MapApply", "ParallelMap", "Assuming",
                "ParallelTable", "ParallelSum", "ParallelDo", "Not", "Print", "Echo", "Map", "Select", "Table"}


def wfunctions() -> list:
    """[(Mathematica name, WolfSymb name)] for the package's W-functions (WIntegrate, WSimplify, ...):
    Mathematica heads that the converter maps to a WolfSymb built-in, operation or binder form."""
    from . import convert
    from .reference import help_index
    from .script import BUILTINS, SPECIAL
    targets = set(BUILTINS) | set(SPECIAL) | {"integrate", "sum", "product", "series", "lim", "diff", "assuming",
                                              "dsolve"}
    candidates = set(convert._SAME) | set(convert._SPECIAL) | set(convert._PLOTS)
    for k in list(BUILTINS) + list(SPECIAL):
        if k[:1].isalpha():
            candidates.add(k[0].upper() + k[1:])
    for name, r in help_index()["functions"].items():
        for a in r.get("aliases", []):
            if a[:1].isupper() and a.isidentifier() and "_" not in a:
                candidates.add(a)
    x, y = {"atom": "sym", "value": "x"}, {"atom": "sym", "value": "y"}
    spec = {"head": "List", "args": [x, {"atom": "int", "value": "0"}, {"atom": "int", "value": "1"}]}
    shapes = [[x, y], [x], [x, spec], [x, spec, {"head": "List", "args": [y] + spec["args"][1:]}],
              [x, {"head": "Rule", "args": [x, {"atom": "int", "value": "0"}]}], [{"head": "Equal", "args": [x, y]}, x, y]]
    shapes.append([{"head": "List", "args": []}, {"head": "List", "args": [{"atom": "int", "value": "2"}]*2}])
    out = []
    for m in sorted(candidates - _NOT_WRAPPED):
        if not m.isidentifier() or "_" in m:
            continue
        for args in shapes:                      # the first argument shape the converter accepts
            try:
                tree = convert.conv({"head": m, "args": args})
            except Exception:  # noqa: BLE001
                continue
            head = tree.get("head")
            if head in ("assuming", "withDomain") and len(tree["args"]) == 2:
                head = tree["args"][1].get("head")
            if head in targets and head != "mmaUnsupported" and not m.startswith("Mma"):
                out.append((m, head))
                break
    return out


# ---------------------------------------------------------------- server

def _peak_rss() -> int:
    """Peak resident memory of this process in bytes."""
    import resource
    peak = resource.getrusage(resource.RUSAGE_SELF).ru_maxrss
    return peak if sys.platform == "darwin" else peak * 1024


class Server:
    """The request loop. A reader thread takes the requests from stdin: "stats" and "cancel" are answered at
    once, also while a request runs (the kernel releases the GIL in long calls); the others run one by one in
    the main thread inside an abort scope. A request with "heartbeat": s > 0 gets progress lines every s
    seconds while it runs, {"id", "event": "progress", "elapsed", "cpu", "rss", "peak_rss", "stack"}, and
    {"id", "event": "print", "text"} lines with its printed output as it appears. Every line is one JSON
    object; the reply of a request is the line with its id and no "event"."""

    def __init__(self, out=None):
        import queue
        import threading
        self.session = Session()
        self.out = out if out is not None else sys.stdout
        self.lock = threading.Lock()
        self.queue = queue.Queue()
        self.current = None           # {"id", "op", "started", "cpu", "controller"} of the running request
        self.served = 0
        self.status_file, self.status_interval, self._status_thread = None, 2.0, None
        self._status_stop = threading.Event()
        self.profiling, self.profile_interval = False, 0.01
        self._worker = None
        import os
        if os.environ.get("WOLFSYMB_STATUS_FILE"):
            self.configure({"status_file": os.environ["WOLFSYMB_STATUS_FILE"]})
        self._control = None

    def send(self, obj: dict) -> None:
        text = json.dumps(obj, ensure_ascii=False)
        with self.lock:
            self.out.write(text + "\n")
            self.out.flush()

    def snapshot(self) -> dict:
        """Elapsed and CPU seconds of the running request, resident and peak memory, and the user functions
        the main thread is inside (outermost first, with their small arguments)."""
        import time
        from . import api
        cur = self.current
        out = {"busy": cur["id"] if cur else None, "rss": api.resident_memory(), "peak_rss": _peak_rss(),
               "requests": self.served, "definitions": sum(1 for k in self.session.it.env if k != "previousResult")}
        if cur:
            w = self.where()
            out.update({"op": cur["op"], "elapsed": round(time.monotonic() - cur["started"], 3),
                        "cpu": round(time.process_time() - cur["cpu"], 3), "stack": w["functions"], "where": w})
        return out

    def stack(self, limit: int = 12) -> list:
        return self.where(limit)["functions"]

    _PLUMBING = ("script.py", "mathematica_bridge.py", "patterns.py", "threading.py", "__main__.py")

    def where(self, limit: int = 12) -> dict:
        """Where the main thread is now, read from its Python frames by the calling thread (nothing is recorded
        while computing, so this costs nothing until asked):
          statement   the top-level statement being run (WolfSymb text of the converted input) and its line
          functions   the user functions it is inside, outermost first, with their small arguments
          operations  the innermost script operations (heads of the expressions being evaluated)
          python      the innermost WolfSymb library frames, "module.function:line", innermost last
          native      the kernel (C++) operation running now, if any ("_core.together"), else None
          code        the source line of the innermost library frame"""
        import linecache
        import re
        import threading
        from . import api
        UF = UserFunctionType()
        frame = sys._current_frames().get(self._worker or threading.main_thread().ident)
        calls, heads, lib, statement = [], [], [], None
        top = frame
        while frame is not None:
            code = frame.f_code
            name = code.co_name
            fn = code.co_filename
            if fn.endswith("script.py"):
                if name == "apply" and "vals" in code.co_varnames:
                    f = frame.f_locals.get("f")
                    if isinstance(f, UF):
                        args = []
                        for v in frame.f_locals.get("vals") or []:
                            small = isinstance(v, (int, bool)) or (isinstance(v, api.Expr) and v.kind in ("number", "symbol"))
                            args.append(str(v)[:24] if small else "…")
                        calls.append(f"{f.name}[{', '.join(args)}]")
                elif name == "_eval" and len(heads) < 64:
                    t = frame.f_locals.get("t")
                    if isinstance(t, dict) and isinstance(t.get("head"), str):
                        heads.append(t["head"])
                elif name == "statement" and statement is None:
                    src = frame.f_locals.get("src")
                    if isinstance(src, str):
                        statement = {"text": src[:300], "line": getattr(self.session.it, "lineno", None)}
            elif "/wolfsymb/" in fn and not fn.endswith(self._PLUMBING) and len(lib) < 8:
                mod = fn.rsplit("/wolfsymb/", 1)[1][:-3].replace("/", ".")
                lib.append((f"{mod}.{name}:{frame.f_lineno}", fn, frame.f_lineno))
            frame = frame.f_back
        calls.reverse()
        if len(calls) > limit:
            calls = calls[:limit // 2] + ["…"] + calls[-limit // 2:]
        ops = []
        for h in heads:                     # innermost first; drop structural heads and repeats
            if h in ("block", "void", ":=", "local", "list") or (ops and ops[-1] == h):
                continue
            ops.append(h)
            if len(ops) >= 6:
                break
        ops.reverse()
        native, code_line = None, None
        if lib:
            code_line = linecache.getline(lib[0][1], lib[0][2]).strip()[:200] or None
        if top is not None:
            line = linecache.getline(top.f_code.co_filename, top.f_lineno)
            m = re.search(r"_core\.(\w+)", line)
            if m:
                native = "_core." + m.group(1)
        return {"statement": statement, "functions": calls, "operations": ops,
                "python": [x[0] for x in reversed(lib)], "native": native, "code": code_line}

    # ---------------------------------------------------------------- sampling profile and status file

    def _sample_key(self):
        """(innermost user function, innermost operation, library location, native op, inclusive functions)."""
        w = self.where(limit=1000)
        fns = [f.split("[", 1)[0] for f in w["functions"] if f != "…"]
        return (fns[-1] if fns else None, w["operations"][-1] if w["operations"] else None,
                w["python"][-1] if w["python"] else None, w["native"], fns)

    def _profile_loop(self, stop, interval, prof):
        import collections
        for k in ("functions", "inclusive", "operations", "python", "native"):
            prof.setdefault(k, collections.Counter())
        while not stop.wait(interval):
            if self.current is None:
                continue
            try:
                fn, op, py, nat, fns = self._sample_key()
            except Exception:  # noqa: BLE001 - a frame vanished while being read
                continue
            prof["samples"] = prof.get("samples", 0) + 1
            prof["functions"][fn or "(top level)"] += 1
            for f in set(fns):
                prof["inclusive"][f] += 1
            if op:
                prof["operations"][op] += 1
            prof["python"][py or "(interpreter)"] += 1
            prof["native"][nat or "(Python)"] += 1

    @staticmethod
    def _profile_summary(prof, interval) -> dict:
        n = prof.get("samples", 0)
        out = {"samples": n, "interval_ms": round(interval * 1000, 3)}
        for k in ("functions", "inclusive", "operations", "python", "native"):
            c = prof.get(k)
            if c:
                out[k] = [[name, round(cnt / n, 4)] for name, cnt in c.most_common(12)] if n else []
        return out

    def _status_loop(self):
        import os
        import time
        while not self._status_stop.wait(self.status_interval):
            path = self.status_file
            if not path:
                continue
            doc = {"time": time.time(), "pid": os.getpid(), **self.snapshot()}
            cur = self.current
            if cur is not None:
                doc["input"] = cur.get("input")
                prof = cur.get("profile")
                if prof is not None:
                    doc["profile"] = self._profile_summary(prof, self.profile_interval)
            try:
                tmp = path + ".tmp"
                with open(tmp, "w") as f:
                    json.dump(doc, f, ensure_ascii=False, indent=1)
                os.replace(tmp, path)
            except OSError:
                pass

    # ---------------------------------------------------------------- control directory (no stdin needed)

    def _control_setup(self):
        """Register this server in the control directory and watch it for command files, so that a monitor (an
        agent, `wolfsymb monitor`) can reach a server whose client is blocked in a long call. Off with
        WOLFSYMB_CONTROL=0. Files: <pid>.json (registry), <pid>.cmd (a command, JSON), <pid>.reply.json."""
        import atexit
        import os
        import threading
        import time
        if os.environ.get("WOLFSYMB_CONTROL", "1") == "0":
            return
        d = control_dir()
        self._control = os.path.join(d, str(os.getpid()))
        try:
            with open(self._control + ".json", "w") as f:
                json.dump({"pid": os.getpid(), "ppid": os.getppid(), "started": time.time(), "cwd": os.getcwd(),
                           "python": sys.executable, "kind": "mathematica-server"}, f)
        except OSError:
            return
        atexit.register(self._control_cleanup)
        threading.Thread(target=self._control_loop, name="wolfsymb-control", daemon=True).start()
        try:
            from .session_channel import serve_socket
            serve_socket(self, self._control + ".sock")
        except OSError:
            pass                                  # the file channel still works

    def _control_cleanup(self):
        import os
        for ext in (".json", ".cmd", ".reply.json", ".status.json", ".sock"):
            try:
                os.remove(self._control + ext)
            except OSError:
                pass

    def _control_loop(self):
        import os
        import time
        cmd = self._control + ".cmd"
        while True:
            time.sleep(0.5)
            if not os.path.exists(cmd):
                continue
            try:
                taken = cmd + ".taken"
                os.replace(cmd, taken)
                text = open(taken).read().strip()
                os.remove(taken)
                req = json.loads(text) if text else {"op": "where"}
                if isinstance(req, str):
                    req = {"op": req}
                op = req.get("op", "where")
                if op == "monitor":            # status file next to the registry, profile optional
                    req = {"op": "configure", "status_file": self._control + ".status.json",
                           "status_interval": req.get("interval", self.status_interval),
                           **({"profile": req["profile"]} if "profile" in req else {})}
                    op = "configure"
                if op in ("where", "stats", "configure", "cancel"):
                    out = self.control({**req, "op": op})
                else:                              # every side-channel operation (wolfsymb.session_channel)
                    from .session_channel import dispatch
                    out = dispatch(self, {**req, "op": op})
                if op != "stats":
                    out["stats"] = self.snapshot()
                    cur = self.current
                    if cur is not None and cur.get("input"):
                        out["input"] = cur["input"]
                out["time"] = time.time()
                tmp = self._control + ".reply.tmp"
                with open(tmp, "w") as f:
                    json.dump(out, f, ensure_ascii=False, indent=1, default=str)
                os.replace(tmp, self._control + ".reply.json")
            except Exception:  # noqa: BLE001 - a malformed command must not stop the watcher
                continue

    def configure(self, req: dict) -> dict:
        """{"op": "configure", "status_file": path or null, "status_interval": s, "profile": bool,
        "profile_interval_ms": ms}: the status file (rewritten every status_interval seconds with the snapshot,
        where the computation is and the profile so far) and sampling profiles of later requests."""
        import threading
        if "status_interval" in req:
            self.status_interval = max(0.2, float(req["status_interval"]))
        if "profile" in req:
            self.profiling = bool(req["profile"])
            cur = self.current
            if self.profiling and cur is not None and cur.get("profile") is None and cur.get("op") == "eval":
                cur["profile"] = prof = {}          # profile the running request from now on
                t = threading.Thread(target=self._profile_loop, args=(cur["stop"], self.profile_interval, prof),
                                     name="wolfsymb-profile", daemon=True)
                cur["sampler"] = t
                t.start()
        if "profile_interval_ms" in req:
            self.profile_interval = max(0.001, float(req["profile_interval_ms"]) / 1000)
        if req.get("system_names"):          # the client's Names["System`*"], for the WXF transport
            from . import _core
            _core.wxf_set_system_names([str(n) for n in req["system_names"]])
            _SYSTEM_NAMES[:] = [len(req["system_names"])]
        if "status_file" in req:
            self.status_file = req["status_file"] or None
            if self.status_file and self._status_thread is None:
                self._status_thread = threading.Thread(target=self._status_loop, name="wolfsymb-status", daemon=True)
                self._status_thread.start()
        return {"status_file": self.status_file, "status_interval": self.status_interval, "profile": self.profiling,
                "profile_interval_ms": self.profile_interval * 1000}

    def control(self, req: dict) -> dict:
        op = req["op"]
        out = {"id": req.get("id"), "event": op, "ok": True}
        if op == "stats":
            out["output"] = self.snapshot()
            return out
        if op == "where":
            cur = self.current
            out["output"] = None if cur is None else {**self.where(), "elapsed": self.snapshot().get("elapsed")}
            if cur is not None and cur.get("profile") is not None:
                out["output"]["profile"] = self._profile_summary(cur["profile"], self.profile_interval)
            return out
        if op == "configure":
            out["output"] = self.configure(req)
            return out
        cur = self.current                                   # cancel
        want = req.get("target")
        if cur is None or (want is not None and want != cur["id"]):
            out["output"] = "idle"
        else:
            cur["controller"].abort()
            from . import api
            api.interrupt_all()                              # kernel calls without an abort check of their own
            out["output"] = f"cancel requested for request {cur['id']}"
        return out

    def reader(self, stream) -> None:
        for line in stream:
            line = line.strip()
            if not line:
                continue
            try:
                req = json.loads(line)
            except json.JSONDecodeError as ex:
                self.send({"ok": False, "error": {"code": "E_PARSE", "message": str(ex)}})
                continue
            if req.get("op") in ("stats", "cancel", "where", "configure"):
                self.send(self.control(req))
                continue
            self.queue.put(req)
            if req.get("op") == "quit":
                return
        self.queue.put(None)

    def serve(self, req: dict) -> None:
        import threading
        if req.get("op") == "side":                 # the side-channel operations, from the client itself
            from .session_channel import dispatch
            ans = dispatch(self, dict(req.get("request") or {}))
            ans["id"] = req.get("id")
            self.send(ans)
            return
        import time
        from . import api
        from .errors import OperationAborted, error_payload
        controller = api.AbortController()
        started, cpu0 = time.monotonic(), time.process_time()
        prof = {} if (self.profiling or req.get("profile")) and req.get("op", "eval") == "eval" else None
        self.current = {"id": req.get("id"), "op": req.get("op", "eval"), "started": started,
                        "cpu": cpu0, "controller": controller, "profile": prof,
                        "input": str(req.get("input", ""))[:300] or None}
        beat = float(req.get("heartbeat") or 0)
        stop = threading.Event()
        self.current["stop"] = stop

        def pulse():
            while not stop.wait(beat):
                text = self.session.take_printed()
                if text:
                    self.send({"id": req.get("id"), "event": "print", "text": text})
                if not stop.is_set():
                    self.send({"id": req.get("id"), "event": "progress", **self.snapshot()})

        ticker = threading.Thread(target=pulse, name="wolfsymb-heartbeat", daemon=True) if beat > 0 else None
        if ticker:
            ticker.start()
        sampler = None
        if prof is not None:
            sampler = threading.Thread(target=self._profile_loop, args=(stop, self.profile_interval, prof),
                                       name="wolfsymb-profile", daemon=True)
            sampler.start()
        try:
            try:
                with api.abort_scope(controller):
                    reply = self.session.handle(req)
            except OperationAborted as ex:          # aborted after the result was made: report the abort
                reply = {"ok": False, "error": error_payload(ex)}
        finally:
            stop.set()
            if ticker:
                ticker.join()
            if sampler:
                sampler.join()
            late = self.current.get("sampler") if self.current else None
            if late is not None:
                late.join()
            last_profile = self.current.get("profile") if self.current else None
            self.current = None
            self.served += 1
        cur_stats = {"wall_s": round(time.monotonic() - started, 6), "cpu_s": round(time.process_time() - cpu0, 6),
                     "rss_after": api.resident_memory(), "peak_rss": _peak_rss()}
        if isinstance(reply, dict):
            reply["stats"] = cur_stats
            prof = prof if prof is not None else last_profile
            if prof is not None:
                reply["profile"] = self._profile_summary(prof, self.profile_interval)
        if not reply.get("ok") and controller.requested:
            reply.setdefault("error", {})["code"] = "E_ABORTED"
            reply["error"]["message"] = "cancelled; the session and its definitions are kept"
        reply["id"] = req.get("id")
        self.send(reply)

    def run(self, stream=None) -> int:
        import threading
        self._worker = threading.get_ident()      # the thread that evaluates: where() reads its frames
        threading.Thread(target=self.reader, args=(stream if stream is not None else sys.stdin,),
                         name="wolfsymb-reader", daemon=True).start()
        while True:
            req = self.queue.get()
            if req is None or req.get("op") == "quit":
                return 0
            self.serve(req)


def control_dir() -> str:
    """The directory where servers register and take commands: WOLFSYMB_CONTROL_DIR, else <tmp>/wolfsymb-<uid>
    (private to the user)."""
    import os
    d = os.environ.get("WOLFSYMB_CONTROL_DIR") or os.path.join(tempfile.gettempdir(), f"wolfsymb-{os.getuid()}")
    os.makedirs(d, mode=0o700, exist_ok=True)
    return d


def main(argv=None) -> int:
    """wolfsymb mathematica-server: JSON requests on stdin, one reply line each (see Server)."""
    server = Server()
    server._control_setup()
    return server.run()


def monitor_main(argv=None) -> int:
    """wolfsymb monitor: the running WolfSymb servers and where each one is, without touching their clients.

        wolfsymb monitor                       every server: pid, busy request, elapsed, where
        wolfsymb monitor PID                   one server, in full (JSON)
        wolfsymb monitor PID --profile on      sample a profile from now on (also of the running request); off
        wolfsymb monitor PID --watch 5         every 5 seconds until interrupted
        wolfsymb monitor PID --status-file     rewrite <control dir>/PID.status.json every 2 s from now on
        wolfsymb monitor PID --cancel          cancel the running request (the session keeps its state)
    """
    import argparse
    import os
    import time
    ap = argparse.ArgumentParser(prog="wolfsymb monitor", description=monitor_main.__doc__.split("\n")[0])
    ap.add_argument("pid", nargs="?", type=int)
    ap.add_argument("--profile", choices=["on", "off"])
    ap.add_argument("--watch", type=float, metavar="SECONDS")
    ap.add_argument("--status-file", action="store_true")
    ap.add_argument("--cancel", action="store_true")
    ap.add_argument("--timeout", type=float, default=5.0)
    a = ap.parse_args(argv)
    d = control_dir()

    def alive(pid):
        try:
            os.kill(pid, 0)
            return True
        except OSError:
            return False

    def ask(pid, req):
        base = os.path.join(d, str(pid))
        reply = base + ".reply.json"
        before = os.path.getmtime(reply) if os.path.exists(reply) else 0
        with open(base + ".cmd.tmp", "w") as f:
            json.dump(req, f)
        os.replace(base + ".cmd.tmp", base + ".cmd")
        end = time.time() + a.timeout
        while time.time() < end:
            if os.path.exists(reply) and os.path.getmtime(reply) > before:
                try:
                    return json.load(open(reply))
                except ValueError:
                    pass
            time.sleep(0.1)
        return {"ok": False, "error": {"message": "no answer (the server may be stuck in a long Python step)"}}

    servers = []
    for name in sorted(os.listdir(d)):
        if name.endswith(".json") and name[:-5].isdigit():
            pid = int(name[:-5])
            if alive(pid):
                servers.append(pid)
            else:
                for ext in (".json", ".cmd", ".reply.json", ".status.json"):
                    try:
                        os.remove(os.path.join(d, f"{pid}{ext}"))
                    except OSError:
                        pass
    if a.pid is None:
        if not servers:
            print(f"no WolfSymb servers registered in {d}")
            return 0
        for pid in servers:
            r = ask(pid, {"op": "where"})
            st, w = r.get("stats", {}), r.get("output") or {}
            busy = st.get("busy")
            line = f"{pid}: " + (f"busy {st.get('elapsed', 0):.0f} s, {st.get('rss', 0) / 2**30:.2f} GB" if busy
                                 else f"idle, {st.get('requests', 0)} requests served")
            if busy:
                line += "  " + " » ".join(w.get("functions") or []) + ("  in " + " » ".join(w["operations"])
                                                                       if w.get("operations") else "")
                if w.get("native"):
                    line += f"  [{w['native']}]"
            print(line)
        return 0
    if a.pid not in servers:
        print(f"no WolfSymb server {a.pid} in {d}; running: {servers}")
        return 1
    if a.cancel:
        print(json.dumps(ask(a.pid, {"op": "cancel"}), indent=1))
        return 0
    if a.profile or a.status_file:
        req = {"op": "monitor" if a.status_file else "configure"}
        if a.profile:
            req["profile"] = a.profile == "on"
        r = ask(a.pid, req)
        print(json.dumps(r.get("output"), indent=1))
        if a.status_file:
            print(f"status file: {os.path.join(d, str(a.pid))}.status.json")
    while True:
        print(json.dumps(ask(a.pid, {"op": "where"}), indent=1, ensure_ascii=False))
        if not a.watch:
            return 0
        time.sleep(a.watch)
