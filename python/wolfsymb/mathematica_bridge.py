"""The WolfSymb side of the Mathematica package (mathematica/WolfSymb.wl).

    wolfsymb mathematica-server          (started by the package; JSON lines on stdin/stdout)

Each request {"id": n, "op": "eval", "input": "<Mathematica InputForm>"} is translated by the
Mathematica-to-.ws converter (wolfsymb.convert), evaluated in one persistent script interpreter (so
definitions made in Mathematica, f[x_] := ..., stay available) and answered with
{"id": n, "ok": true, "output": "<InputForm>", "messages": [...], "printed": "..."}; failures answer
{"ok": false, "error": <payload>} with the code, message, hint and suggestions of wolfsymb.errors.
Figures are published into a temporary folder and returned as WolfSymb`Private`figure["dir"].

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
        text = re.sub(r"(?<![`\w$])f2(?![\w$])", "WolfSymb`F2", text)
    return text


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
        digits = max(len(v.real.lstrip("-").replace(".", "").lstrip("0")), 2)
        re = f"{v.real}`{digits}"
        return re if v._im == 0 else f"({re} + {v.imag}`{digits}*I)"
    if hasattr(v, "mathematica_text"):      # associations, Key[...], verbatim forms (wolfsymb.mmacompat)
        return v.mathematica_text(lambda x: to_mathematica_text(x, figure_dir))
    kind = type(v).__name__
    if kind == 'NumericValue':
        from decimal import Decimal
        def component(s):
            parts=s.lower().split('e')
            return parts[0]+f'`{v.digits}'+('*^'+parts[1] if len(parts)>1 else '')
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


class Session:
    """One persistent interpreter fed with Mathematica input."""

    def __init__(self):
        from .script import Interpreter
        self.out = io.StringIO()
        self.it = Interpreter(self.out, echo=True)
        self.it.echo_source = False
        self.it.mathematica_globals = True     # assignments to names no Module/With binds are global
        self.it.mathematica_heads = True       # undefined heads: no W_SPELL; f[{1, 2}] stays f[{1, 2}]
        self.figure_dir = None

    def eval(self, text: str) -> dict:
        from . import messages
        from .convert import Untranslatable, convert_report
        from .errors import error_payload, CompatibilityError
        self.out.seek(0)
        self.out.truncate()
        self.it.compatibility_domains = []
        self.it.compatibility_assumptions = []
        try:
            compatibility = convert_report(text, source="<mathematica>")
            if not compatibility["executable"]:
                issue = next(d for d in compatibility["diagnostics"] if d["status"] == "unsupported")
                error = CompatibilityError(issue["message"], where=issue["where"], data={"diagnostics": compatibility["diagnostics"]})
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
                output = to_mathematica_text(value, self.figure_dir)
            except Untranslatable as ex:
                return {"ok": False, "error": error_payload(ex)}
            except BaseException as ex:  # noqa: BLE001 - OperationAborted too: the session survives
                return {"ok": False, "error": error_payload(ex), "messages": self._messages(before, seen),
                        "printed": self.out.getvalue(), "script": "\n".join(lines)}
        printed = self.out.getvalue()
        if value is not _NOTHING:     # the echo of the value itself is not "printed" output
            printed = "\n".join(printed.splitlines()[:-1])
        return {"ok": True, "output": output, "messages": self._messages(before, seen), "printed": printed,
                "script": "\n".join(lines), "compatibility": {"status": compatibility["status"],
                "executed": True, "validated": False, "diagnostics": compatibility["diagnostics"],
                "domains": self.it.compatibility_domains, "assumptions": self.it.compatibility_assumptions}}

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
                parts = s.lower().split("e")
                return parts[0] + f"`{digits}" + ("*^" + parts[1] if len(parts) > 1 else "")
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
        fn = str(req["fn"])
        a = req.get("args", {})
        E = lambda t: api.from_mathematica(str(t))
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
        if fn == "svhpl":
            return _mma(_core.svhpl([int(l) for l in a["word"]], E(a["z"])))
        if fn == "solve_canonical":
            return lst([_mma(c) for c in _core.de_solve_canonical(Mx(a["A"]), E(a["x"]), E(a["eps"]), Mx(a["boundary"]), int(a["order"]))])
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

    def handle(self, req: dict) -> dict:
        op = req.get("op", "eval")
        if op == "eval":
            out = self.eval(req.get("input", ""))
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

def main(argv=None) -> int:
    """wolfsymb mathematica-server: JSON requests on stdin, one reply line each."""
    session = Session()
    for line in sys.stdin:
        line = line.strip()
        if not line:
            continue
        try:
            req = json.loads(line)
        except json.JSONDecodeError as ex:
            print(json.dumps({"ok": False, "error": {"code": "E_PARSE", "message": str(ex)}}), flush=True)
            continue
        if req.get("op") == "quit":
            break
        print(json.dumps(session.handle(req), ensure_ascii=False), flush=True)
    return 0
