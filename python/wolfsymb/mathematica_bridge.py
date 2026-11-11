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
Requests whose MZV weight (|w| + order for eta_small) needs reduction tables that are not on disk yet, or exceeds
the supported maximum 18, answer E_ETA_WEIGHT (the first is overridden by "allow_slow": true).
"""

from __future__ import annotations

import io
import json
import sys
import tempfile

__all__ = ["Session", "to_mathematica_text", "wfunctions", "main"]

_NOTHING = object()
_MAX_MZV_WEIGHT = 20  # kMaxZetaWeight of cpp/mzv/reduce.hpp


def _mzv_tables_cached(weight: int) -> bool:
    """Whether zeta_reduce can answer a weight-`weight` request without building tables (weights below 10 are
    recomputed in milliseconds; weight w >= 10 is read from ~/.cache/wolfsymb/zeta-v1-L1-w<w>.txt, written once)."""
    import os
    from pathlib import Path
    if os.environ.get("WOLFSYMB_NO_CACHE"):
        return weight < 10
    base = Path(os.environ.get("WOLFSYMB_CACHE_DIR") or Path.home() / ".cache" / "wolfsymb")
    return all((base / f"zeta-v1-L1-w{w}.txt").exists() for w in range(10, weight + 1))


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
        return api.to_mathematica(v)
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


def _series(s) -> str:
    """A truncated series as Normal + O[x]^n (Mathematica reads it back as SeriesData)."""
    from . import api
    text = str(s)
    if "O(" not in text:
        return api.to_mathematica(s.normal())
    order = text[text.rindex("O(") + 2:].rstrip(")")
    base, _, power = order.partition("^")
    return f"{api.to_mathematica(s.normal())} + O[{base}]^{power or 1}"


class Session:
    """One persistent interpreter fed with Mathematica input."""

    def __init__(self):
        from .script import Interpreter
        self.out = io.StringIO()
        self.it = Interpreter(self.out, echo=True)
        self.it.echo_source = False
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

    def eta_op(self, op: str, req: dict) -> dict:
        """The eta-algebra ops of the Mathematica package."""
        from decimal import Decimal
        from . import api
        from .api import I, eta, symbol, zeta, zeta_reduce
        from .eta import EtaAlgebra, eval_words
        try:
            # A request whose tables are not cached starts a build that takes very long (about 15 minutes at weight 16-17,
            # longer above); weights above the supported maximum are refused. Both need "allow_slow" or are errors.
            if op == "zeta_reduce":
                weights = [sum(map(abs, map(int, w))) for w in req["words"]]
            elif op == "eta_small":
                weights = [sum(map(abs, map(int, req["word"]))) + int(req["order"])]
            elif op == "eta_small_batch":
                weights = [sum(map(abs, map(int, item[0]))) + int(item[2]) for item in req["items"]]
            else:
                weights = []
            if weights and max(weights) > _MAX_MZV_WEIGHT:
                return {"ok": False, "error": {"code": "E_ETA_WEIGHT", "message":
                        f"MZV weight {max(weights)} exceeds the supported maximum {_MAX_MZV_WEIGHT}"}}
            if weights and not _mzv_tables_cached(max(weights)) and not req.get("allow_slow"):
                return {"ok": False, "error": {"code": "E_ETA_WEIGHT", "message":
                        f"the reduction tables for MZV weight {max(weights)} are not cached; "
                        'pass "allow_slow": true to build them (very slow, once per machine)'}}
            if op == "zeta_basis":
                from .api import zeta_basis
                w = int(req["weight"])
                if w > _MAX_MZV_WEIGHT:
                    return {"ok": False, "error": {"code": "E_ETA_WEIGHT", "message": f"weight {w} exceeds {_MAX_MZV_WEIGHT}"}}
                return {"ok": True, "output": "{" + ", ".join("{" + ", ".join(map(str, b)) + "}" for b in zeta_basis(w)) + "}"}
            if op == "zeta_reduce":
                vals = [api.to_mathematica(zeta_reduce(zeta(*map(int, w)))) for w in req["words"]]
                return {"ok": True, "output": "{" + ", ".join(vals) + "}"}
            if op == "eta_eval":
                digits = int(req.get("digits", 30))
                words = [[int(a) for a in w] for w in req["words"]]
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
            var_name = str(req.get("var", "u"))
            u = symbol(var_name)
            conv = str(req.get("convention", "QSCWeakCoupling"))
            if var_name == "u" and conv == "QSCWeakCoupling":
                E = self._eta_algebra = getattr(self, "_eta_algebra", None) or EtaAlgebra(u)
            else:
                E = EtaAlgebra(u, convention=conv)
            if op == "eta_small_batch":
                out_items = []
                for w_raw, sh_raw, n_raw in req["items"]:
                    w_i = [int(a) for a in w_raw]
                    sh_i = int(sh_raw)
                    n_i = int(n_raw)
                    s = E.small_u(eta(u + sh_i * I, *w_i), order=n_i)
                    out_items.append("{" + ", ".join(api.to_mathematica(s.coefficient(k)) for k in range(n_i + 1)) + "}")
                return {"ok": True, "output": "{" + ", ".join(out_items) + "}"}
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
                    return {"ok": True, "output": "{" + api.to_mathematica(p) + ", " + api.to_mathematica(m) + "}"}
                else:
                    line_im = api.from_mathematica(str(req.get("line_im", "0")))
                    res = E.half_shift_R(expr, line_im=line_im)
                return {"ok": True, "output": api.to_mathematica(res)}
            word = [int(a) for a in req["word"]]
            n = int(req["order"])
            if op == "eta_small":
                s = E.small_u(eta(u + int(req.get("shift", 1)) * I, *word), order=n)
                return {"ok": True, "output": "{" + ", ".join(api.to_mathematica(s.coefficient(k)) for k in range(n + 1)) + "}"}
            return {"ok": True, "output": _series(E.large_u(eta(u, *word), order=n))}
        except Exception as ex:  # noqa: BLE001
            return {"ok": False, "error": {"code": "E_ETA", "message": f"{type(ex).__name__}: {ex}"}}

    def eta_reflect_op(self, req: dict) -> dict:
        """{"op": "eta_reflect", "word": [s1..sk], "form": "minus_u" | "minus_u_plus_i", "var": "u"}:
        eta(u, word) through eta(-u, w) (or eta(-u + I, w)), etaPeriodic[k, u] and MZVs (wolfsymb.eta_reflect)."""
        from . import api
        from .eta_reflect import eta_reflect
        try:
            word = [int(a) for a in req["word"]]
            weight = sum(word)
            if weight > _MAX_MZV_WEIGHT:
                return {"ok": False, "error": {"code": "E_ETA_WEIGHT", "message":
                        f"MZV weight {weight} exceeds the supported maximum {_MAX_MZV_WEIGHT}"}}
            if not _mzv_tables_cached(weight) and not req.get("allow_slow"):
                return {"ok": False, "error": {"code": "E_ETA_WEIGHT", "message":
                        f"the reduction tables for MZV weight {weight} are not cached; "
                        'pass "allow_slow": true to build them (very slow, once per machine)'}}
            res = eta_reflect(word, u=api.symbol(str(req.get("var", "u"))), form=str(req.get("form", "minus_u")))
            return {"ok": True, "output": api.to_mathematica(res.to_expr())}
        except Exception as ex:  # noqa: BLE001
            return {"ok": False, "error": {"code": "E_ETA", "message": f"{type(ex).__name__}: {ex}"}}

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
        elif op in ("eta_small", "eta_small_batch", "eta_large", "eta_eval", "eta_canonical", "eta_shift",
                    "eta_diff", "eta_sigma", "eta_analytic_split", "eta_half_shift_R", "zeta_reduce", "zeta_basis"):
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
