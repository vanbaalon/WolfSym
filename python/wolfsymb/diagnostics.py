"""Error diagnostics (plan-help §4): the error registry behind the error pages and ``explain``, names
suggested for typos, hints generated from the function specs, and signature checks for calls.

    suggest("integrat")              -> ["integrate", ...]
    usage_hint("ellipticPi")         -> "ellipticPi(n, m) · ellipticPi(n, phi, m)"
    check_call(fn, "integrate", args, kwargs)   -> a UsageError, or None when the call matches
"""

from __future__ import annotations

import difflib
import inspect

from . import errors

__all__ = ["ERRORS", "suggest", "usage_hint", "option_hint", "check_call", "enrich", "guard", "error_page",
           "explain_text"]

# code -> meaning, causes, fixes, example (Python with `w` = wolfsymb, or %ws script; None: not triggered
# by ordinary input). Every class in wolfsymb.errors has an entry (tests/unit/test_errors.py).
ERRORS = {
    "E_MMA_COMPAT": dict(
        meaning="A Mathematica calculation requests unsupported semantics; it was not silently approximated.",
        causes=["An unsupported System function, option, held construct or package dependency."],
        fixes=["Inspect convert_report() for source locations and the retained input tree.",
               "Use a supported form or keep the conversion inert until the dependency is implemented."],
        example='%ws\nmmaUnsupported("NIntegrate", "not implemented")'),
    "E_REPLACE_LIMIT": dict(
        meaning="ReplaceRepeated reached a cycle or exhausted its iteration budget.",
        causes=["Rules cycle between expressions or continue to grow the expression."],
        fixes=["Check rule orientation and termination; set an explicit finite MaxIterations."],
        example='%ws\nreplaceRepeated(x, {x -> y, y -> x})'),
    "E_IO_FORMAT": dict(
        meaning="The data format is unknown, cannot be told from the file, or has no reader or writer yet.",
        causes=["A format name that is not registered (dataFormats() lists them).",
                "A file without a known extension whose first bytes do not identify the format."],
        fixes=["Give the format explicitly: readData(path, \"JSON\") or dataio.read(path, \"CBOR\").",
               "See docs_external/development/data-io-plan.md for the formats still to come."],
        example='%ws\nparseData("a,b", "Parquet")'),
    "E_IO_PARSE": dict(
        meaning="The input is not valid in its data format; the error gives the line, column and byte offset.",
        causes=["Malformed text (a trailing comma, a missing quote, a leading zero), invalid UTF-8, a lone "
                "surrogate in a JSON \\u escape, a duplicate key under \"Duplicates\" -> \"Error\".",
                "Truncated binary data (CBOR, MessagePack) or bytes after the last item."],
        fixes=["Fix the input at the reported position.",
               "For JSON with comments, trailing commas or NaN: \"Lenient\" -> True (lenient=True).",
               "For several CBOR or MessagePack items one after another: \"Sequence\" -> True."],
        example='%ws\nparseData("[1, 2,]", "JSON")'),
    "E_IO_LIMIT": dict(
        meaning="The input exceeds a reading limit: MaxBytes, MaxDepth, MaxElements or MaxExponent.",
        causes=["Deeply nested data, a very large file, or an exact decimal such as 1e999999999."],
        fixes=["Raise the limit explicitly if the input is trusted (\"MaxDepth\" -> 100000, max_depth=...).",
               "Read decimals as machine numbers (\"Numbers\" -> \"Machine\") when exactness is not needed."],
        example='%ws\nparseData("[[[[1]]]]", "JSON", "MaxDepth" -> 2)'),
    "E_IO_TYPE": dict(
        meaning="A value the data format cannot hold under the chosen options; nothing is rounded or dropped "
                "silently.",
        causes=["An exact rational such as 1/3 written as a JSON number; NaN or Infinity in JSON; an integer "
                "beyond 64 bits in MessagePack; a decimal beyond the machine range read as a machine number."],
        fixes=["Choose how to write it: \"Rationals\" -> \"Real\" or \"String\", \"NonFinite\" -> "
               "\"Null\", \"BigIntegers\" -> \"String\"; or a format that holds it exactly (CBOR).",
               "Read such decimals exactly: \"Numbers\" -> \"Exact\"."],
        example='%ws\nformatData(1/3, "JSON")'),
    "E_UNKNOWN": dict(
        meaning="The base code of WolfSymbError; not raised directly.",
        causes=["Code catching `WolfSymbError` sees the specific code of the subclass instead."],
        fixes=["Catch `WolfSymbError` to handle every WolfSymb error; read `err.code` for the kind."],
        example=None),
    "E_PARSE": dict(
        meaning="The text is not a valid expression in the requested dialect.",
        causes=["An unbalanced bracket or a dangling operator.", "Mathematica syntax given to the native dialect "
                "(use `dialect=\"mathematica\"` or `from_mathematica`)."],
        fixes=["The message gives the offset; scripts show a caret under it.", "Write `x^2` or `x**2`, calls with ()."],
        example='w.parse("x +")'),
    "E_DESERIALIZATION": dict(
        meaning="The bytes are not WolfSymb CBOR data, or exceed the size bound.",
        causes=["Data from another program or a truncated file.", "Input larger than `max_bytes`."],
        fixes=["Serialise with `serialize(expr)`; raise `max_bytes` for large trusted data."],
        example='w.deserialize(b"not cbor")'),
    "E_ARITY": dict(
        meaning="A function was called with a number of arguments it does not accept.",
        causes=["A declared function (`function(\"f\", 2)`) called with another count.",
                "A script built-in or user function called with the wrong number of arguments."],
        fixes=["The hint lists the accepted forms (`help(name)` shows them with meanings)."],
        example='w.function("f", 2)(w.symbol("x"))'),
    "E_USAGE": dict(
        meaning="A Python call does not match the function's signature (unknown option, missing or extra argument).",
        causes=["A misspelt keyword option.", "A Mathematica-style option name (`Assumptions`) instead of the "
                "WolfSymb one (`assume`)."],
        fixes=["The hint lists the valid options and the nearest one; `options(name)` describes them."],
        example='w.integrate(w.symbol("x"), w.symbol("x"), asume=None)'),
    "E_SCRIPT": dict(
        meaning="An error found by the script interpreter (a statement it cannot evaluate).",
        causes=["A list function applied to an unsuitable value (`first({})`).", "A malformed special form."],
        fixes=["The message names the line and the statement; `help(name)` shows the accepted forms."],
        example="%ws\nfirst({})"),
    "E_UNKNOWN_FUNCTION": dict(
        meaning="A script calls a name that is neither a built-in nor defined, with arguments that cannot "
                "make a symbolic function (strings, lists, objects).",
        causes=["A typo in a function name.", "A Mathematica name without its WolfSymb spelling."],
        fixes=["`did_you_mean` lists the nearest names; `names(\"*part*\")` searches."],
        example='%ws\nstringLenght("abc")'),
    "E_DECLARATION_CONFLICT": dict(
        meaning="A declaration conflicts with an existing one or with the naming rules.",
        causes=["A symbol name with `_` (FacetIR reads `a_b` as a subscript).", "The same function declared "
                "with another arity or derivative rule."],
        fixes=["Use letters and digits (`ab`, `a1`); declare a function once."],
        example='w.symbol("a_b")'),
    "E_ASSUMPTION": dict(
        meaning="An invalid symbol declaration or inconsistent scoped assumption set.",
        causes=["A misspelt assumption keyword.", "A negated declaration (`positive=False`).",
                "Contradictory sign, rational-interval, integer or exclusion facts in a nested scope."],
        fixes=["Native flags: positive, negative, nonnegative, nonzero, real, integer.",
               "Check interval endpoints: x>=0 includes zero; x>0 excludes it. Nested scopes intersect rather than override.",
               "Use Assumptions.ask for three-valued inference; residual constraints do not imply general satisfiability."],
        example='w.symbol("x", happy=True)'),
    "E_CONTEXT_MISMATCH": dict(
        meaning="Expressions from different contexts (characteristic, conventions) were combined.",
        causes=["A symbol made in `context(characteristic=7)` added to one of the default context."],
        fixes=["Bring one side over with `import_(expr, context)`."],
        example='w.symbol("x") + w.symbol("x", context=w.context(characteristic=7))'),
    "E_EXACTNESS": dict(
        meaning="A Python float or complex was given where an exact number is needed.",
        causes=["`x + 0.5`: floats are never converted silently (0.1 is not 1/10)."],
        fixes=["Write `rational(1, 2)` or `\"1/2\"`; numerical work uses `evaluate(..., backend=\"arb\")`."],
        example='w.symbol("x") + 0.5'),
    "E_DIVISION_BY_ZERO": dict(
        meaning="An exact division by zero.",
        causes=["A denominator that is exactly 0 after L0 simplification."],
        fixes=["Check the denominator; limits (`limit`) handle removable singularities."],
        example='w.symbol("x") / 0'),
    "E_UNSUPPORTED_DOMAIN": dict(
        meaning="The operation is not supported for this input or option value.",
        causes=["An option value outside the supported set (`serialize(format=\"json\")`).",
                "A problem class the algorithm does not cover (the message says which)."],
        fixes=["The message names what is supported; a numerical alternative is often `backend=\"arb\"`."],
        example='w.serialize(w.symbol("x"), format="json")'),
    "E_NOT_ELEMENTARY": dict(
        meaning="The antiderivative is proved not to be elementary (by the transcendental Risch algorithm), and "
                "no special-function answer was found or allowed.",
        causes=["An integrand such as `x^x` or `exp(exp(x)) * x`, whose integral is not an elementary function.",
                "`integrate(f, x, special=False)` for an integral that needs erf, Ei, li, Si, Ci or Li2."],
        fixes=["Integrate with limits (a definite integral), numerically with `backend=\"arb\"`, or allow "
               "special functions (the default `special=True`).", "`err.data[\"proof\"]` states the proof."],
        example='w.integrate(w.parse("x^x"), w.symbol("x"))'),
    "E_UNSUPPORTED_INTERCHANGE": dict(
        meaning="A format or projection cannot represent the value, or is unknown.",
        causes=["An unknown FacetIR projection name.", "A node kind with no serialised form."],
        fixes=["Projections: surface, strict, core, object, latex."],
        example='w.to_text(w.symbol("x"), "bogus")'),
    "E_CONVENTION_REQUIRED": dict(
        meaning="A result depends on a convention that must be stated (no silent defaults, PLAN-V4 §3.6).",
        causes=["`levi_civita` without the metric signature."],
        fixes=["Pass the convention named in the message (for example `signature=-1`)."],
        example='w.tensor.levi_civita(w.tensor.index_space("L", 3))'),
    "E_NUMERICAL_PRECISION": dict(
        meaning="A numerical evaluation could not reach the requested accuracy, or is ill-posed.",
        causes=["Degenerate parameters (a Weierstrass lattice with g2^3 = 27 g3^2).",
                "A numerical integral that does not converge."],
        fixes=["Change the parameters, raise `digits`, or split the range at singular points."],
        example='w.evaluate(w.parse("weierstrassP(1, 3, 1)"), backend="arb")'),
    "E_UNDEFINED": dict(
        meaning="The value is undefined at that point (never silently 0).",
        causes=["`arg(0)`, `atan2(0, 0)`."],
        fixes=["Avoid the point, or take a limit."],
        example='w.evaluate(w.parse("arg(0)"), backend="arb")'),
    "E_BUDGET": dict(
        meaning="The base code of the budget errors; not raised directly.",
        causes=["Catch `BudgetExceeded` to handle every budget."],
        fixes=["`err.partial` holds a valid, incompletely reduced result when there is one."],
        example=None),
    "E_BUDGET_EXPANSION": dict(
        meaning="An expansion would exceed its term budget; it stops before allocating.",
        causes=["`expand(e, max_terms=n)` or `budget=Budget(terms=n)` with a larger result."],
        fixes=["Raise the bound, or work with the factored form; `err.partial` is the unexpanded input."],
        example='w.expand((w.symbol("x") + w.symbol("y") + 1)**20, max_terms=10)'),
    "E_BUDGET_TIME": dict(
        meaning="A computation ran out of its time budget (cooperative checkpoints).",
        causes=["`budget=Budget(seconds=s)` or `time_limit(s)` shorter than the computation."],
        fixes=["Raise the limit, simplify the input, or use a numerical method."],
        example='with w.time_limit(1e-6):\n    w.expand((w.symbol("x") + w.symbol("y") + w.symbol("z") + 1)**60)'),
    "E_BUDGET_MEMORY": dict(
        meaning="A computation would need, or already uses, more memory than its budget.",
        causes=["Exact linear algebra whose predicted working copy or result exceeds `max_bytes=` (default a quarter "
                "of physical memory).",
                "Resident memory of the process above the limit of an enclosing `memory_limit(bytes)` scope."],
        fixes=["Raise `max_bytes=` or the limit, cut the problem first (`independent_rows`, modular methods), or "
               "free memory held by other data."],
        example='w.null_space(w.SparseArray({(0, 0): 1, (0, 2): 3}, (1, 3)), max_bytes=10)'),
    "E_BUDGET_NODES": dict(
        meaning="A result has more distinct DAG nodes than `Budget.nodes` (checked on the result).",
        causes=["`budget=Budget(nodes=n)` smaller than the result."],
        fixes=["Raise the bound; `err.partial` is the result."],
        example='w.expand((w.symbol("x") + w.symbol("y"))**10, budget=w.Budget(nodes=5))'),
    "E_BRANCH_REQUIRED": dict(
        meaning="A value off the principal sheet was asked for without a continuation path.",
        causes=["An Appell or Horn function at a point whose radial path from the origin meets the singular locus "
                "(the point is on a cut of the principal sheet) and the side is not fixed.",
                "A germ, transport or asymptotic expansion asked for another sheet without `path=`."],
        fixes=["Pass a ContinuationPath (`path=`, `hyper_continue`, `hypergeom.multi_continue`) that fixes the side "
               "of the cut; plain calls use the principal branch."],
        example=None),
    "E_PARAMETER_POLE": dict(
        meaning="The function has a pole at these parameter values (e.g. 2F1 with c = 0, -1, -2, ...).",
        causes=["A lower parameter at a non-positive integer without a terminating upper parameter.",
                "2F1 at z = 1 with Re(c - a - b) <= 0 (the series diverges there)."],
        fixes=["Use the regularized function (hypergeometric2F1Regularized), `hypergeom.hyper_laurent` for the "
               "Laurent jet in the parameter, or `hypergeom.hyper_parameter_limit` for a combined limit."],
        example='w.hyper_eval(w.parse("hypergeometric2F1(1, 1, -1, 1/2)"))'),
    "E_RESONANCE": dict(
        meaning="Parameters on a resonant locus: separate connection terms diverge, only their combined limit exists.",
        causes=["c - a - b or a - b an integer in a connection formula of 2F1.",
                "A Horn system whose rank drops at these parameters."],
        fixes=["`hypergeom.hyper_parameter_limit(F, at=1)` computes the combined limit (with its logarithmic terms); "
               "evaluation by `hyper_eval` chooses such routes itself."],
        example=None),
    "E_SINGULAR_SHIFT": dict(
        meaning="A parameter-shift step crosses a singular divisor of the contiguity operators.",
        causes=["Shifting through a parameter value where the inverse shift does not exist."],
        fixes=["Let the planner choose another path, or evaluate by continuation instead of shifts."],
        example=None),
    "E_NO_STABLE_RECURRENCE": dict(
        meaning="No numerically stable direction for the parameter recurrence was found.",
        causes=["Forward recurrence would lose too many digits and no minimal solution is decided.",
                "The requested solution is dominant but forward recurrence is ill-conditioned, or Olver's algorithm "
                "did not reach the accuracy.", "A degenerate recurrence (a leading or trailing coefficient vanishes)."],
        fixes=["Compute independent anchors near the target, or evaluate the target directly (`hyper_eval`, whose "
               "planner chooses another route); `solution=\"minimal\"` when the minimal solution is meant."],
        example=None),
    "E_NO_CERTIFIED_METHOD": dict(
        meaning="No method certifies an enclosure here.",
        causes=["A regime outside Arb's coverage and without a bounded continuation.",
                "A divergent pFq (p > q + 1) evaluated without a summation prescription."],
        fixes=["`hyper_plan(...).explain()` lists the routes and why each failed.",
               "For a divergent series pass `summation=\"mb\"` (Mellin-Barnes, certified for p = q + 2) or "
               "`summation=\"borel\"` (heuristic).",
               "`certified=False` admits heuristic values, marked with the message W_HEURISTIC."],
        example='w.hyper_eval(w.hyper([1, 1, 1], [], w.rational(1, 2)))'),
    "E_BOUNDARY_DATA": dict(
        meaning="Too few anchor values for the order of the recurrence or ODE.",
        causes=["A second-order recurrence with one anchor (and no declared minimal solution)."],
        fixes=["Give as many independent anchors as the order, e.g. y(n0) and y(n0 + 1), declare "
               "`solution=\"minimal\"` with one anchor, or let the planner compute them (`hyper_eval`)."],
        example=None),
    "E_INTERNAL": dict(
        meaning="An internal invariant failed: a bug in WolfSymb.",
        causes=["Not expected from any input."],
        fixes=["Please report it with the input that triggers it."],
        example=None),
    "E_ABORTED": dict(
        meaning="The calculation was aborted on purpose (an AbortController, `abort()` in a script, a host's "
                "stop button). A KeyboardInterrupt, not an Exception.",
        causes=["`controller.abort()` while the computation runs, or before a checkpoint."],
        fixes=["Bindings and expressions stay usable; run the next statement."],
        example='c = w.AbortController()\nc.abort()\nwith w.abort_scope(c):\n    w.check_abort()'),
    "E_CONFIRMATION_REQUIRED": dict(
        meaning="A job's budget is above the policy limit (`confirm_over_seconds`, 4 hours by default), so it was "
                "not started; `data` holds the estimate and the budget.",
        causes=["`jobs.submit(..., budget={\"seconds\": 86400})` without `confirm=True`."],
        fixes=["Ask the user, then resubmit with `confirm=True`, or narrow the problem or the budget."],
        example=None),
    "E_PYTHON": dict(
        meaning="A Python exception that is not a WolfSymb error (reported with its class).",
        causes=["A wrong value type passed through to Python code."],
        fixes=["The class and message say what Python rejected; `help(name)` shows the expected arguments."],
        example=None),
}


def suggest(name: str, extra=(), n: int = 3) -> list:
    """Nearest known names: documented functions and their aliases (Mathematica names map to WolfSymb
    ones, case-insensitively), plus `extra` (script variables, options)."""
    from .reference import _aliases, help_index
    index = help_index()["functions"]
    aliases = _aliases()
    hit = aliases.get(name.lower()) or (name if name in index else None)
    out = [hit] if hit and hit != name else []
    pool = list(index) + list(extra)
    for h in difflib.get_close_matches(name, pool, n=n + 2, cutoff=0.7):
        out.append(h)
    for h in difflib.get_close_matches(name.lower(), list(aliases), n=n, cutoff=0.8):
        out.append(aliases[h])
    seen = []
    for h in out:
        if h not in seen and h != name:
            seen.append(h)
    return seen[:n]


def usage_hint(name: str) -> str | None:
    """The accepted forms of a documented function, one line."""
    from .reference import help_record
    r = help_record(name)
    if not r or not r.get("usage"):
        return None
    return " · ".join(form for form, _ in r["usage"])


def option_hint(name: str, fn, bad: str) -> tuple[str, list]:
    """(hint text, nearest options) for an unknown keyword `bad` of fn."""
    try:
        params = [p for p in inspect.signature(fn).parameters.values()
                  if p.kind in (p.KEYWORD_ONLY, p.POSITIONAL_OR_KEYWORD)]
    except (TypeError, ValueError):
        return f"see options(\"{name}\")", []
    names = [p.name for p in params]
    near = difflib.get_close_matches(bad, names, n=2, cutoff=0.5) or \
        difflib.get_close_matches(bad.lower(), names, n=2, cutoff=0.5)
    text = f"{name} accepts: {', '.join(names)}"
    return text, near


def check_call(fn, name: str, args, kwargs) -> errors.UsageError | None:
    """A UsageError describing why fn(*args, **kwargs) does not match fn's signature, or None."""
    try:
        sig = inspect.signature(fn)
    except (TypeError, ValueError):
        return None
    try:
        sig.bind(*args, **kwargs)
        return None
    except TypeError as ex:
        text = str(ex)
    bad = None
    if "unexpected keyword argument" in text:
        bad = text.split("'")[1] if "'" in text else None
    if bad is not None:
        hint, near = option_hint(name, fn, bad)
        msg = f"{name}: unknown option '{bad}'" + (f"; did you mean {near[0]}?" if near else "")
        return errors.UsageError(msg, where={"function": name, "argument": bad}, hint=hint, did_you_mean=near,
                                 data={"option": bad})
    forms = usage_hint(name) or f"{name}{sig}"
    return errors.UsageError(f"{name}: {text}", where={"function": name}, hint=f"forms: {forms}",
                             data={"given": len(args)})


def enrich(ex: BaseException, name: str, args=()):
    """Fill the payload of a WolfSymb error raised by the function `name`: where.function, a hint
    from the spec (the forms for E_ARITY), the column of a parse error with the text and a caret."""
    if not isinstance(ex, errors.WolfSymbError):
        return ex
    if not isinstance(ex.where, dict) or ex.where is errors.WolfSymbError.where:
        ex.where = {}
    ex.where.setdefault("function", name)
    if ex.hint is None and ex.code in ("E_ARITY", "E_USAGE"):
        forms = usage_hint(name)
        if forms:
            ex.hint = f"forms: {forms}"
    if ex.code == "E_PARSE" and args and isinstance(args[0], str) and "column" not in ex.where:
        import re
        m = re.search(r"at offset (\d+)", ex.message)
        if m and "\n" not in args[0]:
            col = int(m.group(1)) + 1
            ex.where["column"] = col
            ex.data.setdefault("text", args[0])
            if ex.hint is None:
                ex.hint = "\n    " + args[0] + "\n    " + " " * (col - 1) + "^"
    return ex


def guard(fn, name: str):
    """fn with error payloads: WolfSymb errors get where.function and a spec hint; a TypeError from a
    call that does not match the signature becomes a UsageError (E_USAGE) naming the valid options."""
    import functools

    @functools.wraps(fn)
    def call(*args, **kwargs):
        try:
            return fn(*args, **kwargs)
        except errors.WolfSymbError as ex:
            enrich(ex, name, args)
            raise
        except TypeError as ex:
            usage = check_call(fn, name, args, kwargs)
            if usage is not None:
                raise usage from None
            raise
    return call


def _class_of(code: str):
    return next((c for c in errors._BY_NAME.values() if getattr(c, "code", None) == code), None)


def explain_text(code: str) -> str:
    """What an error or message code means: class, meaning, causes, fixes, page."""
    from . import messages
    code = code.strip()
    if code.startswith("W_") or "::" in code:
        c = messages.resolve(code)
        meaning, tags = messages.MESSAGES[c]
        alias = f" (Mathematica: {', '.join(tags)})" if tags else ""
        return f"{c}: message{alias}\n{meaning}\nSuppress: messages.off(\"{c}\") or quiet(\"{c}\")."
    info = ERRORS.get(code)
    if info is None:
        raise KeyError(f"unknown error code '{code}'")
    cls = _class_of(code)
    title = (f"{cls.__name__} ({', '.join(b.__name__ for b in cls.__mro__[1:] if b is not object)})"
             if cls is not None else "a Python exception")
    lines = [f"{code}: {title}", info["meaning"], "Causes:"]
    lines += [f"  - {c}" for c in info["causes"]]
    lines += ["Fixes:"] + [f"  - {f}" for f in info["fixes"]]
    lines.append(f"See: docs_external/errors/{code}.md")
    return "\n".join(lines)


def error_page(code: str, example_output: str | None = None) -> str:
    """The markdown page of an error code (tools/build_reference.py writes docs_external/errors/)."""
    info = ERRORS[code]
    cls = _class_of(code)
    if cls is None:
        head = "**Class:** any exception that is not a WolfSymb error (the payload names its class)"
    else:
        bases = ", ".join(f"`{b.__name__}`" for b in cls.__mro__[1:] if b not in (object, BaseException))
        head = f"**Class:** `{cls.__name__}` ({bases})"
    out = [f"# {code}", "", head, "", info["meaning"], "", "## Causes", ""]
    out += [f"- {c}" for c in info["causes"]]
    out += ["", "## Fixes", ""] + [f"- {f}" for f in info["fixes"]]
    if info["example"]:
        lang = "ws" if info["example"].startswith("%ws") else "python"
        code_text = info["example"].split("\n", 1)[1] if lang == "ws" else info["example"]
        out += ["", "## Example", "", f"```{lang}", code_text, "```"]
        if example_output:
            out += ["", "```text", example_output, "```"]
    out += ["", "## Payload", "",
            "Every error carries `code`, `message`, `where` (function, argument, file, line, column, statement), "
            "`hint`, `did_you_mean`, `doc` and `data`: `err.to_dict()` in Python, `wolfsymb run --json` for "
            "scripts.", "", "[All error codes](index.md)", ""]
    return "\n".join(out)
