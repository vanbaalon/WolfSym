"""Build the WolfSymb function reference (docs_external/reference) from its sources.

Each source file docs_external/reference/source/<area>.py defines

    GUIDE = dict(name="eta-functions", title="η-functions and zeta values", summary="...",
                 sections=[("Heading", ["eta", "EtaAlgebra", ...]), ...])
    ENTRIES = [entry(...), ...]

and every entry becomes one page, laid out like a Mathematica reference page:
usage, details, definition, examples (executed here: the outputs shown are the
real outputs), algorithms and credits, related functions, guides.

    python tools/build_reference.py            # write the pages and python/wolfsymb/_help.json
    python tools/build_reference.py --check    # run every example, write nothing

The pages are for people; _help.json (schema "wolfsymb-help/1") is the same content as data, shipped in
the package for runtime help (wolfsymb.help) and for agents (plan H0, docs/plan-help.md).
"""

from __future__ import annotations

import ast
import importlib.util
import io
import json
import re
import sys
import traceback
from contextlib import redirect_stdout
from dataclasses import dataclass, field
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
REF = ROOT / "docs_external" / "reference"
SRC = REF / "source"

EXAMPLE_SECTIONS = ["Basic examples", "Scope", "Options", "Applications", "Properties and relations",
                    "Possible issues"]
MAX_OUT = 1200


@dataclass
class Entry:
    name: str                          # page name, e.g. "eta" or "EtaAlgebra.Sigma"
    usage: list                        # [(call signature, description), ...]
    module: str = "wolfsymb"
    details: list = field(default_factory=list)
    definition: str = ""
    examples: dict = field(default_factory=dict)  # section -> [code, ...] (a str may hold "# text" lines)
    algorithms: str = ""               # methods and credits (papers, with links)
    related: list = field(default_factory=list)
    guides: list = field(default_factory=list)
    setup: str = ""                    # code run before the examples (not shown)
    # structured contract (plan H0); rendered only when given, and exported to _help.json
    summary: str = ""                  # one sentence; defaults to the first usage line's description
    args: dict = field(default_factory=dict)       # argument -> "type: meaning"
    options: dict = field(default_factory=dict)    # option -> dict(type=, default=, doc=) or "doc"
    returns: str = ""
    conventions: list = field(default_factory=list)
    errors: dict = field(default_factory=dict)     # error code -> when it is raised
    aliases: list = field(default_factory=list)    # other names: Mathematica, script names
    trust: str = ""                    # how results are checked (verified, certified, exact, heuristic)
    since: str = ""
    status: str = ""                   # implemented (default) | partial (with limits) | experimental
    impl: str = ""                     # dotted path of the implementation, if not module.name


def entry(name, usage, **kw):
    return Entry(name=name, usage=usage, **kw)


# ---------------------------------------------------------------- running examples

def run_ws(code: str, ns: dict) -> list:
    """A script example (first line %ws): run by the .ws interpreter of this entry; the echo is the output."""
    from wolfsymb.script import Interpreter
    text = code.split("\n", 1)[1] if "\n" in code else ""
    buf = io.StringIO()
    it = ns.get("__ws__")
    if it is None:
        it = ns["__ws__"] = Interpreter(buf, echo=True)
        it.echo_source = False
    it.out = buf
    it.run(text.strip("\n") + "\n", "<example>")
    printed = buf.getvalue().rstrip("\n")
    return [("ws", text.strip("\n"))] + ([("print", printed)] if printed else [])


def run_block(code: str, ns: dict) -> list:
    """Executes `code`; returns [(kind, text)] with kind "in", "out", "print" or "note"."""
    if code.startswith("%ws"):
        return run_ws(code, ns)
    out = []
    lines = code.strip("\n").split("\n")
    notes = [ln[2:] for ln in lines if ln.startswith("# ")] if all(ln.startswith("# ") for ln in lines) else []
    if notes:
        return [("note", " ".join(notes))]
    tree = ast.parse(code)
    stmts = tree.body
    shown = code.strip("\n")
    out.append(("in", shown))
    buf = io.StringIO()
    value = None
    with redirect_stdout(buf):
        if stmts and isinstance(stmts[-1], ast.Expr):
            body = ast.Module(body=stmts[:-1], type_ignores=[])
            exec(compile(body, "<example>", "exec"), ns)
            value = eval(compile(ast.Expression(stmts[-1].value), "<example>", "eval"), ns)
        else:
            exec(compile(tree, "<example>", "exec"), ns)
    printed = buf.getvalue().rstrip("\n")
    if printed:
        out.append(("print", printed))
    if value is not None:
        text = str(value)
        if len(text) > MAX_OUT:
            text = text[:MAX_OUT] + " ... (output truncated)"
        out.append(("out", text))
    return out


PRELUDE = "from wolfsymb import *\nimport wolfsymb as ws\nfrom fractions import Fraction"


def fresh_namespace():
    ns: dict = {}
    exec(PRELUDE, ns)
    return ns


# ---------------------------------------------------------------- rendering

# File names: macOS and Windows file systems ignore case, so a page whose name differs from
# another only in case (`Series` and `series`) gets a suffix: Series -> Series-class.md.
FILE_NAMES: dict = {}


def file_name(name: str) -> str:
    return FILE_NAMES.get(name, name)


def assign_file_names(names):
    lower = {}
    for n in names:
        lower.setdefault(n.lower(), []).append(n)
    for group in lower.values():
        for n in group:
            FILE_NAMES[n] = n
        if len(group) > 1:
            for n in group:
                if n != n.lower():
                    FILE_NAMES[n] = n + "-class"


def link(name: str) -> str:
    return f"[`{name}`]({file_name(name)}.md)"


def _option(o):
    if isinstance(o, str):
        return {"type": "", "default": None, "doc": o}
    return {"type": o.get("type", ""), "default": o.get("default"), "doc": o.get("doc", "")}


def render(e: Entry, guides: dict, failures: list, record: dict | None = None) -> str:
    md = [f"# {e.name}", ""]
    for call, desc in e.usage:
        md += [f"> `{call}`  ", f"> {desc}", ">"]
    if md[-1] == ">":
        md.pop()
    md += ["", f"*Module:* `{e.module}`", ""]
    if e.details:
        md += ["## Details", ""] + [f"- {d}" for d in e.details] + [""]
    if e.definition:
        md += ["## Definition", "", e.definition.strip(), ""]
    if e.examples:
        md += ["## Examples", ""]
        ns = fresh_namespace()
        if e.setup:
            exec(e.setup, ns)
        for sec in EXAMPLE_SECTIONS + [s for s in e.examples if s not in EXAMPLE_SECTIONS]:
            if sec not in e.examples:
                continue
            md += [f"### {sec}", ""]
            for code in e.examples[sec]:
                try:
                    parts = run_block(code, ns)
                except Exception as ex:  # an example that raises is shown with its error type
                    parts = [("in", code.strip("\n")), ("error", f"{type(ex).__name__}: {ex}")]
                    if not code.lstrip().startswith("# raises"):
                        failures.append((e.name, code, traceback.format_exc(limit=2)))
                if record is not None:
                    record.setdefault(sec, []).append(parts)
                for kind, text in parts:
                    if kind == "note":
                        md += [text, ""]
                    elif kind == "in":
                        md += ["```python", text, "```"]
                    elif kind == "ws":
                        md += ["```ws", text, "```"]
                    elif kind == "print":
                        md += ["```text", text, "```"]
                    elif kind == "out":
                        md += ["```text", f"= {text}", "```"]
                    else:
                        md += ["```text", f"! {text}", "```"]
                md += [""]
    if e.options:
        md += ["## Options", "", "| Option | Type | Default | Meaning |", "|---|---|---|---|"]
        for name, o in e.options.items():
            o = _option(o)
            cell = lambda t: str(t).replace("|", "\\|")
            md.append(f"| `{name}` | {cell(o['type'])} | `{o['default']!r}` | {cell(o['doc'])} |")
        md += [""]
    if e.returns:
        md += ["## Returns", "", e.returns.strip(), ""]
    if e.conventions:
        md += ["## Conventions", ""] + [f"- {c}" for c in e.conventions] + [""]
    if e.errors:
        md += ["## Errors", ""] + [f"- `{c}`: {w}" for c, w in e.errors.items()] + [""]
    if e.algorithms:
        md += ["## Algorithms and credits", "", e.algorithms.strip(), ""]
    if e.related:
        md += ["## Related functions", "", " · ".join(link(r) for r in e.related), ""]
    if e.guides:
        md += ["## Guides", "", " · ".join(f"[{guides[g]['title']}](guide-{g}.md)" for g in e.guides if g in guides), ""]
    return "\n".join(md).rstrip() + "\n"


def render_guide(g: dict, entries: dict) -> str:
    md = [f"# {g['title']}", "", g["summary"].strip(), ""]
    for heading, names in g["sections"]:
        md += [f"## {heading}", ""]
        for n in names:
            e = entries.get(n)
            desc = e.usage[0][1] if e else ""
            md.append(f"- {link(n)} — {desc}")
        md.append("")
    if g.get("tutorial"):
        md += ["## Tutorial", "", g["tutorial"].strip(), ""]
    return "\n".join(md).rstrip() + "\n"


def load_sources():
    guides, entries, order = {}, {}, []
    sys.path.insert(0, str(ROOT / "tools"))
    for path in sorted(SRC.glob("*.py")):
        spec = importlib.util.spec_from_file_location(f"refsrc_{path.stem}", path)
        mod = importlib.util.module_from_spec(spec)
        spec.loader.exec_module(mod)
        g = getattr(mod, "GUIDE", None)
        if g:
            guides[g["name"]] = g
            order.append(g["name"])
        for e in getattr(mod, "ENTRIES", []):
            if e.name in entries:
                raise SystemExit(f"duplicate reference entry {e.name} ({path.name})")
            entries[e.name] = e
    return guides, entries, order


def render_index(guides, entries, order) -> str:
    md = ["# WolfSymb reference", "",
          "One page per function, laid out like the Mathematica documentation: usage, details, definition, "
          "examples whose outputs are produced by running them, algorithms with credits, related functions. "
          "Start from a guide, or use the alphabetical index.", "", "## Guides", ""]
    for g in order:
        md.append(f"- [{guides[g]['title']}](guide-{g}.md) — {guides[g]['summary'].strip().splitlines()[0]}")
    md += ["", "## All functions", ""]
    for n in sorted(entries, key=str.lower):
        md.append(f"- {link(n)} — {entries[n].usage[0][1]}")
    return "\n".join(md) + "\n"


# ---------------------------------------------------------------- the data index (_help.json)

HELP_JSON = ROOT / "python" / "wolfsymb" / "_help.json"
PROVISIONAL = ROOT / ".build" / "help-provisional.json"


def index_record(e: Entry, guides: dict, examples: dict) -> dict:
    """One function's record: everything a help view or an agent needs, no Markdown layout."""
    def ex(parts):
        d = {}
        for kind, text in parts:
            if kind in ("in", "ws"):
                d["code"] = text
                if kind == "ws":
                    d["lang"] = "ws"
            elif kind in ("out", "print", "error", "note"):
                d[{"out": "output", "print": "printed", "error": "error", "note": "note"}[kind]] = text
        return d
    category = next((guides[g]["name"] for g in e.guides if g in guides), "")
    return {
        "name": e.name, "module": e.module, "impl": e.impl or (f"{e.module}.{e.name}" if e.module else e.name),
        "summary": e.summary or (e.usage[0][1] if e.usage else ""), "usage": [list(u) for u in e.usage],
        "details": e.details, "definition": e.definition.strip(), "args": e.args,
        "options": e.options, "returns": e.returns,
        "conventions": e.conventions, "errors": e.errors, "aliases": e.aliases, "category": category,
        "guides": e.guides, "related": e.related, "trust": e.trust, "since": e.since,
        "status": e.status or "implemented", "algorithms": e.algorithms.strip(),
        "examples": {sec: [ex(p) for p in plist] for sec, plist in examples.items()},
        "setup": e.setup,               # hidden code run (after the index's "prelude") before the Python examples
    }


def _option_docs():
    """docs_external/reference/source/option_docs.py: OPTION_DOCS = {"entry.option": text} for options whose
    meaning is neither common nor in the docstring."""
    path = SRC / "option_docs.py"
    if not path.exists():
        return {}
    ns = {}
    exec(path.read_text(), ns)
    return ns.get("OPTION_DOCS", {})


OPTION_DOCS = _option_docs()


def _extra_aliases():
    path = SRC / "aliases.py"
    ns = {}
    if path.exists():
        exec(path.read_text(), ns)
    return ns.get("ALIASES", {})


EXTRA_ALIASES = _extra_aliases()

COMMON_OPTIONS = {
    "context": "the Context to build in (None: the default context)",
    "budget": "a `Budget` (terms, seconds, nodes) limiting the work; exceeding it raises `BudgetExceeded` with `.partial`",
    "modulus": "a prime p: compute over F_p (None: over Q or Q(i))",
    "digits": "correct significant digits of numerical results",
    "time_limit": "seconds before the evaluation stops with `TimeBudgetExceeded` (None: no limit)",
    "dialect": "the input syntax: \"native\" (FacetIR) or \"mathematica\"",
    "strict": "refuse ambiguous syntax instead of choosing a reading",
    "symbols": "a mapping name -> Expr for identifiers in the text",
    "name": "the display name of the result",
    "backend": "how the result is computed (see the forms above)",
    "variables": "the variables (None: the free symbols)",
    "variable": "the variable the operation acts in",
    "var": "the variable",
    "substitutions": "a mapping symbol -> value applied first",
    "characteristic": "0, or a prime p for arithmetic modulo p",
    "order": "the monomial order (\"lex\", \"grevlex\", ...) or the series order, as in the forms above",
    "terms": "a number of terms",
    "point": "the expansion point",
    "complex": "complex instead of real arithmetic",
    "prec": "working precision in bits",
}


def _jsonable(v):
    if v is None or isinstance(v, (bool, int, float, str)):
        return v
    return repr(v)


def resolve(e: Entry):
    """The Python object an entry documents (None when it is not a callable of the package)."""
    import importlib
    path = e.impl or (e.module + "." + e.name if e.module else e.name)
    parts = path.split(".")
    for cut in range(len(parts), 0, -1):
        try:
            obj = importlib.import_module(".".join(parts[:cut]))
        except ImportError:
            continue
        rest = parts[cut:]
        if rest and rest[0] == parts[cut - 1]:      # module "wolfsymb.polylog", name "polylog.mzv"
            rest = rest[1:]
        try:
            for r in rest:
                obj = getattr(obj, r)
        except AttributeError:
            return None
        return obj
    return None


def option_doc(name: str, fn) -> str:
    doc = (getattr(fn, "__doc__", None) or "")
    for pat in (f"``{name}``", f"`{name}`", f"{name}="):
        i = doc.find(pat)
        if i >= 0:
            start = max(doc.rfind(". ", 0, i), doc.rfind("\n\n", 0, i))
            end = doc.find(". ", i)
            sent = doc[start + 1 if start >= 0 else 0: end + 1 if end >= 0 else len(doc)]
            return " ".join(sent.split())
    return COMMON_OPTIONS.get(name, "")


def auto_options(e: Entry) -> dict:
    """Options from the implementation's signature (names, defaults, annotations); the entry's own option
    texts win. Parameters without a default are arguments, not options."""
    import inspect
    explicit = {k: _option(v) for k, v in e.options.items()}
    fn = resolve(e)
    try:
        sig = inspect.signature(fn) if callable(fn) else None
    except (TypeError, ValueError):
        sig = None
    if sig is None:
        return explicit
    import re
    positional = set()                                  # optional arguments the usage forms show as positional
    for call, _ in e.usage:
        inner = call[call.find("(") + 1: call.rfind(")")] if "(" in call else ""
        for tok in re.split(r"[,\s()\[\]{}|]+", inner):
            if tok and "=" not in tok and tok.isidentifier():
                positional.add(tok)
    out = {}
    for p in sig.parameters.values():
        if p.default is inspect.Parameter.empty or p.kind in (p.VAR_POSITIONAL, p.VAR_KEYWORD):
            continue
        if p.kind != p.KEYWORD_ONLY and p.name in positional and p.name not in explicit:
            continue
        o = explicit.get(p.name, {})
        typ = o.get("type") or ("" if p.annotation is inspect.Parameter.empty else
                                getattr(p.annotation, "__name__", str(p.annotation)).replace("typing.", ""))
        out[p.name] = {"type": typ, "default": _jsonable(p.default),
                       "doc": o.get("doc") or OPTION_DOCS.get(f"{e.name}.{p.name}") or option_doc(p.name, fn)}
    for k, o in explicit.items():                       # documented but not in the signature (**kwargs)
        out.setdefault(k, o)
    return out


def script_aliases(entries) -> dict:
    """{entry name: [script names]} for script builtins that call a documented function."""
    try:
        from wolfsymb.script import BUILTINS
    except Exception:  # noqa: BLE001
        return {}
    import re
    out = {}
    try:
        from wolfsymb.script import SPECIAL
        names = list(BUILTINS) + list(SPECIAL)
    except Exception:  # noqa: BLE001
        names = list(BUILTINS)
    for k in names:
        if k in entries:
            continue
        v = BUILTINS.get(k)
        nm = getattr(v, "__name__", "")
        snake = re.sub(r"(?<=[a-z0-9])([A-Z])", r"_\1", k).lower()     # trigExpand -> trig_expand
        target = nm if (nm and nm != "<lambda>" and nm in entries) else (snake if snake in entries else None)
        if target:
            out.setdefault(target, []).append(k)
    return out


def catalogue_records() -> dict:
    """The numeric and branch data of the built-in math heads (wolfsymb.function_catalogue)."""
    try:
        from wolfsymb import function_catalogue
    except Exception:  # noqa: BLE001 - building without the package
        return {}
    return function_catalogue()


def write_index(entries, guides, order, examples, path=None):
    import wolfsymb
    cat = catalogue_records()
    data = {
        "schema": "wolfsymb-help/1", "version": getattr(wolfsymb, "__version__", ""),
        "prelude": PRELUDE,                 # run before every record's setup and Python examples
        "functions": {}, "guides": {g: {"title": guides[g]["title"], "summary": guides[g]["summary"].strip(),
                                         "sections": [[h, list(n)] for h, n in guides[g]["sections"]]}
                                    for g in order},
    }
    sa = script_aliases(entries)
    for name, e in sorted(entries.items(), key=lambda kv: kv[0].lower()):
        r = index_record(e, guides, examples.get(name, {}))
        if name in sa or name in EXTRA_ALIASES:
            r["aliases"] = sorted(set(r["aliases"]) | set(sa.get(name, [])) | set(EXTRA_ALIASES.get(name, [])))
        if name in cat:
            r["numerics"] = cat[name]
            r["aliases"] = sorted(set(r["aliases"]) | {cat[name]["mathematica"]})
        data["functions"][name] = r
    aliased = {a for r in data["functions"].values() for a in r.get("aliases", [])}
    for name, c in cat.items():                       # heads without a page still answer help
        if name in aliased:                           # documented on a sibling's page: keep its numerics there
            owner = next(n for n, r in data["functions"].items() if name in r.get("aliases", []))
            data["functions"][owner].setdefault("numerics_of", {})[name] = c
            continue
        if name not in data["functions"] and name != "declared":
            data["functions"][name] = {"name": name, "module": "wolfsymb", "impl": f"wolfsymb.{name}",
                                       "summary": c.get("domain", ""), "usage": [], "aliases": [c["mathematica"]],
                                       "numerics": c, "status": "implemented", "category": "functions"}
    path = path or HELP_JSON
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(json.dumps(data, ensure_ascii=False, sort_keys=True, separators=(",", ":")) + "\n")
    return len(data["functions"])


ERRORS_DIR = ROOT / "docs_external" / "errors"


def trigger(example: str):
    """Runs an error page's example; returns the exception it raises (None if it raises nothing)."""
    import wolfsymb as w
    from wolfsymb.script import run_text
    try:
        if example.startswith("%ws"):
            run_text(example.split("\n", 1)[1] + "\n", out=io.StringIO())
        else:
            exec(compile(example, "<example>", "exec"), {"w": w})
    except BaseException as ex:  # noqa: BLE001 - OperationAborted is a KeyboardInterrupt
        return ex
    return None


def error_pages(failures: list) -> dict:
    """docs_external/errors/<code>.md for every code in wolfsymb.diagnostics.ERRORS, plus index.md with the
    error and message codes; each example must raise its code."""
    from wolfsymb import messages
    from wolfsymb.diagnostics import ERRORS, error_page
    pages = {}
    for code, info in ERRORS.items():
        output = None
        if info["example"]:
            ex = trigger(info["example"])
            got = getattr(ex, "code", None)
            if got != code:
                failures.append((f"errors/{code}", info["example"], f"raised {type(ex).__name__ if ex else 'nothing'} "
                                                                     f"with code {got}, expected {code}"))
            elif ex is not None:
                output = f"{type(ex).__name__} ({code}): {ex}"
        pages[code] = error_page(code, output)
    rows = ["# Error and message codes", "", "Every WolfSymb error has a stable `.code` and a payload "
            "(`err.to_dict()`; `wolfsymb run --json` for scripts); `explain(code)` prints the page's summary.", "",
            "## Errors", "", "| Code | Meaning |", "|---|---|"]
    rows += [f"| [{c}]({c}.md) | {i['meaning']} |" for c, i in ERRORS.items()]
    rows += ["", "## Messages (warnings)", "", "Suppress with `messages.off(code)` or `with messages.quiet(code):`; "
             "Mathematica tags are accepted as aliases.", "", "| Code | Meaning | Mathematica |", "|---|---|---|"]
    rows += [f"| {c} | {m} | {', '.join(t)} |" for c, (m, t) in messages.MESSAGES.items()]
    pages["index"] = "\n".join(rows) + "\n"
    return pages


def main(argv):
    check = "--check" in argv
    only = [a for a in argv[1:] if not a.startswith("--")]
    guides, entries, order = load_sources()
    assign_file_names(entries)
    for e in entries.values():                          # options from the signatures (plan H1)
        e.options = auto_options(e)
    # a provisional index (no examples) first: examples about the help system read the current content
    write_index(entries, guides, order, {}, path=PROVISIONAL)
    try:
        import wolfsymb.reference as _ref
        _ref._INDEX = PROVISIONAL
        _ref.help_index.cache_clear()
        _ref._aliases.cache_clear()
    except Exception:  # noqa: BLE001
        pass
    failures = []
    pages = {}
    examples = {}
    for name, e in entries.items():
        if only and name not in only:
            continue
        examples[name] = {}
        pages[name] = render(e, guides, failures, examples[name])
    errs = error_pages(failures) if not only else {}
    # Related links must point to existing pages.
    missing = sorted({r for e in entries.values() for r in e.related if r not in entries})
    if failures:
        for name, code, tb in failures:
            print(f"--- example failed in {name}:\n{code}\n{tb}", file=sys.stderr)
    if missing:
        print("related functions without a page: " + ", ".join(missing), file=sys.stderr)
    if check:
        print(f"{len(pages)} pages checked, {len(failures)} failing examples, {len(missing)} missing related pages")
        return 1 if failures else 0
    REF.mkdir(parents=True, exist_ok=True)
    for name, text in pages.items():
        (REF / f"{file_name(name)}.md").write_text(text)
    if not only:
        for g in order:
            (REF / f"guide-{g}.md").write_text(render_guide(guides[g], entries))
        (REF / "index.md").write_text(render_index(guides, entries, order))
        ERRORS_DIR.mkdir(parents=True, exist_ok=True)
        for code, text in errs.items():
            (ERRORS_DIR / f"{code}.md").write_text(text)
        print(f"wrote {len(errs) - 1} error pages")
        n = write_index(entries, guides, order, examples)
        print(f"wrote {HELP_JSON.relative_to(ROOT)} ({n} functions)")
        sys.path.insert(0, str(ROOT / "python"))      # the agent digest (docs_external/llms.txt) from the new index
        from wolfsymb import reference as _reference
        _reference.help_index.cache_clear()
        _reference._aliases.cache_clear()
        from wolfsymb.agent import digest
        (ROOT / "docs_external" / "llms.txt").write_text(digest(), encoding="utf-8")
        print("wrote docs_external/llms.txt")
    print(f"wrote {len(pages)} pages, {len(order)} guides; {len(failures)} failing examples")
    return 1 if failures else 0


if __name__ == "__main__":
    sys.exit(main(sys.argv))
