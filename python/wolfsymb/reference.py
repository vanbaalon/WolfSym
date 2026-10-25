"""The reference index at run time: records, usage cards, docstrings (plan H0, docs/plan-help.md).

The index ``_help.json`` (schema ``wolfsymb-help/1``) is written by ``tools/build_reference.py`` from the
reference sources, the same content as the pages in docs_external/reference, as data. It ships with the
package, so help works offline and agents can read the contracts without scraping prose.
"""

from __future__ import annotations

import json
from functools import lru_cache
from pathlib import Path

__all__ = ["help_index", "help_record", "usage_card"]

_INDEX = Path(__file__).with_name("_help.json")


@lru_cache(maxsize=1)
def help_index() -> dict:
    """The whole index: ``{"schema", "version", "functions": {name: record}, "guides": {...}}`` (empty when
    the package was built without it)."""
    try:
        return json.loads(_INDEX.read_text())
    except (OSError, ValueError):
        return {"schema": "wolfsymb-help/1", "version": "", "functions": {}, "guides": {}}


@lru_cache(maxsize=1)
def _aliases() -> dict:
    out = {}
    for name, r in help_index()["functions"].items():
        out.setdefault(name.lower(), name)
        for a in r.get("aliases", []):
            out.setdefault(a.lower(), name)
    return out


def help_record(name: str):
    """The record of a function by its name or an alias (Mathematica name, case-insensitive); None if absent."""
    fns = help_index()["functions"]
    if name in fns:
        return fns[name]
    key = _aliases().get(name.lower())
    return fns.get(key) if key else None


def _default(v):
    return "None" if v is None else repr(v)


def usage_card(r: dict, examples: int = 1) -> str:
    """The short help text of a record: forms, options, one example (plain text, also used as docstring)."""
    lines = []
    for call, desc in r.get("usage", []):
        lines.append(f"{call}\n    {desc}")
    if not lines and r.get("summary"):
        lines.append(r["summary"])
    opts = r.get("options") or {}
    if opts:
        lines.append("Options: " + ", ".join(f"{k}={_default(o.get('default'))}" for k, o in opts.items()))
    shown = 0
    for sec in ("Basic examples", "Scope"):
        for ex in r.get("examples", {}).get(sec, []):
            if shown >= examples or "code" not in ex:
                continue
            out = ex.get("output") or ex.get("printed") or ex.get("error")
            lines.append("Example:\n    " + ex["code"].replace("\n", "\n    ") + (f"\n    = {out}" if out else ""))
            shown += 1
    lines.append(f"More: help('{r['name']}', full=True)")
    return "\n\n".join(lines)


def fill_docstrings(namespace: dict, names) -> int:
    """Gives every exported callable without a docstring its usage card; returns how many were filled."""
    n = 0
    for name in names:
        obj = namespace.get(name)
        if obj is None or not callable(obj) or (getattr(obj, "__doc__", None) or "").strip():
            continue
        r = help_record(name)
        if r is None:
            continue
        try:
            obj.__doc__ = usage_card(r)
            n += 1
        except (AttributeError, TypeError):   # built-in (nanobind) objects keep their own
            pass
    return n


# ---------------------------------------------------------------- the help views (plan H2)

class HelpEntry:
    """One function's help: ``.usage``, ``.options``, ``.examples``, ``.to_json()``; prints as the usage card,
    renders as Markdown in notebooks (the full page)."""

    def __init__(self, record: dict):
        self.record = record
        for k in ("name", "summary", "usage", "details", "options", "returns", "conventions", "errors",
                  "aliases", "category", "related", "status", "trust", "since", "examples", "numerics"):
            setattr(self, k, record.get(k))

    def __repr__(self):
        return usage_card(self.record)

    def to_json(self) -> dict:
        return dict(self.record)

    def markdown(self) -> str:
        return full_text(self.record)

    def _repr_markdown_(self):
        return self.markdown()


def full_text(r: dict) -> str:
    """Everything about a function, as Markdown (the ??name view)."""
    md = [f"# {r['name']}", ""]
    for call, desc in r.get("usage", []):
        md += [f"`{call}`  ", desc, ""]
    if not r.get("usage") and r.get("summary"):
        md += [r["summary"], ""]
    if r.get("aliases"):
        md += ["Also: " + ", ".join(f"`{a}`" for a in r["aliases"]), ""]
    if r.get("details"):
        md += ["## Details", ""] + [f"- {d}" for d in r["details"]] + [""]
    if r.get("definition"):
        md += ["## Definition", "", r["definition"], ""]
    if r.get("options"):
        md += ["## Options", "", "| Option | Type | Default | Meaning |", "|---|---|---|---|"]
        md += [f"| `{k}` | {o.get('type', '')} | `{_default(o.get('default'))}` | {o.get('doc', '')} |"
               for k, o in r["options"].items()] + [""]
    for key, title in (("returns", "Returns"),):
        if r.get(key):
            md += [f"## {title}", "", r[key], ""]
    if r.get("conventions"):
        md += ["## Conventions", ""] + [f"- {c}" for c in r["conventions"]] + [""]
    if r.get("errors"):
        md += ["## Errors", ""] + [f"- `{c}`: {w}" for c, w in r["errors"].items()] + [""]
    if r.get("numerics"):
        n = r["numerics"]
        md += ["## Numerics and branches", "", f"- domain: {n.get('domain', '')}",
               f"- branch: {n.get('branch', '')}", f"- trust: {n.get('trust', '')}", ""]
    for sec, items in (r.get("examples") or {}).items():
        md += [f"## {sec}", ""]
        for ex in items:
            if "note" in ex and "code" not in ex:
                md += [ex["note"], ""]
                continue
            md += ["```python", ex.get("code", ""), "```"]
            for k, pre in (("printed", ""), ("output", "= "), ("error", "! ")):
                if k in ex:
                    md += ["```text", pre + ex[k], "```"]
            md.append("")
    if r.get("algorithms"):
        md += ["## Algorithms and credits", "", r["algorithms"], ""]
    if r.get("related"):
        md += ["## Related", "", " · ".join(f"`{x}`" for x in r["related"]), ""]
    return "\n".join(md).rstrip() + "\n"


def _key(obj):
    if isinstance(obj, str):
        return obj
    if getattr(obj, "kind", None) == "symbol":       # a bare name in a script (special forms, unknowns)
        return str(obj)
    return getattr(obj, "__name__", None) or type(obj).__name__


def info(obj) -> HelpEntry:
    """The help entry of a function (an object or its name; Mathematica names work too)."""
    r = help_record(_key(obj))
    if r is None:
        raise KeyError(_unknown(_key(obj)))
    return HelpEntry(r)


def _unknown(name: str) -> str:
    near = _close(name)
    return f"no help for '{name}'" + (f"; did you mean {', '.join(near)}?" if near else "")


def _close(name: str, n: int = 5):
    import difflib
    keys = list(help_index()["functions"]) + list(_aliases())
    hits = difflib.get_close_matches(name, keys, n=n, cutoff=0.6)
    hits += difflib.get_close_matches(name.lower(), list(_aliases()), n=n, cutoff=0.6)
    out = []
    for h in hits:
        h = h if h in help_index()["functions"] else _aliases().get(h, h)
        if h not in out:
            out.append(h)
    return out[:n]


def names(pattern: str = "*") -> list:
    """Function names matching a glob pattern (``*``, ``?``; case-insensitive; aliases count)."""
    import fnmatch
    pat = pattern.lower()
    out = set()
    for name, r in help_index()["functions"].items():
        if fnmatch.fnmatchcase(name.lower(), pat):
            out.add(name)
        for a in r.get("aliases", []):                  # WolfSymb-style aliases (besselY on besselJ's page);
            if a[:1].islower() and fnmatch.fnmatchcase(a.lower(), pat):   # Mathematica names resolve but
                out.add(a)                                                 # are not listed
    return sorted(out, key=str.lower)


def search(query: str, limit: int = 10) -> list:
    """Functions ranked by a full-text match of the query's words: names and aliases first, then summaries,
    usage, details, options and conventions. Returns ``[(name, summary)]``."""
    import re
    words = [w for w in re.findall(r"[\w']+", query.lower()) if len(w) > 1]
    if not words:
        return []
    scored = []
    for name, r in help_index()["functions"].items():
        fields = [(name.lower() + " " + " ".join(r.get("aliases", [])).lower(), 6),
                  (r.get("summary", "").lower(), 3),
                  (" ".join(c + " " + d for c, d in r.get("usage", [])).lower(), 2),
                  (" ".join(r.get("details", []) + r.get("conventions", [])).lower() + " " +
                   " ".join(k + " " + o.get("doc", "") for k, o in (r.get("options") or {}).items()).lower(), 1)]
        s = 0
        for w in words:
            for text, weight in fields:
                if w in text:
                    s += weight
        if all(any(w in t for t, _ in fields) for w in words):
            s *= 2                                   # every word present somewhere
        if s:
            scored.append((s, name))
    scored.sort(key=lambda p: (-p[0], p[1].lower()))
    fns = help_index()["functions"]
    return [(n, fns[n].get("summary", "")) for _, n in scored[:limit]]


def options(obj) -> dict:
    """The options of a function: ``{name: {"type", "default", "doc"}}``."""
    return dict(info(obj).options or {})


def guide(name: str | None = None) -> str:
    """The list of guides, or one guide (its sections and functions) as text."""
    gs = help_index()["guides"]
    if name is None:
        return "\n".join(f"{k}: {g['title']}" for k, g in gs.items())
    g = gs.get(name)
    if g is None:
        raise KeyError(f"no guide '{name}'; guides: {', '.join(gs)}")
    fns = help_index()["functions"]
    lines = [g["title"], "", g["summary"], ""]
    for heading, items in g["sections"]:
        lines.append(heading)
        lines += [f"  {n:24s} {fns.get(n, {}).get('summary', '')}" for n in items]
        lines.append("")
    return "\n".join(lines).rstrip()


def explain(code: str) -> str:
    """What an error code means, which class raises it, and where it is documented."""
    from . import errors
    code = code.strip()
    for n in errors.__all__:
        cls = getattr(errors, n, None)
        if isinstance(cls, type) and getattr(cls, "code", None) == code:
            doc = (cls.__doc__ or "").strip()
            bases = ", ".join(b.__name__ for b in cls.__mro__[1:] if b is not object)
            return f"{code}: {n} ({bases})\n{doc}\nSee: reference/errors.md"
    raise KeyError(f"unknown error code '{code}'")


def help_text(obj=None, full: bool = False, name: str | None = None) -> str:
    """The text show_help prints (scripts return it as a value). name: the name the caller knows obj by."""
    if obj is None and name is None:
        return ("help(name) · help(name, full=True) · help('*pattern*') · search('words') · info(name) · "
                "options(name) · guide() · explain('E_CODE')")
    if isinstance(obj, str) and any(c in obj for c in "*?"):
        hits = names(obj)
        return "\n".join(f"{n:28s} {(help_record(n) or {}).get('summary', '')}" for n in hits) or f"no names match {obj}"
    keys = [k for k in (name, _key(obj) if obj is not None else None) if k]
    for k in keys:
        r = help_record(k)
        if r is not None:
            return full_text(r) if full else usage_card(r)
    return _unknown(keys[0]) if keys else "no help"


def show_help(obj=None, full: bool = False) -> None:
    """Prints help: the usage card, the full page (full=True), or for a pattern with * or ? the matching names
    with their summaries; any other object falls back to Python's help."""
    import builtins
    if obj is None:
        print("help(name) · help(name, full=True) · help('*pattern*') · search('words') · info(name) · "
              "options(name) · guide() · explain('E_CODE')")
        return
    key = _key(obj)
    if isinstance(obj, str) and any(c in obj for c in "*?"):
        fns = help_index()["functions"]
        for n in names(obj):
            print(f"{n:28s} {(help_record(n) or {}).get('summary', '')}")
        return
    r = help_record(key)
    if r is None:
        if not isinstance(obj, str):
            return builtins.help(obj)
        print(_unknown(key))
        return
    print(full_text(r) if full else usage_card(r))
