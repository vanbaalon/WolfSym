"""Which papers a computation relies on, as BibTeX.

WolfSymb's algorithms record the papers they implement while they run (C++: ``WOLFSYMB_CITE(key)``, Python:
``citations.use(key)``). Any piece of code can therefore report its bibliography:

>>> import wolfsymb as ws
>>> from wolfsymb.hpl_algebra import sv_transform
>>> with ws.citations.track() as c:
...     sv_transform([0, 0, 1, 1], ws.symbols("z"), "conj")
>>> c.keys              # ['Brown2004svmpl', 'DixonDuhrPennington2012', ...]
>>> print(c.bibtex())   # the BibTeX entries, WolfSymb and FLINT first

``used()`` and ``reset()`` work on the whole session, ``cite(f, *args)`` runs a call and returns its result with
the keys, ``bibtex(keys)`` formats entries, and ``register(bibtex)`` adds the entries of another package: a package
built on WolfSymb registers its papers once and calls ``use(key)`` in its algorithms, and its users get one
bibliography for the whole computation.
"""

from __future__ import annotations

import re
from contextlib import contextmanager
from importlib import resources

from . import _core

__all__ = ["track", "used", "reset", "use", "cite", "bibtex", "register", "entry", "entries", "Tracker",
           "FOUNDATIONS"]

# always part of a report: the system and the library every computation runs on
FOUNDATIONS = ("WolfSymb", "Hart2010FLINT")

_ENTRIES: dict[str, str] = {}


def _parse(text: str) -> dict[str, str]:
    """BibTeX text -> {key: entry text} (entries start with @type{key, and end at the matching brace)."""
    out = {}
    i = 0
    while True:
        m = re.compile(r"@(\w+)\s*\{\s*([^,\s]+)\s*,").search(text, i)
        if not m:
            return out
        depth, j = 0, m.end() - 1
        start = text.index("{", m.start())
        j = start
        while j < len(text):
            if text[j] == "{":
                depth += 1
            elif text[j] == "}":
                depth -= 1
                if depth == 0:
                    break
            j += 1
        out[m.group(2)] = text[m.start():j + 1]
        i = j + 1


def _load():
    if not _ENTRIES:
        _ENTRIES.update(_parse(resources.files("wolfsymb").joinpath("citations.bib").read_text(encoding="utf-8")))
    return _ENTRIES


def register(text: str) -> list[str]:
    """Add BibTeX entries (a package's own papers); returns their keys. An entry may carry a ``uses`` field naming
    the functions that cite it. Existing keys are replaced."""
    new = _parse(text)
    if not new:
        raise ValueError("register: no BibTeX entry found")
    _load().update(new)
    return list(new)


def entries() -> list[str]:
    """All known keys."""
    return sorted(_load())


def entry(key: str) -> str:
    """The BibTeX entry of key."""
    e = _load().get(key)
    if e is None:
        raise KeyError(f"citations: unknown key {key!r} (register its BibTeX entry first)")
    return e


def use(key: str) -> None:
    """Record that the running computation uses the paper key (for algorithms written in Python)."""
    _core.cite_use(str(key))


def used(foundations: bool = False) -> dict[str, int]:
    """{key: number of uses} since the session started or the last reset()."""
    d = dict(_core.cite_used())
    if foundations:
        for k in FOUNDATIONS:
            d.setdefault(k, 0)
    return d


def reset() -> None:
    """Forget the session's uses (open track() scopes are unaffected)."""
    _core.cite_reset()


def _strip_uses(e: str) -> str:
    return re.sub(r",\s*\n\s*uses\s*=\s*\{(?:[^{}]|\{[^{}]*\})*\}", "", e)


def bibtex(keys=None, foundations: bool = True, uses: bool = False) -> str:
    """The BibTeX entries of keys (default: the session's uses), WolfSymb and FLINT first unless foundations is
    False; the WolfSymb-specific ``uses`` field is dropped unless uses is True. Unknown keys become comments."""
    if keys is None:
        keys = list(used())
    order = [k for k in FOUNDATIONS if foundations] + [k for k in keys if k not in FOUNDATIONS or not foundations]
    seen, parts = set(), []
    for k in order:
        if k in seen:
            continue
        seen.add(k)
        e = _load().get(k)
        parts.append((e if uses else _strip_uses(e)) if e else f"% {k}: no BibTeX entry registered")
    return "\n\n".join(parts) + "\n"


class Tracker:
    """The keys used inside a track() block (available while the block runs and after it ends)."""

    def __init__(self, scope: int):
        self._scope = scope
        self._keys: list[str] | None = None

    @property
    def keys(self) -> list[str]:
        return list(self._keys) if self._keys is not None else list(_core.cite_scope_keys(self._scope))

    def bibtex(self, foundations: bool = True, uses: bool = False) -> str:
        return bibtex(self.keys, foundations=foundations, uses=uses)

    def report(self) -> str:
        """One line per paper: key, authors and title, and what it was used for."""
        lines = []
        for k in self.keys:
            e = _load().get(k, "")
            f = lambda name: (re.search(name + r"\s*=\s*\{((?:[^{}]|\{[^{}]*\})*)\}", e) or [None, ""])[1]
            lines.append(f"{k}: {f('author')}, {f('title')} [{f('uses')}]".replace("{", "").replace("}", ""))
        return "\n".join(lines)

    def _close(self):
        self._keys = list(_core.cite_end(self._scope))

    def __repr__(self):
        return f"Tracker({self.keys})"


@contextmanager
def track():
    """Collect the papers used by the code in the with-block: ``with track() as c: ...; c.keys, c.bibtex()``."""
    t = Tracker(_core.cite_begin())
    try:
        yield t
    finally:
        t._close()


def cite(f, *args, **kwargs):
    """(f(*args, **kwargs), keys used by the call)."""
    with track() as t:
        r = f(*args, **kwargs)
    return r, t.keys
