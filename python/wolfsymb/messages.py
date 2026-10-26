"""Warnings (messages) with stable codes, as Mathematica's f::tag (plan-help §4).

A message is a WolfSymbWarning carrying ``code`` (W_*), the text, ``where`` and ``data``. Codes are plain;
Mathematica tags are accepted as aliases (``off("General::spell1")`` is ``off("W_SPELL")``).

    message("W_SPELL", "integrat is not defined; did you mean integrate?")
    with quiet("W_SPELL"): ...          # suppressed inside the block
    off("W_SHADOW"); on("W_SHADOW")      # globally
    with collect() as seen: ...          # the messages raised inside, as payload dicts

Without a collector a message goes to Python's warnings module (so ``warnings.filterwarnings`` and
pytest's ``-W`` apply); scripts collect them per statement and print each once with its code.
"""

from __future__ import annotations

import warnings
from contextlib import contextmanager

__all__ = ["WolfSymbWarning", "MESSAGES", "message", "off", "on", "quiet", "collect", "resolve", "is_on"]

# code -> (meaning, Mathematica tags accepted as aliases)
MESSAGES = {
    "W_SPELL": ("A name close to a built-in is used undefined (a symbolic function or symbol); probably a typo.",
                ("General::spell", "General::spell1")),
    "W_SHADOW": ("A definition hides a built-in function, a constant or an algebra generator.", ("General::shdw",)),
    "W_SYMBOL_CAPTURE": ("A name used earlier as a symbol now has a value; what held the symbol keeps it.", ()),
    "W_LATE_BINDING": ("A function reads a global when called and now sees its new value.", ()),
    "W_RULE_SYMBOL": ("A rule or binder names a variable that has a value; the rule uses the symbol.", ()),
    "W_FAILED_DEPENDENCY": ("A definition uses a name whose statement failed (with --keep-going).", ()),
    "W_NOT_IMPORTED": ("An isolated definition uses a global it does not import: inside, it is a symbol.", ()),
    "W_DEPRECATED": ("A deprecated name or member; the message names the replacement.", ()),
    "W_CLASS_CHANGED": ("A loaded object's class changed since it was saved; cached members are recomputed.", ()),
    "W_UNVERIFIED": ("A result could not be checked numerically (verification skipped or inconclusive).", ()),
    "W_REGION": ("A result holds on a region only (branch choices, assumptions taken from samples).", ()),
    "W_IDENTIFIED": ("A closed form was identified numerically (integer relation found at 50 digits, re-checked "
                     "to 80); it is a candidate, not a proof.", ()),
    "W_PRINCIPAL": ("An integral diverges at simple poles on the path; the result is its Cauchy principal value.",
                    ("Integrate::idiv",)),
    "W_PRECISION": ("A numerical value lost precision; fewer correct digits than requested.", ("N::meprec",)),
    "W_HEURISTIC": ("A numerical value without a certified enclosure (estimate only).", ()),
    "W_NEAR_SINGULAR": ("A path or parameter lies close to a singular locus; precision was raised.", ()),
    "W_SCRIPT": ("Another interpreter diagnostic.", ()),
}

_ALIASES = {tag.lower(): code for code, (_, tags) in MESSAGES.items() for tag in tags}
_OFF: set[str] = set()
_QUIET: list[set[str]] = []
_COLLECTORS: list[list] = []


class WolfSymbWarning(UserWarning):
    """A WolfSymb message: ``code``, ``where``, ``data``; ``to_dict()`` is its payload."""

    def __init__(self, code: str, text: str, where=None, data=None):
        super().__init__(f"{code}: {text}")
        self.code, self.text = code, text
        self.where, self.data = dict(where or {}), dict(data or {})

    def to_dict(self) -> dict:
        return {"code": self.code, "message": self.text,
                "where": {k: v for k, v in self.where.items() if v is not None}, "data": self.data}


def resolve(code: str) -> str:
    """The plain code of a code or a Mathematica tag (case-insensitive tags)."""
    c = code.strip()
    if c in MESSAGES:
        return c
    hit = _ALIASES.get(c.lower())
    if hit is None:
        raise KeyError(f"unknown message code '{code}' (codes: {', '.join(MESSAGES)})")
    return hit


def is_on(code: str) -> bool:
    return code not in _OFF and not any(code in q for q in _QUIET)


def off(*codes: str) -> None:
    """Suppress these messages from now on."""
    _OFF.update(resolve(c) for c in codes)


def on(*codes: str) -> None:
    """Show these messages again."""
    _OFF.difference_update(resolve(c) for c in codes)


@contextmanager
def quiet(*codes: str):
    """Suppress these messages (all, without arguments) inside the block."""
    _QUIET.append({resolve(c) for c in codes} if codes else set(MESSAGES))
    try:
        yield
    finally:
        _QUIET.pop()


@contextmanager
def collect():
    """Collect the messages raised inside the block (as WolfSymbWarning objects) instead of warning."""
    seen: list = []
    _COLLECTORS.append(seen)
    try:
        yield seen
    finally:
        _COLLECTORS.remove(seen)


def message(code: str, text: str, *, where=None, stacklevel: int = 2, **data) -> WolfSymbWarning | None:
    """Raise the message code (unless it is off or quieted); returns it, or None when suppressed."""
    code = resolve(code)
    if not is_on(code):
        return None
    w = WolfSymbWarning(code, text, where, data)
    if _COLLECTORS:
        _COLLECTORS[-1].append(w)
    else:
        warnings.warn(w, stacklevel=stacklevel + 1)
    return w
