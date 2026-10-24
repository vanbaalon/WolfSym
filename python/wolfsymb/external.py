"""Optional external Groebner engines (V1 §5.5: large bases go to a dedicated tool).

* msolve (F4, very fast): rational coefficients, no parameters, degrevlex.
* Singular: parameters allowed (coefficient field Q(parameters)), any of
  lex / deglex / degrevlex; real coefficients.

The basis comes back as text and is handed to the kernel as a trusted
basis; the kernel checks that every relation reduces to zero modulo it.
"""

from __future__ import annotations

import os
import shutil
import subprocess
import tempfile

from . import _core
from ._core import Expr


def available(name: str) -> bool:
    return shutil.which(name) is not None


def _text(e: Expr) -> str:
    # FacetIR surface uses ^ and * like msolve and Singular.
    return _core.to_text(e, "surface").replace(" ", "")


def _symbols(rels):
    out = set()
    for r in rels:
        out |= set(_core.free_symbols(r))
    return out


def msolve_basis(gens, rels, timeout=None) -> list[Expr]:
    """Reduced degrevlex basis from msolve (rational coefficients only)."""
    names = [str(g) for g in gens]
    with tempfile.TemporaryDirectory() as d:
        src, out = os.path.join(d, "in.ms"), os.path.join(d, "out.ms")
        with open(src, "w") as f:
            # expanded: msolve accepts neither parentheses nor repeated factors such as x*x
            f.write(",".join(names) + "\n0\n" + ",\n".join(_text(_core.expand(r)) for r in rels) + "\n")
        subprocess.run(["msolve", "-g", "2", "-f", src, "-o", out], check=True, capture_output=True, timeout=timeout)
        text = open(out).read()
    body = text[text.index("[") + 1:text.rindex("]")]
    sym = {n: g for n, g in zip(names, gens)}
    return [_core.parse(p.strip(), "surface", sym, None, False) for p in body.split(",") if p.strip()]


_SINGULAR_ORDER = {"lex": "lp", "deglex": "Dp", "degrevlex": "dp"}


def singular_basis(gens, rels, order="lex", timeout=None) -> list[Expr]:
    """Reduced basis over Q(parameters) from Singular."""
    names = [str(g) for g in gens]
    params = sorted(str(s) for s in _symbols(rels) - set(gens))
    field = "(0" + "".join("," + p for p in params) + ")"
    script = (f"ring r={field},({','.join(names)}),{_SINGULAR_ORDER[order]};\n"
              f"ideal I = {', '.join(_text(r) for r in rels)};\n"
              "option(redSB);\nideal G = std(I);\nshort=0;\nprint(string(G));\nquit;\n")
    res = subprocess.run(["Singular", "-q"], input=script, text=True, capture_output=True, check=True, timeout=timeout)
    sym = {str(s): s for s in set(gens) | _symbols(rels)}
    out, depth, cur = [], 0, ""
    for ch in res.stdout.strip():
        depth += ch == "("
        depth -= ch == ")"
        if ch == "," and depth == 0:
            out.append(cur)
            cur = ""
        else:
            cur += ch
    if cur.strip():
        out.append(cur)
    return [_core.parse(p.strip(), "surface", sym, None, False) for p in out]
