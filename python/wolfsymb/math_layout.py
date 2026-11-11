"""Width-aware LaTeX layout and pagination, ported from Wolfbook's BTL addon.

Presentation only: neither expression trees nor the original LaTeX are changed.
The same C++ implementation is available as an offline browser WebAssembly module.
"""
from __future__ import annotations

import ctypes
from functools import lru_cache
import json
import math
from pathlib import Path


@lru_cache(maxsize=1)
def _library():
    root = Path(__file__).resolve().parent
    candidates = [root / ("_math_layout" + suffix) for suffix in (".dylib", ".so", ".dll")]
    path = next((p for p in candidates if p.is_file()), None)
    if path is None:
        raise RuntimeError("Math layout library missing; run tools/build_math_layout.py or rebuild the wheel")
    lib = ctypes.CDLL(str(path))
    lib.wolfsymb_layout.argtypes = [ctypes.c_char_p, ctypes.c_double, ctypes.c_int]
    lib.wolfsymb_layout.restype = ctypes.c_void_p
    lib.wolfsymb_layout_free.argtypes = [ctypes.c_void_p]
    return lib


def layout_latex(latex: str, page_width: float = 80, *, max_rows: int = 0,
                 page_width_px: float | None = None, font_size_px: float = 16) -> dict:
    """Return ``result``, ``pages`` and ``totalPages`` for a LaTeX expression.

    Width is in math em units; optional CSS pixels take priority. ``max_rows=0``
    disables paging; positive values page the outer lines. All pages are returned
    in one call, so moving between pages needs no computation or kernel session.
    Already multiline environments and indivisible atoms remain intact.
    """
    if not isinstance(latex, str) or "\0" in latex:
        raise ValueError("latex must be a string without NUL characters")
    if not isinstance(max_rows, int) or isinstance(max_rows, bool) or not 0 <= max_rows <= 1000:
        raise ValueError("max_rows must be an integer from 0 to 1000")
    if page_width_px is not None:
        if not math.isfinite(font_size_px) or font_size_px <= 0 or not math.isfinite(page_width_px):
            raise ValueError("Pixel dimensions must be finite and font size positive")
        page_width = page_width_px / font_size_px
    if not math.isfinite(page_width) or not 4 <= page_width <= 10000:
        raise ValueError("page_width must be finite and between 4 and 10000 em")
    lib = _library()
    ptr = lib.wolfsymb_layout(latex.encode(), page_width, max_rows)
    if not ptr:
        raise MemoryError("Math layout allocation failed")
    try:
        result = json.loads(ctypes.string_at(ptr))
    finally:
        lib.wolfsymb_layout_free(ptr)
    if "error" in result:
        raise ValueError(result["error"])
    return result


def line_break_latex(latex: str, page_width: float = 80, **kwargs) -> str:
    """Return the first formatted page; use :func:`layout_latex` for all pages."""
    return layout_latex(latex, page_width, **kwargs)["result"]
