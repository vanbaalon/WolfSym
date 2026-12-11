"""Data import and export (docs_external/development/data-io-plan.md, stages IO0 and IO1).

    from wolfsymb import dataio
    data = dataio.read("runs.json")                         # format from the extension, then the content
    dataio.write("out.cbor", {"spin": 26, "rho": [1, 2]})
    dataio.loads(b'{"a": 0.1}', "JSON", numbers="fraction") # {'a': Fraction(1, 10)}
    for rec in dataio.stream("events.jsonl"): ...           # JSON Lines, block by block
    dataio.info("runs.json"); dataio.formats()

The codecs are C++ (cpp/io/json.cpp, cpp/io/cbor_data.cpp); this module chooses the format, applies the options
and handles files and compression (.gz, .bz2, .xz by extension or content). Formats: JSON (RFC 8259), JSON Lines,
CBOR (RFC 8949), MessagePack.

Reading options (all formats):
  numbers     "float" (default; integers stay exact Python ints) | "fraction" (exact) | "decimal" (decimal.Decimal)
              | "expr" (exact WolfSymb numbers) | "string" (the text as written)
  objects     "dict" (default) | "pairs" (lists of (key, value): order and duplicates kept, any key)
  duplicates  "last" (default) | "first" | "error"
  arrays      "list" (default) | "numpy" (rectangular numeric arrays as numpy arrays, int64 or float64)
  expressions None (default) | "facet": objects in the FacetIR object form ({"head": ..., "args": ...}) become
              expressions | "text": every string is parsed as a Mathematica expression
  lenient     JSON only: comments, trailing commas, NaN and Infinity (not RFC 8259)
  overflow    "error" (default) | "inf": decimals beyond the double range under numbers="float"
  max_depth (10000), max_elements, max_exponent (100000, exact decimal exponents), max_bytes (input size),
  threads (JSON Lines), sequence (CBOR/MessagePack: several items one after another, read as a list)

Writing options:
  indent, ensure_ascii, sort_keys (JSON)
  rationals    "exact" (default: CBOR tag 30; JSON a terminating decimal, else an error) | "string" | "real"
  nonfinite    "error" (default for JSON) | "null" | "literal" (NaN/Infinity, not JSON)
  bigints      "native" (default) | "string"; bytes "error" | "base64" (JSON)
  expressions  "text" (default: Mathematica InputForm) | "facet" (FacetIR object) | "error"

Errors: E_IO_FORMAT (unknown or undetectable format), E_IO_PARSE (malformed input; where has line and column,
data has the byte offset), E_IO_LIMIT, E_IO_TYPE (a value the format cannot hold under the chosen options).
"""

from __future__ import annotations

import bz2
import gzip
import lzma
import os
from dataclasses import dataclass, field
from pathlib import Path

from ._values import UNDEFINED, Ext, RawNumber, Simple, Tagged

__all__ = ["read", "write", "loads", "dumps", "stream", "info", "formats", "detect", "Format", "Tagged", "Ext",
           "Simple", "UNDEFINED", "RawNumber"]


# ---------------------------------------------------------------- registry

@dataclass(frozen=True)
class Format:
    """A registered format: its name, other names, file extensions, whether it is binary, a content test, the
    native codec name, and its capabilities."""

    name: str
    aliases: tuple
    extensions: tuple
    binary: bool
    codec: str
    spec: str
    summary: str
    streamable: bool = False
    magic: object = None            # bytes -> bool
    exact: bool = False             # holds exact rationals and big integers without loss
    elements: tuple = ("Data",)
    options: tuple = field(default=())


def _json_magic(head: bytes) -> bool:
    s = head.lstrip(b"\xef\xbb\xbf \t\r\n")[:1]
    return s in (b"{", b"[", b'"') or (s[:1].isdigit() if s else False) or s == b"-"


def _jsonl_magic(head: bytes) -> bool:
    lines = [ln.strip() for ln in head.split(b"\n")[:3] if ln.strip()]
    return len(lines) >= 2 and all(ln[:1] in (b"{", b"[") and ln[-1:] in (b"}", b"]") for ln in lines[:-1])


def _cbor_magic(head: bytes) -> bool:
    return head[:3] == b"\xd9\xd9\xf7"


_FORMATS = [
    Format("JSON", ("RawJSON", "json", "rawjson"), (".json",), False, "json", "RFC 8259, I-JSON (RFC 7493)",
           "JavaScript Object Notation: objects, arrays, strings, numbers, true, false, null.", magic=_json_magic),
    Format("JSONLines", ("NDJSON", "JSONL", "jsonl", "ndjson", "jsonlines"), (".jsonl", ".ndjson"), False, "jsonl",
           "jsonlines.org", "One JSON value per line; read in parallel and as a stream.", streamable=True,
           magic=_jsonl_magic),
    Format("CBOR", ("cbor",), (".cbor",), True, "cbor", "RFC 8949, RFC 8746 typed arrays",
           "Concise Binary Object Representation: exact big integers (tags 2, 3), rationals (tag 30) and decimals "
           "(tag 4).", magic=_cbor_magic, exact=True),
    Format("MessagePack", ("MsgPack", "msgpack"), (".msgpack", ".mpk", ".msgp"), True, "msgpack",
           "msgpack specification (2017)", "Compact binary JSON-like data with byte strings and extensions."),
]

_BY_NAME = {}
for _f in _FORMATS:
    for _n in (_f.name,) + _f.aliases:
        _BY_NAME[_n.lower()] = _f
_COMPRESSION = {".gz": "gzip", ".gzip": "gzip", ".bz2": "bz2", ".xz": "xz", ".lzma": "xz"}


def formats() -> list:
    """The registered formats as dicts: name, aliases, extensions, binary, spec, summary, streamable, exact."""
    return [{"name": f.name, "aliases": list(f.aliases), "extensions": list(f.extensions), "binary": f.binary,
             "spec": f.spec, "summary": f.summary, "streamable": f.streamable, "exact": f.exact} for f in _FORMATS]


def _format(name) -> Format:
    from ..errors import DataFormatError
    f = _BY_NAME.get(str(name).lower())
    if f is None:
        known = ", ".join(x.name for x in _FORMATS)
        raise DataFormatError(f"unknown data format {name!r}; known: {known}",
                              did_you_mean=_near(str(name)), data={"format": str(name)})
    return f


def _near(name: str) -> list:
    import difflib
    return difflib.get_close_matches(name, [f.name for f in _FORMATS] + [a for f in _FORMATS for a in f.aliases],
                                     n=3, cutoff=0.5)


def _split_ext(path: str):
    """(format extension, compression) of a file name: data.json.gz -> (".json", "gzip")."""
    p = Path(path)
    suffixes = [s.lower() for s in p.suffixes]
    comp = _COMPRESSION.get(suffixes[-1]) if suffixes else None
    if comp:
        suffixes = suffixes[:-1]
    return (suffixes[-1] if suffixes else ""), comp


def detect(path=None, head: bytes = b"", format=None) -> Format:
    """The format of a file or of its first bytes: the format given, else the extension, else the content."""
    from ..errors import DataFormatError
    if format is not None:
        return _format(format)
    if path is not None:
        ext, _ = _split_ext(str(path))
        for f in _FORMATS:
            if ext in f.extensions:
                return f
    for f in sorted(_FORMATS, key=lambda f: f.name != "CBOR"):  # strongest test first
        if f.magic is not None and head and f.magic(head):
            if f.name == "JSON" and _jsonl_magic(head):
                return _format("JSONLines")
            return f
    raise DataFormatError(f"cannot tell the format of {path or 'the data'}; give it explicitly "
                          f"({', '.join(f.name for f in _FORMATS)})", data={"path": str(path) if path else None})


def _decompress(data: bytes, comp):
    if comp is None:
        if data[:2] == b"\x1f\x8b":
            comp = "gzip"
        elif data[:3] == b"BZh":
            comp = "bz2"
        elif data[:6] == b"\xfd7zXZ\x00":
            comp = "xz"
    if comp == "gzip":
        return gzip.decompress(data)
    if comp == "bz2":
        return bz2.decompress(data)
    if comp == "xz":
        return lzma.decompress(data)
    return data


def _compress(data: bytes, comp):
    if comp == "gzip":
        return gzip.compress(data)
    if comp == "bz2":
        return bz2.compress(data)
    if comp == "xz":
        return lzma.compress(data)
    return data


# ---------------------------------------------------------------- options

_READ = {"numbers", "objects", "duplicates", "arrays", "lenient", "overflow", "max_depth", "max_elements",
         "max_exponent", "threads", "sequence", "expressions", "max_bytes"}
_WRITE = {"indent", "ensure_ascii", "sort_keys", "rationals", "nonfinite", "bigints", "bytes", "expressions",
          "max_depth", "compression"}


def _check(opts: dict, allowed: set, what: str):
    from ..errors import UsageError
    bad = sorted(set(opts) - allowed)
    if bad:
        import difflib
        near = [m for b in bad for m in difflib.get_close_matches(b, sorted(allowed), n=1)]
        raise UsageError(f"unknown {what} option(s) {', '.join(bad)}", did_you_mean=near)


def _native_read_opts(opts: dict) -> dict:
    out = {k: v for k, v in opts.items() if k not in ("expressions", "max_bytes")}
    if out.get("threads") is None:
        out["threads"] = os.cpu_count() or 1
    return out


# ---------------------------------------------------------------- reading

def loads(data, format="JSON", **opts):
    """Decode bytes (or str for the text formats) in the given format; see the module for the options."""
    _check(opts, _READ, "read")
    f = _format(format)
    if isinstance(data, (bytes, bytearray, memoryview)) and opts.get("max_bytes") and len(data) > opts["max_bytes"]:
        from ..errors import DataLimitError
        raise DataLimitError(f"input of {len(data)} bytes exceeds max_bytes={opts['max_bytes']}")
    if f.binary and isinstance(data, str):
        from ..errors import DataFormatError
        raise DataFormatError(f"{f.name} is binary: pass bytes, not str")
    from .. import _core
    value = _core.data_parse(data, f.codec, _native_read_opts(opts))
    return _expressions(value, opts.get("expressions"))


def read(path, format=None, **opts):
    """Read a file: the format from `format`, the extension or the content; .gz/.bz2/.xz are decompressed."""
    _check(opts, _READ, "read")
    path = os.fspath(path)
    data = Path(path).read_bytes()
    if opts.get("max_bytes") and len(data) > opts["max_bytes"]:
        from ..errors import DataLimitError
        raise DataLimitError(f"{path} has {len(data)} bytes, more than max_bytes={opts['max_bytes']}")
    _, comp = _split_ext(path)
    data = _decompress(data, comp)
    f = detect(path, data[:4096], format)
    return loads(data, f.name, **opts)


def stream(path, format=None, block_bytes: int = 8 << 20, **opts):
    """Yield the records of a JSON Lines file (or JSON Lines bytes) block by block, without reading it all."""
    _check(opts, _READ, "read")
    if isinstance(path, (bytes, bytearray)):
        import io
        fh, f = io.BytesIO(path), _format(format or "JSONLines")
    else:
        path = os.fspath(path)
        _, comp = _split_ext(path)
        opener = {"gzip": gzip.open, "bz2": bz2.open, "xz": lzma.open}.get(comp, open)
        fh = opener(path, "rb")
        with opener(path, "rb") as probe:
            head = probe.read(4096)
        f = detect(path, head, format)
    if not f.streamable:
        from ..errors import DataFormatError
        raise DataFormatError(f"{f.name} cannot be streamed record by record; use read()")
    from .. import _core
    native = _native_read_opts(opts)
    rest = b""
    with fh:
        while True:
            block = fh.read(block_bytes)
            if not block:
                break
            block = rest + block
            cut = block.rfind(b"\n") + 1
            if cut == 0:
                rest = block
                continue
            rest = block[cut:]
            for rec in _core.data_parse(block[:cut], f.codec, native):
                yield _expressions(rec, opts.get("expressions"))
        if rest.strip():
            for rec in _core.data_parse(rest, f.codec, native):
                yield _expressions(rec, opts.get("expressions"))


def info(path, format=None) -> dict:
    """What a file holds without converting it all: format, bytes, compression, and the top-level kind, length
    and (for objects or records) the keys."""
    path = os.fspath(path)
    raw = Path(path).read_bytes()
    _, comp = _split_ext(path)
    data = _decompress(raw, comp)
    f = detect(path, data[:4096], format)
    out = {"format": f.name, "bytes": len(raw), "compression": comp or ("auto" if data is not raw else None)}
    if f.name == "JSONLines":
        records = [ln for ln in data.split(b"\n") if ln.strip()]
        out["records"] = len(records)
        if records:
            first = loads(records[0], "JSON", numbers="string")
            out["keys"] = list(first)[:50] if isinstance(first, dict) else None
        return out
    v = loads(data, f.name, numbers="string", objects="pairs")
    out["kind"] = "object" if _is_pairs(v) else type(v).__name__
    if isinstance(v, list):
        out["length"] = len(v)
        if _is_pairs(v):
            out["keys"] = [k for k, _ in v][:50]
    return out


def _is_pairs(v) -> bool:
    return isinstance(v, list) and all(isinstance(p, tuple) and len(p) == 2 for p in v) and bool(v)


def _expressions(value, mode):
    if mode is None:
        return value
    from .. import api
    if mode == "text":
        def conv(v):
            if isinstance(v, str):
                try:
                    return api.from_mathematica(v)
                except Exception:  # noqa: BLE001 - not an expression: keep the string
                    return v
            return _walk(v, conv)
        return conv(value)
    if mode == "facet":
        import json
        from .. import _core

        def conv(v):
            if isinstance(v, dict) and ("head" in v and "args" in v or "atom" in v):
                return api.parse(_core.facet_convert(json.dumps(v), "object", "surface"))
            return _walk(v, conv)
        return conv(value)
    from ..errors import UsageError
    raise UsageError(f"expressions must be None, 'text' or 'facet', not {mode!r}")


def _walk(v, conv):
    if isinstance(v, list):
        return [conv(x) for x in v]
    if isinstance(v, dict):
        return {k: conv(x) for k, x in v.items()}
    if isinstance(v, tuple) and len(v) == 2:
        return (v[0], conv(v[1]))
    return v


# ---------------------------------------------------------------- writing

def dumps(value, format="JSON", **opts) -> bytes:
    """Encode a value; JSON text comes back as UTF-8 bytes (decode it for a str)."""
    _check(opts, _WRITE, "write")
    f = _format(format)
    from .. import _core
    native = {k: v for k, v in opts.items() if k not in ("expressions", "compression")}
    mode = opts.get("expressions", "text")
    return _core.data_dump(value, f.codec, native, lambda v, fmt: _fallback(v, fmt, mode))


def write(path, value, format=None, **opts):
    """Write a file; the format from `format` or the extension, compressed by a .gz/.bz2/.xz extension (or
    compression="gzip"|"bz2"|"xz"). Returns the path."""
    _check(opts, _WRITE, "write")
    path = os.fspath(path)
    ext, comp = _split_ext(path)
    comp = opts.pop("compression", None) or comp
    if format is None:
        f = next((x for x in _FORMATS if ext in x.extensions), None)
        if f is None:
            from ..errors import DataFormatError
            raise DataFormatError(f"cannot tell the format from {path}; give it explicitly")
        format = f.name
    data = _compress(dumps(value, format, **opts), comp)
    tmp = path + ".tmp"
    with open(tmp, "wb") as fh:
        fh.write(data)
    os.replace(tmp, path)
    return path


def _fallback(v, fmt, mode):
    """A plain equivalent of a value the codecs do not know (called from C++ for each such value)."""
    from .. import api
    if fmt == "json-key":
        return _text(v)
    try:
        import numpy as np
        if isinstance(v, np.ndarray):
            return v.tolist()
        if isinstance(v, np.generic):
            return v.item()
    except ImportError:
        pass
    kind = type(v).__name__
    if kind == "Association":
        return {(k if fmt != "json" or isinstance(k, str) else _text(k)): x for k, x in v.items()}
    if kind == "Rule":
        return {v[0] if fmt != "json" or isinstance(v[0], str) else _text(v[0]): v[1]}
    if kind == "NumericValue":
        if v.imag not in ("0", "0.0") and float(v.imag) != 0:
            return [RawNumber(_jnum(v.real)), RawNumber(_jnum(v.imag))]
        return RawNumber(_jnum(v.real))
    if kind == "PackedMatrix":
        return v.normal()
    if kind == "SparseArray":
        return v.normal() if hasattr(v, "normal") else list(v)
    if isinstance(v, api.Ball):
        return RawNumber(_jnum(v.real))
    if isinstance(v, (set, frozenset)):
        return sorted(v, key=repr)
    if isinstance(v, tuple):
        return list(v)
    if isinstance(v, api.Expr) and v.kind == "symbol" and v.name in ("Null", "None"):
        return None
    if isinstance(v, api.Expr) and v.kind == "constant" and str(v) in ("oo", "inf", "-oo"):
        return float("inf") if not str(v).startswith("-") else float("-inf")
    if isinstance(v, api.Expr):
        if mode == "error":
            from ..errors import DataTypeError
            raise DataTypeError(f"{fmt} has no form for the expression {api.to_mathematica(v)[:80]} "
                                f"(\"Expressions\" -> \"Error\")")
        if mode == "facet":
            import json
            from .. import _core
            return json.loads(_core.facet_convert(api.to_text(v), "surface", "object"))
        return api.to_mathematica(v)
    if hasattr(v, "mathematica_text"):
        return v.mathematica_text(_text)
    return v


def _text(v) -> str:
    from .. import api
    if isinstance(v, str):
        return v
    if isinstance(v, api.Expr):
        return api.to_mathematica(v)
    return str(v)


def _jnum(text: str) -> str:
    """A decimal printed by WolfSymb or mpmath as JSON number text ("1.5e-3", "-2", ".5" -> "0.5")."""
    t = str(text).strip().replace("E", "e").replace("*^", "e")
    if t.startswith("."):
        t = "0" + t
    if t.startswith("-."):
        t = "-0" + t[1:]
    if t.startswith("+"):
        t = t[1:]
    if "e" in t:
        m, e = t.split("e", 1)
        if m.endswith("."):
            m = m[:-1]
        t = m + "e" + e
    elif t.endswith("."):
        t = t[:-1]
    return t
