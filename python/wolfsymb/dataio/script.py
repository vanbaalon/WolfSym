"""Script functions of the data formats: readData, writeData, parseData, formatData, dataInfo, dataFormats.

The converter writes Mathematica's Import, Export, ImportString and ExportString as these. Options are Mathematica
style rules ("Numbers" -> "Exact"). Script values: objects become associations ("RawJSON", CBOR, MessagePack) or
lists of rules ("JSON", as Mathematica's Import does), numbers are exact by default (decimals as the rationals
they denote, as the converter reads decimals), null is Null.
"""

from __future__ import annotations

from . import _format, dumps, info, loads, read, write, formats

__all__ = ["SCRIPT_FUNCTIONS"]

_READ_OPTIONS = {
    "Numbers": ("numbers", {"Exact": "expr", "Machine": "float", "Real": "float", "Decimal": "decimal",
                            "String": "string"}),
    "Duplicates": ("duplicates", {"Last": "last", "First": "first", "Error": "error"}),
    "Lenient": ("lenient", None), "MaxDepth": ("max_depth", None), "MaxElements": ("max_elements", None),
    "MaxExponent": ("max_exponent", None), "MaxBytes": ("max_bytes", None), "Sequence": ("sequence", None),
    "Overflow": ("overflow", {"Error": "error", "Infinity": "inf"}),
    "Expressions": ("expressions", {"FacetIR": "facet", "Text": "text", "None": None}),
    "Objects": ("objects", None),
    # tables (CSV, TSV, Table)
    "Delimiter": ("delimiter", None), "FieldSeparators": ("delimiter", None), "Quote": ("quote", None),
    "Comment": ("comment", None), "Header": ("header", {True: True, False: False, None: "auto"}),
    "Output": ("output", {"Rows": "rows", "Records": "records", "Columns": "columns", "Array": "array"}),
    "Types": ("types", {"Automatic": "auto", None: "auto", "String": "string"}), "Strict": ("strict", None),
    "SkipRows": ("skip_rows", None), "HeaderLines": ("skip_rows", None), "Missing": ("missing", None),
    "SkipBlank": ("skip_blank", None),
    # arrays (NPY, NPZ, MatrixMarket, WXF, Raw)
    "Sparse": ("sparse", {"SparseArray": "wolfsymb", "COO": "coo", "SciPy": "scipy"}),
    "Symmetric": ("symmetric", {"Expand": "expand", "Keep": "keep"}),
    "DataType": ("dtype", None), "Dimensions": ("shape", None), "Offset": ("offset", None),
    "Order": ("order", None),
}
_WRITE_OPTIONS = {
    "Rationals": ("rationals", {"Exact": "exact", "String": "string", "Real": "real"}),
    "NonFinite": ("nonfinite", {"Error": "error", "Null": "null", "Literal": "literal"}),
    "BigIntegers": ("bigints", {"Native": "native", "String": "string"}),
    "Bytes": ("bytes", {"Error": "error", "Base64": "base64"}),
    "Expressions": ("expressions", {"Text": "text", "FacetIR": "facet", "Error": "error"}),
    "Compact": ("compact", None), "Indent": ("indent", None), "SortKeys": ("sort_keys", None),
    "EnsureASCII": ("ensure_ascii", None), "Compression": ("compression", None), "MaxDepth": ("max_depth", None),
    "Delimiter": ("delimiter", None), "FieldSeparators": ("delimiter", None), "Header": ("header", None),
    "Newline": ("newline", None), "Compressed": ("compressed", None), "Field": ("field", None),
    "Symmetry": ("symmetry", None), "DataType": ("dtype", None), "Pack": ("pack", None),
}


def _plain(v):
    """A script value as plain Python for an option value."""
    from .. import api
    if isinstance(v, api.Expr):
        if v.kind == "symbol":
            name = v.name
            return {"True": True, "False": False, "true": True, "false": False, "None": None, "Null": None,
                    "Automatic": None}.get(name, name)
        if v.is_number:
            p = v.to_python()
            return int(p) if hasattr(p, "denominator") and p.denominator == 1 else p
    return v


def _split(args, table, what):
    """(positional arguments, keyword options) from script arguments with trailing rules."""
    from ..errors import UsageError
    from ..script import Rule
    pos, kw = [], {}
    for a in args:
        if isinstance(a, Rule):
            key = _plain(a[0])
            key = key if isinstance(key, str) else str(a[0])
            if key not in table:
                import difflib
                raise UsageError(f"{what}: unknown option {key!r}",
                                 did_you_mean=difflib.get_close_matches(key, list(table), n=2))
            name, values = table[key]
            val = _plain(a[1])
            if values is not None:
                if val not in values:
                    raise UsageError(f"{what}: {key} -> {val!r}; use one of {', '.join(map(str, values))}")
                val = values[val]
            kw[name] = val
        else:
            pos.append(a)
    return pos, kw


def _text_arg(v, what):
    from ..errors import UsageError
    v = _plain(v)
    if not isinstance(v, str):
        raise UsageError(f"{what} must be a string")
    return v


def _to_script(v, rules: bool):
    """Plain decoded data as script values: objects as associations (or lists of rules), floats as machine
    numbers (NumericValue), None as Null."""
    from ..mmacompat import Association
    from ..script import Rule
    if isinstance(v, list):
        return [_to_script(x, rules) for x in v]
    if isinstance(v, dict):
        return Association([(_to_script(k, rules), _to_script(x, rules)) for k, x in v.items()])
    if isinstance(v, tuple):
        return [_to_script(x, rules) for x in v]
    if isinstance(v, _Pairs):
        items = [(_to_script(k, rules), _to_script(x, rules)) for k, x in v.items]
        return [Rule(p) for p in items] if rules else Association(items)
    if isinstance(v, float):
        return _machine(v)
    if isinstance(v, (bytes, bytearray)):
        return bytes(v)
    if type(v).__name__ == "Decimal":
        from ..numerics.values import NumericValue
        t = format(v, "f") if v.is_finite() else str(v)
        return NumericValue(t, "0", max(len(v.as_tuple().digits), 1))
    return v


class _Pairs:
    __slots__ = ("items",)

    def __init__(self, items):
        self.items = items


def _mark_pairs(v):
    """Lists of (key, value) tuples from objects="pairs" as _Pairs (the decoder returns tuples only there)."""
    if isinstance(v, list):
        if v and all(type(p) is tuple and len(p) == 2 for p in v):
            return _Pairs([(_mark_pairs(k), _mark_pairs(x)) for k, x in v])
        return [_mark_pairs(x) for x in v]
    return v


def _machine(x: float):
    from ..numerics.values import NumericValue
    import math
    if not math.isfinite(x):
        from .. import api
        return api.inf if x > 0 else (-api.inf if x < 0 else api.symbol("Indeterminate"))
    return NumericValue(repr(x), "0", 15, source="machine")


_ARRAY_FORMATS = ("npy", "npz", "mtx", "wxf", "raw")


def _read_kw(fmt: str, kw: dict):
    kw = dict(kw)
    codec = _format(fmt).codec
    if "shape" in kw and isinstance(kw["shape"], list):
        kw["shape"] = tuple(_plain(x) for x in kw["shape"])
    if codec in _ARRAY_FORMATS:      # script values: lists, exact sparse arrays, WolfSymb expressions
        kw.setdefault("arrays", "list")
        if codec == "mtx":
            kw.setdefault("sparse", "wolfsymb")
            kw.setdefault("numbers", "expr")
        if codec == "wxf":
            kw.setdefault("expressions", "wolfsymb")
        return kw
    kw.setdefault("numbers", "expr")
    kw["objects"] = "pairs"     # objects decide below; empty objects are distinguished from empty lists
    return kw


def _finish(value, fmt: str):
    rules = _format(fmt).name == "JSON" and fmt.lower() != "rawjson"
    return _to_script(_mark_pairs(value), rules)


def read_data(*args):
    """readData(path, format, opts): Import[path, format]."""
    pos, kw = _split(args, _READ_OPTIONS, "readData")
    if not pos:
        from ..errors import UsageError
        raise UsageError("readData(path, format, options)")
    path = _text_arg(pos[0], "readData: the path")
    fmt = _text_arg(pos[1], "readData: the format") if len(pos) > 1 else None
    if fmt is not None and fmt.lower() in ("data", "elements"):
        fmt = None
    from . import detect
    name = fmt or detect(path, open(path, "rb").read(4096)).name
    return _finish(read(path, name, **_read_kw(name, kw)), name)


def parse_data(*args):
    """parseData(text, format, opts): ImportString[text, format]."""
    pos, kw = _split(args, _READ_OPTIONS, "parseData")
    if len(pos) < 2:
        from ..errors import UsageError
        raise UsageError("parseData(text, format, options)")
    data = pos[0] if isinstance(pos[0], (bytes, bytearray)) else _text_arg(pos[0], "parseData: the text")
    fmt = _text_arg(pos[1], "parseData: the format")
    if _format(fmt).binary and isinstance(data, str):
        data = data.encode("latin-1")   # Mathematica's ExportString of a binary format: one character per byte
    return _finish(loads(data, fmt, **_read_kw(fmt, kw)), fmt)


def _write_kw(kw: dict, fmt: str):
    kw = dict(kw)
    compact = kw.pop("compact", None)
    if compact is False and "indent" not in kw and _format(fmt).name == "JSON":
        kw["indent"] = 2
    return kw


def _for_writing(v):
    """Lists of rules become objects (Mathematica's JSON export does the same)."""
    from ..script import Rule
    if isinstance(v, list):
        if v and all(isinstance(r, Rule) for r in v):
            out = {}
            for r in v:
                k = _plain(r[0]) if not isinstance(r[0], str) else r[0]
                out[k if isinstance(k, (str, int, float, bool)) or k is None else r[0]] = _for_writing(r[1])
            return out
        return [_for_writing(x) for x in v]
    if type(v).__name__ == "Association":
        return {k: _for_writing(x) for k, x in v.items()}
    return v


def write_data(*args):
    """writeData(path, value, format, opts): Export[path, value, format]; the path."""
    pos, kw = _split(args, _WRITE_OPTIONS, "writeData")
    if len(pos) < 2:
        from ..errors import UsageError
        raise UsageError("writeData(path, value, format, options)")
    path = _text_arg(pos[0], "writeData: the path")
    fmt = _text_arg(pos[2], "writeData: the format") if len(pos) > 2 else None
    if fmt is None:
        from . import _split_ext
        ext, _ = _split_ext(path)
        f = next((x for x in formats() if ext in x["extensions"]), None)
        fmt = f["name"] if f else None
    return write(path, _for_writing(pos[1]), fmt, **_write_kw(kw, fmt or "JSON"))


def format_data(*args):
    """formatData(value, format, opts): ExportString[value, format] (a string; binary formats one character per
    byte, as Mathematica's ExportString)."""
    pos, kw = _split(args, _WRITE_OPTIONS, "formatData")
    if len(pos) < 2:
        from ..errors import UsageError
        raise UsageError("formatData(value, format, options)")
    fmt = _text_arg(pos[1], "formatData: the format")
    kw = _write_kw(kw, fmt)
    kw.pop("compression", None)
    data = dumps(_for_writing(pos[0]), fmt, **kw)
    return data.decode("utf-8") if not _format(fmt).binary else data.decode("latin-1")


def data_info(*args):
    """dataInfo(path, format): an association of what the file holds (format, bytes, kind, length, keys)."""
    from ..mmacompat import Association
    from ..script import Rule
    pos, _ = _split(args, {}, "dataInfo")
    path = _text_arg(pos[0], "dataInfo: the path")
    fmt = _text_arg(pos[1], "dataInfo: the format") if len(pos) > 1 else None
    d = info(path, fmt)
    return Association([(k, v if v is not None else None) for k, v in d.items()])


def data_formats():
    """dataFormats(): the registered formats, each an association."""
    from ..mmacompat import Association
    return [Association(list(f.items())) for f in formats()]


SCRIPT_FUNCTIONS = {"readData": read_data, "writeData": write_data, "parseData": parse_data,
                    "formatData": format_data, "dataInfo": data_info, "dataFormats": data_formats}
