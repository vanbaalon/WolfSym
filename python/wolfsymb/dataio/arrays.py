"""Array formats (data-io plan IO3): NPY, NPZ, Matrix Market, raw binary, WXF.

The parsing and encoding is C++ (cpp/io/arrays.cpp): NPY headers, Matrix Market text, WXF tokens and FullForm. This
module turns the decoded buffers into numpy arrays (or nested lists when numpy is not installed or arrays="list"),
SciPy sparse matrices, WolfSymb SparseArrays or plain coordinate dicts, and does the container work (zip for NPZ,
zlib for compressed WXF).
"""

from __future__ import annotations

import io
import struct
import zipfile
import zlib
from fractions import Fraction

from .. import _core
from ._values import Mathematica, nest

_STRUCT = {"b1": "?", "i1": "b", "u1": "B", "i2": "h", "u2": "H", "i4": "i", "u4": "I", "i8": "q", "u8": "Q",
           "f2": "e", "f4": "f", "f8": "d", "c8": "f", "c16": "d"}


def _numpy(arrays):
    if arrays == "list":
        return None
    try:
        import numpy as np
        return np
    except ImportError:
        if arrays == "numpy":
            from ..errors import UsageError
            raise UsageError("arrays='numpy' needs numpy installed") from None
        return None


def _type_error(msg):
    from ..errors import DataTypeError
    return DataTypeError(msg)


def _parse_error(msg):
    from ..errors import DataParseError
    return DataParseError(msg)


def _inflate(data: bytes) -> bytes:
    try:
        return b"8:" + zlib.decompress(data[3:])
    except zlib.error as ex:
        raise _parse_error(f"WXF: the compressed (8C:) data is damaged: {ex}") from None


# ---------------------------------------------------------------- NPY / NPZ

def npy_loads(data: bytes, arrays=None, mmap_path=None):
    h = _core.npy_header_parse(data)
    shape, descr, fortran, off = h["shape"], h["descr"], h["fortran_order"], h["offset"]
    np = _numpy(arrays)
    count = 1
    for d in shape:
        count *= d
    if np is not None:
        try:
            dt = np.dtype(descr)
        except TypeError:
            raise _type_error(f"NPY: unknown dtype {descr!r}") from None
        if mmap_path is not None:
            return np.memmap(mmap_path, dtype=dt, mode="r", offset=off, shape=shape, order="F" if fortran else "C")
        need = count * dt.itemsize
        if len(data) - off < need:
            raise _type_error(f"NPY: {len(data) - off} data bytes for {count} values of {descr}")
        a = np.frombuffer(data, dtype=dt, count=count, offset=off)
        return a.reshape(shape, order="F" if fortran else "C")
    order, kind = descr[0], descr[1:]
    if kind not in _STRUCT:
        raise _type_error(f"NPY: dtype {descr} needs numpy (only numbers and booleans are read without it)")
    code = _STRUCT[kind]
    per = 2 if kind[0] == "c" else 1
    endian = ">" if order == ">" else "<"
    size = struct.calcsize(code)
    try:
        flat = list(struct.unpack_from(f"{endian}{count * per}{code}", data, off))
    except struct.error:
        raise _parse_error(f"NPY: the data is shorter than {count} values of {descr}") from None
    if per == 2:
        flat = [complex(flat[k], flat[k + 1]) for k in range(0, len(flat), 2)]
    if fortran and len(shape) > 1:       # column-major to nested row-major lists
        idx = _fortran_to_c(shape)
        flat = [flat[i] for i in idx]
    _ = size
    return nest(flat, tuple(shape)) if shape else flat[0]


def _fortran_to_c(shape):
    import itertools
    strides, s = [], 1
    for d in shape:
        strides.append(s)
        s *= d
    return [sum(i * st for i, st in zip(ix, strides)) for ix in itertools.product(*[range(d) for d in shape])]


def _infer(value):
    """(descr, flat row-major values, shape) of nested lists for an NPY without numpy."""
    shape, cur = [], value
    while isinstance(cur, (list, tuple)):
        shape.append(len(cur))
        cur = cur[0] if cur else None
    flat = []

    def walk(v, k):
        if k == len(shape):
            flat.append(v)
            return
        if not isinstance(v, (list, tuple)) or len(v) != shape[k]:
            raise _type_error("NPY: a ragged nested list")
        for x in v:
            walk(x, k + 1)
    walk(value, 0)
    if all(isinstance(x, bool) for x in flat):
        return "|b1", flat, shape
    if all(isinstance(x, int) and not isinstance(x, bool) and -2 ** 63 <= x < 2 ** 63 for x in flat):
        return "<i8", flat, shape
    if all(isinstance(x, (int, float)) and not isinstance(x, bool) for x in flat):
        return "<f8", [float(x) for x in flat], shape
    if all(isinstance(x, (int, float, complex)) and not isinstance(x, bool) for x in flat):
        return "<c16", [complex(x) for x in flat], shape
    raise _type_error("NPY holds numbers of one machine type: integers beyond 64 bits, rationals and expressions "
                      "do not fit (use CBOR or WXF for exact values)")


def npy_dumps(value) -> bytes:
    try:
        import numpy as np
    except ImportError:
        np = None
    if np is not None and not isinstance(value, np.ndarray):
        try:
            descr, flat, shape = _infer(value)
            value = np.array(value, dtype=np.dtype(descr))
        except Exception:
            raise
    if np is not None:
        a = value
        if a.dtype.hasobject:
            raise _type_error("NPY: object arrays are pickles; they are never written")
        if a.dtype.names is not None:
            raise _type_error("NPY: structured dtypes are not supported")
        fortran = bool(a.flags.f_contiguous and not a.flags.c_contiguous)
        descr = np.lib.format.dtype_to_descr(a.dtype)
        head = _core.npy_header_encode(descr, fortran, list(a.shape))
        return head + a.tobytes(order="F" if fortran else "C")
    descr, flat, shape = _infer(value)
    head = _core.npy_header_encode(descr, False, shape)
    kind = descr[1:]
    if kind == "c16":
        flat = [p for z in flat for p in (z.real, z.imag)]
    return head + struct.pack(f"<{len(flat)}{_STRUCT[kind]}", *flat)


def npz_loads(data: bytes, arrays=None):
    out = {}
    try:
        with zipfile.ZipFile(io.BytesIO(data)) as z:
            for name in z.namelist():
                key = name[:-4] if name.endswith(".npy") else name
                out[key] = npy_loads(z.read(name), arrays)
    except (zipfile.BadZipFile, zlib.error, EOFError) as ex:
        raise _parse_error(f"NPZ: not a readable zip archive: {ex}") from None
    return out


def npz_dumps(value, compressed=False) -> bytes:
    if not isinstance(value, dict):
        value = {f"arr_{k}": v for k, v in enumerate(value if isinstance(value, (list, tuple)) else [value])}
    buf = io.BytesIO()
    with zipfile.ZipFile(buf, "w", zipfile.ZIP_DEFLATED if compressed else zipfile.ZIP_STORED) as z:
        for k, v in value.items():
            z.writestr(f"{k}.npy", npy_dumps(v))
    return buf.getvalue()


# ---------------------------------------------------------------- raw binary

def raw_loads(data: bytes, dtype="<f8", shape=None, offset=0, order="C", arrays=None):
    np = _numpy(arrays)
    if np is not None:
        dt = np.dtype(dtype)
        count = -1 if shape is None else int(__import__("math").prod(shape))
        a = np.frombuffer(data, dtype=dt, count=count, offset=offset)
        return a if shape is None else a.reshape(shape, order=order)
    d = str(dtype)
    order_ch, kind = (d[0], d[1:]) if d[0] in "<>|=" else ("<", d)
    if kind not in _STRUCT:
        raise _type_error(f"raw dtype {dtype} needs numpy")
    size = struct.calcsize(_STRUCT[kind]) * (2 if kind[0] == "c" else 1)
    n = (len(data) - offset) // size
    flat = list(struct.unpack_from(f"{'>' if order_ch == '>' else '<'}{n * (2 if kind[0] == 'c' else 1)}{_STRUCT[kind]}",
                                   data, offset))
    if kind[0] == "c":
        flat = [complex(flat[k], flat[k + 1]) for k in range(0, len(flat), 2)]
    return nest(flat, tuple(shape)) if shape else flat


def raw_dumps(value, dtype=None) -> bytes:
    import numpy as np
    a = np.asarray(value, dtype=dtype)
    return a.tobytes()


# ---------------------------------------------------------------- Matrix Market

def mm_loads(data: bytes, sparse="coo", numbers="float", arrays=None, symmetric="expand", max_elements=None):
    """sparse: "coo" (a dict: shape, rows, cols, values, field, symmetry), "scipy" (scipy.sparse coo_array),
    "wolfsymb" (matrices.SparseArray, exact). Array-form files give a dense 2-D array."""
    exact = numbers in ("fraction", "expr") or sparse == "wolfsymb"
    m = _core.mm_parse(data, exact, {"max_elements": max_elements} if max_elements else {})
    np = _numpy(arrays)
    rows = list(struct.unpack(f"<{len(m['rows']) // 8}q", m["rows"])) if np is None else \
        np.frombuffer(m["rows"], dtype="<i8")
    cols = list(struct.unpack(f"<{len(m['cols']) // 8}q", m["cols"])) if np is None else \
        np.frombuffer(m["cols"], dtype="<i8")
    field = m["field"]
    if field == "integer":
        vals = list(struct.unpack(f"<{len(m['ints']) // 8}q", m["ints"]))
        for at, text in m["bigints"]:
            vals[at] = int(text)
        if np is not None and not m["bigints"]:
            vals = np.array(vals, dtype=np.int64)
    elif field == "pattern":
        vals = [1] * len(rows) if np is None else np.ones(len(rows), dtype=np.int64)
    else:
        if exact:
            from .__init__ import _exact_number
            re = [_exact_number(t, numbers) for t in m["text_re"]]
            vals = re if field == "real" else [(a, _exact_number(b, numbers)) for a, b in zip(re, m["text_im"])]
        else:
            re = struct.unpack(f"<{len(m['re']) // 8}d", m["re"]) if np is None else np.frombuffer(m["re"], "<f8")
            if field == "complex":
                im = struct.unpack(f"<{len(m['im']) // 8}d", m["im"]) if np is None else np.frombuffer(m["im"], "<f8")
                vals = [complex(a, b) for a, b in zip(re, im)] if np is None else re + 1j * im
            else:
                vals = list(re) if np is None else re
    shape = tuple(m["shape"])
    sym = m["symmetry"]
    if np is not None and isinstance(vals, list):     # exact or big values: plain Python lists throughout
        rows, cols = [int(x) for x in rows], [int(x) for x in cols]
    if sym != "general" and symmetric == "expand":
        rows, cols, vals = _mirror(rows, cols, vals, sym, np)
    if m["format"] == "array":
        if np is not None and not isinstance(vals, list):
            dense = np.zeros(shape, dtype=vals.dtype)
            dense[np.asarray(rows), np.asarray(cols)] = vals
            return dense
        dense = [[0] * shape[1] for _ in range(shape[0])]
        for i, j, v in zip(rows, cols, vals):
            dense[i][j] = v
        return dense
    if sparse == "scipy":
        import scipy.sparse as sp
        return sp.coo_array((np.asarray(vals), (np.asarray(rows), np.asarray(cols))), shape=shape)
    if sparse == "wolfsymb":
        from .. import api
        from ..matrices import SparseArray
        conv = [api.number(v) if not isinstance(v, tuple) else api.number(v[0]) + api.I * api.number(v[1]) for v in vals]
        return SparseArray({(int(i), int(j)): v for i, j, v in zip(rows, cols, conv)}, shape, max_entries=len(conv) + 1)
    return {"shape": shape, "rows": rows, "cols": cols, "values": vals, "field": field,
            "symmetry": sym if symmetric != "expand" else "general", "comments": m["comments"]}


def _mirror(rows, cols, vals, sym, np):
    """The full matrix from the lower triangle: symmetric (a_ji = a_ij), skew (−a_ij), hermitian (conj a_ij)."""
    if np is not None and not isinstance(vals, list):
        off = rows != cols
        mv = vals[off]
        if sym == "skew-symmetric":
            mv = -mv
        elif sym == "hermitian":
            mv = np.conj(mv)
        return (np.concatenate([rows, cols[off]]), np.concatenate([cols, rows[off]]), np.concatenate([vals, mv]))
    rows, cols = [int(x) for x in rows], [int(x) for x in cols]
    r2, c2, v2 = list(rows), list(cols), list(vals)
    for i, j, v in zip(rows, cols, vals):
        if i != j:
            r2.append(j)
            c2.append(i)
            if sym == "skew-symmetric":
                v2.append(-v if not isinstance(v, tuple) else (-v[0], -v[1]))
            elif sym == "hermitian":
                v2.append(v.conjugate() if not isinstance(v, tuple) else (v[0], -v[1]))
            else:
                v2.append(v)
    return r2, c2, v2


def mm_dumps(value, field=None, symmetry="general", comment=None) -> bytes:
    """A scipy sparse matrix, a coo dict (as read), a WolfSymb SparseArray (exact integers only) or a dense 2-D
    array / nested list. Dense input is written in the array form, sparse input in the coordinate form."""
    np = _numpy(None)
    if hasattr(value, "tocoo"):
        c = value.tocoo()
        rows, cols, vals, shape, fmt = c.row.tolist(), c.col.tolist(), c.data.tolist(), c.shape, "coordinate"
    elif isinstance(value, dict) and "rows" in value:
        rows, cols, shape, fmt = list(value["rows"]), list(value["cols"]), value["shape"], "coordinate"
        vals = list(value["values"])
        field = field or value.get("field")
    elif type(value).__name__ == "SparseArray" and hasattr(value, "entries"):
        items = sorted(value.entries.items())
        rows = [k[0] for k, _ in items]
        cols = [k[1] for k, _ in items]
        vals = []
        for _, v in items:
            x = v.to_python() if v.kind == "number" else None
            if not isinstance(x, int):
                raise _type_error("MatrixMarket: entries are integers or reals; this SparseArray holds "
                                  f"{v} (write it as CBOR or WXF to keep it exact)")
            vals.append(x)
        shape, fmt = value.shape, "coordinate"
    else:
        a = np.asarray(value) if np is not None else None
        if a is not None:
            shape = a.shape
            vals = a.flatten(order="F").tolist()
        else:
            shape = (len(value), len(value[0]) if value else 0)
            vals = [value[i][j] for j in range(shape[1]) for i in range(shape[0])]
        rows = cols = []
        fmt = "array"
    if field is None:
        if fmt == "coordinate" and not vals:
            field = "pattern"
        elif all(isinstance(v, int) and not isinstance(v, bool) for v in vals):
            field = "integer"
        elif any(isinstance(v, complex) for v in vals):
            field = "complex"
        else:
            field = "real"
    if field == "real":
        vals = [float(v) for v in vals]
    return _core.mm_dump(fmt, field, symmetry, int(shape[0]), int(shape[1]), rows, cols,
                         None if field == "pattern" else vals, comment)


# ---------------------------------------------------------------- WXF

def wxf_loads(data: bytes, arrays=None, expressions=None, max_depth=None, max_elements=None):
    """WXF bytes: numbers, strings, lists, associations (dicts), packed/numeric arrays (numpy arrays, else
    lists), True/False/Null, Rational and Complex; other expressions come back as Mathematica (FullForm text),
    or as WolfSymb expressions with expressions="wolfsymb" where WolfSymb can read them."""
    if data[:3] == b"8C:":
        data = _inflate(data)
    opts = {}
    if arrays is not None:
        opts["arrays"] = arrays
    if max_depth:
        opts["max_depth"] = max_depth
    if max_elements:
        opts["max_elements"] = max_elements
    v = _core.wxf_parse(data, opts)
    if expressions == "wolfsymb":
        v = _to_wolfsymb(v)
    return v


def _to_wolfsymb(v):
    from .. import api
    if isinstance(v, Mathematica):
        try:
            return api.from_mathematica(str(v))
        except Exception:  # noqa: BLE001 - no WolfSymb form: keep the text
            return v
    if isinstance(v, list):
        return [_to_wolfsymb(x) for x in v]
    if isinstance(v, dict):
        return {k: _to_wolfsymb(x) for k, x in v.items()}
    return v


_WXF_ELEM = {"int8": 0, "int16": 1, "int32": 2, "int64": 3, "uint8": 16, "uint16": 17, "uint32": 18, "uint64": 19,
             "float32": 34, "float64": 35, "complex64": 51, "complex128": 52}
_PACKABLE = {0, 1, 2, 3, 35, 52}


def _wxf_fallback(v):
    from .. import api
    try:
        import numpy as np
        if isinstance(v, np.ndarray):
            code = _WXF_ELEM.get(v.dtype.name)
            if code is None or v.ndim == 0:
                return v.tolist()
            a = np.ascontiguousarray(v, dtype=v.dtype.newbyteorder("<"))
            return ("array", code in _PACKABLE, code, list(a.shape), a.tobytes())
        if isinstance(v, np.generic):
            return v.item()
    except ImportError:
        pass
    if isinstance(v, Fraction):
        return ("fullform", f"Rational[{v.numerator}, {v.denominator}]")
    if isinstance(v, Mathematica):
        return ("fullform", str(v))
    if isinstance(v, api.Expr):
        return ("fullform", api.to_mathematica(v, True))
    if hasattr(v, "normal") and callable(v.normal):
        return v.normal()
    if isinstance(v, (set, frozenset)):
        return sorted(v, key=repr)
    from decimal import Decimal
    if isinstance(v, Decimal):
        t = format(v, "f") if v == v.to_integral_value() else str(v)
        digits = len(v.as_tuple().digits)
        return ("fullform", f"{t.replace('E', '*^')}`{digits}.")
    return v


def wxf_dumps(value, compression=None, pack=True) -> bytes:
    out = _core.wxf_dump(value, {"pack": bool(pack)}, _wxf_fallback)
    if compression in ("zlib", True, "wxf"):
        return b"8C:" + zlib.compress(out[2:])
    return out


def wxf_of_expression(expr) -> bytes:
    """The WXF bytes of a WolfSymb expression (BinarySerialize in Mathematica gives the same expression)."""
    from .. import api
    return _core.wxf_of_fullform(api.to_mathematica(expr, True))


def expression_of_wxf(data: bytes):
    """A WolfSymb expression from WXF bytes (BinarySerialize output)."""
    from .. import api
    if data[:3] == b"8C:":
        data = _inflate(data)
    return api.from_mathematica(_core.wxf_to_fullform(data))
