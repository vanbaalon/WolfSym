"""Bounded binary datasets. Source rows stay distinct from display aggregates."""

from __future__ import annotations

import base64
import hashlib
import math
import struct
import sys
from array import array
from functools import lru_cache

PACKED_BYTES = 8 * 1024 * 1024
PACKED_SPEC_BYTES = 12 * 1024 * 1024


def spec_budget(spec):
    leaves = (
        [p.get("figure", {}) for p in spec.get("panels", [])]
        if spec.get("schema") == "wolfsymb.visual/3"
        else [spec]
    )
    return (
        PACKED_SPEC_BYTES
        if any(p.get("packed") for f in leaves for p in f.get("plots", []))
        else 1_000_000
    )


def _pack(values, shape, kind):
    raw = struct.pack("<" + "d" * len(values), *values)
    return {
        "version": 1,
        "encoding": "base64-f64le",
        "kind": kind,
        "shape": shape,
        "bytes": len(raw),
        "sha256": hashlib.sha256(raw).hexdigest(),
        "data": base64.b64encode(raw).decode("ascii"),
    }


@lru_cache(maxsize=1)
def _unpack(data, digest, size):
    raw = base64.b64decode(data, validate=True)
    if len(raw) != size or hashlib.sha256(raw).hexdigest() != digest:
        raise ValueError("packed buffer length or checksum mismatch")
    values = array("d")
    values.frombytes(raw)
    if sys.byteorder != "little":
        values.byteswap()
    if any(not math.isfinite(v) or abs(v) > 1e100 for v in values):
        raise ValueError("packed data must be finite")
    return values


def validate_packed(plot):
    p = plot["packed"]
    if (
        not isinstance(p, dict)
        or p.get("version") != 1
        or p.get("encoding") != "base64-f64le"
        or p.get("kind") not in ("xy", "grid")
    ):
        raise ValueError("unsupported packed buffer")
    shape = p.get("shape")
    if (
        not isinstance(shape, list)
        or len(shape) != 2
        or any(type(n) is not int or n < 1 for n in shape)
    ):
        raise ValueError("invalid packed shape")
    if p["kind"] == "xy":
        if (
            shape[0] > 200000
            or shape[1] != 2
            or plot["kind"] != "series"
            or plot["mode"] not in ("line", "scatter")
            or plot.get("data")
            or plot.get("ids")
            or plot.get("errors")
        ):
            raise ValueError(
                "packed xy supports at most 200000 finite pairs in line/scatter views"
            )
    elif (
        max(shape) > 1024
        or plot["kind"] != "field"
        or plot["mode"] != "density"
        or plot.get("program")
    ):
        raise ValueError("packed grids support density views up to 1024 per axis")
    size = math.prod(shape) * 8
    if (
        p.get("bytes") != size
        or size > PACKED_BYTES
        or not isinstance(p.get("sha256"), str)
        or len(p["sha256"]) != 64
        or not isinstance(p.get("data"), str)
        or len(p["data"]) != 4 * ((size + 2) // 3)
    ):
        raise ValueError("packed buffer exceeds bounds")
    values = _unpack(p["data"], p["sha256"], size)
    if (
        p["kind"] == "xy"
        and plot["mode"] == "line"
        and any(values[i] < values[i - 2] for i in range(2, len(values), 2))
    ):
        raise ValueError("packed line x coordinates must be nondecreasing")
    return size


def large_list_plot(
    points,
    *,
    mode="scatter",
    label=r"\text{Data}",
    color="#3067c9",
    xrange=None,
    yrange=None,
    **options,
):
    """Pack up to 200000 finite pairs; zoom refines aggregates into original rows.

    Line input must be ordered by nondecreasing x. For gaps or custom row IDs use
    list_plot instead. Aggregate marks never acquire an individual row identity.
    """
    from .scientific import _bounds, _coordinate, _figure

    rows = []
    for row in points:
        if len(rows) >= 200000:
            raise ValueError("packed xy exceeds 200000 rows")
        if len(row) != 2:
            raise ValueError("packed xy requires coordinate pairs")
        rows.append([_coordinate(v) for v in row])
    if not rows or mode not in ("line", "scatter"):
        raise ValueError("supply finite pairs and line or scatter mode")
    xr, yr = _bounds(rows)
    p = {
        "kind": "series",
        "mode": mode,
        "label": label,
        "color": color,
        "width": 2,
        "data": [],
        "ids": [],
        "errors": {},
        "marker_size": 2,
        "baseline": 0,
        "fill": "#b8cdf0",
        "packed": _pack([v for row in rows for v in row], [len(rows), 2], "xy"),
    }
    return _figure([p], xrange or xr, yrange or yr, **options)


def large_heatmap(
    values, *, x=(0, 1), y=(0, 1), colors="viridis", color_range=None, **options
):
    """Finite regular grid; viewport tiles use exact source-cell means and counts."""
    from .scientific import _color_scale, _coordinate, _figure

    rows = []
    for row in values:
        if len(rows) >= 1024:
            raise ValueError("packed grid exceeds 1024 rows")
        r = [_coordinate(v) for v in row]
        if not 1 <= len(r) <= 1024 or rows and len(r) != len(rows[0]):
            raise ValueError("expected rectangular finite grid, at most 1024 columns")
        rows.append(r)
    if not rows:
        raise ValueError("empty grid")
    flat = [v for row in rows for v in row]
    p = {
        "kind": "field",
        "mode": "density",
        "label": options.pop("label", r"\text{Cell mean}"),
        "color": "#3067c9",
        "width": 1,
        "grid": [[0]],
        "grid_domain": [*x, *y],
        "resolution": 64,
        "levels": [],
        "component": "re",
        "show_colorbar": True,
        "color_scale": _color_scale(flat, colors=colors, color_range=color_range),
        "packed": _pack(flat, [len(rows), len(rows[0])], "grid"),
    }
    return _figure([p], x, y, **options)


def unpack_data(figure, plot=0):
    """Recover original binary rows, never the display aggregation."""
    p = figure.spec.to_dict()["plots"][plot]
    validate_packed(p)
    b = p["packed"]
    v = _unpack(b["data"], b["sha256"], b["bytes"])
    n = b["shape"][1]
    return [list(v[i : i + n]) for i in range(0, len(v), n)]


def with_numeric_backend(figure, backend="wasm"):
    """Request the optional bounded arithmetic WASM backend; unsupported programs
    retain the JavaScript interpreter. Actual use is reported in diagnostics.
    """
    if backend not in ("javascript", "wasm"):
        raise ValueError("backend must be javascript or wasm")
    from . import Figure, VisualSpec

    spec = figure.spec.to_dict()

    def visit(value):
        if isinstance(value, dict):
            if {
                "instructions",
                "outputs",
                "dtype",
                "variables",
                "guards",
                "sources",
                "branch",
            } <= value.keys():
                value["backend"] = backend
            for k, v in list(value.items()):
                if k not in ("data", "payload", "expression"):
                    visit(v)
        elif isinstance(value, list):
            for v in value:
                visit(v)

    visit(spec)
    return Figure(VisualSpec.from_dict(spec))
