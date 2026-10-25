"""Bounded scalar/vector fields, slices, isosurfaces and volumes for offline 3D."""

from __future__ import annotations
import copy
import math
from .three import _node, _figure, _point, _range
from .scientific import _axis, _records
from .program import compile_program, validate_program
from .spec import _finite
from .composition import ColorBar, colorbar, _validate_colorbar

FIELD_KINDS = {"implicit", "slice", "vector", "stream", "volume"}


def clip_plane(
    normal=(1, 0, 0),
    offset=0,
    *,
    enabled=True,
    clip=True,
    section=True,
    color="#d24f26",
):
    """Keep normal·world_position >= offset; sections intersect the original mesh."""
    n = _point(normal)
    length = math.sqrt(sum(v * v for v in n))
    _finite(offset)
    if length < 1e-12:
        raise ValueError("plane normal must be nonzero")
    p = {
        "normal": [v / length for v in n],
        "offset": float(offset) / length,
        "enabled": enabled,
        "clip": clip,
        "section": section,
        "color": color,
    }
    validate_planes([p])
    return p


def validate_planes(planes):
    from .scene import validate_style

    if not isinstance(planes, list) or len(planes) > 4:
        raise ValueError("at most four clipping/section planes")
    for p in planes:
        if not isinstance(p, dict) or any(
            type(p.get(k)) is not bool for k in ("enabled", "clip", "section")
        ):
            raise ValueError("invalid clipping plane flags")
        n = _point(p["normal"])
        _finite(p["offset"])
        if abs(sum(v * v for v in n) - 1) > 1e-8:
            raise ValueError("plane normal must have unit length")
        validate_style({"stroke": p["color"]})


def _scale(scale):
    if scale is None:
        scale = colorbar(-1, 1, colors=("#264b96", "#37b8b1", "#f5d06a"), label="f")
    if not isinstance(scale, ColorBar):
        raise TypeError("color_scale must be viz.ColorBar")
    return scale.to_dict()


def _field(
    kind,
    expressions,
    *,
    x=(-2, 2),
    y=(-2, 2),
    z=(-2, 2),
    parameters=None,
    resolution=20,
    color_scale=None,
    level=None,
    plane=None,
    seeds=None,
    steps=256,
    step_size=0.04,
    vector_scale=0.7,
    mode="mip",
    data=None,
    **options,
):
    expressions = list(expressions)
    axes = [
        _axis(r, name, expressions, None) for r, name in zip((x, y, z), ("x", "y", "z"))
    ]
    variables = [a for a, _ in axes]
    ranges = [r for _, r in axes]
    mapped = kind != "implicit" or color_scale is not None
    fields = {
        "ranges": ranges,
        "resolution": resolution,
        "color_scale": _scale(color_scale),
        "color_by": "scalar" if mapped else "uniform",
        "show_colorbar": options.pop("show_colorbar", mapped),
    }
    if level is None:
        level = 0 if kind == "implicit" else sum(fields["color_scale"]["domain"]) / 2
    records = _records(variables, parameters)
    if data is None:

        def projected(e):
            return hasattr(e, "kind") and (
                (
                    e.kind == "call"
                    and e.head.name in ("re", "im", "arg", "abs", "conjugate")
                )
                or any(projected(a) for a in e.args)
            )

        try:
            program = compile_program(
                expressions,
                variables,
                parameters or {},
                complex=any(projected(e) for e in expressions),
            )
        except ValueError as exc:
            if str(exc) != "unsupported numeric domain":
                raise
            program = compile_program(
                expressions, variables, parameters or {}, complex=True
            )
        fields["program"] = program
    else:
        if parameters:
            raise ValueError("supplied volumes have no native parameters")
        values = []
        size = None
        layers = list(data)
        if not 2 <= len(layers) <= 32:
            raise ValueError("volume dimensions must be 2–32")
        ny = nx = None
        for layer in layers:
            layer = list(layer)
            if ny is None:
                ny = len(layer)
            if len(layer) != ny or not 2 <= ny <= 32:
                raise ValueError("volume must be rectangular [z][y][x]")
            for row in layer:
                row = list(row)
                if nx is None:
                    nx = len(row)
                if len(row) != nx or not 2 <= nx <= 32:
                    raise ValueError("volume must be rectangular [z][y][x]")
                for v in row:
                    if v is None:
                        values.append(None)
                    else:
                        from . import _coordinate

                        values.append(_coordinate(v))
        size = [nx, ny, len(layers)]
        if len(values) > 32768:
            raise ValueError("volume sample budget exceeded")
        fields.update(values=values, grid_size=size, data_source=True)
    if kind in ("implicit", "volume"):
        fields["level"] = float(level)
    if kind == "slice":
        fields["plane"] = copy.deepcopy(plane or clip_plane((0, 0, 1), 0, clip=False))
    if kind == "vector":
        fields["vector_scale"] = float(vector_scale)
    if kind == "stream":
        fields.update(
            seeds=[_point(s) for s in (seeds if seeds is not None else [(1, 0, 0)])],
            steps=steps,
            step_size=float(step_size),
        )
    if kind == "volume":
        fields["mode"] = mode
    styles = {
        k: options.pop(k)
        for k in list(options)
        if k in ("color", "opacity", "wireframe", "name", "label", "metadata")
    }
    styles["width"] = options.pop("line_width", 2)
    if "transform" in options:
        raise ValueError(
            "field coordinates are world coordinates; transform explicit sampled geometry instead"
        )
    node = _node(kind, **fields, **styles)
    for key, r in zip(("xrange", "yrange", "zrange"), ranges):
        options.setdefault(key, r)
    return _figure([node], inputs=records, **options)


def implicit_plot3d(expression, **options):
    """Sample f(x,y,z)=level with bounded marching tetrahedra."""
    return _field("implicit", [expression], **options)


def slice_plot(expression, **options):
    """Scalar field on an arbitrary plane, colored with an explicit scale."""
    options.setdefault("resolution", 32)
    return _field("slice", [expression], **options)


def vector_plot3d(expressions, **options):
    expressions = list(expressions)
    if len(expressions) != 3:
        raise ValueError("a 3D vector field needs three outputs")
    options.setdefault("resolution", 6)
    return _field("vector", expressions, **options)


def stream_plot3d(expressions, **options):
    expressions = list(expressions)
    if len(expressions) != 3:
        raise ValueError("a 3D vector field needs three outputs")
    options.setdefault("resolution", 4)
    return _field("stream", expressions, **options)


def volume_plot(expression, **options):
    """WebGL2 maximum-intensity projection or ray-marched isosurface."""
    return _field("volume", [expression], **options)


def list_volume_plot(data, **options):
    """Uniform scalar grid in [z][y][x] order; None marks missing samples."""
    return _field("volume", [], data=data, **options)


def list_isosurface(data, **options):
    return _field("implicit", [], data=data, **options)


def list_slice_plot(data, **options):
    options.setdefault("resolution", 32)
    return _field("slice", [], data=data, **options)


def validate_field(n, parameters):
    kind = n["kind"]
    if len(n["ranges"]) != 3:
        raise ValueError("fields require three world ranges")
    for r in n["ranges"]:
        _range(r)
    limits = {"implicit": 24, "slice": 64, "vector": 10, "stream": 10, "volume": 31}
    if type(n["resolution"]) is not int or not 2 <= n["resolution"] <= limits[kind]:
        raise ValueError("3D field resolution budget")
    if n["transform"] != [1, 0, 0, 0, 0, 1, 0, 0, 0, 0, 1, 0, 0, 0, 0, 1]:
        raise ValueError("field transforms must be identity")
    _validate_colorbar(n["color_scale"])
    if n.get("color_by", "scalar") not in ("scalar", "uniform"):
        raise ValueError("invalid field color mapping")
    if type(n.get("show_colorbar", True)) is not bool:
        raise ValueError("invalid colorbar flag")
    if "program" in n:
        validate_program(n["program"], parameters)
        if len(n["program"]["variables"]) != 3 or len(n["program"]["outputs"]) != (
            3 if kind in ("vector", "stream") else 1
        ):
            raise ValueError("invalid 3D field program shape")
    else:
        size = n.get("grid_size")
        values = n.get("values")
        if (
            kind in ("vector", "stream")
            or not isinstance(size, list)
            or len(size) != 3
            or any(type(v) is not int or not 2 <= v <= 32 for v in size)
        ):
            raise ValueError("invalid volume dimensions")
        if (
            not isinstance(values, list)
            or len(values) != math.prod(size)
            or len(values) > 32768
        ):
            raise ValueError("invalid volume payload")
        for v in values:
            if v is not None:
                _finite(v)
    if kind in ("implicit", "volume"):
        _finite(n["level"])
    if kind == "volume" and n["mode"] not in ("mip", "iso"):
        raise ValueError("unsupported volume mode")
    if kind == "slice":
        validate_planes([n["plane"]])
    if kind == "vector":
        _finite(n["vector_scale"])
        if not 0 < n["vector_scale"] <= 2:
            raise ValueError("vector scale must be 0–2")
    if kind == "stream":
        if not isinstance(n["seeds"], list) or not 1 <= len(n["seeds"]) <= 32:
            raise ValueError("streamline seed budget")
        for p in n["seeds"]:
            _point(p)
        _finite(n["step_size"])
        if (
            type(n["steps"]) is not int
            or not 8 <= n["steps"] <= 512
            or not 1e-5 <= n["step_size"] <= 1
        ):
            raise ValueError("streamline integration budget")
    return (
        math.prod(n.get("grid_size", [n["resolution"] + 1] * 3))
        if kind in ("implicit", "volume")
        else (n["resolution"] + 1) ** 2
        if kind == "slice"
        else len(n["seeds"]) * (n["steps"] + 1)
        if kind == "stream"
        else (n["resolution"] + 1) ** 3 * 5
    )


def validate_field_view(nodes, view):
    from .three import _flatten

    if "planes3d" in view:
        validate_planes(view["planes3d"])
    if "fields3d" not in view:
        return
    controls = view["fields3d"]
    byid = {n["id"]: n for n in _flatten(nodes) if n["kind"] in FIELD_KINDS}
    if not isinstance(controls, dict) or set(controls) - set(byid):
        raise ValueError("unknown 3D field control")
    for id, c in controls.items():
        n = byid[id]
        if not isinstance(c, dict) or set(c) - {"level", "plane", "mode"}:
            raise ValueError("invalid field control")
        if "level" in c:
            _finite(c["level"])
            if n["kind"] not in ("implicit", "volume"):
                raise ValueError("field has no level")
        if "plane" in c:
            if n["kind"] != "slice":
                raise ValueError("field has no slice plane")
            validate_planes([c["plane"]])
        if "mode" in c and (n["kind"] != "volume" or c["mode"] not in ("mip", "iso")):
            raise ValueError("invalid volume mode")
