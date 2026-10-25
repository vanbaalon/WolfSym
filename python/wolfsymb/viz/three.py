"""Portable core 3D. Native expressions are retained; Three.js handles geometry/rendering."""

from __future__ import annotations
from dataclasses import dataclass
import copy
import math
from .. import api
from .spec import VisualSpec, canonical, _finite, _text
from .program import compile_program, validate_program, evaluate_program
from .scientific import _axis, _records

IDENTITY = [1, 0, 0, 0, 0, 1, 0, 0, 0, 0, 1, 0, 0, 0, 0, 1]
KINDS = {
    "implicit",
    "slice",
    "vector",
    "stream",
    "volume",
    "surface",
    "parametric_surface",
    "curve",
    "mesh",
    "points",
    "line",
    "sphere",
    "box",
    "cylinder",
    "cone",
    "arrow",
    "polygon",
    "text",
    "group",
}


def _point(p):
    from . import _coordinate

    p = [_coordinate(v) for v in p]
    if len(p) != 3:
        raise ValueError("expected three coordinates")
    return p


def _range(r):
    from . import _coordinate

    r = [_coordinate(v) for v in r]
    if len(r) != 2 or r[1] - r[0] < max(1, abs(r[0]), abs(r[1])) * 1e-14:
        raise ValueError("invalid 3D range")
    return r


# Positions are normalized scene coordinates, shared by GPU and vector renderers.
DEFAULT_LIGHTS = [
    {"kind": "ambient", "color": "#ffffff", "intensity": 0.32, "position": [0, 0, 0]},
    {
        "kind": "directional",
        "color": "#ffe0b2",
        "intensity": 2.0,
        "position": [3, -4, 6],
    },
    {
        "kind": "directional",
        "color": "#91b9ff",
        "intensity": 1.15,
        "position": [-4, -1, 2],
    },
    {
        "kind": "directional",
        "color": "#ffc5d6",
        "intensity": 1.1,
        "position": [1, 4, 3],
    },
]


def light3d(kind="directional", *, color="#ffffff", intensity=1, position=(3, -4, 6)):
    """Declarative ambient, directional or point light in normalized scene units."""
    light = {
        "kind": kind,
        "color": color,
        "intensity": float(intensity),
        "position": _point(position),
    }
    _lights([light])
    return light


def _lights(lights):
    from .scene import validate_style

    if not isinstance(lights, list) or len(lights) > 8:
        raise ValueError("expected at most eight 3D lights")
    for light in lights:
        if not isinstance(light, dict) or light.get("kind") not in (
            "ambient",
            "directional",
            "point",
        ):
            raise ValueError("invalid 3D light kind")
        validate_style({"stroke": light.get("color"), "opacity": 1})
        _finite(light.get("intensity"))
        if not 0 <= light["intensity"] <= 10:
            raise ValueError("light intensity must be between 0 and 10")
        p = _point(light.get("position", []))
        if (
            any(abs(v) > 1e4 for v in p)
            or light["kind"] == "directional"
            and sum(v * v for v in p) < 1e-10
        ):
            raise ValueError("invalid normalized light position")


def camera3d(
    *,
    projection="perspective",
    position=(3.2, -4.5, 3),
    target=(0, 0, 0),
    up=(0, 0, 1),
    zoom=1,
    fov=42,
):
    """Camera position/target use normalized scene units; z points up by default."""
    c = {
        "projection": projection,
        "position": _point(position),
        "target": _point(target),
        "up": _point(up),
        "zoom": float(zoom),
        "fov": float(fov),
    }
    _camera(c)
    return c


def _camera(c):
    if c["projection"] not in ("perspective", "orthographic"):
        raise ValueError("unsupported projection")
    for k in ("position", "target", "up"):
        if len(c[k]) != 3:
            raise ValueError("invalid camera vector")
        for v in c[k]:
            _finite(v)
        if any(abs(v) > 1e4 for v in c[k]):
            raise ValueError("camera exceeds normalized scene bounds")
    d = [c["position"][i] - c["target"][i] for i in range(3)]
    cross = [
        d[1] * c["up"][2] - d[2] * c["up"][1],
        d[2] * c["up"][0] - d[0] * c["up"][2],
        d[0] * c["up"][1] - d[1] * c["up"][0],
    ]
    if (
        sum(v * v for v in d) < 1e-8
        or sum(v * v for v in d) > 1e8
        or sum(v * v for v in cross) < 1e-10
    ):
        raise ValueError("degenerate camera orientation")
    _finite(c["zoom"])
    _finite(c["fov"])
    if not 0.05 <= c["zoom"] <= 100 or not 10 <= c["fov"] <= 100:
        raise ValueError("invalid camera zoom or field of view")


@dataclass(frozen=True)
class Transform3D:
    matrix: tuple

    def __post_init__(self):
        if len(self.matrix) != 16 or list(self.matrix[12:]) != [0, 0, 0, 1]:
            raise ValueError("expected a row-major affine 4x4 matrix")
        for v in self.matrix:
            _finite(v)

    def __iter__(self):
        return iter(self.matrix)

    def __matmul__(self, other):
        if not isinstance(other, Transform3D):
            return NotImplemented
        a, b = self.matrix, other.matrix
        return Transform3D(
            tuple(
                sum(a[4 * i + k] * b[4 * k + j] for k in range(4))
                for i in range(4)
                for j in range(4)
            )
        )


def translate3d(x, y, z):
    p = _point((x, y, z))
    m = list(IDENTITY)
    for i in range(3):
        m[4 * i + 3] = p[i]
    return Transform3D(tuple(m))


def scale3d(x, y=None, z=None):
    if y is None and z is None:
        y = z = x
    p = _point((x, y, z))
    m = list(IDENTITY)
    for i in range(3):
        m[5 * i] = p[i]
    return Transform3D(tuple(m))


def rotate3d(angle, axis=(0, 0, 1)):
    from . import _coordinate

    angle = _coordinate(angle)
    axis = _point(axis)
    length = math.hypot(*axis)
    if length == 0:
        raise ValueError("rotation axis must be nonzero")
    x, y, z = [v / length for v in axis]
    c = math.cos(angle)
    s = math.sin(angle)
    q = 1 - c
    return Transform3D(
        (
            c + x * x * q,
            x * y * q - z * s,
            x * z * q + y * s,
            0,
            y * x * q + z * s,
            c + y * y * q,
            y * z * q - x * s,
            0,
            z * x * q - y * s,
            z * y * q + x * s,
            c + z * z * q,
            0,
            0,
            0,
            0,
            1,
        )
    )


@dataclass(frozen=True)
class Primitive3D:
    _json: str

    def to_dict(self):
        import json

        return json.loads(self._json)


def _node(
    kind,
    *,
    name="",
    label="",
    color="#3067c9",
    opacity=1,
    wireframe=False,
    size=5,
    width=2,
    transform=None,
    metadata=None,
    **fields,
):
    node = {
        "kind": kind,
        "id": "pending",
        "name": name or kind,
        "label": label,
        "style": {
            "color": color,
            "opacity": opacity,
            "wireframe": wireframe,
            "size": size,
            "width": width,
        },
        "transform": list(IDENTITY if transform is None else transform),
        "metadata": metadata or {},
        **fields,
    }
    _nodes(
        [node],
        set(),
        [0, 0, 0],
        parameters=[
            i["id"]
            for i in fields.get("program", {}).get("instructions", [])
            if i["op"] == "input"
            and i["id"]
            not in {v["id"] for v in fields.get("program", {}).get("variables", [])}
        ],
    )
    return Primitive3D(canonical(node))


def point3d(position, **options):
    return _node("points", points=[_point(position)], **options)


def list_plot3d(points, *, ids=None, **options):
    points = [_point(p) for p in points]
    node_options = {
        k: options.pop(k)
        for k in list(options)
        if k in ("name", "label", "color", "opacity", "size", "metadata", "transform")
    }
    return graphics3d(
        [
            _node(
                "points",
                data_source=True,
                points=points,
                ids=list(map(str, range(len(points)))) if ids is None else list(ids),
                **node_options,
            )
        ],
        **options,
    )


def line3d(points, **options):
    return _node("line", points=[_point(p) for p in points], **options)


def arrow3d(start, end, **options):
    return _node("arrow", points=[_point(start), _point(end)], **options)


def sphere(center=(0, 0, 0), radius=1, **options):
    return _node("sphere", center=_point(center), radius=float(radius), **options)


def cuboid(lower=(0, 0, 0), upper=(1, 1, 1), **options):
    return _node("box", lower=_point(lower), upper=_point(upper), **options)


def cylinder(start=(0, 0, -1), end=(0, 0, 1), radius=0.3, **options):
    return _node(
        "cylinder", points=[_point(start), _point(end)], radius=float(radius), **options
    )


def cone(start=(0, 0, -1), end=(0, 0, 1), radius=0.5, **options):
    return _node(
        "cone", points=[_point(start), _point(end)], radius=float(radius), **options
    )


def polygon3d(points, **options):
    return _node("polygon", points=[_point(p) for p in points], **options)


def text3d(text, position, *, math=True, occlude=True, font_size=15, **options):
    return _node(
        "text",
        text=text,
        position=_point(position),
        math=math,
        occlude=occlude,
        font_size=font_size,
        **options,
    )


def group3d(*children, **options):
    if len(children) == 1 and isinstance(children[0], (list, tuple)):
        children = tuple(children[0])
    return _node("group", children=materialize3d(children), **options)


def materialize3d(nodes):
    result = []
    count = 0

    def visit(node):
        nonlocal count
        if isinstance(node, Primitive3D):
            node = node.to_dict()
        else:
            node = copy.deepcopy(node)
        node["id"] = f"object:{count}"
        count += 1
        if node["kind"] == "group":
            node["children"] = [visit(c) for c in node["children"]]
        return node

    for n in nodes:
        result.append(visit(n))
    return result


def mesh(vertices, faces, *, ids=None, **options):
    """Indexed triangle mesh. Faces index vertices; optional IDs identify supplied faces."""
    faces = list(faces)
    node_options = {
        k: options.pop(k)
        for k in list(options)
        if k
        in ("name", "label", "color", "opacity", "wireframe", "metadata", "transform")
    }
    n = _node(
        "mesh",
        vertices=[_point(v) for v in vertices],
        faces=[list(f) for f in faces],
        ids=list(map(str, range(len(faces)))) if ids is None else list(ids),
        **node_options,
    )
    return graphics3d([n], **options)


def _plot(kind, expressions, ranges, variables, parameters, resolution, label, options):
    def projected(expr):
        return hasattr(expr, "kind") and (
            (
                expr.kind == "call"
                and expr.head.name in ("re", "im", "arg", "abs", "conjugate")
            )
            or any(projected(a) for a in expr.args)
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
    records = _records(variables, parameters)
    # A spatial symbol is a coordinate input, never an editable parameter.
    node = _node(
        kind,
        width=options.pop("line_width", 3 if kind == "curve" else 2),
        program=program,
        ranges=ranges,
        resolution=resolution,
        label=label,
        **{
            k: options.pop(k)
            for k in list(options)
            if k in ("color", "opacity", "wireframe", "name", "metadata", "transform")
        },
    )
    return _figure([node], inputs=records, **options)


def surface(
    expression,
    *,
    x=(-3, 3),
    y=(-3, 3),
    parameters=None,
    resolution=32,
    variable_x=None,
    variable_y=None,
    label=None,
    **options,
):
    """Sample z=f(x,y) locally; non-finite/guard-crossing cells remain gaps."""
    a, xr = _axis(x, "x", [expression], variable_x)
    b, yr = _axis(y, "y", [expression], variable_y)
    if options.get("transform") is None:
        options.setdefault("xrange", xr)
        options.setdefault("yrange", yr)
    return _plot(
        "surface",
        [a, b, expression],
        [xr, yr],
        [a, b],
        parameters,
        resolution,
        api.latex(api._as_expr(expression, a.context)) if label is None else label,
        options,
    )


def parametric_surface(
    expressions,
    *,
    u=(0, 2 * math.pi),
    v=(0, math.pi),
    parameters=None,
    resolution=32,
    variable_u=None,
    variable_v=None,
    label="",
    **options,
):
    expressions = list(expressions)
    if len(expressions) != 3:
        raise ValueError("parametric surface requires three expressions")
    a, ur = _axis(u, "u", expressions, variable_u)
    b, vr = _axis(v, "v", expressions, variable_v)
    return _plot(
        "parametric_surface",
        expressions,
        [ur, vr],
        [a, b],
        parameters,
        resolution,
        label,
        options,
    )


def parametric3d(
    expressions,
    *,
    t=(0, 2 * math.pi),
    variable=None,
    parameters=None,
    resolution=256,
    label="",
    **options,
):
    expressions = list(expressions)
    if len(expressions) != 3:
        raise ValueError("3D curve requires three expressions")
    a, tr = _axis(t, "t", expressions, variable)
    return _plot(
        "curve", expressions, [tr], [a], parameters, resolution, label, options
    )


def graphics3d(primitives, **options):
    if isinstance(primitives, Primitive3D):
        primitives = [primitives]
    return _figure(primitives, **options)


def _figure(
    nodes,
    *,
    inputs=None,
    xrange=None,
    yrange=None,
    zrange=None,
    camera=None,
    lights=None,
    clipping=(),
    title="",
    xlabel="x",
    ylabel="y",
    zlabel="z",
    width=840,
    height=600,
    theme="paper",
    axes=True,
    quality="adaptive",
):
    from . import Figure

    nodes = materialize3d(nodes)
    # Initial bounds are sampled once in Python. Programs still resample in the browser.
    points = []

    def collect(n, parent=IDENTITY):
        m = [
            sum(parent[4 * i + k] * n["transform"][4 * k + j] for k in range(4))
            for i in range(4)
            for j in range(4)
        ]
        if n["kind"] == "group":
            for child in n["children"]:
                collect(child, m)
            return
        begin = len(points)
        if n["kind"] in ("implicit", "slice", "vector", "stream", "volume"):
            import itertools

            points.extend([list(p) for p in itertools.product(*n["ranges"])])
        elif "program" in n:
            p = n["program"]
            parameters = {v["id"]: v["value"] for v in (inputs or [])[1:]}
            count = 16 if n["kind"] != "curve" else 64
            for i in range(count + 1):
                for j in range(count + 1 if len(n["ranges"]) == 2 else 1):
                    vals = [
                        r[0] + (r[1] - r[0]) * k / count
                        for r, k in zip(n["ranges"], [i, j])
                    ]
                    out = evaluate_program(
                        p,
                        {
                            **parameters,
                            **{v["id"]: x for v, x in zip(p["variables"], vals)},
                        },
                    )
                    if out and all(
                        abs(v.imag) < 1e-12
                        and math.isfinite(v.real)
                        and abs(v.real) <= 1e100
                        for v in out
                    ):
                        points.append([v.real for v in out])
        elif n["kind"] == "group":
            for c in n["children"]:
                collect(c)
        elif "vertices" in n:
            points.extend(n["vertices"])
        elif "points" in n:
            points.extend(n["points"])
            if n["kind"] in ("cylinder", "cone"):
                points.extend(
                    [
                        [p[i] + sgn * n["radius"] for i in range(3)]
                        for p in n["points"]
                        for sgn in [-1, 1]
                    ]
                )
        elif n["kind"] == "sphere":
            points.extend(
                [
                    [n["center"][i] + sgn * n["radius"] for i in range(3)]
                    for sgn in [-1, 1]
                ]
            )
        elif n["kind"] == "box":
            points.extend([n["lower"], n["upper"]])
        elif n["kind"] == "text":
            points.append(n["position"])
        for j in range(begin, len(points)):
            p = points[j]
            points[j] = [
                sum(m[4 * i + k] * p[k] for k in range(3)) + m[4 * i + 3]
                for i in range(3)
            ]

    for n in nodes:
        collect(n)
    bounds = []
    for i, r in enumerate((xrange, yrange, zrange)):
        if r is not None:
            bounds.append(_range(r))
            continue
        vals = [p[i] for p in points]
        lo = min(vals, default=-1)
        hi = max(vals, default=1)
        pad = (
            (hi - lo) * 0.05
            if hi - lo > max(1, abs(lo), abs(hi)) * 1e-12
            else max(1, abs(lo) * 0.05)
        )
        bounds.append([lo - pad, hi + pad])
    if camera is None:
        camera = camera3d()
        span = max(r[1] - r[0] for r in bounds) / 2
        half = [(r[1] - r[0]) / (2 * span) for r in bounds]
        pos = camera["position"]
        direction = [-v for v in pos]

        def unit(v):
            length = math.sqrt(sum(x * x for x in v))
            return [x / length for x in v]

        def cross(a, b):
            return [
                a[1] * b[2] - a[2] * b[1],
                a[2] * b[0] - a[0] * b[2],
                a[0] * b[1] - a[1] * b[0],
            ]

        direction = unit(direction)
        right = unit(cross(direction, camera["up"]))
        up = cross(right, direction)
        extent = 0
        aspect = (width - 32) / (
            height
            - (
                160
                if any(
                    n.get("color_scale") and n.get("show_colorbar", True)
                    for n in _flatten(nodes)
                )
                else 92
            )
        )
        tan = math.tan(camera["fov"] * math.pi / 360)
        from itertools import product

        for sign in product((-1, 1), repeat=3):
            p = [sign[i] * half[i] - pos[i] for i in range(3)]
            depth = sum(p[i] * direction[i] for i in range(3))
            extent = max(
                extent,
                abs(sum(p[i] * right[i] for i in range(3)) / (depth * tan * aspect)),
                abs(sum(p[i] * up[i] for i in range(3)) / (depth * tan)),
            )
        camera["zoom"] = min(100, max(0.05, 0.78 / max(0.01, extent)))
    s = {
        "schema": "wolfsymb.visual/5",
        "title": title,
        "xlabel": xlabel,
        "ylabel": ylabel,
        "width": width,
        "height": height,
        "theme": theme,
        "quality": quality,
        "domain": bounds[0],
        "yrange": bounds[1],
        "inputs": inputs or [],
        "layers": [],
        "scene": [],
        "axes": axes,
        "aspect": "auto",
        "clip_to_view": True,
        "three": {
            "nodes": nodes,
            "bounds": bounds,
            "camera": camera3d() if camera is None else copy.deepcopy(camera),
            "zlabel": zlabel,
            "clipping": copy.deepcopy(list(clipping)),
            "lights": copy.deepcopy(DEFAULT_LIGHTS if lights is None else list(lights)),
        },
        "provenance": {
            "compiler": "wolfsymb-three/0.5",
            "precision_bits": 53,
            "trust": "sampled_or_supplied_or_user_geometry",
        },
    }
    return Figure(VisualSpec.from_dict(s))


def _nodes(nodes, ids, budget, depth=0, parameters=()):
    from .scene import validate_style

    if not isinstance(nodes, list) or depth > 8:
        raise ValueError("invalid 3D hierarchy")
    for n in nodes:
        budget[0] += 1
        if budget[0] > 128 or not isinstance(n, dict) or n.get("kind") not in KINDS:
            raise ValueError("3D node budget or kind invalid")
        for k in ("id", "name", "label"):
            _text(n[k], 128 if k == "id" else 4096)
        if not n["id"] or n["id"] in ids:
            raise ValueError("duplicate 3D identity")
        ids.add(n["id"])
        m = n["transform"]
        if (
            not isinstance(m, list)
            or len(m) != 16
            or any(
                type(v) not in (int, float) or not math.isfinite(v) or abs(v) > 1e100
                for v in m
            )
            or m[12:] != [0, 0, 0, 1]
        ):
            raise ValueError("3D transform must be a row-major affine matrix")
        st = n["style"]
        validate_style({"stroke": st["color"], "opacity": st["opacity"]})
        if type(st["wireframe"]) is not bool:
            raise ValueError("invalid wireframe flag")
        for k, lo, hi in [("size", 1, 50), ("width", 0.5, 12)]:
            _finite(st[k])
            if not lo <= st[k] <= hi:
                raise ValueError("invalid 3D screen size")
        if not isinstance(n["metadata"], dict) or len(canonical(n["metadata"])) > 8192:
            raise ValueError("invalid metadata")
        kind = n["kind"]
        if "data_source" in n and type(n["data_source"]) is not bool:
            raise ValueError("invalid supplied data flag")

        def pts(values):
            if not isinstance(values, list):
                raise ValueError("invalid 3D point array")
            budget[1] += len(values)
            for p in values:
                if not isinstance(p, list) or len(p) != 3:
                    raise ValueError("invalid 3D coordinate")
                for v in p:
                    _finite(v)

        if kind in ("implicit", "slice", "vector", "stream", "volume"):
            from .advanced import validate_field

            budget[1] += validate_field(n, parameters)
        elif kind == "group":
            if m != IDENTITY and any(
                c["kind"] in ("implicit", "slice", "vector", "stream", "volume")
                for c in _flatten(n["children"])
            ):
                raise ValueError(
                    "transformed groups cannot contain world-coordinate fields"
                )
            _nodes(n["children"], ids, budget, depth + 1, parameters)
        elif kind in ("surface", "parametric_surface", "curve"):
            validate_program(n["program"], parameters)
            dims = 1 if kind == "curve" else 2
            if (
                len(n["program"]["outputs"]) != 3
                or len(n["program"]["variables"]) != dims
                or n["program"]["dtype"] not in ("real", "complex")
                or len(n["ranges"]) != dims
            ):
                raise ValueError("invalid 3D numeric program shape")
            for r in n["ranges"]:
                _range(r)
            if type(n["resolution"]) is not int or not (
                8 <= n["resolution"] <= 2048
                if dims == 1
                else 4 <= n["resolution"] <= 96
            ):
                raise ValueError("3D resolution exceeds budget")
            budget[1] += (n["resolution"] + 1) ** dims
            budget[2] += 0 if dims == 1 else n["resolution"] ** 2 * 2
        elif kind == "mesh":
            pts(n["vertices"])
            faces = n["faces"]
            if not isinstance(faces, list) or not faces:
                raise ValueError("mesh needs triangles")
            for f in faces:
                if (
                    not isinstance(f, list)
                    or len(f) != 3
                    or len(set(f)) != 3
                    or any(
                        type(i) is not int or i < 0 or i >= len(n["vertices"])
                        for i in f
                    )
                ):
                    raise ValueError("invalid triangle index")
            budget[2] += len(faces)
        elif kind == "sphere":
            pts([n["center"]])
            _finite(n["radius"])
            if n["radius"] <= 0:
                raise ValueError("radius must be positive")
            budget[1] += 325
            budget[2] += 576
        elif kind == "box":
            pts([n["lower"], n["upper"]])
            if any(a >= b for a, b in zip(n["lower"], n["upper"])):
                raise ValueError("cuboid bounds must increase")
            budget[1] += 24
            budget[2] += 12
        elif kind == "text":
            pts([n["position"]])
            _text(n["text"])
            _finite(n.get("font_size", 15))
            if not 8 <= n.get("font_size", 15) <= 64:
                raise ValueError("3D label size must be in [8,64]")
            if type(n["math"]) is not bool or type(n["occlude"]) is not bool:
                raise ValueError("invalid 3D label flags")
        else:
            pts(n["points"])
            minimum = 1 if kind == "points" else 3 if kind == "polygon" else 2
            if (
                len(n["points"]) < minimum
                or kind in ("cylinder", "cone", "arrow")
                and (len(n["points"]) != 2 or n["points"][0] == n["points"][1])
            ):
                raise ValueError("invalid primitive endpoints")
            if kind in ("cylinder", "cone"):
                _finite(n["radius"])
                if n["radius"] <= 0:
                    raise ValueError("radius must be positive")
                budget[1] += 160
                budget[2] += 96
            elif kind == "arrow":
                budget[1] += 100
                budget[2] += 48
            elif kind == "polygon":
                budget[2] += len(n["points"]) - 2
        if "ids" in n:
            count = len(n["faces"]) if kind == "mesh" else len(n["points"])
            if (
                not isinstance(n["ids"], list)
                or len(n["ids"]) != count
                or len(set(n["ids"])) != count
            ):
                raise ValueError("invalid supplied IDs")
            for id in n["ids"]:
                _text(id, 256)
        if budget[1] > 32768 or budget[2] > 65536:
            raise ValueError("3D geometry budget exceeded")


def validate_three(s):
    t = s["three"]
    c = s.get("interaction", {})
    if c.get("locators") or c.get("probes") or c.get("selection_group"):
        raise ValueError("3D uses ray picking; 2D probes/locators need a 2D panel")
    if not isinstance(t, dict) or len(t["bounds"]) != 3:
        raise ValueError("invalid 3D scene")
    for r in t["bounds"]:
        _range(r)
    from .advanced import validate_planes

    validate_planes(t.get("clipping", []))
    _camera(t["camera"])
    _lights(t.get("lights", DEFAULT_LIGHTS))
    _text(t["zlabel"])
    if s["layers"] or s.get("plots") or s.get("scene"):
        raise ValueError("3D leaves contain 3D nodes; combine 2D using grid")
    ids = set()
    _nodes(t["nodes"], ids, [0, 0, 0], parameters=[v["id"] for v in s["inputs"][1:]])
    flat = _flatten(t["nodes"])
    if sum(n["kind"] == "volume" for n in flat) > 2:
        raise ValueError("at most two volumes per 3D leaf")
    scales = {
        canonical(n["color_scale"])
        for n in flat
        if n.get("color_scale") and n.get("show_colorbar", True)
    }
    if len(scales) > 2:
        raise ValueError(
            "at most two visible scalar color scales per 3D leaf; use a grid"
        )
    if not ids or set(s.get("hidden_layers", [])) - ids:
        raise ValueError("invalid 3D visibility")
    if len([n for n in _flatten(t["nodes"]) if n["kind"] == "text"]) > 32:
        raise ValueError("3D label budget exceeded")
    if s.get("selection3d") is not None and s["selection3d"] not in ids:
        raise ValueError("invalid 3D selection")


def _flatten(nodes):
    return [
        n
        for a in nodes
        for n in [a, *(_flatten(a["children"]) if a["kind"] == "group" else [])]
    ]


def validate_three_view(s, v):
    from .advanced import validate_field_view

    validate_field_view(s["three"]["nodes"], v)
    if "lights3d" in v:
        _lights(v["lights3d"])
    if "camera3d" in v:
        _camera(v["camera3d"])
    if "bounds3d" in v:
        if len(v["bounds3d"]) != 3:
            raise ValueError("invalid 3D view bounds")
        for r in v["bounds3d"]:
            _range(r)
    ids = {n["id"] for n in _flatten(s["three"]["nodes"])}
    if v.get("selection3d") is not None and v["selection3d"] not in ids:
        raise ValueError("invalid 3D view selection")


def overlay3d(figures, *, shared_parameters=True, title=None, **options):
    from .composition import _identity, _signature
    from . import Figure

    specs = [f.spec.to_dict() for f in figures]
    base = copy.deepcopy(specs[0])
    records = []
    groups = {}
    nodes = []
    origins = []
    for index, s in enumerate(specs):
        mapping = {}
        for r in s["inputs"][1:]:
            key = _identity(s, r) if shared_parameters else (index, _identity(s, r))
            if key in groups:
                v = groups[key]
                if _signature(v) != _signature(r):
                    raise ValueError("incompatible shared 3D control")
            else:
                v = {
                    **r,
                    "id": f"overlay3d:p{len(records)}",
                    "binding_identity": _identity(s, r)
                    if shared_parameters
                    else f"3d:{index}:{_identity(s, r)}",
                }
                groups[key] = v
                records.append(v)
            mapping[r["id"]] = v["id"]
        source = copy.deepcopy(s["three"]["nodes"])
        for n in _flatten(source):
            if "program" in n:
                for op in n["program"]["instructions"]:
                    if op["op"] == "input" and op["id"] in mapping:
                        op["id"] = mapping[op["id"]]
        nodes.extend(source)
        origins.append({"figure_digest": figures[index].spec.digest, "inputs": mapping})
    base["inputs"] = (
        ([{"id": "axis:3d", "name": "3d", "latex": "x"}] + records) if records else []
    )
    base["three"]["nodes"] = materialize3d(nodes)
    base["three"]["bounds"] = [
        [
            min(s["three"]["bounds"][i][0] for s in specs),
            max(s["three"]["bounds"][i][1] for s in specs),
        ]
        for i in range(3)
    ]
    base["domain"] = base["three"]["bounds"][0]
    base["yrange"] = base["three"]["bounds"][1]
    base["overlay_sources"] = origins
    for k in (
        "interaction_history",
        "hidden_layers",
        "selection3d",
        "interaction_state",
    ):
        base.pop(k, None)
    if title is not None:
        base["title"] = title
    if "clipping" in options:
        from .advanced import validate_planes

        planes = list(options.pop("clipping"))
        validate_planes(planes)
        base["three"]["clipping"] = copy.deepcopy(planes)
    if "lights" in options:
        lights = list(options.pop("lights"))
        _lights(lights)
        base["three"]["lights"] = copy.deepcopy(lights)
    for k in options:
        if k not in ("width", "height", "theme", "xlabel", "ylabel"):
            raise TypeError("unsupported 3D overlay option " + k)
    base.update(options)
    return Figure(VisualSpec.from_dict(base))
