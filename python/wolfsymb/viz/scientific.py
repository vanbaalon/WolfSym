"""Scientific 2D plots: typed datasets and retained offline numerical programs."""

from __future__ import annotations

from dataclasses import dataclass
import copy
import math
from numbers import Real
from .program import compile_program, evaluate_program, validate_program
from .spec import VisualSpec, _finite, _text
from .scene import materialize
from .. import api
from .._core import Expr

PALETTES = {
    "viridis": ["#440154", "#3b528b", "#21918c", "#5ec962", "#fde725"],
    "diverging": ["#3067c9", "#f7f9fc", "#b94d31"],
    "gray": ["#080c14", "#ffffff"],
    "heat": ["#180b30", "#bd3460", "#f89540", "#ffffc8"],
    "phase": [
        "#ff3030",
        "#ffff30",
        "#30ff30",
        "#30ffff",
        "#3030ff",
        "#ff30ff",
        "#ff3030",
    ],
}
KINDS = {"series", "parametric", "field", "vector", "triangles"}
MODES = {
    "line",
    "scatter",
    "step",
    "stem",
    "lollipop",
    "area",
    "band",
    "bubble",
    "curve",
    "polar",
    "complex",
    "component",
    "complex-grid",
    "fill-between",
    "density",
    "contour",
    "contourf",
    "implicit",
    "region",
    "domain-color",
    "vector",
    "stream",
    "phase-portrait",
    "stream-density",
    "lic",
    "tripcolor",
    "tricontour",
    "tricontourf",
}


def _coordinate(v):
    from . import _coordinate as convert

    return convert(v)


def _axis(value, name, expressions, variable=None):
    if len(value) == 3 and isinstance(value[0], Expr):
        variable, *value = value
    if variable is None:
        syms = {
            v
            for e in expressions
            if isinstance(e, Expr)
            for v in api.free_symbols(e)
            if v.name == name
        }
        if len(syms) > 1:
            raise ValueError("ambiguous spatial symbol; supply its native identity")
        context = next((e.context for e in expressions if isinstance(e, Expr)), None)
        variable = next(iter(syms)) if syms else api.symbol(name, context=context)
    return variable, [_coordinate(v) for v in value]


def _records(variables, parameters):
    from . import Slider, slider

    records = (
        [
            {
                "id": api.digest(variables[0]),
                "name": variables[0].name,
                "latex": api.latex(variables[0]),
            }
        ]
        if variables
        else [{"id": "axis:x", "name": "x", "latex": "x"}]
    )
    for symbol, control in (parameters or {}).items():
        if (
            not isinstance(symbol, Expr)
            or not symbol.is_symbol()
            or symbol in variables
        ):
            raise ValueError("invalid parameter identity")
        fixed = not isinstance(control, Slider)
        if fixed:
            value = _coordinate(control)
            span = max(1, abs(value) * 0.01)
            control = slider(value - span, value + span, value=value)
        records.append(
            {
                "id": api.digest(symbol),
                "name": symbol.name,
                "latex": api.latex(symbol),
                "context_hash": symbol.context.id,
                "min": control.minimum,
                "max": control.maximum,
                "value": control.value,
                "step": control.step,
                "fixed": fixed,
                **({"choices":control.choices} if hasattr(control,"choices") else {}),
            }
        )
    return records


def _scale(value):
    if isinstance(value, str):
        value = {"type": value}
    value = copy.deepcopy(value)
    if value.get("type") not in ("linear", "log", "symlog", "time"):
        raise ValueError("unsupported scale")
    if value["type"] == "symlog":
        value.setdefault("threshold", 1)
        _finite(value["threshold"])
        if value["threshold"] <= 0:
            raise ValueError("symlog threshold must be positive")
    if value["type"] == "time":
        value.setdefault("timezone", "UTC")
        from zoneinfo import ZoneInfo

        ZoneInfo(value["timezone"])
    return value


def _bounds(points):
    points = [
        p
        for p in points
        if p is not None and all(math.isfinite(v) and abs(v) <= 1e100 for v in p[:2])
    ]
    if not points:
        return [-1, 1], [-1, 1]

    def axis(i):
        lo = min(p[i] for p in points)
        hi = max(p[i] for p in points)
        pad = (
            (hi - lo) * 0.07
            if hi - lo > max(1, abs(lo), abs(hi)) * 1e-12
            else max(1, abs(lo) * 0.1)
        )
        return [lo - pad, hi + pad]

    return axis(0), axis(1)


def _color_scale(values=(), colors="viridis", color_range=None, norm="linear"):
    colors = list(PALETTES[colors]) if isinstance(colors, str) else list(colors)
    finite = [float(v) for v in values if math.isfinite(v) and (norm != "log" or v > 0)]
    if color_range is None:
        if norm == "log" and not finite:
            raise ValueError(
                "log color normalization has no positive samples; supply an explicit positive color_range"
            )
        lo = min(finite, default=0)
        hi = max(finite, default=1)
        if hi - lo <= max(1, abs(lo), abs(hi)) * 1e-12:
            if norm == "log":
                lo /= 2
                hi *= 2
            else:
                lo -= max(1, abs(lo) * 0.1)
                hi += max(1, abs(hi) * 0.1)
        color_range = [lo, hi]
    return {"domain": list(color_range), "colors": colors, "norm": norm, "threshold": 1}


def _figure(
    plots,
    x,
    y,
    *,
    variables=(),
    parameters=None,
    title="",
    xlabel="x",
    ylabel="y",
    width=840,
    height=540,
    theme="paper",
    aspect="auto",
    xscale="linear",
    yscale="linear",
    scene=(),
    ticks=None,
    units=None,
    metadata=None,
    axes=True,
):
    from . import Figure

    scales = {"x": _scale(xscale), "y": _scale(yscale)}
    if scales["x"]["type"] not in ("linear", "time") or scales["y"]["type"] not in (
        "linear",
        "time",
    ):
        aspect = "auto"
    spec = {
        "schema": "wolfsymb.visual/4",
        "title": title,
        "xlabel": xlabel,
        "ylabel": ylabel,
        "width": width,
        "height": height,
        "domain": list(x),
        "yrange": list(y) if y is not None else None,
        "theme": theme,
        "quality": "adaptive",
        "inputs": _records(variables, parameters),
        "layers": [],
        "plots": copy.deepcopy(plots),
        "scene": materialize(
            [p.to_dict() if hasattr(p, "to_dict") else p for p in scene]
        ),
        "axes": bool(axes),
        "aspect": aspect,
        "clip_to_view": True,
        "scales": scales,
        "ticks": ticks or {},
        "units": units or {},
        "data_context": metadata or {},
        "provenance": {
            "compiler": "wolfsymb-scientific/0.4",
            "trust": "sampled-or-supplied-data",
            "precision_bits": 53,
        },
    }
    for i, p in enumerate(spec["plots"]):
        p.setdefault("id", f"plot:{i}")
    return Figure(VisualSpec.from_dict(spec))


def _initial(program, parameters):
    records = _records([], parameters)
    return {r["id"]: r["value"] for r in records[1:]}


def _parametric(
    expressions,
    *,
    t=(0, 2 * math.pi),
    variable=None,
    parameters=None,
    mode="curve",
    component="re",
    complex=False,
    xrange=None,
    yrange=None,
    color="#3067c9",
    label=None,
    line_width=2,
    markers=False,
    resolution=256,
    orientation=False,
    color_by=None,
    colors="viridis",
    color_range=None,
    _cartesian=False,
    **options,
):
    expressions = list(expressions)
    variable, trange = _axis(t, "t", expressions, variable)
    if color_by is not None:
        expressions.append(color_by)
    program = compile_program(
        expressions, [variable], parameters or {}, complex=complex
    )
    plot = {
        "kind": "parametric",
        "mode": mode,
        "program": program,
        "parameter_domain": trange,
        "component": component,
        "label": label or program["sources"][1 if _cartesian else 0]["latex"],
        "color": color,
        "width": line_width,
        "markers": bool(markers),
        "resolution": resolution,
        "orientation": bool(orientation),
        "path_color": color_by is not None,
        "viewport_parameter": bool(_cartesian),
    }
    points = []
    color_values = []
    values = _initial(program, parameters)
    for i in range(129):
        v = trange[0] + (trange[1] - trange[0]) * i / 128
        result = evaluate_program(program, {**values, api.digest(variable): v})
        if result is None:
            continue
        if color_by is not None:
            color_values.append(result[-1].real)
        if mode == "polar":
            p = [result[0].real * math.cos(v), result[0].real * math.sin(v)]
        elif mode == "complex":
            p = [result[0].real, result[0].imag]
        elif mode == "component":
            p = (
                [
                    v,
                    {
                        "re": lambda: z.real,
                        "im": lambda: z.imag,
                        "abs": lambda: abs(z),
                        "arg": lambda: math.atan2(z.imag, z.real),
                        "logabs": lambda: math.log(abs(z)),
                    }[component](),
                ]
                if (z := result[0])
                else [v, 0]
            )
        else:
            p = [result[0].real, result[1].real]
        points.append(p)
    if color_by is not None:
        plot.update(
            color_scale=_color_scale(color_values, colors, color_range),
            show_colorbar=True,
        )
    xr, yr = _bounds(points)
    for axis, r, given, index in [("x", xr, xrange, 0), ("y", yr, yrange, 1)]:
        scale = options.get(axis + "scale", "linear")
        scale = scale if isinstance(scale, str) else scale["type"]
        if scale == "log" and given is None:
            positive = [p[index] for p in points if p[index] > 0]
            if not positive:
                raise ValueError("log scale has no positive samples")
            lo = min(positive)
            hi = max(positive)
            pad = math.log(hi / lo) * 0.07 if hi > lo else 0.2
            r[:] = [lo * math.exp(-pad), hi * math.exp(pad)]
    if mode == "component":
        xr = trange
    return _figure(
        [plot],
        xrange or xr,
        yrange or yr,
        variables=[variable],
        parameters=parameters,
        **options,
    )


def parametric(expressions, **options):
    if len(expressions) != 2:
        raise ValueError("parametric needs two coordinate expressions")
    return _parametric(expressions, **options)


def polar(radius, *, theta=(0, 2 * math.pi), variable=None, **options):
    if variable is None:
        variable, _ = _axis(theta, "theta", [radius])
    return _parametric([radius], t=theta, variable=variable, mode="polar", **options)


def complex_parametric(expression, **options):
    return _parametric([expression], mode="complex", complex=True, **options)


def re_im(expression, *, x, variable=None, parameters=None, **options):
    from .composition import overlay

    variable, domain = _axis(x, "x", [expression], variable)
    return overlay(
        *[
            _parametric(
                [expression],
                t=domain,
                variable=variable,
                parameters=parameters,
                mode="component",
                component=c,
                complex=True,
                color=color,
                label=label,
                **options,
            )
            for c, color, label in [
                ("re", "#3067c9", r"\Re f"),
                ("im", "#b94d31", r"\Im f"),
            ]
        ]
    )


def abs_arg(expression, *, x, variable=None, parameters=None, **options):
    from .composition import grid

    variable, domain = _axis(x, "x", [expression], variable)
    return grid(
        [
            _parametric(
                [expression],
                t=domain,
                variable=variable,
                parameters=parameters,
                mode="component",
                component=c,
                complex=True,
                title=label,
                **options,
            )
            for c, label in [("abs", r"|f|"), ("arg", r"\arg f")]
        ],
        sharex=True,
    )


def _data(points):
    result = []
    for i, p in enumerate(points):
        if p is None:
            result.append(None)
            continue
        if hasattr(p, "tolist"):
            p = p.tolist()
        if not isinstance(p, (list, tuple)) or len(p) < 2:
            raise ValueError("data requires coordinate rows")
        row = []
        for v in p:
            if v is None or isinstance(v, Real) and not math.isfinite(v):
                row.append(None)
            else:
                row.append(_coordinate(v))
        result.append(row)
    if len(result) > 20000:
        raise ValueError("data exceeds 20000 rows")
    return result


def _error_bars(errors, n):
    """Error bars as {"x"|"y": [[minus, plus], ...]}: a list means y errors, a number or a pair per point
    (symmetric or [minus, plus]); a dict gives x and y."""
    if errors is None:
        return None
    if not isinstance(errors, dict):
        errors = {"y": errors}
    out = {}
    for axis, values in errors.items():
        if axis not in ("x", "y"):
            raise ValueError('error bars are given for "x" and "y"')
        values = list(values)
        if len(values) != n:
            raise ValueError(f"error bars need one entry per point ({n}), got {len(values)}")
        pairs = []
        for v in values:
            pair = list(v) if isinstance(v, (list, tuple)) else [v, v]
            if len(pair) != 2:
                raise ValueError("an error bar is a number or a pair (minus, plus)")
            pairs.append([float(_coordinate(pair[0])), float(_coordinate(pair[1]))])
        out[axis] = pairs
    return out


def list_plot(
    points,
    *,
    mode="scatter",
    ids=None,
    color="#3067c9",
    label=r"\text{Data}",
    baseline=0,
    marker_size=3,
    errors=None,
    fill="#b8cdf0",
    xrange=None,
    yrange=None,
    metadata=None,
    **options,
):
    points = list(points)
    first = next((p for p in points if p is not None), None)
    if points and (first is None or not hasattr(first, "__iter__")):
        points = list(enumerate(points))
    errors = _error_bars(errors, len(points))
    data = _data(points)
    bounds = []
    for i, p in enumerate(data):
        if p is None or p[0] is None or p[1] is None:
            continue
        bounds.append(p[:2])
        if mode == "band" and len(p) > 2 and p[2] is not None:
            bounds.append([p[0], p[2]])
        for axis, error in (errors or {}).items():
            if i < len(error):
                for sign, v in zip((-1, 1), error[i]):
                    q = p[:2]
                    q[0 if axis == "x" else 1] += sign * v
                    bounds.append(q)
    xr, yr = _bounds(bounds)
    for axis, r, given in [("x", xr, xrange), ("y", yr, yrange)]:
        sc = options.get(axis + "scale", "linear")
        sc = sc if isinstance(sc, str) else sc["type"]
        if sc == "log" and given is None:
            positive = [
                p[0 if axis == "x" else 1]
                for p in bounds
                if p[0 if axis == "x" else 1] > 0
            ]
            if not positive:
                raise ValueError("log scale has no positive data")
            lo = min(positive)
            hi = max(positive)
            pad = math.log(hi / lo) * 0.07 if hi > lo else 0.2
            r[:] = [lo * math.exp(-pad), hi * math.exp(pad)]
    if mode in ("stem", "lollipop", "area"):
        yr = [min(yr[0], baseline), max(yr[1], baseline)]
    plot = {
        "kind": "series",
        "mode": mode,
        "data": data,
        "ids": list(map(str, range(len(data)))) if ids is None else list(ids),
        "label": label,
        "color": color,
        "width": 2,
        "marker_size": marker_size,
        "baseline": baseline,
        "fill": fill,
        "errors": errors or {},
    }
    return _figure([plot], xrange or xr, yrange or yr, metadata=metadata, **options)


def list_line(points, **options):
    return list_plot(points, mode="line", **options)


def step(points, **options):
    return list_plot(points, mode="step", **options)


def stem(points, **options):
    return list_plot(points, mode="stem", **options)


def area(points, **options):
    return list_plot(points, mode="area", **options)


def bubble(points, **options):
    return list_plot(points, mode="bubble", **options)


def band(points, **options):
    return list_plot(points, mode="band", **options)


def errorbar(points, *, xerr=None, yerr=None, **options):
    points = list(points)

    def errors(values):
        if values is None:
            return None
        if isinstance(values, (int, float)):
            values = [values] * len(points)
        return [[v, v] if isinstance(v, (int, float)) else list(v) for v in values]

    return list_plot(
        points,
        errors={
            k: v
            for k, values in [("x", xerr), ("y", yerr)]
            if (v := errors(values)) is not None
        },
        **options,
    )


def list_polar(points, *, degrees=False, **options):
    points = list(points)
    data = [
        (
            r * math.cos(math.radians(t) if degrees else t),
            r * math.sin(math.radians(t) if degrees else t),
        )
        for t, r in points
    ]
    return list_plot(
        data,
        metadata={
            "coordinates": "polar",
            "angular_unit": "degrees" if degrees else "radians",
            "polar_data": points,
        },
        **options,
    )


def complex_list(values, *, joined=False, **options):
    points = [[complex(v).real, complex(v).imag] for v in values]
    return list_plot(
        points,
        mode="line" if joined else "scatter",
        metadata={"coordinates": "complex-plane"},
        **options,
    )


@dataclass(frozen=True)
class Condition:
    op: str
    args: tuple

    def __and__(self, other):
        return Condition("and", (self, other))

    def __or__(self, other):
        return Condition("or", (self, other))

    def __invert__(self):
        return Condition("not", (self,))

    def __bool__(self):
        raise TypeError("a plot condition has no Python truth value")


def lt(a, b):
    return Condition("lt", (a, b))


def le(a, b):
    return Condition("le", (a, b))


def gt(a, b):
    return Condition("gt", (a, b))


def ge(a, b):
    return Condition("ge", (a, b))


def eq(a, b):
    return Condition("eq", (a, b))


def _condition_program(condition, variables, parameters, with_nodes=False):
    """Compatibility syntax lowers through native core predicates, not a second Boolean algebra."""
    converted = {}

    def native(c):
        if not isinstance(c, Condition):
            return api._as_expr(c, variables[0].context)
        args = [native(a) for a in c.args]
        if c.op == "and":
            e = api.and_(*args)
        elif c.op == "or":
            e = api.or_(*args)
        elif c.op == "not":
            e = api.not_(args[0])
        else:
            e = getattr(api, c.op)(*args)
        converted[id(c)] = e
        return e

    expression = native(condition)
    nodes = {}
    program = compile_program([expression], variables, parameters, _node_map=nodes)
    mapping = {identity: nodes[e] for identity, e in converted.items() if e in nodes}
    return (program, mapping) if with_nodes else program


def _native_predicate(value):
    return (
        isinstance(value, Expr)
        and value.kind == "call"
        and value.head.name
        in ("lt", "le", "eq", "ne", "not", "and", "or", "true", "false", "piecewise")
    )


def _field(
    expression,
    *,
    x,
    y,
    mode="density",
    parameters=None,
    variables=None,
    variable=None,
    component="re",
    levels=9,
    colors="viridis",
    color_range=None,
    norm="linear",
    resolution=64,
    show_colorbar=True,
    label=None,
    seeds=None,
    steps=400,
    duration=10,
    normalize=False,
    color="#3067c9",
    line_width=1.7,
    labels=False,
    mask=None,
    hatch=False,
    flow_color=False,
    arrows=True,
    **options,
):
    expressions = (
        [expression] if not isinstance(expression, (list, tuple)) else list(expression)
    )
    if isinstance(expression, Condition):

        def leaves(c):
            return [
                a
                for arg in c.args
                for a in (leaves(arg) if isinstance(arg, Condition) else [arg])
            ]

        expressions = leaves(expression)
    if mode in ("domain-color", "complex-grid") or options.pop("_complex", False):
        variable, _ = _axis((0, 1), "z", expressions, variable)
        variables = [variable]
        xr = list(map(_coordinate, x))
        yr = list(map(_coordinate, y))
        is_complex = True
    else:
        vx, xr = _axis(x, "x", expressions, variables[0] if variables else None)
        vy, yr = _axis(y, "y", expressions, variables[1] if variables else None)
        variables = [vx, vy]
        is_complex = False
    if isinstance(expression, Condition):
        program, condition_nodes = _condition_program(
            expression, variables, parameters or {}, with_nodes=True
        )
    else:
        condition_nodes = {}
        program = compile_program(
            expressions,
            variables,
            parameters or {},
            complex=is_complex,
            _node_map=condition_nodes,
        )
    values = _initial(program, parameters)
    samples = []
    mapped_points = []
    for j in range(9):
        for i in range(9):
            a = xr[0] + (xr[1] - xr[0]) * i / 8
            b = yr[0] + (yr[1] - yr[0]) * j / 8
            ins = (
                {variables[0]: complex(a, b)}
                if is_complex
                else {variables[0]: a, variables[1]: b}
            )
            result = evaluate_program(
                program, {**values, **{api.digest(v): n for v, n in ins.items()}}
            )
            if result:
                z = result[0]
                mapped_points.append((z.real, z.imag))
                samples.append(
                    math.hypot(result[0].real, result[1].real)
                    if mode
                    in ("vector", "stream", "phase-portrait", "stream-density", "lic")
                    else {
                        "re": lambda: z.real,
                        "im": lambda: z.imag,
                        "abs": lambda: abs(z),
                        "arg": lambda: math.atan2(z.imag, z.real),
                        "logabs": lambda: math.log(abs(z)) if z else float("nan"),
                    }[component]()
                )
    if mode == "domain-color":
        colors = "phase"
        color_range = [-math.pi, math.pi]
        norm = "cyclic"
    if mode in ("vector", "stream", "phase-portrait", "stream-density", "lic"):
        samples = [abs(v) for v in samples]
    scale = _color_scale(samples, colors, color_range, norm)
    if isinstance(levels, int):
        levels = [
            scale["domain"][0]
            + (scale["domain"][1] - scale["domain"][0]) * i / (levels + 1)
            for i in range(1, levels + 1)
        ]
    plot = {
        "kind": "vector"
        if mode in ("vector", "stream", "phase-portrait", "stream-density", "lic")
        else "parametric"
        if mode == "complex-grid"
        else "field",
        "mode": mode,
        "program": program,
        "complex_input": is_complex,
        "component": component,
        "label": label or program["sources"][0]["latex"],
        "color": color,
        "width": line_width,
        "contour_labels": bool(labels),
        "hatch": bool(hatch),
        "color_scale": scale,
        "levels": list(levels),
        "resolution": resolution,
        "show_colorbar": bool(show_colorbar),
        "seeds": list(seeds) if seeds is not None else [],
        "steps": steps,
        "duration": duration,
        "normalize": bool(normalize),
        "seed": 17,
        "flow_color": bool(flow_color),
        "flow_arrows": bool(arrows),
    }
    if mask is not None:
        if is_complex:
            raise ValueError(
                "complex masks use explicit supplied grid holes or function domains"
            )
        if isinstance(mask, Condition):
            plot["mask"] = _condition_program(mask, variables, parameters or {})
        elif _native_predicate(mask):
            plot["mask"] = compile_program([mask], variables, parameters or {})
        else:
            raise ValueError("mask requires a native core predicate or viz.Condition")
    if isinstance(expression, Condition):
        boundaries = []

        def boundary(c):
            if id(c) not in condition_nodes:
                return
            if c.op in ("lt", "le", "gt", "ge", "eq"):
                difference = api._as_expr(
                    c.args[0], variables[0].context
                ) - api._as_expr(c.args[1], variables[0].context)
                boundaries.append(
                    {
                        "program": compile_program(
                            [difference], variables, parameters or {}
                        ),
                        "closed": c.op in ("le", "ge", "eq"),
                        "equality": c.op == "eq",
                        "predicate": condition_nodes[id(c)],
                    }
                )
            else:
                for child in c.args:
                    if isinstance(child, Condition):
                        boundary(child)

        boundary(expression)
        plot["boundaries"] = boundaries
    if mode == "region" and _native_predicate(expression):
        boundaries = []

        def native_boundary(c):
            if c.kind != "call":
                return
            op = c.head.name
            if op in ("lt", "le", "eq", "ne"):
                boundaries.append(
                    {
                        "program": compile_program(
                            [c.args[0] - c.args[1]], variables, parameters or {}
                        ),
                        "closed": op in ("le", "eq"),
                        "equality": op == "eq",
                        "predicate": condition_nodes[c],
                    }
                )
            else:
                for child in c.args:
                    native_boundary(child)

        native_boundary(expression)
        plot["boundaries"] = boundaries
    if is_complex:
        options.setdefault(
            "xlabel", r"\Re z" if mode != "complex-grid" else r"\Re f(z)"
        )
        options.setdefault(
            "ylabel", r"\Im z" if mode != "complex-grid" else r"\Im f(z)"
        )
    if mode == "complex-grid":
        plot.update(
            input_domain=[*xr, *yr],
            grid_lines=9,
            parameter_domain=[0, 1],
            resolution=128,
        )
        xr, yr = _bounds(mapped_points)
    return _figure(
        [plot], xr, yr, variables=variables, parameters=parameters, **options
    )


def density(expression, **options):
    return _field(expression, mode="density", **options)


def contour(expression, **options):
    return _field(expression, mode="contour", **options)


def contourf(expression, **options):
    return _field(expression, mode="contourf", **options)


def implicit(expression, *, level=0, **options):
    return _field(
        expression, mode="implicit", levels=[level], show_colorbar=False, **options
    )


def region(condition, **options):
    return _field(condition, mode="region", show_colorbar=False, **options)


def vector(expressions, **options):
    return _field(expressions, mode="vector", **options)


def stream(expressions, **options):
    return _field(expressions, mode="stream", **options)


def stream_density(expressions, **options):
    return _field(expressions, mode="stream-density", **options)


def lic(expressions, **options):
    return _field(expressions, mode="lic", show_colorbar=False, **options)


def phase_portrait(expressions, *, initial_conditions=(), **options):
    return _field(
        expressions, mode="phase-portrait", seeds=initial_conditions, **options
    )


def complex_plot(expression, **options):
    from .hypergeometric import delegate_complex

    delegated = delegate_complex(expression, "phase", options)
    if delegated is not None:  # a hypergeometric head: sampled by the fast path
        return delegated
    return _field(expression, mode="domain-color", **options)


def complex_density(expression, *, component="abs", **options):
    from .hypergeometric import delegate_complex

    delegated = delegate_complex(expression, component, options)
    if delegated is not None:  # a hypergeometric head: sampled by the fast path
        return delegated
    return _field(
        expression, mode="density", component=component, _complex=True, **options
    )


def complex_contour(expression, *, component="abs", **options):
    return _field(
        expression, mode="contour", component=component, _complex=True, **options
    )


def complex_grid(expression, **options):
    return _field(expression, mode="complex-grid", show_colorbar=False, **options)


def heatmap(
    values,
    *,
    x=None,
    y=None,
    mode="density",
    colors="viridis",
    color_range=None,
    norm="linear",
    levels=9,
    resolution=64,
    show_colorbar=True,
    label=r"\text{Values}",
    interpolation=None,
    labels=False,
    mask=None,
    **options,
):
    """A data grid as a field: density, contour or contourf mode. labels: label the isolines (contour modes);
    mask: a matrix of booleans of the same shape, True for cells to leave out."""
    values = [list(row) for row in values]
    if not values or not values[0] or len({len(row) for row in values}) != 1:
        raise ValueError("heatmap requires a rectangular matrix")
    if mask is not None:
        mask = [list(row) for row in mask]
        if len(mask) != len(values) or any(len(m) != len(v) for m, v in zip(mask, values)):
            raise ValueError("heatmap mask must be a matrix of booleans with the shape of the values")
        values = [[None if bool(m) else v for m, v in zip(mrow, vrow)] for mrow, vrow in zip(mask, values)]
    ny = len(values)
    nx = len(values[0])
    data = []
    for row in values:
        data.append(
            [
                None
                if v is None or isinstance(v, Real) and not math.isfinite(v)
                else _coordinate(v)
                for v in row
            ]
        )
    interpolation = interpolation or (
        "linear" if mode in ("contour", "contourf") else "nearest"
    )
    axes = []
    for axis, dimension in ((x, nx), (y, ny)):
        axis = list(axis) if axis is not None else [0, dimension]
        if len(axis) == 2:
            axis = [
                axis[0]
                + (axis[1] - axis[0])
                * i
                / (dimension if interpolation == "nearest" else max(1, dimension - 1))
                for i in range(
                    dimension + 1 if interpolation == "nearest" else max(2, dimension)
                )
            ]
        if len(axis) != (
            dimension + 1 if interpolation == "nearest" else max(2, dimension)
        ) or any(a >= b for a, b in zip(axis, axis[1:])):
            raise ValueError(
                "grid coordinates must increase; supply cell edges for nearest or node coordinates for linear interpolation"
            )
        axes.append(axis)
    xr = [axes[0][0], axes[0][-1]]
    yr = [axes[1][0], axes[1][-1]]
    scale = _color_scale(
        [v for row in data for v in row if v is not None], colors, color_range, norm
    )
    if isinstance(levels, int):
        levels = [
            scale["domain"][0]
            + (scale["domain"][1] - scale["domain"][0]) * i / (levels + 1)
            for i in range(1, levels + 1)
        ]
    return _figure(
        [
            {
                "kind": "field",
                "mode": mode,
                "grid": data,
                "grid_domain": [*xr, *yr],
                "grid_axes": axes,
                "interpolation": interpolation,
                "label": label,
                "color": "#3067c9",
                "width": 1.7,
                "component": "re",
                "color_scale": scale,
                "levels": list(levels),
                "resolution": resolution,
                "show_colorbar": show_colorbar,
                "contour_labels": bool(labels),
            }
        ],
        xr,
        yr,
        **options,
    )


def matrix_plot(values, **options):
    return heatmap(values, **options)


def list_contour(values, **options):
    return heatmap(values, mode="contour", **options)


def list_contourf(values, **options):
    return heatmap(values, mode="contourf", **options)


def sparsity(values, **options):
    return heatmap(
        [[0 if not v else 1 for v in row] for row in values],
        colors="gray",
        color_range=(0, 1),
        **options,
    )


def triangulation(
    points,
    triangles=None,
    *,
    mode="tripcolor",
    levels=9,
    colors="viridis",
    color_range=None,
    show_colorbar=True,
    **options,
):
    points = _data(points)
    if not points or any(
        p is None or len(p) < 3 or any(v is None for v in p[:3]) for p in points
    ):
        raise ValueError("triangulation requires finite (x,y,value) points")
    if triangles is None:
        from .statistics import _delaunay

        triangles = _delaunay(points)
    scale = _color_scale([p[2] for p in points], colors, color_range)
    if isinstance(levels, int):
        levels = [
            scale["domain"][0]
            + (scale["domain"][1] - scale["domain"][0]) * i / (levels + 1)
            for i in range(1, levels + 1)
        ]
    xr, yr = _bounds(points)
    return _figure(
        [
            {
                "kind": "triangles",
                "mode": mode,
                "points": points,
                "triangles": [list(t) for t in triangles],
                "label": r"\text{Mesh}",
                "color": "#3067c9",
                "width": 1.5,
                "color_scale": scale,
                "levels": list(levels),
                "show_colorbar": show_colorbar,
            }
        ],
        xr,
        yr,
        **options,
    )


def tripcolor(points, triangles=None, **options):
    return triangulation(points, triangles, mode="tripcolor", **options)


def tricontour(points, triangles=None, **options):
    return triangulation(points, triangles, mode="tricontour", **options)


def tricontourf(points, triangles=None, **options):
    return triangulation(points, triangles, mode="tricontourf", **options)


def validate_scientific(spec):
    import re

    if not isinstance(spec.get("plots"), list) or not 1 <= len(spec["plots"]) <= 32:
        raise ValueError("scientific figure requires 1–32 layers")
    for axis, ticks in spec.get("ticks", {}).items():
        if axis not in ("x", "y") or not isinstance(ticks, list) or len(ticks) > 64:
            raise ValueError("invalid ticks")
        for t in ticks:
            if not isinstance(t, list) or len(t) != 2:
                raise ValueError("invalid tick")
            _finite(t[0])
            _text(t[1])
    for axis, unit in spec.get("units", {}).items():
        if axis not in ("x", "y"):
            raise ValueError("invalid unit axis")
        _text(unit, 128)
    for axis in ("x", "y"):
        s = _scale(spec["scales"][axis])
        r = spec["domain"] if axis == "x" else spec["yrange"]
        if s["type"] == "log" and r is not None and min(r) <= 0:
            raise ValueError("log ranges must be positive")
        if s["type"] in ("log", "symlog") and spec["aspect"] == "equal":
            raise ValueError("nonlinear scales require automatic aspect")
    ids = {l["id"] for l in spec["layers"]}
    vertices = 0
    packed_bytes = 0

    def finite(v):
        _finite(v)

    def color(v):
        if not isinstance(v, str) or not re.fullmatch(r"#[0-9a-fA-F]{6}", v):
            raise ValueError("scientific colors require #RRGGBB")

    for p in spec["plots"]:
        if "packed" in p:
            from .scale import validate_packed, PACKED_BYTES
            packed_bytes += validate_packed(p)
            if packed_bytes > PACKED_BYTES: raise ValueError("total packed buffer budget exceeded")
        _text(p["id"], 128)
        _text(p["label"])
        if p["mode"] not in MODES:
            raise ValueError(f"unknown mode {p['mode']!r}; modes: {', '.join(sorted(MODES))}")
        if p["id"] in ids or p["kind"] not in KINDS:
            raise ValueError("invalid scientific layer (duplicate id or unknown kind)")
        ids.add(p["id"])
        color(p["color"])
        finite(p["width"])
        if not 0 < p["width"] <= 20:
            raise ValueError("invalid line width")
        modes = {
            "series": {
                "line",
                "scatter",
                "step",
                "stem",
                "lollipop",
                "area",
                "band",
                "bubble",
            },
            "parametric": {
                "curve",
                "polar",
                "complex",
                "component",
                "complex-grid",
                "fill-between",
                "fill-between",
            },
            "field": {
                "density",
                "contour",
                "contourf",
                "implicit",
                "region",
                "domain-color",
            },
            "vector": {"vector", "stream", "phase-portrait", "stream-density", "lic"},
            "triangles": {"tripcolor", "tricontour", "tricontourf"},
        }
        if p["mode"] not in modes[p["kind"]] or p.get("component", "re") not in (
            "re",
            "im",
            "abs",
            "arg",
            "logabs",
        ):
            raise ValueError("incompatible scientific mode")
        if len(p.get("boundaries", [])) > 16:
            raise ValueError("region boundary budget")
        for boundary in p.get("boundaries", []):
            validate_program(boundary["program"], [v["id"] for v in spec["inputs"][1:]])
            if type(boundary.get("predicate")) is not int or not 0 <= boundary[
                "predicate"
            ] < len(p["program"]["instructions"]):
                raise ValueError("invalid boundary predicate")
            if (
                type(boundary["closed"]) is not bool
                or type(boundary["equality"]) is not bool
            ):
                raise ValueError("invalid region boundary semantics")
        for key in (
            "hatch",
            "flow_color",
            "flow_arrows",
            "orientation",
            "path_color",
            "contour_labels",
            "markers",
            "complex_input",
            "viewport_parameter",
        ):
            if key in p and type(p[key]) is not bool:
                raise ValueError("invalid scientific boolean")
        if "mask" in p:
            validate_program(p["mask"], [v["id"] for v in spec["inputs"][1:]])
        if "program" in p:
            validate_program(p["program"], [v["id"] for v in spec["inputs"][1:]])
        if p["kind"] == "series":
            data = p["data"]
            identities = p["ids"]
            if (
                not isinstance(data, list)
                or len(data) > 20000
                or not isinstance(identities, list)
                or len(identities) != len(data)
                or len(set(identities)) != len(identities)
            ):
                raise ValueError("invalid dataset identities")
            for identity in identities:
                _text(identity, 128)
            for row in data:
                if row is not None:
                    if not isinstance(row, list) or not 2 <= len(row) <= 8:
                        raise ValueError("invalid data row")
                    for v in row:
                        if v is not None:
                            finite(v)
            vertices += len(data)
            color(p["fill"])
            finite(p["marker_size"])
            finite(p["baseline"])
            if not 0 < p["marker_size"] <= 50 or set(p["errors"]) - {"x", "y"}:
                raise ValueError("invalid dataset style")
            for errors in p["errors"].values():
                if not isinstance(errors, list) or len(errors) != len(data):
                    raise ValueError("error bars must match data")
                for error in errors:
                    if (
                        not isinstance(error, list)
                        or len(error) != 2
                        or any(v < 0 for v in error)
                    ):
                        raise ValueError("errors must be nonnegative pairs")
                    for v in error:
                        finite(v)
        if "resolution" in p and (
            type(p["resolution"]) is not int or not 16 <= p["resolution"] <= 256
        ):
            raise ValueError("resolution must be 16–256")
        if p["kind"] in ("field", "vector"):
            if p["resolution"] > 128:
                raise ValueError("field resolution limited to 128")
            if "program" not in p and "grid" not in p:
                raise ValueError("field has no data source")
        if "grid" in p:
            grid = p["grid"]
            if (
                not isinstance(grid, list)
                or not grid
                or not isinstance(grid[0], list)
                or not grid[0]
                or len(grid) > 128
                or len(grid[0]) > 128
                or any(not isinstance(r, list) or len(r) != len(grid[0]) for r in grid)
            ):
                raise ValueError("invalid scalar grid")
            for row in grid:
                for v in row:
                    if v is not None:
                        finite(v)
            from .composition import _range

            if (
                not isinstance(p["grid_domain"], list)
                or len(p["grid_domain"]) != 4
                or not _range(p["grid_domain"][:2])
                or not _range(p["grid_domain"][2:])
            ):
                raise ValueError("invalid grid extent")
            if p.get("interpolation", "linear") not in ("linear", "nearest"):
                raise ValueError("invalid grid interpolation")
            if "grid_axes" in p:
                for axis, dimension in zip(p["grid_axes"], (len(grid[0]), len(grid))):
                    if (
                        not isinstance(axis, list)
                        or len(axis)
                        != (
                            dimension + 1
                            if p["interpolation"] == "nearest"
                            else max(2, dimension)
                        )
                        or any(a >= b for a, b in zip(axis, axis[1:]))
                    ):
                        raise ValueError("invalid grid coordinates")
                    for value in axis:
                        finite(value)
            vertices += len(grid) * len(grid[0])
        for key in ("vector_grid", "imag_grid"):
            if key in p:
                if len(p[key]) != len(p["grid"]) or any(
                    len(a) != len(b) for a, b in zip(p[key], p["grid"])
                ):
                    raise ValueError("component grids must match")
                for row in p[key]:
                    for value in row:
                        if value is not None:
                            finite(value)
        if "color_scale" in p:
            scale = p["color_scale"]
            r = scale["domain"]
            if not isinstance(r, list) or len(r) != 2 or r[0] >= r[1]:
                raise ValueError("invalid scalar color range")
            for v in r:
                finite(v)
            if (
                scale["norm"]
                not in ("linear", "log", "symlog", "cyclic", "categorical")
                or scale["norm"] == "log"
                and r[0] <= 0
            ):
                raise ValueError("invalid color normalization")
            if (
                not isinstance(scale["colors"], list)
                or not 2 <= len(scale["colors"]) <= 32
            ):
                raise ValueError("color palette budget")
            for c in scale["colors"]:
                color(c)
            if "labels" in scale:
                if not isinstance(scale["labels"], list) or not 1 <= len(
                    scale["labels"]
                ) <= len(scale["colors"]):
                    raise ValueError("invalid category labels")
                for label in scale["labels"]:
                    _text(label, 128)
            finite(scale["threshold"])
            if scale["threshold"] <= 0:
                raise ValueError("invalid color scale threshold")
            if type(p["show_colorbar"]) is not bool:
                raise ValueError("invalid colorbar flag")
        if "levels" in p:
            levels = p["levels"]
            if (
                not isinstance(levels, list)
                or len(levels) > 32
                or levels != sorted(set(levels))
            ):
                raise ValueError("contour levels must increase")
            for level in levels:
                finite(level)
        if p["kind"] == "parametric":
            from .composition import _range

            if "program" not in p or not _range(p["parameter_domain"]):
                raise ValueError("invalid parametric domain")
        if p.get("mode") == "complex-grid":
            if (
                len(p["input_domain"]) != 4
                or not _range(p["input_domain"][:2])
                or not _range(p["input_domain"][2:])
                or type(p["grid_lines"]) is not int
                or not 2 <= p["grid_lines"] <= 16
            ):
                raise ValueError("invalid mapped grid")
        if p["kind"] == "vector":
            if "program" in p and (
                len(p["program"]["outputs"]) != 2
                or p["program"]["dtype"] != "real"
                or len(p["program"]["variables"]) != 2
            ):
                raise ValueError("vector fields need two real components")
            if "program" not in p and "vector_grid" not in p:
                raise ValueError("sampled vectors need two grids")
            if (
                type(p["steps"]) is not int
                or not 8 <= p["steps"] <= 1000
                or not 0 < p["duration"] <= 1000
                or len(p["seeds"]) > 32
            ):
                raise ValueError("integration budget")
            for seed in p["seeds"]:
                if len(seed) != 2:
                    raise ValueError("invalid seed")
                for v in seed:
                    finite(v)
        if p["kind"] == "triangles":
            points = p["points"]
            triangles = p["triangles"]
            if (
                not isinstance(points, list)
                or len(points) > 5000
                or not isinstance(triangles, list)
                or len(triangles) > 10000
            ):
                raise ValueError("mesh budget")
            for row in points:
                if not isinstance(row, list) or len(row) != 3:
                    raise ValueError("invalid mesh point")
                for v in row:
                    finite(v)
            for tri in triangles:
                if (
                    not isinstance(tri, list)
                    or len(tri) != 3
                    or len(set(tri)) != 3
                    or any(type(i) is not int or not 0 <= i < len(points) for i in tri)
                ):
                    raise ValueError("invalid mesh connectivity")
            vertices += len(points)
    if vertices > 50000:
        raise ValueError("scientific data budget exceeded")


def fill_between(
    upper,
    lower=0,
    *,
    x,
    variable=None,
    parameters=None,
    color="#3067c9",
    fill="#b8cdf0",
    yrange=None,
    **options,
):
    """Retain both boundary programs; recompute bounded ribbons on every camera edit."""
    variable, domain = _axis(x, "x", [upper, lower], variable)
    program = compile_program([upper, lower], [variable], parameters or {})
    points = []
    values = _initial(program, parameters)
    for i in range(129):
        t = domain[0] + (domain[1] - domain[0]) * i / 128
        v = evaluate_program(program, {**values, api.digest(variable): t})
        if v:
            points.extend([(t, z.real) for z in v])
    _, y = _bounds(points)
    return _figure(
        [
            {
                "kind": "parametric",
                "mode": "fill-between",
                "program": program,
                "parameter_domain": domain,
                "label": program["sources"][0]["latex"],
                "color": color,
                "fill": fill,
                "width": 1.5,
                "resolution": 256,
                "component": "re",
            }
        ],
        domain,
        yrange or y,
        variables=[variable],
        parameters=parameters,
        **options,
    )


def stacked_area(series, *, x=None, normalize=False, **options):
    from .composition import overlay

    series = [list(map(float, row)) for row in series]
    if (
        not series
        or len(series) > 16
        or len({len(row) for row in series}) != 1
        or any(v < 0 or not math.isfinite(v) for row in series for v in row)
    ):
        raise ValueError("stacked area requires equal, nonnegative rows")
    n = len(series[0])
    xs = list(range(n)) if x is None else list(x)
    if len(xs) != n:
        raise ValueError("x coordinates must match series")
    totals = [sum(row[i] for row in series) for i in range(n)]
    base = [0.0] * n
    figures = []
    from .statistics import COLORS

    for j, row in enumerate(series):
        top = [
            base[i] + v / (totals[i] or 1) if normalize else base[i] + v
            for i, v in enumerate(row)
        ]
        figures.append(
            band(
                [(xs[i], base[i], top[i]) for i in range(n)],
                color=COLORS[j % 6],
                fill=COLORS[j % 6],
                label=r"\text{Series " + str(j + 1) + "}",
                **options,
            )
        )
        base = top
    return overlay(*figures)


def vector_data(x_coordinates, y_coordinates, u, v, *, mode="vector", **options):
    """Sampled vector grids retain two scalar grids and their explicit node coordinates."""
    u = [list(row) for row in u]
    v = [list(row) for row in v]
    if len(u) != len(v) or any(len(a) != len(b) for a, b in zip(u, v)):
        raise ValueError("vector component shapes must match")
    x = list(x_coordinates)
    y = list(y_coordinates)
    if len(y) != len(u) or any(len(row) != len(x) for row in u):
        raise ValueError("vector nodes must match coordinate arrays")
    f = heatmap(u, x=x, y=y, interpolation="linear", **options)
    spec = f.spec.to_dict()
    p = spec["plots"][0]
    p.update(
        kind="vector",
        mode=mode,
        vector_grid=v,
        seeds=[],
        steps=400,
        duration=10,
        normalize=False,
        seed=17,
        flow_arrows=True,
    )
    if mode == "lic":
        p["show_colorbar"] = False
    if "color_range" not in options:
        p["color_scale"]["domain"] = _color_scale(
            [
                math.hypot(a, b)
                for ra, rb in zip(u, v)
                for a, b in zip(ra, rb)
                if a is not None and b is not None
            ]
        )["domain"]
    from . import Figure

    return Figure(VisualSpec.from_dict(spec))


def complex_heatmap(
    values, *, x=None, y=None, component="abs", domain_coloring=True, **options
):
    values = [[None if v is None else complex(v) for v in row] for row in values]
    real = [[None if v is None else v.real for v in row] for row in values]
    imag = [[None if v is None else v.imag for v in row] for row in values]
    f = heatmap(real, x=x, y=y, **options)
    spec = f.spec.to_dict()
    p = spec["plots"][0]
    p.update(imag_grid=imag, component=component)
    if domain_coloring:
        p.update(
            mode="domain-color",
            color_scale=_color_scale(
                (), colors="phase", color_range=(-math.pi, math.pi), norm="cyclic"
            ),
        )
    elif "color_range" not in options:

        def scalar(z):
            return {
                "re": lambda: z.real,
                "im": lambda: z.imag,
                "abs": lambda: abs(z),
                "logabs": lambda: math.log(abs(z)) if z else float("nan"),
                "arg": lambda: math.atan2(z.imag, z.real) if z else float("nan"),
            }[component]()

        p["color_scale"]["domain"] = _color_scale(
            [scalar(z) for row in values for z in row if z is not None]
        )["domain"]
    from . import Figure

    return Figure(VisualSpec.from_dict(spec))


def categorical_heatmap(values, *, categories=None, colors=None, **options):
    """Cell values are category names; order and palette are retained explicitly."""
    rows = [list(row) for row in values]
    categories = (
        list(categories)
        if categories is not None
        else list(dict.fromkeys(v for row in rows for v in row if v is not None))
    )
    if not 1 <= len(categories) <= 32 or len(set(categories)) != len(categories):
        raise ValueError("categorical grid needs 1–32 distinct category names")
    if any(not isinstance(v, str) for v in categories):
        raise ValueError("category names must be strings")
    from .statistics import COLORS

    colors = (
        list(colors)
        if colors is not None
        else [COLORS[i % len(COLORS)] for i in range(len(categories))]
    )
    if len(colors) != len(categories):
        raise ValueError("one color per category is required")
    if len(colors) == 1:
        colors = colors * 2
    mapping = {v: i for i, v in enumerate(categories)}
    try:
        data = [[None if v is None else mapping[v] for v in row] for row in rows]
    except KeyError as e:
        raise ValueError("unknown category") from e
    f = heatmap(
        data,
        colors=colors,
        color_range=(0, max(1, len(categories) - 1)),
        norm="categorical",
        metadata={"kind": "categorical heatmap", "categories": categories},
        **options,
    )
    s = f.spec.to_dict()
    s["plots"][0]["color_scale"]["labels"] = categories
    from . import Figure

    return Figure(VisualSpec.from_dict(s))


def stacked_curves(expressions, *, x, variable=None, parameters=None, **options):
    """Analytic cumulative ribbons, resampled from retained boundary expressions."""
    from .composition import overlay
    from .statistics import COLORS

    expressions = list(expressions)
    if not 1 <= len(expressions) <= 16:
        raise ValueError("stacked curves need 1–16 expressions")
    baseline = 0
    figures = []
    for i, e in enumerate(expressions):
        top = baseline + e
        figures.append(
            fill_between(
                top,
                baseline,
                x=x,
                variable=variable,
                parameters=parameters,
                color=COLORS[i % 6],
                fill=COLORS[i % 6],
                **options,
            )
        )
        baseline = top
    return overlay(*figures)
