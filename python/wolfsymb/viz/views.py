"""Offline time, coordinate, relation, and supplied spatial views."""

from __future__ import annotations
import datetime as dt
import math
from zoneinfo import ZoneInfo
from .scientific import list_plot, _bounds
from .statistics import _scene, COLORS, _color, _color_scale, _styled
from .scene import line, polygon, rectangle, text, point, arrow, bezier, circle

line, polygon, rectangle, text, point, arrow, bezier, circle = map(
    _styled, (line, polygon, rectangle, text, point, arrow, bezier, circle)
)


def _time(value, timezone):
    if isinstance(value, str):
        value = dt.datetime.fromisoformat(value.replace("Z", "+00:00"))
    if isinstance(value, dt.date) and not isinstance(value, dt.datetime):
        value = dt.datetime.combine(value, dt.time())
    if isinstance(value, dt.datetime):
        return (
            value.replace(tzinfo=ZoneInfo(timezone)).timestamp()
            if value.tzinfo is None
            else value.timestamp()
        )
    value = float(value)
    if not math.isfinite(value):
        raise ValueError("nonfinite time")
    return value


def time_series(points, *, timezone="UTC", **options):
    ZoneInfo(timezone)
    points = list(points)
    data = [(_time(t, timezone), y) for t, y in points]
    return list_plot(
        data,
        mode="line",
        xscale={"type": "time", "timezone": timezone},
        metadata={
            "kind": "time_series",
            "time_unit": "Unix seconds",
            "timezone": timezone,
            "input_times": [str(p[0]) for p in points],
        },
        **options,
    )


def timeline(events, *, timezone="UTC", **options):
    """Events are (label,start,end[,lane]); naive dates use the explicit timezone."""
    ZoneInfo(timezone)
    events = list(events)
    if not 1 <= len(events) <= 128:
        raise ValueError("timeline needs 1–128 events")
    nodes = []
    prepared = []
    lanes = []
    for i, event in enumerate(events):
        label, start, end, *rest = event
        a = _time(start, timezone)
        b = _time(end, timezone)
        if b < a:
            raise ValueError("event end precedes its start")
        lane = rest[0] if rest else label
        if lane not in lanes:
            lanes.append(lane)
        y = lanes.index(lane)
        meta = {
            "id": str(i),
            "label": str(label),
            "start": a,
            "end": b,
            "lane": str(lane),
        }
        prepared.append(meta)
        nodes.append(
            rectangle(
                (a, y - 0.3),
                (b, y + 0.3),
                style={"fill": COLORS[y % 6], "stroke": "none"},
                metadata=meta,
            )
            if b > a
            else point((a, y), style={"fill": COLORS[y % 6]}, metadata=meta)
        )
        nodes.append(
            text(
                str(label),
                ((a + b) / 2, y),
                math=False,
                style={"font_size": 12, "fill": "#172236"},
            )
        )
    xr, _ = _bounds(
        [(v["start"], 0) for v in prepared] + [(v["end"], 0) for v in prepared]
    )
    return _scene(
        nodes,
        x=xr,
        y=(-0.7, len(lanes) - 0.3),
        xscale={"type": "time", "timezone": timezone},
        ticks={"y": [[i, str(v)] for i, v in enumerate(lanes)]},
        metadata={
            "kind": "timeline",
            "events": prepared,
            "timezone": timezone,
            "time_unit": "Unix seconds",
        },
        **options,
    )


def ohlc(rows, *, timezone="UTC", candlestick=True, **options):
    rows = list(rows)
    if not 1 <= len(rows) <= 128:
        raise ValueError("OHLC needs 1–128 rows")
    values = []
    for t, o, h, l, c in rows:
        row = [_time(t, timezone), *map(float, (o, h, l, c))]
        if (
            not all(math.isfinite(v) for v in row)
            or l > min(o, c)
            or h < max(o, c)
            or l > h
        ):
            raise ValueError("invalid OHLC bounds")
        values.append(row)
    xs = sorted(set(r[0] for r in values))
    w = min((b - a for a, b in zip(xs, xs[1:])), default=86400) * 0.32
    nodes = []
    for i, (t, o, h, l, c) in enumerate(values):
        color = "#168574" if c >= o else "#b94d31"
        st = {"stroke": color, "fill": color, "width": 1.5}
        meta = {"id": str(i), "time": t, "open": o, "high": h, "low": l, "close": c}
        nodes.append(line([(t, l), (t, h)], style=st, metadata=meta))
        if candlestick and o != c:
            nodes.append(
                rectangle(
                    (t - w, min(o, c)), (t + w, max(o, c)), style=st, metadata=meta
                )
            )
        else:
            nodes.extend(
                [
                    line([(t - w, o), (t, o)], style=st),
                    line([(t, c), (t + w, c)], style=st),
                ]
            )
    xr, yr = _bounds([(t, y) for t, o, h, l, c in values for y in (l, h)])
    return _scene(
        nodes,
        x=xr,
        y=yr,
        xscale={"type": "time", "timezone": timezone},
        metadata={
            "kind": "candlestick" if candlestick else "OHLC",
            "rows": values,
            "timezone": timezone,
        },
        **options,
    )


def calendar_heatmap(values, *, year, colors="viridis", **options):
    values = {
        dt.date.fromisoformat(str(k)[:10]) if not isinstance(k, dt.date) else k: float(
            v
        )
        for k, v in dict(values).items()
    }
    if any(d.year != year or not math.isfinite(v) for d, v in values.items()):
        raise ValueError("calendar values must belong to selected year")
    scale = _color_scale(values.values(), colors)
    first = dt.date(year, 1, 1)
    origin = first - dt.timedelta(days=first.weekday())
    nodes = []
    for d, v in sorted(values.items()):
        index = (d - origin).days
        x = index // 7
        y = 6 - d.weekday()
        nodes.append(
            rectangle(
                (x + 0.05, y + 0.05),
                (x + 0.95, y + 0.95),
                style={"stroke": "none", "fill": _color(v, scale)},
                metadata={"date": d.isoformat(), "value": v},
            )
        )
    return _scene(
        nodes,
        x=(0, 54),
        y=(0, 7),
        ticks={
            "y": [
                [6 - i, d]
                for i, d in enumerate(["Mon", "Tue", "Wed", "Thu", "Fri", "Sat", "Sun"])
            ]
        },
        metadata={
            "kind": "calendar_heatmap",
            "year": year,
            "calendar": "Gregorian, Monday first",
            "values": [[d.isoformat(), v] for d, v in sorted(values.items())],
            "color_scale": scale,
            "missing": "unfilled cells",
        },
        **options,
    )


def _ternary(p):
    if (
        len(p) != 3
        or any(not math.isfinite(float(v)) or v < 0 for v in p)
        or sum(p) <= 0
    ):
        raise ValueError("ternary coordinates must be nonnegative with positive sum")
    a, b, c = (v / sum(p) for v in p)
    return b + c / 2, c * math.sqrt(3) / 2


def ternary(points, *, labels=("A", "B", "C"), joined=False, **options):
    points = list(points)
    data = [_ternary(p) for p in points]
    f = list_plot(
        data,
        mode="line" if joined else "scatter",
        xrange=(-0.15, 1.15),
        yrange=(-0.15, 1.02),
        aspect="equal",
        axes=False,
        metadata={
            "kind": "ternary",
            "barycentric": points,
            "normalization": "sum to one",
            "vertices": [[0, 0], [1, 0], [0.5, math.sqrt(3) / 2]],
        },
        **options,
    )
    nodes = [
        polygon(
            [(0, 0), (1, 0), (0.5, math.sqrt(3) / 2)],
            style={"stroke": "#62758b", "fill": "none"},
        )
    ]
    for k in range(1, 5):
        t = k / 5
        for endpoints in [
            ((t, 1 - t, 0), (t, 0, 1 - t)),
            ((1 - t, t, 0), (0, t, 1 - t)),
            ((1 - t, 0, t), (0, 1 - t, t)),
        ]:
            nodes.append(
                line(
                    [_ternary(p) for p in endpoints],
                    style={"stroke": "#dfe6ee", "width": 0.6},
                )
            )
    nodes.extend(
        text(str(l), p, math=False)
        for l, p in zip(labels, [(-0.05, -0.04), (1.05, -0.04), (0.5, 0.96)])
    )
    return f.with_primitives(nodes)


def radar(rows, *, labels=None, ranges=None, **options):
    rows = [list(map(float, r)) for r in rows]
    if (
        not rows
        or len(rows) > 16
        or not 3 <= len(rows[0]) <= 32
        or len({len(r) for r in rows}) != 1
    ):
        raise ValueError("radar needs equal rows with 3–32 axes")
    n = len(rows[0])
    labels = labels or [str(i + 1) for i in range(n)]
    ranges = ranges or [(0, max(1, max(row[i] for row in rows))) for i in range(n)]
    if (
        len(labels) != n
        or len(ranges) != n
        or any(a >= b or not math.isfinite(a + b) for a, b in ranges)
        or any(not math.isfinite(v) for r in rows for v in r)
    ):
        raise ValueError("invalid radar dimensions")
    xy = lambda i, r: (
        r * math.cos(math.pi / 2 + i * 2 * math.pi / n),
        r * math.sin(math.pi / 2 + i * 2 * math.pi / n),
    )
    nodes = []
    for r in (0.25, 0.5, 0.75, 1):
        nodes.append(
            polygon(
                [xy(i, r) for i in range(n)],
                style={"fill": "none", "stroke": "#dfe6ee", "width": 0.8},
            )
        )
    for i, l in enumerate(labels):
        nodes.extend(
            [
                line([(0, 0), xy(i, 1)], style={"stroke": "#dfe6ee"}),
                text(str(l), xy(i, 1.2), math=False, style={"font_size": 12}),
            ]
        )
    for j, row in enumerate(rows):
        nodes.append(
            polygon(
                [
                    xy(i, (v - ranges[i][0]) / (ranges[i][1] - ranges[i][0]))
                    for i, v in enumerate(row)
                ],
                style={
                    "fill": COLORS[j % 6],
                    "stroke": COLORS[j % 6],
                    "opacity": 0.23,
                    "width": 2,
                },
                metadata={"row": j, "values": row},
            )
        )
    return _scene(
        nodes,
        x=(-1.5, 1.5),
        y=(-1.5, 1.5),
        aspect="equal",
        axes=False,
        metadata={
            "kind": "radar",
            "rows": rows,
            "ranges": ranges,
            "labels": labels,
            "normalization": "per-axis affine ranges",
        },
        **options,
    )


def parallel(rows, *, labels=None, ranges=None, **options):
    rows = [list(map(float, r)) for r in rows]
    if (
        not rows
        or len(rows) > 128
        or not 2 <= len(rows[0]) <= 32
        or len({len(r) for r in rows}) != 1
    ):
        raise ValueError("parallel coordinates need rectangular observations")
    n = len(rows[0])
    labels = labels or [str(i + 1) for i in range(n)]
    ranges = ranges or [
        (min(row[i] for row in rows), max(row[i] for row in rows)) for i in range(n)
    ]
    ranges = [(a, b if b > a else a + 1) for a, b in ranges]
    nodes = []
    if (
        len(labels) != n
        or len(ranges) != n
        or any(a >= b or not math.isfinite(a + b) for a, b in ranges)
    ):
        raise ValueError("invalid parallel ranges")
    for i, l in enumerate(labels):
        nodes.extend(
            [
                line([(i, 0), (i, 1)], style={"stroke": "#62758b"}),
                text(str(l), (i, -0.1), math=False, style={"font_size": 12}),
            ]
        )
    for j, row in enumerate(rows):
        nodes.append(
            line(
                [
                    (i, (v - ranges[i][0]) / (ranges[i][1] - ranges[i][0]))
                    for i, v in enumerate(row)
                ],
                style={"stroke": COLORS[j % 6], "opacity": 0.6, "width": 1.5},
                metadata={"observation": str(j), "values": row},
            )
        )
    return _scene(
        nodes,
        x=(-0.3, n - 0.7),
        y=(-0.2, 1.1),
        metadata={"kind": "parallel", "rows": rows, "ranges": ranges, "labels": labels},
        **options,
    )


def smith(values, *, reference=1, joined=True, **options):
    if not math.isfinite(reference) or reference <= 0:
        raise ValueError("Smith reference must be positive")
    values = list(map(complex, values))
    mapped = []
    for z in values:
        if not math.isfinite(z.real + z.imag) or z == -reference:
            mapped.append(None)
        else:
            w = (z / reference - 1) / (z / reference + 1)
            mapped.append((w.real, w.imag))
    f = list_plot(
        mapped,
        mode="line" if joined else "scatter",
        xrange=(-1.2, 1.2),
        yrange=(-1.2, 1.2),
        aspect="equal",
        axes=False,
        metadata={
            "kind": "Smith",
            "impedances": [[z.real, z.imag] for z in values],
            "reference": reference,
            "transform": "Gamma=(z/Z0-1)/(z/Z0+1)",
        },
        **options,
    )
    nodes = [circle((0, 0), 1, style={"stroke": "#62758b"})]
    for r in (0, 0.2, 0.5, 1, 2, 5):
        nodes.append(
            circle(
                (r / (r + 1), 0), 1 / (r + 1), style={"stroke": "#dfe6ee", "width": 0.7}
            )
        )
    for x in (-5, -2, -1, -0.5, 0.5, 1, 2, 5):
        curve = []
        for k in range(129):
            r = 10 ** (-3 + k * 7 / 128)
            z = complex(r, x)
            g = (z - 1) / (z + 1)
            curve.append((g.real, g.imag))
        nodes.append(line(curve, style={"stroke": "#dfe6ee", "width": 0.7}))
    return f.with_primitives(nodes)


def graph(nodes, edges, *, positions=None, layout="circle", directed=False, **options):
    supplied_positions = positions is not None
    original = dict(nodes) if isinstance(nodes, dict) else {n: str(n) for n in nodes}
    labels = {str(n): str(label) for n, label in original.items()}
    if len(labels) != len(original):
        raise ValueError("node identities collide after string conversion")
    identities = list(labels)
    edges = [(str(e[0]), str(e[1]), *e[2:]) for e in edges]
    if positions is not None:
        positions = {str(n): p for n, p in positions.items()}
    if (
        not 1 <= len(identities) <= 128
        or len(edges) > 256
        or any(len(e) < 2 or e[0] not in labels or e[1] not in labels for e in edges)
    ):
        raise ValueError("invalid graph identities or budget")
    if positions is None:
        if layout != "circle":
            raise ValueError("provide positions or use circle layout")
        positions = {
            key: (
                math.cos(2 * math.pi * i / len(labels)),
                math.sin(2 * math.pi * i / len(labels)),
            )
            for i, key in enumerate(identities)
        }
    if set(positions) != set(labels):
        raise ValueError("positions must match node identities")
    span = max(
        max(v[0] for v in positions.values()) - min(v[0] for v in positions.values()),
        max(v[1] for v in positions.values()) - min(v[1] for v in positions.values()),
        1,
    )
    prim = []
    for i, e in enumerate(edges):
        a, b = e[:2]
        weight = float(e[2]) if len(e) > 2 else 1
        if not math.isfinite(weight) or weight < 0:
            raise ValueError("edge weights must be nonnegative")
        start = positions[a]
        end = positions[b]
        length = math.dist(start, end)
        if length == 0:
            raise ValueError("graph edges require distinct node positions")
        gap = min(span * 0.025, length * 0.2)
        end = tuple(end[i] + (start[i] - end[i]) / length * gap for i in (0, 1))
        prim.append(
            (
                arrow(
                    start,
                    end,
                    head_size=6,
                    style={
                        "stroke": "#8295ad",
                        "width": max(0.5, min(8, math.sqrt(weight))),
                    },
                    metadata={
                        "edge": str(i),
                        "source": a,
                        "target": b,
                        "weight": weight,
                    },
                )
                if directed
                else line(
                    [positions[a], positions[b]],
                    style={
                        "stroke": "#8295ad",
                        "width": max(0.5, min(8, math.sqrt(weight))),
                    },
                    metadata={
                        "edge": str(i),
                        "source": a,
                        "target": b,
                        "weight": weight,
                    },
                )
            )
        )
    for key in identities:
        prim.extend(
            [
                point(
                    positions[key],
                    style={"fill": "#3067c9", "stroke": "white", "size": 7},
                    name=str(labels[key]),
                    metadata={"node": key},
                ),
                text(
                    str(labels[key]),
                    positions[key],
                    math=False,
                    offset=(0, -14),
                    style={"font_size": 12},
                ),
            ]
        )
    xr, yr = _bounds(list(positions.values()))
    return _scene(
        prim,
        x=(xr[0] - 0.2, xr[1] + 0.2),
        y=(yr[0] - 0.2, yr[1] + 0.2),
        aspect="equal",
        axes=False,
        metadata={
            "kind": "graph",
            "nodes": labels,
            "edges": edges,
            "positions": positions,
            "layout": layout
            if layout != "circle"
            else "supplied"
            if supplied_positions
            else "circle",
            "directed": directed,
        },
        **options,
    )


def tree(edges, *, root=None, labels=None, **options):
    edges = [tuple(e) for e in edges]
    children = {}
    parents = {}
    nodes = []
    for a, b in edges:
        if b in parents:
            raise ValueError("tree node has multiple parents")
        parents[b] = a
        children.setdefault(a, []).append(b)
        for n in (a, b):
            if n not in nodes:
                nodes.append(n)
    roots = [n for n in nodes if n not in parents]
    if root is None:
        if len(roots) != 1:
            raise ValueError("tree needs one root")
        root = roots[0]
    positions = {}
    visiting = set()
    leaf = 0

    def visit(n, depth):
        nonlocal leaf
        if n in visiting or n in positions:
            raise ValueError("tree contains a cycle or repeated node")
        visiting.add(n)
        xs = [visit(c, depth + 1) for c in children.get(n, [])]
        x = sum(xs) / len(xs) if xs else leaf
        if not xs:
            leaf += 1
        positions[n] = (x, -depth)
        visiting.remove(n)
        return x

    visit(root, 0)
    if len(positions) != len(nodes):
        raise ValueError("tree is disconnected")
    return graph(
        {n: str(labels.get(n, n)) if labels else str(n) for n in nodes},
        edges,
        positions=positions,
        layout="tree mean-child x",
        directed=True,
        **options,
    )


def dendrogram(linkage, *, labels=None, **options):
    linkage = list(linkage)
    n = len(linkage) + 1
    labels = labels or [str(i) for i in range(n)]
    positions = {i: (i, 0.0) for i in range(n)}
    nodes = []
    for i, row in enumerate(linkage):
        a, b, height, *_ = row
        a = int(a)
        b = int(b)
        height = float(height)
        if (
            a not in positions
            or b not in positions
            or a == b
            or height < max(positions[a][1], positions[b][1])
        ):
            raise ValueError("invalid ascending linkage")
        x1, y1 = positions.pop(a)
        x2, y2 = positions.pop(b)
        positions[n + i] = ((x1 + x2) / 2, height)
        nodes.append(
            line(
                [(x1, y1), (x1, height), (x2, height), (x2, y2)],
                style={"stroke": "#3067c9", "width": 1.5},
                metadata={"merge": i, "left": a, "right": b, "height": height},
            )
        )
    return _scene(
        nodes,
        x=(-0.5, n - 0.5),
        y=(-0.05, max((row[2] for row in linkage), default=1) * 1.1 or 1),
        ticks={"x": [[i, str(l)] for i, l in enumerate(labels)]},
        metadata={
            "kind": "dendrogram",
            "linkage": linkage,
            "labels": labels,
            "layout": "midpoint of merged children",
        },
        **options,
    )


def sankey(edges, *, labels=None, **options):
    """Weighted acyclic flow. Internal nodes must conserve supplied flow."""
    edges = [(a, b, float(v)) for a, b, v in edges]
    keys = list(dict.fromkeys(n for a, b, v in edges for n in (a, b)))
    if (
        not edges
        or len(edges) > 96
        or len(keys) > 64
        or any(v <= 0 or not math.isfinite(v) or a == b for a, b, v in edges)
    ):
        raise ValueError("Sankey requires positive DAG edges within budget")
    incoming = {n: sum(v for a, b, v in edges if b == n) for n in keys}
    outgoing = {n: sum(v for a, b, v in edges if a == n) for n in keys}
    levels = {}
    remaining = set(keys)
    while remaining:
        ready = [
            n
            for n in keys
            if n in remaining and all(a in levels for a, b, v in edges if b == n)
        ]
        if not ready:
            raise ValueError("Sankey cycles require a supplied static graph view")
        for n in ready:
            levels[n] = max((levels[a] + 1 for a, b, v in edges if b == n), default=0)
            remaining.remove(n)
    for n in keys:
        if (
            incoming[n]
            and outgoing[n]
            and not math.isclose(incoming[n], outgoing[n], rel_tol=1e-9, abs_tol=1e-12)
        ):
            raise ValueError(
                "internal Sankey flow must balance; add an explicit source/sink"
            )
    groups = {
        k: [n for n in keys if levels[n] == k] for k in sorted(set(levels.values()))
    }
    totals = {
        k: sum(max(incoming[n], outgoing[n]) for n in group)
        for k, group in groups.items()
    }
    unit = 1 / max(totals.values())
    positions = {}
    nodes = []
    for k, group in groups.items():
        y = 0
        for n in group:
            h = max(incoming[n], outgoing[n]) * unit
            positions[n] = (k, y, h)
            y += h + 0.08
    left = {n: 0.0 for n in keys}
    right = {n: 0.0 for n in keys}
    for i, (a, b, v) in enumerate(edges):
        ax, ay, ah = positions[a]
        bx, by, bh = positions[b]
        h = v * unit
        ya = ay + right[a]
        yb = by + left[b]
        right[a] += h
        left[b] += h
        coords = []
        for t in [j / 24 for j in range(25)]:
            u = t * t * (3 - 2 * t)
            coords.append((ax + 0.1 + (bx - ax - 0.2) * t, ya * (1 - u) + yb * u))
        coords.extend((x, y + h) for x, y in reversed(coords.copy()))
        nodes.append(
            polygon(
                coords,
                style={
                    "fill": COLORS[keys.index(a) % 6],
                    "stroke": "none",
                    "opacity": 0.4,
                },
                metadata={
                    "edge": i,
                    "source": a,
                    "target": b,
                    "weight": v,
                    "thickness": h,
                },
            )
        )
    for n, (x, y, h) in positions.items():
        nodes.extend(
            [
                rectangle(
                    (x - 0.1, y),
                    (x + 0.1, y + h),
                    style={"fill": COLORS[keys.index(n) % 6], "stroke": "none"},
                    metadata={
                        "node": n,
                        "incoming": incoming[n],
                        "outgoing": outgoing[n],
                    },
                ),
                text(
                    str(labels.get(n, n)) if labels else str(n),
                    (x, y + h + 0.025),
                    math=False,
                    style={"font_size": 12},
                ),
            ]
        )
    return _scene(
        nodes,
        x=(-0.5, max(groups) + 0.5),
        y=(-0.05, max(y + h for x, y, h in positions.values()) + 0.15),
        metadata={
            "kind": "Sankey",
            "edges": edges,
            "layout": "topological columns, stable input order",
            "weight_to_height": unit,
            "internal_flow": "conserved",
        },
        **options,
    )


def chord(matrix, *, labels=None, **options):
    matrix = [list(map(float, row)) for row in matrix]
    n = len(matrix)
    labels = labels or [str(i + 1) for i in range(n)]
    if (
        not 1 <= n <= 16
        or any(len(r) != n for r in matrix)
        or any(v < 0 or not math.isfinite(v) for r in matrix for v in r)
        or any(
            not math.isclose(matrix[i][j], matrix[j][i])
            for i in range(n)
            for j in range(n)
        )
        or sum(map(sum, matrix)) <= 0
    ):
        raise ValueError("chord needs a nonnegative symmetric relation matrix")
    totals = list(map(sum, matrix))
    grand = sum(totals)
    angle = 0
    intervals = {}
    nodes = []
    for i, total in enumerate(totals):
        start = angle
        for j, v in enumerate(matrix[i]):
            end = angle + v / grand * 2 * math.pi
            intervals[i, j] = (angle, end)
            angle = end
        end = angle
        ts = [start + (end - start) * k / 32 for k in range(33)]
        nodes.append(
            polygon(
                [
                    (r * math.cos(t), r * math.sin(t))
                    for r, seq in [(1, ts), (1.06, list(reversed(ts)))]
                    for t in seq
                ],
                style={"fill": COLORS[i % 6], "stroke": "white", "width": 0.5},
                metadata={"group": i, "total": total},
            )
        )
        nodes.append(
            text(
                str(labels[i]),
                (1.2 * math.cos((start + end) / 2), 1.2 * math.sin((start + end) / 2)),
                math=False,
                style={"font_size": 12},
            )
        )
    for i in range(n):
        for j in range(i, n):
            if not matrix[i][j]:
                continue
            a, b = intervals[i, j]
            c, d = intervals[j, i]
            if i == j:
                b = (a + b) / 2
                c = b
            arc = lambda start, end: [
                (math.cos(t), math.sin(t))
                for t in [start + (end - start) * k / 16 for k in range(17)]
            ]
            first = arc(a, b)
            second = arc(c, d)
            commands = [
                ["M", *first[0]],
                *[["L", *p] for p in first[1:]],
                ["Q", 0, 0, *second[0]],
                *[["L", *p] for p in second[1:]],
                ["Q", 0, 0, *first[0]],
                ["Z"],
            ]
            from .scene import path as raw_path

            nodes.append(
                _styled(raw_path)(
                    commands,
                    style={
                        "fill": COLORS[i % 6],
                        "stroke": "white",
                        "width": 0.4,
                        "opacity": 0.45,
                    },
                    metadata={"source": i, "target": j, "weight": matrix[i][j]},
                )
            )
    return _scene(
        nodes,
        x=(-1.5, 1.5),
        y=(-1.5, 1.5),
        aspect="equal",
        axes=False,
        metadata={
            "kind": "chord",
            "matrix": matrix,
            "labels": labels,
            "angle": "row sum / total matrix mass",
            "symmetry": "undirected",
        },
        **options,
    )


def project(point, projection="identity", *, inverse=False):
    """Explicit offline identity, equirectangular (degrees), Web Mercator (metres)."""
    x, y = map(float, point)
    if not math.isfinite(x + y):
        raise ValueError("nonfinite spatial coordinate")
    if projection in ("identity", "equirectangular"):
        return x, y
    if projection != "mercator":
        raise ValueError("supported projections: identity, equirectangular, mercator")
    radius = 6378137.0
    if inverse:
        return math.degrees(x / radius), math.degrees(
            2 * math.atan(math.exp(y / radius)) - math.pi / 2
        )
    if abs(y) > 85.05112878:
        raise ValueError("Mercator latitude exceeds supported range")
    return radius * math.radians(x), radius * math.log(
        math.tan(math.pi / 4 + math.radians(y) / 2)
    )


def spatial(
    geojson,
    *,
    projection="identity",
    values=None,
    value_key=None,
    colors="viridis",
    **options,
):
    """Supplied GeoJSON only; retains polygon holes using even-odd compound paths.

    Antimeridian-crossing lines are split; polygon rings must be pre-split at
    that seam to avoid implying a global polygon topology repair.
    """
    import copy

    geojson = copy.deepcopy(geojson)
    features = (
        geojson["features"]
        if geojson.get("type") == "FeatureCollection"
        else [
            geojson
            if geojson.get("type") == "Feature"
            else {"type": "Feature", "geometry": geojson, "properties": {}}
        ]
    )
    if len(features) > 128:
        raise ValueError("spatial feature budget is 128")
    vals = []
    for i, f in enumerate(features):
        key = str(f.get("id", i))
        v = (
            (values or {}).get(key)
            if values is not None
            else f.get("properties", {}).get(value_key)
            if value_key
            else None
        )
        vals.append(None if v is None else float(v))
    if any(v is not None and not math.isfinite(v) for v in vals):
        raise ValueError("choropleth values must be finite")
    scale = _color_scale([v for v in vals if v is not None], colors)
    nodes = []
    coords = []
    vertices = 0
    from .scene import path as raw_path

    path = _styled(raw_path)
    for i, (f, v) in enumerate(zip(features, vals)):
        key = str(f.get("id", i))
        meta = {
            "feature": key,
            "properties": f.get("properties", {}),
            "value": v,
            "projection": projection,
        }
        geometry = f.get("geometry")
        fill = _color(v, scale) if v is not None else "#e8edf3"
        st = {"stroke": "#62758b", "fill": fill, "width": 0.8}

        def mapped(data):
            nonlocal vertices
            vertices += len(data)
            if vertices > 20000:
                raise ValueError("spatial geometry budget is 20000 vertices")
            points = [project(p, projection) for p in data]
            coords.extend(points)
            return points

        def draw(g):
            if g is None:
                return
            kind = g["type"]
            data = g.get("coordinates")
            if kind == "GeometryCollection":
                for child in g["geometries"]:
                    draw(child)
            elif kind == "Point":
                nodes.append(
                    point(
                        mapped([data])[0],
                        style={"fill": fill if v is not None else "#3067c9", "size": 4},
                        metadata=meta,
                    )
                )
            elif kind == "MultiPoint":
                for p in mapped(data):
                    nodes.append(
                        point(p, style={"fill": fill, "size": 4}, metadata=meta)
                    )
            elif kind == "LineString":
                current = []
                for p in data:
                    if (
                        current
                        and projection != "identity"
                        and abs(p[0] - current[-1][0]) > 180
                    ):
                        if len(current) > 1:
                            nodes.append(
                                line(
                                    mapped(current),
                                    style={"stroke": "#3067c9"},
                                    metadata=meta,
                                )
                            )
                        current = []
                    current.append(p)
                if len(current) > 1:
                    nodes.append(
                        line(
                            mapped(current), style={"stroke": "#3067c9"}, metadata=meta
                        )
                    )
            elif kind == "MultiLineString":
                for part in data:
                    draw({"type": "LineString", "coordinates": part})
            elif kind == "Polygon":
                commands = []
                for ring in data:
                    if projection != "identity" and any(
                        abs(a[0] - b[0]) > 180 for a, b in zip(ring, ring[1:])
                    ):
                        raise ValueError("pre-split polygon rings at antimeridian")
                    points = mapped(ring)
                    if len(points) < 3:
                        raise ValueError("polygon ring requires three vertices")
                    commands.extend(
                        [["M" if k == 0 else "L", *p] for k, p in enumerate(points)]
                    )
                    commands.append(["Z"])
                nodes.append(path(commands, style=st, metadata=meta))
            elif kind == "MultiPolygon":
                for part in data:
                    draw({"type": "Polygon", "coordinates": part})
            else:
                raise ValueError("unsupported supplied geometry")

        draw(geometry)
    if not coords:
        raise ValueError("empty spatial geometry")
    xr, yr = _bounds(coords)
    return _scene(
        nodes,
        x=xr,
        y=yr,
        metadata={
            "kind": "choropleth" if values is not None or value_key else "spatial",
            "projection": projection,
            "features": features,
            "values": vals,
            "color_scale": scale,
            "tiles": "none",
            "seam": "lines split; polygon pre-splitting required",
        },
        **options,
    )


def choropleth(geojson, values=None, *, value_key=None, **options):
    if values is None and value_key is None:
        raise ValueError("supply values keyed by feature id or a value property name")
    return spatial(geojson, values=values, value_key=value_key, **options)
