"""Deterministic data preparation for offline statistical and summary views.

All estimators preserve their definitions and prepared values in data_context;
no external service, SciPy, or live evaluator is needed after figure creation.
"""

from __future__ import annotations
import math
from statistics import NormalDist
from .scientific import (
    list_plot,
    list_line,
    heatmap,
    _figure,
    _bounds,
    _color_scale,
)
from .scene import rectangle, polygon, line, text, ellipse, materialize


def _styled(fn):
    from functools import wraps
    from .scene import Style

    @wraps(fn)
    def wrapped(*args, **kwargs):
        if isinstance(kwargs.get("style"), dict):
            kwargs["style"] = Style(**kwargs["style"])
        return fn(*args, **kwargs)

    return wrapped


rectangle, polygon, line, text, ellipse = map(
    _styled, (rectangle, polygon, line, text, ellipse)
)
COLORS = ["#3067c9", "#b94d31", "#168574", "#8354ac", "#a17e17", "#bd4480"]


def _sample(values, weights=None):
    values = [float(v) for v in values]
    if not values or len(values) > 20000 or any(not math.isfinite(v) for v in values):
        raise ValueError("require 1–20000 finite observations")
    weights = [1.0] * len(values) if weights is None else [float(w) for w in weights]
    if (
        len(weights) != len(values)
        or any(not math.isfinite(w) or w < 0 for w in weights)
        or sum(weights) <= 0
    ):
        raise ValueError("weights must be nonnegative with positive total")
    return values, weights


def _edges(values, bins, range=None):
    if isinstance(bins, int):
        if not 1 <= bins <= 128:
            raise ValueError("bin count must be 1–128")
        lo, hi = range or (min(values), max(values))
        if lo == hi:
            lo -= 0.5
            hi += 0.5
        if not math.isfinite(lo + hi) or lo >= hi:
            raise ValueError("invalid bin range")
        return [
            lo + (hi - lo) * i / bins for i in __import__("builtins").range(bins + 1)
        ]
    edges = list(map(float, bins))
    if (
        not 2 <= len(edges) <= 129
        or any(not math.isfinite(v) for v in edges)
        or any(b <= a for a, b in zip(edges, edges[1:]))
    ):
        raise ValueError("bin edges must increase")
    return edges


def _bin(value, edges):
    from bisect import bisect_right

    if value < edges[0] or value > edges[-1]:
        return None
    return min(len(edges) - 2, bisect_right(edges, value) - 1)


def _scene(nodes, *, x, y, metadata=None, **options):
    plot = {
        "kind": "series",
        "mode": "scatter",
        "data": [],
        "ids": [],
        "label": "",
        "color": "#3067c9",
        "width": 2,
        "marker_size": 3,
        "baseline": 0,
        "fill": "#b8cdf0",
        "errors": {},
    }
    if metadata and "color_scale" in metadata:
        plot.update(color_scale=metadata["color_scale"], show_colorbar=True)
    scene = [n.to_dict() for n in nodes]
    for node in scene:
        node["metadata"].setdefault("quality", "derived_from_supplied_data")
        node["metadata"].setdefault(
            "source_kind", (metadata or {}).get("kind", "supplied data")
        )
    return _figure(
        [plot],
        x,
        y,
        scene=materialize(scene),
        metadata=metadata,
        **options,
    )


def histogram(
    values,
    *,
    bins=16,
    weights=None,
    normalization="count",
    range=None,
    color="#3067c9",
    **options,
):
    values, weights = _sample(values, weights)
    edges = _edges(values, bins, range)
    counts = [0.0] * (len(edges) - 1)
    excluded = 0.0
    for v, w in zip(values, weights):
        i = _bin(v, edges)
        if i is None:
            excluded += w
        else:
            counts[i] += w
    total = sum(counts)
    if normalization not in ("count", "probability", "density"):
        raise ValueError("unknown histogram normalization")
    heights = [
        c
        / (total or 1)
        / (edges[i + 1] - edges[i] if normalization == "density" else 1)
        if normalization != "count"
        else c
        for i, c in enumerate(counts)
    ]
    nodes = [
        rectangle(
            (edges[i], 0),
            (edges[i + 1], v),
            style={"fill": color, "stroke": "white", "width": 1},
            name=f"bin {i}",
            metadata={
                "bin": i,
                "count": counts[i],
                "left": edges[i],
                "right": edges[i + 1],
                "height": v,
            },
        )
        for i, v in enumerate(heights)
        if v > 0
    ]
    return _scene(
        nodes,
        x=(edges[0], edges[-1]),
        y=(0, max(heights, default=0) * 1.1 or 1),
        metadata={
            "kind": "histogram",
            "edges": edges,
            "counts": counts,
            "heights": heights,
            "normalization": normalization,
            "total_weight": sum(weights),
            "excluded_weight": excluded,
            "boundary": "left closed, right open; final bin includes right edge",
        },
        **options,
    )


def ecdf(values, *, weights=None, survival=False, **options):
    values, weights = _sample(values, weights)
    pairs = sorted(zip(values, weights))
    total = sum(weights)
    points = [(pairs[0][0], 1 if survival else 0)]
    mass = 0
    for v, w in pairs:
        mass += w
        points.append((v, 1 - mass / total if survival else mass / total))
    return list_plot(
        points,
        mode="step",
        yrange=(-0.03, 1.03),
        metadata={
            "kind": "survival" if survival else "ecdf",
            "total_weight": total,
            "definition": "right-continuous weighted empirical distribution",
        },
        **options,
    )


def survival(values, **options):
    return ecdf(values, survival=True, **options)


def _quantile(values, p):
    values = sorted(values)
    h = (len(values) - 1) * p
    i = math.floor(h)
    f = h - i
    return values[i] * (1 - f) + values[min(i + 1, len(values) - 1)] * f


def quantile(values, **options):
    values, _ = _sample(values)
    return list_line(
        [((i + 0.5) / len(values), v) for i, v in enumerate(sorted(values))],
        metadata={"kind": "quantile", "positions": "(i+0.5)/n"},
        **options,
    )


def _kde(values, weights, bandwidth, points=128):
    total = sum(weights)
    mean = sum(v * w for v, w in zip(values, weights)) / total
    std = math.sqrt(sum(w * (v - mean) ** 2 for v, w in zip(values, weights)) / total)
    n_eff = total**2 / sum(w * w for w in weights)
    h = (
        float(bandwidth)
        if bandwidth is not None
        else 1.06 * (std or max(1, abs(mean) * 0.1)) * n_eff ** (-0.2)
    )
    if not math.isfinite(h) or h <= 0:
        raise ValueError("bandwidth must be positive")
    lo = min(values) - 4 * h
    hi = max(values) + 4 * h
    # Work is bounded independently of browser interaction.
    if len(values) * points > 2500000:
        raise ValueError("KDE exceeds 2.5 million kernel evaluations")
    return [
        (
            x := lo + (hi - lo) * i / (points - 1),
            sum(
                w * math.exp(-0.5 * ((x - v) / h) ** 2) for v, w in zip(values, weights)
            )
            / (total * h * math.sqrt(2 * math.pi)),
        )
        for i in range(points)
    ], h


def kde(values, *, weights=None, bandwidth=None, **options):
    values, weights = _sample(values, weights)
    points, h = _kde(values, weights, bandwidth)
    return list_line(
        points,
        metadata={
            "kind": "gaussian-kde",
            "bandwidth": h,
            "total_weight": sum(weights),
            "grid_points": len(points),
        },
        **options,
    )


def rug(values, *, height=0.08, **options):
    values, _ = _sample(values)
    nodes = [
        line(
            [(v, 0), (v, height)],
            style={"stroke": "#3067c9", "width": 1},
            metadata={"observation": i, "value": v},
        )
        for i, v in enumerate(values)
    ]
    xr, _ = _bounds([(v, 0) for v in values])
    return _scene(
        nodes,
        x=xr,
        y=(-0.02, height * 1.5),
        metadata={"kind": "rug", "values": values},
        **options,
    )


def box(groups, *, labels=None, color="#3067c9", **options):
    if isinstance(groups, dict):
        labels = list(groups)
        groups = list(groups.values())
    groups = list(groups)
    if groups and isinstance(groups[0], (int, float)):
        groups = [groups]
    if not 1 <= len(groups) <= 32:
        raise ValueError("box needs 1–32 groups")
    labels = (
        list(labels) if labels is not None else [str(i + 1) for i in range(len(groups))]
    )
    nodes = []
    summaries = []
    allvalues = []
    if len(labels) != len(groups):
        raise ValueError("labels must match groups")
    for i, g in enumerate(groups):
        g, _ = _sample(g)
        allvalues += g
        q1, med, q3 = (_quantile(g, p) for p in (0.25, 0.5, 0.75))
        iqr = q3 - q1
        inside = [v for v in g if q1 - 1.5 * iqr <= v <= q3 + 1.5 * iqr]
        lo = min(inside)
        hi = max(inside)
        summary = {
            "group": labels[i],
            "q1": q1,
            "median": med,
            "q3": q3,
            "whiskers": [lo, hi],
            "outliers": [v for v in g if v < lo or v > hi],
        }
        summaries.append(summary)
        st = {"stroke": color, "fill": "#dce8fa", "width": 1.5}
        if q1 < q3:
            nodes.append(
                rectangle((i - 0.28, q1), (i + 0.28, q3), style=st, metadata=summary)
            )
        nodes += [
            line(
                [(i - 0.28, med), (i + 0.28, med)], style={"stroke": color, "width": 2}
            ),
            line([(i, lo), (i, q1)], style=st),
            line([(i, q3), (i, hi)], style=st),
        ]
        for v in [lo, hi]:
            nodes.append(line([(i - 0.13, v), (i + 0.13, v)], style=st))
        from .scene import point as raw_point

        point = _styled(raw_point)
        nodes += [
            point(
                (i, v),
                style={"fill": color, "stroke": color, "size": 2},
                metadata={"group": i, "outlier": v},
            )
            for v in summary["outliers"]
        ]
    _, yr = _bounds([(0, v) for v in allvalues])
    return _scene(
        nodes,
        x=(-0.7, len(groups) - 0.3),
        y=yr,
        ticks={"x": [[i, str(l)] for i, l in enumerate(labels)]},
        metadata={
            "kind": "Tukey-box",
            "quantile": "linear interpolation at (n-1)p",
            "summaries": summaries,
        },
        **options,
    )


def violin(groups, *, labels=None, bandwidth=None, **options):
    if isinstance(groups, dict):
        labels = list(groups)
        groups = list(groups.values())
    groups = list(groups)
    if groups and isinstance(groups[0], (int, float)):
        groups = [groups]
    if not 1 <= len(groups) <= 16:
        raise ValueError("violin needs 1–16 groups")
    labels = (
        list(labels) if labels is not None else [str(i + 1) for i in range(len(groups))]
    )
    nodes = []
    meta = []
    bounds = []
    for i, g in enumerate(groups):
        g, w = _sample(g)
        curve, h = _kde(g, w, bandwidth)
        peak = max(d for _, d in curve)
        a = [(i - 0.35 * d / peak, x) for x, d in curve]
        b = [(i + 0.35 * d / peak, x) for x, d in reversed(curve)]
        bounds.extend(a + b)
        nodes.append(
            polygon(
                a + b,
                style={"fill": "#dce8fa", "stroke": COLORS[i % 6]},
                metadata={"group": i, "bandwidth": h},
            )
        )
        meta.append({"group": i, "bandwidth": h, "density": curve})
    _, yr = _bounds(bounds)
    return _scene(
        nodes,
        x=(-0.6, len(groups) - 0.4),
        y=yr,
        ticks={"x": [[i, str(l)] for i, l in enumerate(labels)]},
        metadata={
            "kind": "violin",
            "kernel": "Gaussian",
            "groups": meta,
            "width": "each group normalized to its peak",
        },
        **options,
    )


def qq(values, reference=None, *, model="normal", **options):
    values, _ = _sample(values)
    values.sort()
    positions = [(i + 0.5) / len(values) for i in range(len(values))]
    if reference is None:
        if model != "normal":
            raise ValueError('supply reference observations or model="normal"')
        ref = [NormalDist().inv_cdf(p) for p in positions]
        meta = {"model": "standard normal", "fitted": False}
    else:
        ref, _ = _sample(reference)
        ref = [_quantile(ref, p) for p in positions]
        meta = {
            "reference_count": len(reference),
            "quantile": "linear interpolation at (n-1)p",
        }
    return list_plot(
        list(zip(ref, values)),
        metadata={"kind": "QQ", **meta, "positions": positions},
        **options,
    )


def pp(values, reference=None, *, model="normal", **options):
    from bisect import bisect_right

    values, _ = _sample(values)
    values.sort()
    if reference is None:
        if model != "normal":
            raise ValueError('supply reference observations or model="normal"')
        ref = [NormalDist().cdf(v) for v in values]
        meta = {"model": "standard normal", "fitted": False}
    else:
        reference, _ = _sample(reference)
        reference.sort()
        ref = [bisect_right(reference, v) / len(reference) for v in values]
        meta = {"reference_count": len(reference)}
    return list_plot(
        [(r, (i + 0.5) / len(values)) for i, r in enumerate(ref)],
        xrange=(-0.03, 1.03),
        yrange=(-0.03, 1.03),
        metadata={"kind": "PP", **meta},
        **options,
    )


def residual(observed, predicted, **options):
    observed, _ = _sample(observed)
    predicted, _ = _sample(predicted)
    if len(observed) != len(predicted):
        raise ValueError("paired data must have equal length")
    return list_plot(
        [(p, o - p) for o, p in zip(observed, predicted)],
        metadata={"kind": "residual", "definition": "observed minus predicted"},
        **options,
    )


def covariance_ellipse(points, *, sigma=1, **options):
    points = [tuple(map(float, p)) for p in points]
    if (
        len(points) < 2
        or not 0 < sigma <= 10
        or any(len(p) != 2 or not all(math.isfinite(v) for v in p) for p in points)
    ):
        raise ValueError("need finite paired observations and 0 < sigma <= 10")
    n = len(points)
    mx = sum(p[0] for p in points) / n
    my = sum(p[1] for p in points) / n
    a = sum((p[0] - mx) ** 2 for p in points) / (n - 1)
    b = sum((p[0] - mx) * (p[1] - my) for p in points) / (n - 1)
    d = sum((p[1] - my) ** 2 for p in points) / (n - 1)
    angle = 0.5 * math.atan2(2 * b, a - d)
    delta = math.hypot(a - d, 2 * b)
    r1 = sigma * math.sqrt(max(0, (a + d + delta) / 2))
    r2 = sigma * math.sqrt(max(0, (a + d - delta) / 2))
    curve = [
        (
            mx
            + r1 * math.cos(t) * math.cos(angle)
            - r2 * math.sin(t) * math.sin(angle),
            my
            + r1 * math.cos(t) * math.sin(angle)
            + r2 * math.sin(t) * math.cos(angle),
        )
        for t in [i * 2 * math.pi / 128 for i in range(129)]
    ]
    return list_line(
        curve,
        metadata={
            "kind": "covariance ellipse",
            "sample_count": n,
            "covariance": [[a, b], [b, d]],
            "center": [mx, my],
            "sigma": sigma,
            "confidence": "sigma contour, no distributional confidence claim",
        },
        **options,
    )


def histogram2d(
    points,
    *,
    bins=16,
    weights=None,
    normalization="count",
    xrange=None,
    yrange=None,
    **options,
):
    points = [tuple(map(float, p)) for p in points]
    if not points or any(len(p) != 2 for p in points):
        raise ValueError("require paired observations")
    xs, ws = _sample([p[0] for p in points], weights)
    ys, _ = _sample([p[1] for p in points])
    bx, by = (bins, bins) if isinstance(bins, int) else bins
    xe = _edges(xs, bx, xrange)
    ye = _edges(ys, by, yrange)
    counts = [[0.0] * (len(xe) - 1) for _ in range(len(ye) - 1)]
    outside = 0
    for x, y, w in zip(xs, ys, ws):
        i = _bin(x, xe)
        j = _bin(y, ye)
        if i is None or j is None:
            outside += w
        else:
            counts[j][i] += w
    total = sum(map(sum, counts))
    if normalization not in ("count", "probability", "density"):
        raise ValueError("unknown normalization")
    heights = [
        [
            v
            if normalization == "count"
            else v
            / (total or 1)
            / (
                (xe[i + 1] - xe[i]) * (ye[j + 1] - ye[j])
                if normalization == "density"
                else 1
            )
            for i, v in enumerate(row)
        ]
        for j, row in enumerate(counts)
    ]
    scale = _color_scale([v for r in heights for v in r])
    return heatmap(
        heights,
        x=xe,
        y=ye,
        colors=scale["colors"],
        color_range=scale["domain"],
        metadata={
            "kind": "histogram2d",
            "xedges": xe,
            "yedges": ye,
            "counts": counts,
            "heights": heights,
            "normalization": normalization,
            "excluded_weight": outside,
            "total_weight": sum(ws),
            "color_scale": scale,
        },
        **options,
    )


def density_histogram(points, **options):
    return histogram2d(points, normalization="density", **options)


def _color(value, scale):
    t = max(
        0,
        min(
            1, (value - scale["domain"][0]) / (scale["domain"][1] - scale["domain"][0])
        ),
    ) * (len(scale["colors"]) - 1)
    i = min(len(scale["colors"]) - 2, int(t))
    f = t - i
    rgb = lambda c: [int(c[k : k + 2], 16) for k in (1, 3, 5)]
    return "#" + "".join(
        f"{round(a * (1 - f) + b * f):02x}"
        for a, b in zip(rgb(scale["colors"][i]), rgb(scale["colors"][i + 1]))
    )


def hexbin(points, *, gridsize=20, weights=None, **options):
    points = [tuple(map(float, p)) for p in points]
    if not 2 <= gridsize <= 64:
        raise ValueError("gridsize must be 2–64")
    xs, ws = _sample([p[0] for p in points], weights)
    ys, _ = _sample([p[1] for p in points])
    xr, yr = _bounds(points)
    size = (xr[1] - xr[0]) / gridsize / math.sqrt(3)
    counts = {}
    for x, y, w in zip(xs, ys, ws):
        q = (math.sqrt(3) / 3 * (x - xr[0]) - (y - yr[0]) / 3) / size
        r = 2 / 3 * (y - yr[0]) / size
        s = -q - r
        rq, rr, rs = round(q), round(r), round(s)
        dq, dr, ds = abs(rq - q), abs(rr - r), abs(rs - s)
        if dq > dr and dq > ds:
            rq = -rr - rs
        elif dr > ds:
            rr = -rq - rs
        counts[rq, rr] = counts.get((rq, rr), 0) + w
    if len(counts) > 512:
        raise ValueError("hexbin geometry exceeds 512 cells; reduce gridsize")
    scale = _color_scale(counts.values())
    nodes = []
    for (q, r), v in sorted(counts.items()):
        x = xr[0] + size * math.sqrt(3) * (q + r / 2)
        y = yr[0] + size * 1.5 * r
        coords = [
            (
                x + size * math.cos(math.pi / 6 + k * math.pi / 3),
                y + size * math.sin(math.pi / 6 + k * math.pi / 3),
            )
            for k in range(6)
        ]
        nodes.append(
            polygon(
                coords,
                style={"fill": _color(v, scale), "stroke": "white", "width": 0.3},
                metadata={"hex": [q, r], "weight": v},
            )
        )
    return _scene(
        nodes,
        x=xr,
        y=yr,
        metadata={
            "kind": "hexbin",
            "hex_radius": size,
            "total_weight": sum(ws),
            "bins": [[q, r, v] for (q, r), v in sorted(counts.items())],
            "rounding": "nearest cube coordinate",
            "color_scale": scale,
        },
        **options,
    )


def kde2d(points, *, bandwidth=None, resolution=32, contours=False, **options):
    points = [tuple(map(float, p)) for p in points]
    xs, _ = _sample([p[0] for p in points])
    ys, _ = _sample([p[1] for p in points])
    n = len(points)
    if not 16 <= resolution <= 64:
        raise ValueError(f"kde2d resolution must be between 16 and 64, got {resolution}")
    if n * resolution**2 > 2500000:
        raise ValueError(f"2D KDE budget exceeded: {n} points x {resolution}^2 cells is above 2.5 million "
                         "(use fewer points or a lower resolution)")
    hx = bandwidth or max(
        1e-9, (__import__("statistics").pstdev(xs) or 1) * n ** (-1 / 6)
    )
    hy = bandwidth or max(
        1e-9, (__import__("statistics").pstdev(ys) or 1) * n ** (-1 / 6)
    )
    if min(hx, hy) <= 0:
        raise ValueError("bandwidth must be positive")
    xr = (min(xs) - 3 * hx, max(xs) + 3 * hx)
    yr = (min(ys) - 3 * hy, max(ys) + 3 * hy)
    grid = [
        [
            sum(
                math.exp(-0.5 * (((x - a) / hx) ** 2 + ((y - b) / hy) ** 2))
                for a, b in points
            )
            / (n * 2 * math.pi * hx * hy)
            for x in [
                xr[0] + (xr[1] - xr[0]) * i / (resolution - 1)
                for i in range(resolution)
            ]
        ]
        for y in [
            yr[0] + (yr[1] - yr[0]) * j / (resolution - 1) for j in range(resolution)
        ]
    ]
    return heatmap(
        grid,
        x=xr,
        y=yr,
        mode="contour" if contours else "density",
        metadata={"kind": "Gaussian KDE2d", "bandwidth": [hx, hy], "sample_count": n},
        **options,
    )


def joint_plot(points, **options):
    from .composition import grid

    points = list(points)
    return grid(
        [
            list_plot(points, **options),
            histogram([p[0] for p in points], title="x"),
            histogram([p[1] for p in points], title="y"),
        ],
        columns=2,
    )


def correlation(columns, *, labels=None, **options):
    if isinstance(columns, dict):
        labels = list(columns)
        columns = list(columns.values())
    columns = [_sample(c)[0] for c in columns]
    if not columns or len({len(c) for c in columns}) != 1:
        raise ValueError("columns must have equal nonzero length")
    labels = labels or [str(i + 1) for i in range(len(columns))]
    centered = [[v - sum(c) / len(c) for v in c] for c in columns]
    matrix = [
        [
            sum(x * y for x, y in zip(a, b)) / den
            if (den := math.sqrt(sum(x * x for x in a) * sum(y * y for y in b)))
            else None
            for b in centered
        ]
        for a in centered
    ]
    n = len(columns)
    return heatmap(
        matrix,
        x=(-0.5, n - 0.5),
        y=(-0.5, n - 0.5),
        colors="diverging",
        color_range=(-1, 1),
        ticks={
            "x": [[i, str(l)] for i, l in enumerate(labels)],
            "y": [[i, str(l)] for i, l in enumerate(labels)],
        },
        metadata={
            "kind": "Pearson correlation",
            "labels": labels,
            "matrix": matrix,
            "undefined": "constant columns masked",
        },
        **options,
    )


def bar(values, *, labels=None, mode="grouped", horizontal=False, **options):
    if isinstance(values, dict):
        labels = list(values)
        values = list(values.values())
    values = list(values)
    if values and isinstance(values[0], (int, float)):
        values = [values]
    if (
        not values
        or len(values) > 16
        or len({len(v) for v in values}) != 1
        or len(values[0]) > 64
        or mode not in ("grouped", "stacked", "normalized")
    ):
        raise ValueError("invalid bar groups")
    values = [list(map(float, v)) for v in values]
    if any(not math.isfinite(v) for row in values for v in row):
        raise ValueError("finite bars required")
    n = len(values[0])
    labels = list(labels) if labels is not None else [str(i + 1) for i in range(n)]
    if len(labels) != n:
        raise ValueError("category labels must match")
    if mode == "normalized":
        if any(v < 0 for row in values for v in row):
            raise ValueError("normalized bars require nonnegative data")
        values = [
            [v / (sum(row[i] for row in values) or 1) for i, v in enumerate(series)]
            for series in values
        ]
    nodes = []
    pos = [0.0] * n
    neg = [0.0] * n
    extent = [0.0]
    for j, row in enumerate(values):
        for i, v in enumerate(row):
            if mode == "grouped":
                left = i - 0.4 + j * 0.8 / len(values)
                right = left + 0.8 / len(values)
                base = 0
            else:
                left = i - 0.4
                right = i + 0.4
                base = pos[i] if v >= 0 else neg[i]
            top = base + v
            if v >= 0:
                pos[i] = top
            else:
                neg[i] = top
            extent.extend([base, top])
            if v:
                a = (left, min(base, top))
                b = (right, max(base, top))
                if horizontal:
                    a = a[::-1]
                    b = b[::-1]
                nodes.append(
                    rectangle(
                        a,
                        b,
                        style={"fill": COLORS[j % 6], "stroke": "white", "width": 1},
                        name=str(labels[i]),
                        metadata={
                            "category": str(labels[i]),
                            "series": j,
                            "value": v,
                            "baseline": base,
                        },
                    )
                )
    lo, hi = min(extent), max(extent)
    pad = (hi - lo) * 0.08 or 1
    vr = (lo - pad if lo < 0 else 0, hi + pad)
    cr = (-0.6, n - 0.4)
    return _scene(
        nodes,
        x=vr if horizontal else cr,
        y=cr if horizontal else vr,
        ticks={"y" if horizontal else "x": [[i, str(l)] for i, l in enumerate(labels)]},
        metadata={
            "kind": "bar",
            "mode": mode,
            "values": values,
            "labels": labels,
            "horizontal": horizontal,
        },
        **options,
    )


def pie(values, *, labels=None, donut=0, **options):
    if isinstance(values, dict):
        labels = list(values)
        values = list(values.values())
    values, weights = _sample(values)
    if (
        any(v < 0 for v in values)
        or sum(values) <= 0
        or len(values) > 64
        or not 0 <= donut < 0.9
    ):
        raise ValueError("pie requires nonnegative values and 0 <= donut < .9")
    labels = (
        list(labels) if labels is not None else [str(i + 1) for i in range(len(values))]
    )
    total = sum(values)
    angle = math.pi / 2
    nodes = []
    for i, v in enumerate(values):
        end = angle + 2 * math.pi * v / total
        if not v:
            continue
        ts = [
            angle + (end - angle) * j / max(2, math.ceil((end - angle) * 32))
            for j in range(max(2, math.ceil((end - angle) * 32)) + 1)
        ]
        outer = [(math.cos(t), math.sin(t)) for t in ts]
        inner = (
            [(donut * math.cos(t), donut * math.sin(t)) for t in reversed(ts)]
            if donut
            else [(0, 0)]
        )
        nodes.append(
            polygon(
                outer + inner,
                style={"fill": COLORS[i % 6], "stroke": "white", "width": 1},
                metadata={
                    "category": str(labels[i]),
                    "value": v,
                    "fraction": v / total,
                },
            )
        )
        t = (angle + end) / 2
        nodes.append(
            text(
                str(labels[i]),
                (1.15 * math.cos(t), 1.15 * math.sin(t)),
                math=False,
                style={"font_size": 13},
            )
        )
        angle = end
    return _scene(
        nodes,
        x=(-1.5, 1.5),
        y=(-1.4, 1.4),
        aspect="equal",
        axes=False,
        metadata={
            "kind": "donut" if donut else "pie",
            "values": values,
            "labels": labels,
            "total": total,
            "angle": "value / total",
        },
        **options,
    )


def mosaic(table, *, row_labels=None, column_labels=None, **options):
    table = [list(map(float, row)) for row in table]
    if (
        not table
        or len(table) > 16
        or not table[0]
        or len(table[0]) > 16
        or len({len(r) for r in table}) != 1
        or any(v < 0 or not math.isfinite(v) for r in table for v in r)
        or sum(map(sum, table)) <= 0
    ):
        raise ValueError("mosaic needs a nonnegative rectangular contingency table")
    total = sum(map(sum, table))
    sums = [sum(row[i] for row in table) for i in range(len(table[0]))]
    nodes = []
    x = 0
    for j, col in enumerate(sums):
        width = col / total
        y = 0
        for i, row in enumerate(table):
            height = row[j] / col if col else 0
            if height:
                nodes.append(
                    rectangle(
                        (x, y),
                        (x + width, y + height),
                        style={"fill": COLORS[i % 6], "stroke": "white", "width": 2},
                        metadata={
                            "row": i,
                            "column": j,
                            "count": row[j],
                            "area": row[j] / total,
                        },
                    )
                )
            y += height
        x += width
    return _scene(
        nodes,
        x=(0, 1),
        y=(0, 1),
        metadata={
            "kind": "mosaic",
            "table": table,
            "row_labels": row_labels,
            "column_labels": column_labels,
            "total": total,
            "area": "cell count / grand total",
        },
        **options,
    )


def _delaunay(points):
    """Incremental Bowyer–Watson, deterministic input order, bounded 500 vertices.

    Supplied connectivity is preferable for physical meshes and declared holes.
    Duplicate points and degenerate/collinear data are rejected.
    """
    coords = [tuple(p[:2]) for p in points]
    if not 3 <= len(coords) <= 500 or len(set(coords)) != len(coords):
        raise ValueError("automatic triangulation requires 3–500 distinct points")
    lo = min(x for x, y in coords)
    hi = max(x for x, y in coords)
    bottom = min(y for x, y in coords)
    top = max(y for x, y in coords)
    span = max(hi - lo, top - bottom)
    if span == 0:
        raise ValueError("degenerate triangulation")
    cx = (lo + hi) / 2
    cy = (bottom + top) / 2
    coords = [((x - cx) / span, (y - cy) / span) for x, y in coords]
    cx = cy = 0.0
    span = 1.0
    n = len(coords)
    coords.extend(
        [(cx - 32 * span, cy - span), (cx, cy + 32 * span), (cx + 32 * span, cy - span)]
    )
    triangles = [(n, n + 1, n + 2)]

    def incircle(t, p):
        a, b, c = [coords[i] for i in t]
        ax, ay = a[0] - p[0], a[1] - p[1]
        bx, by = b[0] - p[0], b[1] - p[1]
        cx, cy = c[0] - p[0], c[1] - p[1]
        det = (
            (ax * ax + ay * ay) * (bx * cy - by * cx)
            - (bx * bx + by * by) * (ax * cy - ay * cx)
            + (cx * cx + cy * cy) * (ax * by - ay * bx)
        )
        orientation = (b[0] - a[0]) * (c[1] - a[1]) - (b[1] - a[1]) * (c[0] - a[0])
        return det * orientation > 0

    for i in range(n):
        bad = [t for t in triangles if incircle(t, coords[i])]
        edges = {}
        for t in bad:
            for a, b in zip(t, t[1:] + t[:1]):
                key = tuple(sorted((a, b)))
                edges[key] = edges.get(key, 0) + 1
        triangles = [t for t in triangles if t not in bad] + [
            (a, b, i) for (a, b), count in edges.items() if count == 1
        ]
    triangles = [
        t
        for t in triangles
        if all(i < n for i in t)
        and abs(
            (coords[t[1]][0] - coords[t[0]][0]) * (coords[t[2]][1] - coords[t[0]][1])
            - (coords[t[1]][1] - coords[t[0]][1]) * (coords[t[2]][0] - coords[t[0]][0])
        )
        > span * span * 1e-14
    ]
    if not triangles:
        raise ValueError("collinear/degenerate triangulation")
    return triangles
