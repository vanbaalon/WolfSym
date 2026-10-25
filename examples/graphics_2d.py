"""Stage 3 reference gallery. Generates portable offline plots and real sample images.

Run: python examples/graphics_2d.py --output /path/to/gallery --images /path/to/docs/images
"""

from __future__ import annotations
import argparse
from pathlib import Path
import random
import math
import json
from wolfsymb import symbol, sin, cos, exp, log, sqrt, I, rational, and_, lt, ge
from wolfsymb import viz


def figures():
    x = symbol("x")
    y = symbol("y")
    t = symbol("t")
    z = symbol("z")
    a = symbol("a")
    rng = random.Random(73)
    normal = [rng.gauss(0, 1) for _ in range(140)]
    cloud = [(rng.gauss(0, 1), rng.gauss(0, 0.7)) for _ in range(160)]
    params = {a: viz.slider(0.2, 3, value=1)}
    field = sin(a * x) * cos(y)
    groups = {
        "fields": [
            viz.density(
                field,
                x=(-3, 3),
                y=(-3, 3),
                parameters=params,
                title=r"\sin(ax)\cos(y)",
                resolution=48,
            ),
            viz.contour(
                x * x - y * y,
                x=(-2, 2),
                y=(-2, 2),
                levels=[-2, -1, 0, 1, 2],
                labels=True,
                title=r"x^2-y^2",
                resolution=48,
            ),
            viz.contourf(
                sin(x) * cos(y),
                x=(-3, 3),
                y=(-3, 3),
                title=r"\text{Filled contours}",
                resolution=48,
            ),
            viz.implicit(
                (x * x + y * y) ** 2 - 2 * (x * x - y * y),
                x=(-2, 2),
                y=(-1.5, 1.5),
                title=r"\text{Implicit lemniscate}",
                resolution=64,
            ),
            viz.region(
                and_(lt(x * x + y * y, 2), ge(y, x / 2)),
                x=(-2, 2),
                y=(-2, 2),
                title=r"\text{Boolean region}",
                resolution=48,
                hatch=True,
            ),
            viz.heatmap(
                [[1, 2, None, 4], [2, 4, 2, 1], [1, 2, 3, 1]],
                x=[0, 1, 2, 4, 5],
                y=[0, 1, 3, 4],
                title=r"\text{Irregular cell grid}",
            ),
            viz.tricontourf(
                [(0, 0, 0), (1, 0, 1), (1, 1, 2), (0, 1, 1), (0.4, 0.6, 0.2)],
                title=r"\text{Triangulated field}",
            ),
            viz.sparsity(
                [[1 if (i - j) % 4 == 0 else 0 for i in range(12)] for j in range(12)],
                title=r"\text{Matrix sparsity}",
            ),
        ],
        "curves": [
            viz.parametric(
                [cos(3 * t), sin(2 * t)],
                t=(t, 0, 2 * math.pi),
                color_by=t,
                orientation=True,
                title=r"\text{Lissajous path}",
                aspect="equal",
            ),
            viz.polar(
                1 + cos(5 * t),
                theta=(t, 0, 2 * math.pi),
                title=r"r=1+\cos(5\theta)",
                aspect="equal",
            ),
            viz.fill_between(
                sin(x), cos(x), x=(-4, 4), title=r"\text{Between two curves}"
            ),
            viz.errorbar(
                [(0, 1), (1, 2), (2, 1.5), (3, 2.5)],
                yerr=[0.2, 0.4, 0.3, 0.25],
                title=r"\text{Supplied uncertainty}",
            ),
            viz.band(
                [
                    (i / 10, math.sin(i / 10) - 0.25, math.sin(i / 10) + 0.25)
                    for i in range(61)
                ],
                title=r"\text{Confidence ribbon}",
            ),
            viz.list_line(
                [(1, 1), (2, 4), (4, 16), (8, 64)],
                xscale="log",
                yscale="log",
                title=r"\text{Logarithmic axes}",
            ),
            viz.stacked_area(
                [[1, 2, 3, 2, 1], [2, 1, 2, 1, 2]], title=r"\text{Stacked area}"
            ),
            viz.step([(0, 0), (1, 2), (2, 1), (3, 3)], title=r"\text{Discrete steps}"),
        ],
        "flows": [
            viz.vector(
                [-y, x],
                x=(-2, 2),
                y=(-2, 2),
                title=r"\dot x=-y,\quad\dot y=x",
                resolution=32,
                normalize=True,
            ),
            viz.stream(
                [-y, x],
                x=(-2, 2),
                y=(-2, 2),
                title=r"\text{Streamlines}",
                resolution=32,
                seeds=[(0.5, 0), (1, 0), (1.5, 0)],
                steps=160,
            ),
            viz.stream_density(
                [-y, x],
                x=(-2, 2),
                y=(-2, 2),
                title=r"\text{Speed and flow}",
                resolution=32,
                seeds=[(0.6, 0), (1.2, 0)],
                steps=160,
            ),
            viz.phase_portrait(
                [y, -x - rational(15, 100) * y],
                x=(-2, 2),
                y=(-2, 2),
                initial_conditions=[(1.5, 0), (-1, 1)],
                duration=16,
                steps=240,
                title=r"\text{Damped oscillator}",
                resolution=24,
            ),
            viz.lic(
                [-y, x],
                x=(-2, 2),
                y=(-2, 2),
                title=r"\text{Line integral convolution}",
                resolution=96,
            ),
            viz.vector_data(
                [-1, 0, 1],
                [-1, 0, 1],
                [[1, 1, 1]] * 3,
                [[-1, 0, 1]] * 3,
                title=r"\text{Sampled vector grid}",
                resolution=24,
            ),
        ],
        "complex": [
            viz.complex_plot(z, x=(-2, 2), y=(-2, 2), title=r"f(z)=z", resolution=64),
            viz.complex_plot(
                1 / z, x=(-2, 2), y=(-2, 2), title=r"f(z)=1/z", resolution=64
            ),
            viz.complex_plot(
                log(z), x=(-2, 2), y=(-2, 2), title=r"f(z)=\log z", resolution=64
            ),
            viz.complex_plot(
                sqrt(z), x=(-2, 2), y=(-2, 2), title=r"f(z)=\sqrt z", resolution=64
            ),
            viz.complex_contour(
                exp(z),
                x=(-2, 2),
                y=(-2, 2),
                component="abs",
                title=r"|e^z|",
                resolution=48,
            ),
            viz.complex_grid(z * z, x=(-1, 1), y=(-1, 1), title=r"z\mapsto z^2"),
            viz.complex_parametric(
                exp(I * t) * (1 + t / 10),
                t=(t, 0, 4 * math.pi),
                title=r"\text{Complex spiral}",
            ),
            viz.re_im(exp(I * x), x=(-4, 4), title=r"\Re e^{ix},\Im e^{ix}"),
        ],
        "statistics": [
            viz.histogram(
                normal,
                bins=14,
                normalization="density",
                title=r"\text{Density histogram}",
            ),
            viz.kde(normal, title=r"\text{Gaussian KDE}"),
            viz.ecdf(normal, title=r"\text{Empirical CDF}"),
            viz.box(
                {"A": normal[:70], "B": [v + 0.8 for v in normal[70:]]},
                title=r"\text{Tukey box plot}",
            ),
            viz.violin(
                {"A": normal[:70], "B": [v + 0.8 for v in normal[70:]]},
                title=r"\text{Violin}",
            ),
            viz.qq(normal, title=r"\text{Normal QQ}"),
            viz.histogram2d(cloud, bins=12, title=r"\text{Bivariate histogram}"),
            viz.hexbin(cloud, gridsize=10, title=r"\text{Hexagonal bins}"),
        ],
        "summaries": [
            viz.bar(
                [[2, 3, 1], [1, 2, 4]],
                labels=["A", "B", "C"],
                title=r"\text{Grouped bars}",
            ),
            viz.bar(
                [[2, 3, 1], [1, 2, 4]],
                labels=["A", "B", "C"],
                mode="normalized",
                title=r"\text{Normalized stack}",
            ),
            viz.pie({"A": 4, "B": 3, "C": 2}, donut=0.45, title=r"\text{Donut}"),
            viz.mosaic([[4, 2, 3], [2, 5, 1]], title=r"\text{Mosaic areas}"),
            viz.correlation(
                {
                    "A": normal[:40],
                    "B": [2 * v for v in normal[:40]],
                    "C": normal[40:80],
                },
                title=r"\text{Correlation}",
            ),
            viz.covariance_ellipse(cloud, sigma=2, title=r"\text{Covariance ellipse}"),
        ],
        "coordinates": [
            viz.ternary(
                [(1, 2, 3), (3, 1, 2), (2, 2, 1)], title=r"\text{Ternary simplex}"
            ),
            viz.radar(
                [[0.8, 0.3, 0.6, 0.9, 0.4], [0.5, 0.8, 0.4, 0.6, 0.7]],
                labels=["A", "B", "C", "D", "E"],
                ranges=[(0, 1)] * 5,
                title=r"\text{Radar}",
            ),
            viz.parallel(
                [[1, 4, 3], [2, 3, 1], [3, 2, 4], [4, 1, 2]],
                labels=["A", "B", "C"],
                title=r"\text{Parallel coordinates}",
            ),
            viz.smith(
                [complex(0.3 + 0.05 * i, math.sin(i / 8)) for i in range(60)],
                title=r"\text{Smith transform}",
            ),
            viz.time_series(
                [
                    ("2026-01-01", 2),
                    ("2026-01-10", 3),
                    ("2026-02-01", 1.5),
                    ("2026-03-01", 4),
                ],
                title=r"\text{Irregular dates}",
            ),
            viz.timeline(
                [
                    ("Plan", "2026-01-01", "2026-01-10"),
                    ("Build", "2026-01-08", "2026-02-01"),
                    ("Test", "2026-01-24", "2026-02-10"),
                ],
                title=r"\text{Event intervals}",
            ),
            viz.ohlc(
                [
                    ("2026-01-01", 2, 3, 1.5, 2.5),
                    ("2026-01-02", 2.5, 3.2, 2.1, 2.2),
                    ("2026-01-03", 2.2, 3, 2, 2.8),
                ],
                title=r"\text{Candlesticks}",
            ),
            viz.calendar_heatmap(
                {f"2026-01-{i:02d}": i % 7 for i in range(1, 32)},
                year=2026,
                title=r"\text{Calendar cells}",
            ),
        ],
        "relations": [
            viz.graph(
                ["A", "B", "C", "D"],
                [("A", "B"), ("A", "C"), ("B", "D"), ("C", "D")],
                directed=True,
                title=r"\text{Data graph}",
            ),
            viz.tree(
                [("root", "A"), ("root", "B"), ("A", "C"), ("A", "D")],
                title=r"\text{Rooted tree}",
            ),
            viz.dendrogram(
                [(0, 1, 0.4), (2, 3, 0.7), (4, 5, 1.2)], title=r"\text{Dendrogram}"
            ),
            viz.sankey(
                [("A", "C", 3), ("B", "C", 2), ("C", "D", 4), ("C", "E", 1)],
                title=r"\text{Conserved flow}",
            ),
            viz.chord(
                [[0, 2, 1], [2, 0, 3], [1, 3, 0]],
                labels=["A", "B", "C"],
                title=r"\text{Chord relation}",
            ),
            viz.choropleth(
                {
                    "type": "FeatureCollection",
                    "features": [
                        {
                            "type": "Feature",
                            "id": str(i),
                            "properties": {"name": str(i)},
                            "geometry": {
                                "type": "Polygon",
                                "coordinates": [
                                    [[i, 0], [i + 1, 0], [i + 1, 1], [i, 1], [i, 0]]
                                ],
                            },
                        }
                        for i in range(3)
                    ],
                },
                {"0": 1, "1": 2, "2": 4},
                title=r"\text{Supplied choropleth}",
            ),
        ],
    }
    return groups


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--output", type=Path, required=True)
    parser.add_argument("--images", type=Path)
    args = parser.parse_args()
    args.output.mkdir(parents=True, exist_ok=True)
    groups = figures()
    inventory = {}
    for name, items in groups.items():
        figure = viz.grid(
            items,
            columns=2,
            width=1200,
            legend="none",
            title=r"\text{" + name.title() + "}",
        )
        for ext in ("html", "json", "svg"):
            figure.save(args.output / f"{name}.{ext}")
        if args.images:
            args.images.mkdir(parents=True, exist_ok=True)
            figure.save(args.images / f"{name}.png")
        inventory[name] = {
            "panels": len(items),
            "spec_digest": figure.spec.digest,
            "diagnostics": figure.diagnostics(),
        }
        print(f"{name}: {len(items)} panels", flush=True)
    # A small standalone control/resampling fixture, independent of the gallery layout.
    x = symbol("x")
    y = symbol("y")
    a = symbol("a")
    expr = sin(a * x) * cos(y)
    f = viz.overlay(
        viz.density(
            expr,
            x=(-3, 3),
            y=(-3, 3),
            parameters={a: viz.slider(0.2, 3, value=1)},
            title=r"\sin(ax)\cos(y)",
            resolution=64,
        ),
        viz.contour(
            expr,
            x=(-3, 3),
            y=(-3, 3),
            parameters={a: viz.slider(0.2, 3, value=1)},
            levels=[-0.75, -0.25, 0.25, 0.75],
            color="#172236",
            show_colorbar=False,
        ),
    )
    for ext in ("html", "svg", "json"):
        f.save(args.output / f"interactive-field.{ext}")
    from wolfsymb import piecewise, le, floor

    core = viz.plot(
        piecewise([(floor(x), le(x, 0))], default=log(x)),
        x=(-2, 3),
        title=r"\text{Native core piecewise}",
        ylabel="f(x)",
    )
    for ext in ("html", "json", "svg"):
        core.save(args.output / ("native-piecewise." + ext))
    if args.images:
        core.save(args.images / "native-piecewise.png")
    (args.output / "inventory.json").write_text(json.dumps(inventory, indent=2))
    cards = "".join(
        f'<a href="{name}.html"><strong>{name.title()}</strong><span>{entry["panels"]} interactive panels</span></a>'
        for name, entry in inventory.items()
    )
    (args.output / "index.html").write_text(
        '<!doctype html><html lang="en"><meta charset="utf-8"><meta name="viewport" content="width=device-width"><title>WolfSymb · 2D gallery</title><style>body{font:16px system-ui;background:#f3f5f8;color:#172236;margin:40px auto;max-width:1000px;padding:20px}h1{font-size:32px}p{color:#62758b;line-height:1.6}.cards{display:grid;grid-template-columns:repeat(auto-fit,minmax(220px,1fr));gap:16px}a{color:inherit;text-decoration:none;background:white;padding:24px;border:1px solid #dce3ec;border-radius:10px}span{display:block;color:#62758b;margin-top:10px;font-size:14px}</style><h1>WolfSymb · 2D plotting</h1><p>Offline, interactive plots with vector math labels. Scroll or pinch to zoom, drag to pan, and use View for exact ranges. Analytic views resample locally. Click a plot or data point for source and numerical details.</p><p><a href="interactive-field.html">Open interactive density + contour example →</a></p><p><a href="native-piecewise.html">Native core piecewise and scalar helpers →</a></p><div class="cards">'
        + cards
        + "</div><p>Sampled float64 geometry. Dense fields and LIC are declared raster layers; contours and math labels remain vector. See the source documentation for algorithms and limits.</p></html>"
    )


if __name__ == "__main__":
    main()
