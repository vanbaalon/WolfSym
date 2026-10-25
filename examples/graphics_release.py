"""Stages 9–10: scaled data, core numeric services and portable publication."""

from __future__ import annotations

import argparse
import html
import json
import math
import random
import shutil
import subprocess
from pathlib import Path

from wolfsymb import besselJ, sin, symbols, viz


def figures():
    x, y = symbols("x y")
    count = 180000
    line = viz.large_list_plot(
        (
            (
                i / 1800,
                math.sin(i / 1800) * math.cos(i / 3100) + (0.85 if i == 90137 else 0),
            )
            for i in range(count)
        ),
        mode="line",
        label=r"\sin x\cos(0.58x)",
        title=r"\text{180,000 samples; zoom reveals original rows}",
        width=1100,
        height=650,
    )
    rng = random.Random(17)
    scatter = viz.large_list_plot(
        (
            (rng.gauss((i % 3 - 1) * 1.4, 0.45), rng.gauss((i % 2 - 0.5) * 1.6, 0.5))
            for i in range(120000)
        ),
        title=r"\text{120,000 observations; counted bins at overview}",
        width=1100,
        height=650,
    )
    n = 512
    heatmap = viz.large_heatmap(
        [
            [
                math.sin(i / 18) * math.cos(j / 24)
                + 1.8 * math.exp(-((i - 330) ** 2 + (j - 160) ** 2) / 2500)
                for i in range(n)
            ]
            for j in range(n)
        ],
        x=(-4, 4),
        y=(-4, 4),
        title=r"\text{512}\times\text{512 cells; viewport tile means}",
        width=1100,
        height=650,
    )
    special = viz.sample_plot(
        besselJ(0, x),
        (x, 0, 30),
        samples=385,
        digits=35,
        title=r"J_0(x)\quad\text{prepared by core Arb}",
        width=1100,
        height=650,
    )
    enclosure = viz.enclosure_plot(
        sin(x),
        (x, 0, 2 * math.pi),
        cells=32,
        prec=96,
        title=r"\text{Core interval bounds for }\sin x",
        width=1100,
        height=650,
    )
    enclosure = enclosure.with_primitives(
        viz.line(
            [(i * math.pi / 128, math.sin(i * math.pi / 128)) for i in range(257)],
            stroke="#3067c9",
            width=2,
        )
    )
    pole = viz.enclosure_plot(
        1 / x,
        (x, -2, 2),
        cells=32,
        prec=96,
        title=r"1/x\quad\text{boxes meeting the pole remain unknown}",
        width=1100,
        height=650,
    )
    wasm = viz.with_numeric_backend(
        viz.density(
            (x * x - 1) ** 2 + (y * y - 1) ** 2,
            x=(x, -2, 2),
            y=(y, -2, 2),
            resolution=96,
            title=r"(x^2-1)^2+(y^2-1)^2\quad\text{optional WASM arithmetic}",
            width=1100,
            height=650,
        )
    )
    curve = viz.plot(
        [sin(x), sin(2 * x) / 2],
        variable=x,
        domain=(-math.pi, math.pi),
        title=r"\text{Vector mathematics}",
        width=640,
        height=440,
    )
    surface = viz.surface(
        sin(x) * sin(y),
        x=(x, -3, 3),
        y=(y, -3, 3),
        title=r"\text{Core expression surface}",
        width=640,
        height=440,
        resolution=20,
    )
    publication = viz.grid(
        [[curve, surface]],
        title=r"\text{One portable document; independent 2D and 3D views}",
    )
    return {
        "large-line": line,
        "large-scatter": scatter,
        "large-heatmap": heatmap,
        "core-special": special,
        "enclosures": enclosure,
        "pole-enclosures": pole,
        "wasm": wasm,
        "publication": publication,
        "notebook": curve,
    }


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--output", type=Path, default=Path("graphics-release"))
    p.add_argument("--images", type=Path)
    p.add_argument("--vector-previews", action="store_true")
    args = p.parse_args()
    args.output.mkdir(parents=True, exist_ok=True)
    scenes = figures()
    for name, f in scenes.items():
        for ext in ("html", "json", "svg"):
            f.save(args.output / f"{name}.{ext}")
    scenes["notebook"].publish(args.output / "publication-bundle", width_mm=85)
    (args.output / "notebook-mime.json").write_text(
        json.dumps(scenes["notebook"].mimebundle(static=True))
    )
    if not args.vector_previews:
        subprocess.run(
            [
                "node",
                str(
                    Path(__file__).resolve().parents[1] / "graphics/capture-gallery.mjs"
                ),
                str(args.output.resolve()),
                *scenes,
            ],
            check=True,
        )
    if args.images:
        if args.vector_previews:
            p.error("--images requires browser captures")
        args.images.mkdir(parents=True, exist_ok=True)
        for e in json.loads((args.output / "thumbnails/manifest.json").read_text())[
            "entries"
        ]:
            target = args.images / f"stage9-10-{e['name']}.png"
            shutil.copy2(args.output / e["file"], target)
            target.with_suffix(".png.manifest.json").write_text(
                json.dumps(
                    {**e, "file": target.name, "renderer": "offline-browser"}, indent=2
                )
                + "\n"
            )
    notes = {
        "large-line": "Pixel extrema preserve narrow spikes; zoom for source rows.",
        "large-scatter": "Counts and ranges describe aggregate bins; no individual identity is invented.",
        "large-heatmap": "Visible tiles use cell means, retaining exact source counts and ranges.",
        "core-special": "Core evaluate_batch supplies point balls; the browser retains fixed samples.",
        "enclosures": "Core evaluate_box supplies certified real bounds on fixed input boxes.",
        "pole-enclosures": "Unknown cells near a singularity stay explicit.",
        "wasm": "Local real arithmetic module with interpreter fallback and actual-backend diagnostics.",
        "publication": "The same spec composes 2D and 3D for notebooks, web and paper.",
        "notebook": "Sandboxed notebook HTML, declarative MIME, and vector fallback.",
    }
    cards = "".join(
        f'<a href="{name}.html"><img src="{name + ".svg" if args.vector_previews else "thumbnails/" + name + ".png"}" alt="{html.escape(notes[name])}"><h2>{name.replace("-", " ").title()}</h2><p>{html.escape(notes[name])}</p></a>'
        for name in scenes
    )
    (args.output / "index.html").write_text(
        '<!doctype html><html lang="en"><meta charset="utf-8"><meta name="viewport" content="width=device-width,initial-scale=1"><title>WolfViz · Scale and release</title><style>body{max-width:1200px;margin:48px auto;padding:0 24px;background:#f5f7fb;color:#172236;font:16px system-ui}p{line-height:1.6;color:#62758b}.cards{display:grid;grid-template-columns:repeat(auto-fit,minmax(320px,1fr));gap:20px}.cards a{background:white;color:inherit;text-decoration:none;border:1px solid #dde4ef;border-radius:12px;padding:14px}img{width:100%;height:240px;object-fit:contain}h2{font-size:17px}</style><h1>Scale, core services and release</h1><p>Stages 9–10 · Scroll to zoom; View edits precise ranges. Controls stay compact.<br>Prepared core records retain their scope; the viewer stays offline and kernel-free.</p><p><a href="publication-bundle/index.html">85 mm publication bundle</a> · <a href="docs/visualization-release.md">Documentation and script examples</a></p><div class="cards">'
        + cards
        + "</div></html>",
        encoding="utf8",
    )
    print(
        json.dumps(
            {"gallery": str(args.output / "index.html"), "examples": list(scenes)}
        )
    )


if __name__ == "__main__":
    main()
