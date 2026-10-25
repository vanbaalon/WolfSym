"""Stage 4: portable local interaction, stable row identities and cancellable work."""

from __future__ import annotations
import argparse
import json
from pathlib import Path
from wolfsymb import symbols, sin, exp
from wolfsymb import viz


def figures():
    x, y, a, b, k = symbols("x y a b k")
    controls = {
        a: viz.slider(-2, 2, value=0.5, step=0.05),
        b: viz.slider(-2, 2, value=0, step=0.05),
        k: viz.selector(
            [0.5, 1, 2, 4], labels=["Broad", "Normal", "Narrow", "Sharp"], value=1
        ),
    }
    moving = viz.density(
        exp(-k * ((x - a) ** 2 + (y - b) ** 2)),
        x=(-3, 3),
        y=(-3, 3),
        parameters=controls,
        title=r"e^{-k((x-a)^2+(y-b)^2)}",
        resolution=48,
        width=840,
        height=580,
    ).interact(
        locators=[viz.locator(a, b, name="Gaussian centre")],
        probes=[viz.probe(0, 0, name="Origin")],
        animation=viz.animate(a, seconds=5, loop=False),
    )
    curve = viz.explore(
        sin(k * x),
        x=(-6, 6),
        parameters={
            k: viz.selector(
                [0.5, 1, 2, 4], labels=["Half", "One", "Two", "Four"], value=1
            )
        },
        title=r"\sin(kx)",
        width=840,
        height=500,
        yrange=(-1.5, 1.5),
    ).interact(
        probes=[viz.probe(1, 0, name="At x=1")], animation=viz.animate(k, seconds=4)
    )
    rows = [
        (-2, -1),
        (-1.5, 0.2),
        (-1, 1.2),
        (-0.5, -0.8),
        (0, 0.5),
        (0.5, 1.6),
        (1, -0.5),
        (1.5, 0.8),
        (2, -1.4),
    ]
    ids = [f"row:{i}" for i in range(len(rows))]
    left = viz.list_plot(
        rows,
        ids=ids,
        title=r"\text{Original coordinates}",
        xrange=(-2.5, 2.5),
        yrange=(-2, 2),
    ).interact(selection_group="observations")
    right = viz.list_plot(
        [(y, x * x - 1) for x, y in rows],
        ids=ids,
        title=r"\text{Same rows, transformed}",
        xrange=(-2, 2),
        yrange=(-1.5, 3.5),
    ).interact(selection_group="observations")
    linked = viz.grid(
        [left, right],
        names=["Original", "Transformed"],
        width=1200,
        height=530,
        legend="none",
    )
    stress = viz.density(
        sin(k * x * x) * sin(y * y),
        x=(-5, 5),
        y=(-5, 5),
        parameters={k: viz.slider(0.2, 8, value=1)},
        resolution=96,
        title=r"\sin(kx^2)\sin(y^2)",
        width=840,
        height=560,
    ).interact(
        probes=[viz.probe(1, 1, name="Sample")], animation=viz.animate(k, seconds=6)
    )
    return {
        "locator": moving,
        "selector-animation": curve,
        "linked-selection": linked,
        "worker-stress": stress,
    }


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--output", type=Path, default=Path("graphics-interaction-gallery"))
    p.add_argument("--images", type=Path)
    args = p.parse_args()
    args.output.mkdir(parents=True, exist_ok=True)
    descriptions = {
        "locator": "Drag the green centre handle. The density follows two bounded parameters. Open Interact for playback and probe values.",
        "selector-animation": "Select a frequency, play or scrub its sweep, then Undo or Replay. Everything runs locally.",
        "linked-selection": "Open Interact → Select data. Drag a box or click a point; matching row IDs highlight in both panels. Shift adds to the selection.",
        "worker-stress": "Move k rapidly, zoom, or pan. Superseded work is cancelled. Sampling & source reports worker and cache counters.",
    }
    cards = []
    for name, f in figures().items():
        f.save(args.output / f"{name}.html")
        f.save(args.output / f"{name}.json")
        f.save(args.output / f"{name}.svg")
        if args.images:
            args.images.mkdir(parents=True, exist_ok=True)
            f.save(args.images / f"stage4-{name}.png")
        cards.append(
            f'<a class="card" href="{name}.html"><img src="{name}.svg" alt="{name}"><h2>{name.replace("-", " ").title()}</h2><p>{descriptions[name]}</p></a>'
        )
    (args.output / "index.html").write_text(
        '<!doctype html><html lang="en"><meta charset="utf-8"><meta name="viewport" content="width=device-width,initial-scale=1"><title>WolfViz · Local interaction</title><style>body{max-width:1160px;margin:48px auto;padding:0 24px;background:#f5f7fb;color:#172236;font:16px system-ui}h1{font-size:32px;margin-bottom:8px}.intro{color:#62758b;margin-bottom:32px}.grid{display:grid;grid-template-columns:repeat(auto-fit,minmax(340px,1fr));gap:22px}.card{color:inherit;text-decoration:none;background:white;border:1px solid #dde4ef;border-radius:12px;padding:18px}.card:hover{border-color:#3067c9}.card img{width:100%;height:260px;object-fit:contain}.card h2{font-size:18px}.card p{font-size:14px;color:#536881;line-height:1.6}</style><h1>Local interaction</h1><p class="intro">Stage 4 · Select, probe, drag, animate and replay. Offline, without a kernel.</p><div class="grid">'
        + "".join(cards)
        + "</div></html>",
        encoding="utf8",
    )
    print(
        json.dumps(
            {"gallery": str(args.output / "index.html"), "examples": list(descriptions)}
        )
    )


if __name__ == "__main__":
    main()
