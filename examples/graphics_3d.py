"""Stage 5 offline 3D gallery: native formulas, meshes, primitives and mixed figures."""

from __future__ import annotations
import argparse
import json
import math
from pathlib import Path
from wolfsymb import symbols, sin, cos, rational
from wolfsymb import viz


def figures():
    x, y, t, u, v, a = symbols("x y t u v a")
    control = {a: viz.slider(0.25, 2.5, value=1)}
    wave = (
        viz.surface(
            sin(a * x) * cos(y),
            x=(-3, 3),
            y=(-3, 3),
            parameters=control,
            resolution=40,
            title=r"z=\sin(ax)\cos(y)",
            color="#326bc4",
            height=570,
        )
        .with_primitives(
            viz.text3d(
                r"\sin(ax)\cos(y)", (1.9, 1.9, 1.05), color="#b94d31", occlude=False
            )
        )
        .interact(animation=viz.animate(a, seconds=6))
    )
    torus = viz.parametric_surface(
        [
            (2 + rational(3, 5) * cos(v)) * cos(u),
            (2 + rational(3, 5) * cos(v)) * sin(u),
            rational(3, 5) * sin(v),
        ],
        u=(u, 0, 2 * math.pi),
        v=(v, 0, 2 * math.pi),
        resolution=40,
        title=r"\text{Parametric torus}",
        label=r"(2+.6\cos v)(\cos u,\sin u),\ .6\sin v",
        color="#168574",
        height=570,
    )
    helix = viz.parametric3d(
        [cos(t), sin(t), t / 4],
        t=(t, 0, 4 * math.pi),
        resolution=400,
        title=r"\boldsymbol{r}(t)=(\cos t,\sin t,t/4)",
        label=r"(\cos t,\sin t,t/4)",
        color="#b94d31",
        height=570,
    ).with_primitives(
        viz.arrow3d((0, 0, 0), (0, 0, 3.2), color="#71839e"),
        viz.text3d(r"t=4\pi", (1, 0, math.pi), color="#b94d31", occlude=False),
    )
    primitive_nodes = [
        viz.sphere(
            (-1.4, 0, 0.15),
            0.65,
            color="#168574",
            name="Sphere",
            label=r"\text{sphere}",
        ),
        viz.cuboid(
            (-0.4, -0.55, -0.5),
            (0.6, 0.45, 0.5),
            color="#326bc4",
            name="Cuboid",
            label=r"\text{cuboid}",
        ),
        viz.cylinder(
            (1.3, 0, -0.55), (1.3, 0, 0.55), 0.35, color="#8354ac", name="Cylinder"
        ),
        viz.cone(
            (-0.9, 1.6, -0.6), (-0.9, 1.6, 0.7), 0.45, color="#bd7b19", name="Cone"
        ),
        viz.polygon3d(
            [
                (0, 1.2, -0.5),
                (1.2, 1.2, -0.5),
                (1.35, 2, -0.5),
                (0.5, 2.4, -0.5),
                (-0.2, 1.8, -0.5),
            ],
            color="#bf4f70",
            name="Planar polygon",
        ),
        viz.line3d(
            [(-2, -1.5, -0.7), (-1, -1.5, 0.5), (0, -1.5, -0.7), (1, -1.5, 0.5)],
            color="#b94d31",
            name="Polyline",
        ),
        viz.arrow3d((1.8, 1.5, -0.5), (1.8, 1.5, 1), color="#168574", name="Arrow"),
        viz.point3d((-1.5, 1.5, 0.9), color="#b94d31", size=6, name="Point"),
        viz.text3d(r"\alpha^2+\beta^2", (-1.4, 0, 0.9), occlude=False, color="#168574"),
    ]
    primitives = viz.graphics3d(
        primitive_nodes, title=r"\text{3D graphics primitives}", height=620
    )
    vertices = [
        (0, 0, 1.25),
        (-1, -1, 0),
        (1, -1, 0),
        (1, 1, 0),
        (-1, 1, 0),
        (0, 0, -0.8),
    ]
    faces = [
        (0, 1, 2),
        (0, 2, 3),
        (0, 3, 4),
        (0, 4, 1),
        (5, 2, 1),
        (5, 3, 2),
        (5, 4, 3),
        (5, 1, 4),
    ]
    mesh = viz.mesh(
        vertices,
        faces,
        ids=[f"face:{i}" for i in range(8)],
        title=r"\text{Supplied indexed mesh}",
        label=r"\text{eight identified faces}",
        color="#8354ac",
        height=570,
    ).with_primitives(viz.text3d(r"v_0", (0, 0, 1.25), color="#8354ac", occlude=False))
    cloud = viz.list_plot3d(
        [
            (
                math.cos(i * 0.47) * (1 + 0.04 * i),
                math.sin(i * 0.47) * (1 + 0.04 * i),
                i * 0.06,
            )
            for i in range(60)
        ],
        title=r"\text{Supplied 3D points}",
        height=570,
    )
    section = viz.plot(
        sin(a * x),
        x=(-3, 3),
        parameters=control,
        title=r"\text{Slice at }y=0",
        height=500,
    )
    mixed = viz.grid(
        [wave, section],
        names=["3D surface", "2D cross-section"],
        width=1200,
        height=640,
        legend="shared",
    )
    combined = viz.overlay(
        viz.surface(
            rational(7, 20) * (x * x - y * y),
            x=(-2, 2),
            y=(-2, 2),
            resolution=24,
            color="#326bc4",
            label=r".35(x^2-y^2)",
        ),
        viz.parametric3d(
            [
                rational(8, 5) * cos(t),
                rational(8, 5) * sin(t),
                rational(112, 125) * cos(2 * t),
            ],
            t=(t, 0, 2 * math.pi),
            color="#c44315",
            line_width=4,
            label=r"\text{curve on the saddle}",
        ),
        title=r"\text{A surface and a 3D curve}",
        height=570,
    )
    gaps = viz.surface(
        1 / (x - y),
        x=(-2, 2),
        y=(-2, 2),
        zrange=(-4, 4),
        resolution=48,
        title=r"z=\frac{1}{x-y}",
        label=r"\text{guarded pole; sampled gaps}",
        color="#4e7c91",
        height=570,
    )
    return {
        "surface": wave,
        "parametric-surface": torus,
        "parametric-curve": helix,
        "primitives": primitives,
        "indexed-mesh": mesh,
        "point-cloud": cloud,
        "mixed-document": mixed,
        "overlay": combined,
        "guarded-surface": gaps,
    }


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--output", type=Path, default=Path("graphics-3d-gallery"))
    p.add_argument("--images", type=Path)
    args = p.parse_args()
    args.output.mkdir(parents=True, exist_ok=True)
    cards = []
    for name, f in figures().items():
        f.save(args.output / f"{name}.html")
        f.save(args.output / f"{name}.json")
        f.save(args.output / f"{name}.svg")
        if args.images and name in (
            "surface",
            "parametric-surface",
            "primitives",
            "indexed-mesh",
            "mixed-document",
            "guarded-surface",
        ):
            args.images.mkdir(parents=True, exist_ok=True)
            f.save(args.images / f"stage5-{name}.png")
        cards.append(
            f'<a class="card" href="{name}.html"><img src="{name}.svg" alt="{name}"><h2>{name.replace("-", " ").title()}</h2></a>'
        )
    (args.output / "index.html").write_text(
        '<!doctype html><html lang="en"><meta charset="utf-8"><meta name="viewport" content="width=device-width,initial-scale=1"><title>WolfViz · Core 3D</title><style>body{max-width:1200px;margin:48px auto;padding:0 24px;background:#f5f7fb;color:#172236;font:16px system-ui}h1{font-size:32px;margin-bottom:8px}.intro{color:#62758b;line-height:1.6;margin-bottom:32px}.grid{display:grid;grid-template-columns:repeat(auto-fit,minmax(310px,1fr));gap:20px}.card{color:inherit;text-decoration:none;background:white;border:1px solid #dde4ef;border-radius:12px;padding:14px}.card:hover{border-color:#3067c9}.card img{width:100%;height:245px;object-fit:contain}.card h2{font-size:17px}</style><h1>Core 3D graphics</h1><p class="intro">Stage 5 · Orbit, zoom, pan and pick. Switch projection or edit x, y and z ranges in View.<br>Offline Three.js and vector mathematics. Export projected-vector SVG or a raster SVG of the GPU view.</p><div class="grid">'
        + "".join(cards)
        + "</div></html>",
        encoding="utf8",
    )
    print(
        json.dumps(
            {"gallery": str(args.output / "index.html"), "examples": list(figures())}
        )
    )


if __name__ == "__main__":
    main()
