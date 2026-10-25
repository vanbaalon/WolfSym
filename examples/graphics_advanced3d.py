"""Stage 6 offline 3D gallery with thumbnails captured from the live GPU renderer."""

from __future__ import annotations

import argparse
import json
import math
import shutil
import subprocess
from pathlib import Path

from wolfsymb import cos, exp, rational, sin, symbols, viz


def figures():
    x, y, z, u, v, a = symbols("x y z u v a")
    scalar = viz.colorbar(
        -2, 2, label=r"f(x,y,z)", colors=("#264b96", "#37b8b1", "#f5d06a")
    )
    density = viz.colorbar(
        0, 1, label=r"\rho", colors=("#264b96", "#299bb2", "#f4d35e", "#c94332")
    )
    torus = viz.parametric_surface(
        [
            (2 + rational(3, 5) * cos(v)) * cos(u),
            (2 + rational(3, 5) * cos(v)) * sin(u),
            rational(3, 5) * sin(v),
        ],
        u=(u, 0, 2 * math.pi),
        v=(v, 0, 2 * math.pi),
        resolution=32,
        color="#168574",
        title=r"\text{Oblique clipping and mesh section}",
        height=650,
        clipping=[viz.clip_plane((1, 1, rational(1, 4)), 0)],
    )
    saddle = viz.surface(
        (x * x - y * y) / 3,
        x=(-2, 2),
        y=(-2, 2),
        resolution=28,
        title=r"\text{Move the section plane}",
        height=650,
        clipping=[viz.clip_plane((1, 0, 0), 0.4, clip=False)],
    )
    sphere = viz.implicit_plot3d(
        x * x + y * y + z * z - a,
        x=(-1.6, 1.6),
        y=(-1.6, 1.6),
        z=(-1.6, 1.6),
        resolution=20,
        color="#326bc4",
        color_scale=viz.colorbar(-1, 1, label=r"\ell"),
        parameters={a: viz.slider(0.3, 2, value=1)},
        title=r"x^2+y^2+z^2-a=\ell",
        name="Sphere",
        height=650,
    )
    implicit_torus = viz.implicit_plot3d(
        (x * x + y * y + z * z + 3) ** 2 - 16 * (x * x + y * y),
        x=(-3.2, 3.2),
        y=(-3.2, 3.2),
        z=(-1.5, 1.5),
        resolution=22,
        color="#168574",
        color_scale=viz.colorbar(-5, 5, label=r"\ell"),
        title=r"(x^2+y^2+z^2+3)^2-16(x^2+y^2)=\ell",
        height=650,
        name="Torus",
    )
    expression = sin(x) * cos(y) + z / 2
    oblique = viz.slice_plot(
        expression,
        x=(-2, 2),
        y=(-2, 2),
        z=(-2, 2),
        plane=viz.clip_plane((1, 1, 1), 0, clip=False),
        resolution=28,
        color_scale=scalar,
        title=r"\text{Scalar field on an oblique plane}",
        name="Scalar",
        height=650,
    )
    vectors = viz.vector_plot3d(
        [-y, x, z / 3],
        x=(-1.5, 1.5),
        y=(-1.5, 1.5),
        z=(-1.5, 1.5),
        resolution=5,
        color_scale=viz.colorbar(
            0,
            2.3,
            label=r"\|\boldsymbol{v}\|",
            colors=("#264b96", "#37b8b1", "#f5d06a"),
        ),
        title=r"\boldsymbol{v}=(-y,x,z/3)",
        height=650,
        name="Vortex",
    )
    streams = viz.stream_plot3d(
        [-y, x, rational(1, 4)],
        x=(-1.7, 1.7),
        y=(-1.7, 1.7),
        z=(-1, 2),
        seeds=[(0.5, 0, -1), (0.9, 0, -1), (1.3, 0, -1), (0, 1.1, -1)],
        step_size=0.04,
        steps=256,
        color_scale=viz.colorbar(0, 1.6, label=r"\|\boldsymbol{v}(\mathrm{seed})\|"),
        line_width=3,
        title=r"\text{Helical streamlines; fixed RK4}",
        height=650,
        name="Flow",
    )
    rho = (
        exp(-((x - rational(1, 2)) ** 2 + y * y + z * z) * 2)
        + exp(-((x + rational(3, 4)) ** 2 + (y - rational(1, 2)) ** 2 + z * z) * 3) / 2
    )
    volume = viz.volume_plot(
        rho,
        x=(-2, 2),
        y=(-2, 2),
        z=(-2, 2),
        resolution=22,
        color_scale=density,
        title=r"\rho:\ \text{maximum-intensity projection}",
        name="Density",
        height=650,
    )
    threshold = viz.volume_plot(
        rho,
        x=(-2, 2),
        y=(-2, 2),
        z=(-2, 2),
        resolution=22,
        color_scale=density,
        mode="iso",
        level=0.35,
        title=r"\rho:\ \text{ray-marched threshold surface}",
        name="Density",
        height=650,
        clipping=[viz.clip_plane((1, 0, 0), -0.2, section=False)],
    )
    size = 17
    values = [
        [
            [
                math.exp(
                    -(
                        (i / (size - 1) * 4 - 2) ** 2
                        + (j / (size - 1) * 4 - 2) ** 2
                        + (k / (size - 1) * 4 - 2) ** 2
                    )
                )
                for i in range(size)
            ]
            for j in range(size)
        ]
        for k in range(size)
    ]
    supplied = viz.list_volume_plot(
        values,
        x=(-2, 2),
        y=(-2, 2),
        z=(-2, 2),
        color_scale=density,
        resolution=18,
        title=r"\text{Supplied scalar volume: }[z][y][x]",
        name="Dataset",
        height=650,
    )
    masked = [
        [
            [
                None if 6 < i < 10 and 6 < j < 10 else value
                for i, value in enumerate(row)
            ]
            for j, row in enumerate(layer)
        ]
        for layer in values
    ]
    masked_slice = viz.list_slice_plot(
        masked,
        x=(-2, 2),
        y=(-2, 2),
        z=(-2, 2),
        color_scale=density,
        resolution=32,
        title=r"\text{Trilinear slice with a missing-data mask}",
        name="Masked grid",
        height=650,
    )
    shared = viz.grid(
        [
            viz.slice_plot(
                expression,
                plane=viz.clip_plane((1, 0, 0), 0, clip=False),
                color_scale=scalar,
                show_colorbar=False,
                title=r"x=0",
                name="X slice",
                resolution=24,
            ),
            viz.slice_plot(
                expression,
                plane=viz.clip_plane((0, 0, 1), 0, clip=False),
                color_scale=scalar,
                show_colorbar=False,
                title=r"z=0",
                name="Z slice",
                resolution=24,
            ),
        ],
        colorbars=[scalar],
        names=["X slice", "Z slice"],
        width=1200,
        height=650,
        title=r"\text{Shared scalar color scale}",
    )
    comparison = viz.grid(
        [
            viz.volume_plot(
                rho,
                x=(-2, 2),
                y=(-2, 2),
                z=(-2, 2),
                resolution=20,
                color_scale=density,
                show_colorbar=False,
                title=r"\text{GPU projection}",
                name="Density",
            ),
            viz.slice_plot(
                rho,
                x=(-2, 2),
                y=(-2, 2),
                z=(-2, 2),
                resolution=28,
                color_scale=density,
                show_colorbar=False,
                title=r"z=0",
                name="Density slice",
            ),
        ],
        colorbars=[density],
        names=["Volume", "Density slice"],
        width=1200,
        height=680,
        title=r"\text{Volume and scalar slice}",
    )
    return {
        "volume-comparison": comparison,
        "clipping": torus,
        "mesh-section": saddle,
        "implicit-sphere": sphere,
        "implicit-torus": implicit_torus,
        "oblique-slice": oblique,
        "vector-field": vectors,
        "streamlines": streams,
        "volume-mip": volume,
        "volume-iso": threshold,
        "supplied-volume": supplied,
        "masked-slice": masked_slice,
        "shared-scales": shared,
    }


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--output", type=Path, default=Path("advanced-3d-gallery"))
    p.add_argument("--images", type=Path)
    p.add_argument(
        "--vector-previews",
        action="store_true",
        help="Use labeled approximate SVG previews instead of browser captures",
    )
    args = p.parse_args()
    args.output.mkdir(parents=True, exist_ok=True)
    scenes = figures()
    captures = {}
    image_names = (
        "clipping",
        "implicit-sphere",
        "implicit-torus",
        "oblique-slice",
        "vector-field",
        "streamlines",
        "masked-slice",
        "shared-scales",
    )
    for name, f in scenes.items():
        for extension in ("html", "json", "svg"):
            f.save(args.output / f"{name}.{extension}")
    if not args.vector_previews:
        script = Path(__file__).resolve().parents[1] / "graphics/capture-gallery.mjs"
        node = shutil.which("node")
        if not node or not script.is_file():
            p.error(
                "GPU thumbnails need the repository graphics toolchain; "
                "use --vector-previews for explicitly labeled SVG approximations"
            )
        try:
            subprocess.run(
                [node, str(script), str(args.output.resolve()), *scenes],
                check=True,
                capture_output=True,
                text=True,
            )
        except subprocess.CalledProcessError as error:
            p.error(
                "GPU thumbnail capture failed. Install graphics dependencies and "
                "Chromium (npm ci; npx playwright install chromium), or use "
                "--vector-previews.\n" + error.stderr
            )
        captures = {
            entry["name"]: entry
            for entry in json.loads(
                (args.output / "thumbnails/manifest.json").read_text()
            )["entries"]
        }
    if args.images:
        args.images.mkdir(parents=True, exist_ok=True)
        for name in image_names:
            destination = args.images / f"stage6-{name}.png"
            if args.vector_previews:
                scenes[name].save(destination)
            else:
                shutil.copy2(args.output / "thumbnails" / f"{name}.png", destination)
                destination.with_suffix(".png.manifest.json").write_text(
                    json.dumps(
                        {
                            **captures[name],
                            "file": destination.name,
                            "renderer": "offline-browser",
                            "representation": "webgl2-raster",
                        },
                        indent=2,
                    )
                    + "\n"
                )
    cards = []
    for name in scenes:
        preview = f"{name}.svg" if args.vector_previews else f"thumbnails/{name}.png"
        badge = (
            "<small>Approximate vector preview</small>" if args.vector_previews else ""
        )
        cards.append(
            f'<a href="{name}.html"><img src="{preview}" alt="{name}">'
            f"<h2>{name.replace('-', ' ').title()}</h2>{badge}</a>"
        )
    preview_note = (
        "Cards are approximate vector previews; volumes show orthogonal slices. "
        "Open a plot for its GPU view."
        if args.vector_previews
        else "Thumbnails show the actual initial GPU views, including lighting and volumes."
    )
    (args.output / "index.html").write_text(
        '<!doctype html><html lang="en"><meta charset="utf-8"><meta name="viewport" content="width=device-width,initial-scale=1"><title>WolfViz · Advanced 3D</title><style>body{max-width:1200px;margin:48px auto;padding:0 24px;background:#f5f7fb;color:#172236;font:16px system-ui}h1{font-size:32px}p{line-height:1.6;color:#62758b}.cards{display:grid;grid-template-columns:repeat(auto-fit,minmax(310px,1fr));gap:20px}a{background:white;color:inherit;text-decoration:none;border:1px solid #dde4ef;border-radius:12px;padding:14px}img{width:100%;height:245px;object-fit:contain}h2{font-size:17px}</style><h1>Advanced 3D</h1><p>Stage 6 · Clipping, sections, implicit surfaces, scalar slices, vector fields, streamlines and volumes.<br>View → Fields &amp; sections exposes local controls. '
        + preview_note
        + '</p><div class="cards">'
        + "".join(cards)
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
