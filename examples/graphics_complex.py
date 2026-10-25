"""Stage 7: offline cuts, continuation paths, zero/pole estimates and core-seeded GPLs."""

from __future__ import annotations

import argparse
import json
import math
import shutil
import subprocess
from pathlib import Path

from wolfsymb import I, log, rational, symbols, viz


def circle(center=0, radius=1.2, turns=1, points=24):
    return [
        center
        + radius
        * complex(
            math.cos(2 * math.pi * turns * i / points),
            math.sin(2 * math.pi * turns * i / points),
        )
        for i in range(points)
    ]


def figures():
    z, a = symbols("z a")
    base = 0.4 + 0.2j
    loop = [
        base,
        *[
            1
            + 0.65
            * complex(
                math.cos(math.pi / 2 + 2 * math.pi * i / 24),
                math.sin(math.pi / 2 + 2 * math.pi * i / 24),
            )
            for i in range(25)
        ],
        base,
    ]
    hpl = viz.hpl_continuation([0, 1], base=base)
    gpl = viz.gpl_continuation([1 + 0.4j, -0.6], base=base)
    rational_function = (
        (z - rational(71, 100) - I * rational(19, 100))
        * (z + rational(113, 100) - I * rational(43, 100))
        / (z - rational(23, 100) + I * rational(61, 100)) ** 2
    )
    scenes = {
        "log": viz.complex_lab(
            log(z), path=circle(turns=2), title=r"\log z\quad\text{two turns}"
        ),
        "sqrt": viz.complex_lab(
            z ** rational(1, 2), path=circle(), title=r"\sqrt{z}\quad\text{one turn}"
        ),
        "nested": viz.complex_lab(
            log(z ** rational(1, 2)), path=circle(), title=r"\log\sqrt z"
        ),
        "two-cuts": viz.complex_lab(
            log(z - a) - log(z + a),
            parameters={a: viz.slider(0.5, 1.5, value=1)},
            path=circle(radius=1.8),
            title=r"\log(z-a)-\log(z+a)",
        ),
        "zeros-poles": viz.complex_lab(
            rational_function,
            path=circle(radius=1.6),
            title=r"\text{Zeros and poles: numerical estimates}",
        ),
        "hpl": viz.complex_lab(
            hpl, path=loop, closed=False, title=r"H(0,1;z)=\operatorname{Li}_2(z)"
        ),
        "gpl": viz.complex_lab(gpl, path=loop, closed=False, title=r"G(1+0.4i,-0.6;z)"),
    }

    scenes["riemann-log"] = viz.complex_lab(
        log(z),
        path=circle(turns=2),
        riemann=True,
        title=r"\log z\quad\text{Riemann sheets}",
    )
    scenes["riemann-sqrt"] = viz.complex_lab(
        z ** rational(1, 2),
        path=circle(),
        riemann=True,
        title=r"\sqrt z\quad\text{connected sheets}",
    )
    scenes["riemann-two-cuts"] = viz.complex_lab(
        log(z - a) - log(z + a),
        parameters={a: viz.slider(0.5, 1.5, value=1)},
        path=circle(radius=1.8),
        riemann=True,
        title=r"\log(z-a)-\log(z+a)",
    )
    scenes["riemann-hpl"] = viz.complex_lab(
        hpl,
        path=loop,
        closed=False,
        riemann=True,
        title=r"\operatorname{Li}_2(z)\quad\text{local continuation ribbon}",
    )
    scenes["comparison"] = viz.grid(
        [scenes["sqrt"], scenes["log"]],
        columns=1,
        width=1132,
        height=1450,
        names=["Square root", "Logarithm"],
        title=r"\text{Independent continuation laboratories}",
    )
    return scenes


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output", type=Path, default=Path("complex-gallery"))
    parser.add_argument("--images", type=Path)
    parser.add_argument("--vector-previews", action="store_true")
    args = parser.parse_args()
    args.output.mkdir(parents=True, exist_ok=True)
    scenes = figures()
    for name, figure in scenes.items():
        for ext in ("html", "json", "svg"):
            figure.save(args.output / f"{name}.{ext}")
    captures = {}
    if not args.vector_previews:
        script = Path(__file__).resolve().parents[1] / "graphics/capture-gallery.mjs"
        subprocess.run(
            ["node", str(script), str(args.output.resolve()), *scenes], check=True
        )
        captures = {
            entry["name"]: entry
            for entry in json.loads(
                (args.output / "thumbnails/manifest.json").read_text()
            )["entries"]
        }
    if args.images:
        if args.vector_previews:
            parser.error(
                "--images uses actual browser captures; omit --vector-previews"
            )
        args.images.mkdir(parents=True, exist_ok=True)
        for name in scenes:
            destination = args.images / f"stage7-{name}.png"
            shutil.copy2(args.output / f"thumbnails/{name}.png", destination)
            destination.with_suffix(".png.manifest.json").write_text(
                json.dumps(
                    {
                        **captures[name],
                        "file": destination.name,
                        "renderer": "offline-browser",
                    },
                    indent=2,
                )
                + "\n"
            )
    cards = "".join(
        f'<a href="{name}.html"><img src="{name + ".svg" if args.vector_previews else "thumbnails/" + name + ".png"}" alt="{name}"><h2>{name.replace("-", " ").title()}</h2></a>'
        for name in scenes
    )
    (args.output / "index.html").write_text(
        '<!doctype html><html lang="en"><meta charset="utf-8"><meta name="viewport" content="width=device-width,initial-scale=1"><title>WolfViz · Complex analysis</title><style>body{max-width:1200px;margin:48px auto;padding:0 24px;background:#f5f7fb;color:#172236;font:16px system-ui}p{line-height:1.6;color:#62758b}.cards{display:grid;grid-template-columns:repeat(auto-fit,minmax(340px,1fr));gap:20px}a{background:white;color:inherit;text-decoration:none;border:1px solid #dde4ef;border-radius:12px;padding:14px}img{width:100%;height:250px;object-fit:contain}h2{font-size:17px}</style><h1>Complex analysis</h1><p>Stage 7 · Drag a path, cross a cut, follow the value.<br>View → Complex analysis edits cuts, starting sheets and paths. The Path slider links the input and value views. Choose 3D surface beside it to lift the path onto sampled sheets; drag to orbit and scroll to zoom.<br>Numerical estimates are labeled; HPL/GPL examples use core seeds and continue locally without a kernel.</p><div class="cards">'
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
