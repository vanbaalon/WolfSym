"""Stage 8: exact expression DAGs, typed tensor ports, checked proof records and traces."""

from __future__ import annotations

import argparse
import json
import shutil
import subprocess
from pathlib import Path

from wolfsymb import cos, expand, factor, leaf_count, log, simplify, sin, symbols, viz
from wolfsymb.tensor import (
    antisymmetric,
    index_space,
    riemann_tensor,
    tensor_head,
    tensor_reduce,
)


def figures():
    x, y = symbols("x y")
    shared = x + y
    dag = viz.expression_graph(
        (sin(shared) + cos(shared)) ** 2, title=r"\text{A shared expression DAG}"
    )
    L = index_space("L", dim=4)
    a, b, c, d = L.indices("a b c d")
    T = tensor_head("T", [L, L])
    V = tensor_head("V", [L])
    W = tensor_head("W", [L])
    A = tensor_head("A", [L, L], antisymmetric(2))
    R = riemann_tensor(L)
    source = R(a, b, c, d) * R(-a, -c, -b, -d)
    reduction = tensor_reduce(source, certify=True)
    certificate = viz.rewrite_step(
        source,
        reduction["value"],
        rule="Bianchi identity-instance reduction",
        certificate=reduction["certificate"],
    )
    bad = list(reduction["certificate"])
    coefficient, fs, desc = bad[0]
    bad[0] = (coefficient * 2, fs, desc)
    rejected = viz.rewrite_step(
        source,
        reduction["value"],
        rule="Tampered certificate · rejected",
        certificate=bad,
    )
    initial = (x + 1) * (x + 2)
    expanded = expand(initial)
    factored = factor(expanded)
    s1 = viz.rewrite_step(
        initial,
        expanded,
        rule="Expand product",
        action={"op": "expand", "path": []},
        cost_before=leaf_count(initial),
        cost_after=leaf_count(expanded),
    )
    s2 = viz.rewrite_step(
        expanded,
        factored,
        rule="Factor polynomial",
        action={"op": "factor", "path": []},
        cost_before=leaf_count(expanded),
        cost_after=leaf_count(factored),
    )
    search = (x**2 - 1) / (x - 1)
    report = simplify(search, report=True, max_states=12, patience=6)
    scenes = {
        "dag": dag,
        "tensor": viz.tensor_network(
            T(a, -b) * V(b), title=r"\text{Typed contraction and a free index}"
        ),
        "symmetries": viz.tensor_network(
            A(a, b) * V(-a) * W(-b),
            symmetry=(0, 0),
            title=r"\text{Ordered antisymmetric slots}",
        ),
        "canonical": viz.tensor_network(
            T(a, -b) * L.metric(b, c),
            canonical=True,
            title=r"\text{Core metric contraction}",
        ),
        "rewrite": viz.rewrite_diff(
            log(x * y),
            log(x) + log(y),
            title=r"\text{A recorded pair is not a proof}",
            rule="Branch-sensitive comparison · unverified",
        ),
        "proof-history": viz.proof_history(
            [s1, s2], title=r"\text{Expand and factor: native action replay}"
        ),
        "certificate": viz.proof_history(
            [certificate], title=r"\text{Tensor certificate checked by the core}"
        ),
        "rejected": viz.proof_history(
            [rejected], title=r"\text{The core rejects the modified certificate}"
        ),
        "strategy": viz.strategy_trace(
            search,
            report,
            title=r"\text{Existing simplification trace and domain conditions}",
        ),
    }
    scenes["comparison"] = viz.grid(
        [dag, scenes["tensor"]],
        columns=1,
        width=1132,
        height=1350,
        names=["Expression", "Tensor"],
        title=r"\text{Independent algebra views}",
    )
    return scenes


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output", type=Path, default=Path("algebra-gallery"))
    parser.add_argument("--images", type=Path)
    parser.add_argument("--vector-previews", action="store_true")
    args = parser.parse_args()
    args.output.mkdir(parents=True, exist_ok=True)
    scenes = figures()
    for name, figure in scenes.items():
        for extension in ("html", "json", "svg"):
            figure.save(args.output / f"{name}.{extension}")
    if not args.vector_previews:
        script = Path(__file__).resolve().parents[1] / "graphics/capture-gallery.mjs"
        subprocess.run(
            ["node", str(script), str(args.output.resolve()), *scenes], check=True
        )
    if args.images:
        if args.vector_previews:
            parser.error("--images needs actual browser captures")
        args.images.mkdir(parents=True, exist_ok=True)
        captures = json.loads((args.output / "thumbnails/manifest.json").read_text())[
            "entries"
        ]
        for entry in captures:
            target = args.images / f"stage8-{entry['name']}.png"
            shutil.copy2(args.output / entry["file"], target)
            target.with_suffix(".png.manifest.json").write_text(
                json.dumps(
                    {**entry, "file": target.name, "renderer": "offline-browser"},
                    indent=2,
                )
                + "\n"
            )
    cards = "".join(
        f'<a href="{name}.html"><img src="{name + ".svg" if args.vector_previews else "thumbnails/" + name + ".png"}" alt="{name}"><h2>{name.replace("-", " ").title()}</h2></a>'
        for name in scenes
    )
    (args.output / "index.html").write_text(
        '<!doctype html><html lang="en"><meta charset="utf-8"><meta name="viewport" content="width=device-width,initial-scale=1"><title>WolfViz · Algebra and proof</title><style>body{max-width:1200px;margin:48px auto;padding:0 24px;background:#f5f7fb;color:#172236;font:16px system-ui}p{line-height:1.6;color:#62758b}.cards{display:grid;grid-template-columns:repeat(auto-fit,minmax(340px,1fr));gap:20px}a{background:white;color:inherit;text-decoration:none;border:1px solid #dde4ef;border-radius:12px;padding:14px}img{width:100%;height:250px;object-fit:contain}h2{font-size:17px}</style><h1>Algebra and proof</h1><p>Stage 8 · Select nodes to inspect exact source; double-click expression nodes to collapse.<br>Use the Step row for recorded views and Graphs / Timeline. View → Diagram contains precise selection and fit controls.<br>Certificates and replay checks come from the core; the offline browser displays their records.</p><div class="cards">'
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
