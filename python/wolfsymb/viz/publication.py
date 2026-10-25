"""Deterministic publication bundles and notebook transport, without a kernel handle."""

from __future__ import annotations

import hashlib
import json
import math
import re
from pathlib import Path

MIME = "application/vnd.wolfsymb.visual+json"


def mimebundle(figure, *, static=False):
    """Standard Jupyter/VS Code MIME data. HTML uses an isolated sandboxed frame.

    Custom renderers may consume the declarative MIME; ordinary notebook hosts use
    text/html. Hosts that suppress scripts should request static=True for SVG.
    """
    s = figure.spec.to_dict()
    out = {
        MIME: s,
        "text/html": figure._repr_html_(),
        "text/plain": f"WolfSymb Figure ({s['schema']}, {s['width']}×{s['height']}; save HTML for offline interaction)",
    }
    if static:
        out["image/svg+xml"] = figure.to_svg()
    return out


def publication_svg(figure, *, width_mm=None):
    svg = figure.to_svg()
    if width_mm is not None:
        if (
            not isinstance(width_mm, (float, int))
            or not math.isfinite(width_mm)
            or not 20 <= width_mm <= 1000
        ):
            raise ValueError("width_mm must be between 20 and 1000")
        s = figure.spec.to_dict()
        height = width_mm * s["height"] / s["width"]
        svg = re.sub(
            r'(<svg\b[^>]*\bwidth=)"[^"]*"',
            lambda m: m[1] + f'"{width_mm:g}mm"',
            svg,
            count=1,
        )
        svg = re.sub(
            r'(<svg\b[^>]*\bheight=)"[^"]*"',
            lambda m: m[1] + f'"{height:g}mm"',
            svg,
            count=1,
        )
    return svg


def _sha(data):
    return hashlib.sha256(data).hexdigest()


def publish(figure, directory, *, formats=("html", "json", "svg"), width_mm=None):
    """Write a reproducible, hashed figure bundle. No timestamps or absolute paths.

    SVG/PDF use the documented projected-vector renderer. Browser raster exports
    preserve actual GPU rendering and have separate manifests.
    """
    formats = tuple(formats)
    if (
        not formats
        or len(set(formats)) != len(formats)
        or set(formats) - {"html", "json", "svg", "pdf", "png"}
    ):
        raise ValueError("formats must contain distinct supported export formats")
    directory = Path(directory)
    directory.mkdir(parents=True, exist_ok=True)
    files = {}
    for kind in formats:
        path = directory / f"figure.{kind}"
        if kind == "svg":
            path.write_text(publication_svg(figure, width_mm=width_mm), encoding="utf8")
        elif kind in ("pdf", "png") and width_mm is not None:
            import cairosvg

            getattr(cairosvg, "svg2" + kind)(
                bytestring=publication_svg(figure, width_mm=width_mm).encode(),
                write_to=str(path),
            )
        else:
            figure.save(path)
        files[path.name] = {
            "sha256": _sha(path.read_bytes()),
            "bytes": path.stat().st_size,
            "media_type": {
                "html": "text/html",
                "json": MIME,
                "svg": "image/svg+xml",
                "pdf": "application/pdf",
                "png": "image/png",
            }[kind],
        }
    assets = Path(__file__).parent / "_assets"
    manifest = {
        "format": "wolfviz.publication/1",
        "spec_sha256": figure.spec.digest,
        "schema": figure.spec.to_dict()["schema"],
        "files": files,
        "figure_size_px": [
            figure.spec.to_dict()["width"],
            figure.spec.to_dict()["height"],
        ],
        "physical_width_mm": width_mm,
        "renderers": {
            name: _sha((assets / name).read_bytes())
            for name in ("wolfviz.js", "export.cjs")
        },
        "diagnostics": figure.diagnostics()
        if set(formats) & {"svg", "pdf", "png"}
        else None,
        "trust": "Hashes detect changes; they do not authenticate the author or prove mathematical claims.",
        "vector_representation": "projected-vector SVG; embedded rasters are listed in diagnostics",
    }
    (directory / "manifest.json").write_text(
        json.dumps(manifest, sort_keys=True, indent=2, allow_nan=False) + "\n",
        encoding="utf8",
    )
    # Portable preview: no absolute paths, no script or network dependency.
    links = " · ".join(f'<a href="figure.{f}">{f.upper()}</a>' for f in formats)
    preview = (
        '<img src="figure.svg" alt="WolfSymb figure preview" style="max-width:100%">'
        if "svg" in formats
        else ""
    )
    (directory / "index.html").write_text(
        '<!doctype html><html lang="en"><meta charset="utf-8"><title>WolfSymb figure</title><main><p>'
        + links
        + ' · <a href="manifest.json">Manifest</a></p>'
        + preview
        + "</main></html>",
        encoding="utf8",
    )
    return directory / "manifest.json"


def verify_publication(directory):
    """Check a local export bundle, without executing its HTML or loading a kernel."""
    from . import Figure

    directory = Path(directory)
    m = json.loads((directory / "manifest.json").read_text())
    if (
        m.get("format") != "wolfviz.publication/1"
        or not isinstance(m.get("files"), dict)
        or not 1 <= len(m["files"]) <= 5
    ):
        raise ValueError("invalid publication manifest")
    for name, record in m["files"].items():
        if name not in {f"figure.{f}" for f in ("html", "json", "svg", "pdf", "png")}:
            raise ValueError("invalid publication filename")
        p = directory / name
        if (
            p.stat().st_size != record["bytes"]
            or _sha(p.read_bytes()) != record["sha256"]
        ):
            raise ValueError("publication checksum mismatch: " + name)
    if "figure.json" in m["files"]:
        figure = Figure.from_json((directory / "figure.json").read_text())
        if figure.spec.digest != m["spec_sha256"]:
            raise ValueError("publication source digest mismatch")
    return m


def wolfbook_adapter():
    """Installed Wolfram/Wolfbook adapter file; load it using Get[path]."""
    return Path(__file__).parent / "_assets" / "WolfViz.wl"
