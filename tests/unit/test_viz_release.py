"""Scale, core numeric services, script generation and portable host exports."""

import base64
import io
import json
import math
import struct
import subprocess
import sys
from pathlib import Path

import pytest
import wolfsymb as ws
from wolfsymb import viz
from wolfsymb.script import ScriptError, run_text, write_markdown


def test_packed_rows_roundtrip_beyond_old_json_budget():
    rows = [[i / 1000, math.sin(i / 1000)] for i in range(60000)]
    f = viz.large_list_plot(rows, mode="line")
    assert len(f.to_json()) > 1_000_000
    restored = viz.Figure.from_json(f.to_json())
    assert viz.unpack_data(restored) == rows
    d = restored.diagnostics()["scientific"][0]
    assert d["source_rows"] == 60000 and d["display_rows"] < 4000
    assert (
        d["representation"] == "pixel-minmax-envelope" and not d["individual_identity"]
    )
    assert "retained in portable HTML/JSON" in f.to_svg()
    assert f.spec.to_dict()["plots"][0]["packed"]["data"] not in f.to_svg()


@pytest.mark.parametrize(
    "change", ["checksum", "length", "shape", "nonfinite", "unsorted", "mode"]
)
def test_packed_validation_rejects_corruptions(change):
    f = viz.large_list_plot([(0, 1), (1, 2)], mode="line")
    s = f.spec.to_dict()
    p = s["plots"][0]
    b = p["packed"]
    if change == "checksum":
        b["sha256"] = "0" * 64
    if change == "length":
        b["data"] += "AAAA"
    if change == "shape":
        b["shape"][0] += 1
    if change == "nonfinite":
        import hashlib

        raw = struct.pack("<4d", 0, 1, 1, math.inf)
        b["data"] = base64.b64encode(raw).decode()
        b["sha256"] = hashlib.sha256(raw).hexdigest()
    if change == "unsorted":
        import hashlib

        raw = struct.pack("<4d", 1, 1, 0, 2)
        b["data"] = base64.b64encode(raw).decode()
        b["sha256"] = hashlib.sha256(raw).hexdigest()
    if change == "mode":
        p["mode"] = "band"
    with pytest.raises(ValueError):
        viz.Figure.from_json(json.dumps(s))


def test_packed_grid_preserves_source_and_composes():
    values = [
        [math.sin(i / 20) * math.cos(j / 20) for i in range(256)] for j in range(256)
    ]
    f = viz.large_heatmap(values, x=(-2, 2), y=(-3, 3))
    assert viz.unpack_data(f) == values
    d = f.diagnostics()["scientific"][0]
    assert d["representation"] == "visible-cell-means"
    assert sum(sum(r) for r in d["tile_counts"]) == 256 * 256
    g = viz.grid([[f, viz.large_list_plot([(i, i * i) for i in range(40)])]])
    viz.Figure.from_json(g.to_json())
    assert len(g.diagnostics()["panels"]) == 2


def test_packed_api_bounds_and_ordinary_specs_keep_old_budget():
    for rows in ([], [(1, 2, 3)], [(1, math.nan)]):
        with pytest.raises((ValueError, TypeError)):
            viz.large_list_plot(rows)
    with pytest.raises(ValueError):
        viz.large_heatmap([[1, 2], [3]])
    f = viz.list_plot([(0, 0), (1, 1)])
    s = f.spec.to_dict()
    s["data_context"] = {"oversized": "a" * 1_000_000}
    with pytest.raises(ValueError):
        viz.Figure.from_json(json.dumps(s))


def test_core_special_function_point_balls_and_scope():
    x = ws.symbol("x")
    f = ws.sample_plot(ws.besselJ(0, x), (x, 0, 8), samples=33, digits=35)
    r = f.spec.to_dict()["data_context"]["numeric_service"]
    assert r["counts"] == {"finite": 33} and all(v["certified"] for v in r["records"])
    assert "no between-point" in r["scope"]
    source = ws.deserialize(base64.b64decode(r["source"]["expression"]))
    assert ws.digest(source) == ws.digest(ws.besselJ(0, x))
    assert abs(f.spec.to_dict()["plots"][0]["data"][0][1] - 1) < 1e-15


def test_core_compiled_backend_is_explicitly_uncertified():
    x = ws.symbol("x")
    f = viz.sample_plot(ws.sin(x), (x, -2, 2), samples=33, backend="compiled")
    r = f.spec.to_dict()["data_context"]["numeric_service"]
    assert r["counts"] == {"finite": 33} and not any(
        v["certified"] for v in r["records"]
    )
    for row in f.spec.to_dict()["plots"][0]["data"]:
        assert row[1] == pytest.approx(math.sin(row[0]), abs=1e-14)


def test_numeric_failures_and_cancellation_stay_visible():
    x = ws.symbol("x")
    f = viz.sample_plot(1 / x, (x, -1, 1), samples=33)
    r = f.spec.to_dict()["data_context"]["numeric_service"]
    assert r["counts"]["nonfinite"] == 1
    assert f.spec.to_dict()["plots"][0]["data"][16] is None
    f = viz.sample_plot(ws.sin(x), (x, 0, 2), cancel=lambda: True, samples=33)
    assert f.spec.to_dict()["data_context"]["numeric_service"]["counts"] == {
        "cancelled": 33
    }


def test_box_enclosures_contain_independent_analytic_samples_and_recheck():
    x = ws.symbol("x")
    f = viz.enclosure_plot(ws.sin(x), (x, 0, math.pi), cells=16, prec=96)
    r = f.spec.to_dict()["data_context"]["numeric_service"]
    assert r["counts"] == {"certified": 16}
    for box in r["records"]:
        a, b = box["input"]
        lo, hi = box["bounds"]
        assert all(lo <= math.sin(a + (b - a) * k / 100) <= hi for k in range(101))
    assert all(
        r["contained"]
        for r in viz.recheck_enclosures(viz.Figure.from_json(f.to_json()))
    )
    assert "not topology" in r["scope"]


def test_pole_boxes_are_unknown_and_cancelled_boxes_unresolved():
    x = ws.symbol("x")
    f = viz.enclosure_plot(1 / x, (x, -1, 1), cells=8)
    r = f.spec.to_dict()["data_context"]["numeric_service"]
    assert r["counts"]["unknown"] >= 2
    assert all(b["bounds"] is None for b in r["records"] if b["status"] == "unknown")
    f = viz.enclosure_plot(ws.sin(x), (x, 0, 2), cancel=lambda: True, cells=8)
    assert f.spec.to_dict()["data_context"]["numeric_service"]["counts"] == {
        "unresolved": 8
    }


def test_backend_selection_and_fallback_are_portable():
    x, y = ws.symbols("x y")
    f = viz.with_numeric_backend(
        viz.density(x * x + y * y, x=(x, -2, 2), y=(y, -2, 2), resolution=16)
    )
    d = f.diagnostics()["scientific"][0]["numeric_backend"]
    assert d["actual"] == "wasm" and d["wasm_evaluations"] > 0
    g = viz.with_numeric_backend(
        viz.density(ws.sin(x) + y, x=(x, -2, 2), y=(y, -2, 2), resolution=16)
    )
    d = g.diagnostics()["scientific"][0]["numeric_backend"]
    assert d["actual"] == "javascript" and d["fallback_evaluations"] > 0
    with pytest.raises(ValueError):
        viz.with_numeric_backend(f, "unknown")


def test_core_script_generation_scoping_all_families_and_save(tmp_path):
    path = tmp_path / "sine.html"
    source = (
        """x := 17
f := plot[x : 0 .. 6](sin(x))
check(x = 17)
g := plot3d(sin(u)*cos(v),list(u,-2,2),list(v,-2,2))
d := densityPlot(u*v,list(u,-2,2),list(v,-2,2))
c := contourPlot(u^2+v^2,list(u,-2,2),list(v,-2,2))
p := parametricPlot(list(cos(t),sin(t)),list(t,0,6))
b := samplePlot(besselJ(0,u),list(u,0,8),"samples" -> 33)
e := enclosurePlot(sin(u),list(u,0,3),"cells" -> 8)
l := listPlot(list(list(0,1),list(1,2)),"mode" -> "line")
"""
        + f"savePlot(f,{json.dumps(str(path))})\nf"
    )
    it = run_text(source, out=io.StringIO())
    assert it.passed == 1 and len(it.figures) == 8 and path.exists()
    assert len(repr(it.env["f"])) < 100
    write_markdown(it, str(tmp_path / "report.md"), "Figures")
    report = (tmp_path / "report.md").read_text()
    assert "![WolfSymb figure]" in report and "[Interactive figure]" in report
    with pytest.raises(ScriptError):
        run_text('plot(sin(z),list(z,0,1),"invented" -> 1)', out=io.StringIO())


def test_cli_figures_end_to_end(tmp_path):
    p = tmp_path / "core.ws"
    p.write_text("f := plot[x : 0 .. 6](sin(x))\nf\n")
    r = subprocess.run(
        [sys.executable, "-m", "wolfsymb", "run", "--figures", str(p)],
        check=False,
        text=True,
        capture_output=True,
        timeout=60,
    )
    assert r.returncode == 0, r.stderr
    assert (tmp_path / "core-figures/index.html").exists()
    viz.verify_publication(tmp_path / "core-figures/figure-1")


def test_notebook_mime_is_isolated_and_filterable():
    x = ws.symbol("x")
    f = ws.plot(ws.sin(x), variable=x, domain=(0, 6))
    bundle = f.mimebundle(static=True)
    assert bundle["application/vnd.wolfsymb.visual+json"] == f.spec.to_dict()
    assert (
        'sandbox="allow-scripts allow-downloads"' in bundle["text/html"]
        and "allow-same-origin" not in bundle["text/html"]
    )
    assert "<svg" in bundle["image/svg+xml"]
    assert list(f._repr_mimebundle_(include=["text/plain"])) == ["text/plain"]


def test_reproducible_publication_units_and_tamper_detection(tmp_path):
    x = ws.symbol("x")
    f = ws.plot(ws.sin(x), variable=x, domain=(-3, 3))
    f.publish(tmp_path / "a", width_mm=85)
    f.publish(tmp_path / "b", width_mm=85)
    assert (tmp_path / "a/manifest.json").read_bytes() == (
        tmp_path / "b/manifest.json"
    ).read_bytes()
    m = viz.verify_publication(tmp_path / "a")
    assert m["spec_sha256"] == f.spec.digest
    assert 'width="85mm"' in (tmp_path / "a/figure.svg").read_text()
    (tmp_path / "a/figure.svg").write_text("altered")
    with pytest.raises(ValueError, match="checksum"):
        viz.verify_publication(tmp_path / "a")
    with pytest.raises(ValueError):
        f.publication_svg(width_mm=0)


def test_new_figures_validate_against_schemas():
    import jsonschema

    x = ws.symbol("x")
    fixtures = [
        viz.large_list_plot([(0, 1), (1, 2)]),
        viz.large_heatmap([[1, 2], [3, 4]]),
        viz.enclosure_plot(ws.sin(x), (x, 0, 1), cells=4),
        viz.with_numeric_backend(viz.density(x * x, x=(x, -2, 2), y=(-1, 1))),
    ]
    fixtures.append(viz.grid([fixtures[:2]]))
    root = Path(__file__).parents[2] / "graphics"
    for f in fixtures:
        s = f.spec.to_dict()
        version = s["schema"].split("/")[-1]
        jsonschema.validate(
            s, json.loads((root / f"visualspec-v{version}.schema.json").read_text())
        )


def test_document_combined_buffer_budget_is_independent_of_encoded_size():
    f = viz.large_list_plot(((i, i % 17) for i in range(180000)), mode="line")
    with pytest.raises(ValueError, match="8 MiB"):
        viz.grid([[f, f, f]])


def test_enclosure_recheck_rejects_changed_source_and_narrowed_bounds():
    x = ws.symbol("x")
    f = viz.enclosure_plot(ws.sin(x), (x, 0, 1), cells=4)
    s = f.spec.to_dict()
    s["data_context"]["numeric_service"]["records"][0]["bounds"] = [0, 0]
    assert not viz.recheck_enclosures(viz.Figure.from_json(json.dumps(s)))[0][
        "contained"
    ]
    s["data_context"]["numeric_service"]["source"]["variable_hash"] = "0" * 64
    with pytest.raises(ValueError, match="hash"):
        viz.recheck_enclosures(viz.Figure.from_json(json.dumps(s)))


def test_top_level_plot_exports_and_installed_host_asset():
    assert {"plot", "explore", "sample_plot", "enclosure_plot"} <= set(ws.__all__)
    assert viz.wolfbook_adapter().is_file()
    assert "WolfVizFigure" in viz.wolfbook_adapter().read_text()


def test_script_native_sliders_and_composition():
    it = run_text(
        """
f := plot(sin(a*x), list(x,-3,3), "parameters" -> list(a -> slider(1/5,3,1)))
g := plot(cos(x), list(x,-3,3))
h := gridPlot(list(list(f,g)))
d := expressionGraph((x+1)^2)
""",
        out=io.StringIO(),
    )
    assert len(it.figures) == 4
    assert it.env["f"].spec.to_dict()["inputs"][1]["value"] == 1
    assert it.env["h"].spec.to_dict()["schema"] == "wolfsymb.visual/3"
    assert it.env["d"].spec.to_dict()["algebra"]["kind"] == "expression"


def test_recheck_budget_is_enforced_before_core_work(monkeypatch):
    x = ws.symbol("x")
    f = viz.enclosure_plot(ws.sin(x), (x, 0, 1), cells=4)
    s = f.spec.to_dict()
    r = s["data_context"]["numeric_service"]["records"]
    r.extend([r[0]] * 125)

    def forbidden(*args, **kwargs):
        pytest.fail("oversized replay reached the core")

    monkeypatch.setattr(ws.api, "evaluate_box", forbidden)
    with pytest.raises(ValueError, match="128"):
        viz.recheck_enclosures(viz.Figure.from_json(json.dumps(s)))
    with pytest.raises(ValueError, match="512"):
        viz.recheck_enclosures(f, prec=1000000)
