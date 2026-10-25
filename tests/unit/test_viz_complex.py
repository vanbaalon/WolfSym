"""Complex laboratories keep native identity, bounded state and honest numeric adapters."""

import copy
import json
import math
import runpy
import xml.etree.ElementTree as ET
from pathlib import Path

import pytest
from wolfsymb import abs as ws_abs
from wolfsymb import asin, conjugate, log, symbols, viz

z, a = symbols("z a")


def test_native_identity_controls_and_immutable_roundtrip():
    path = [1 + 0.1j, 1j, -1, -1j]
    figure = viz.complex_lab(
        log(z - a), parameters={a: viz.slider(-0.5, 0.5, value=0)}, path=path
    )
    path[0] = 99
    spec = figure.spec.to_dict()
    assert spec["complex_analysis"]["initial"]["path"][0] == [1, 0.1]
    p = spec["complex_analysis"]["function"]["program"]
    assert p["dtype"] == "complex" and p["sources"][0]["expression_hash"]
    assert {v["id"] for v in spec["inputs"][1:]} == {
        p["instructions"][i]["id"]
        for i in range(len(p["instructions"]))
        if p["instructions"][i]["op"] == "input"
        and p["instructions"][i]["id"] != p["variables"][0]["id"]
    }
    assert viz.Figure.from_json(figure.to_json()).spec.digest == figure.spec.digest
    spec["complex_analysis"]["initial"]["path"][0] = [999, 999]
    assert figure.spec.to_dict()["complex_analysis"]["initial"]["path"][0] == [1, 0.1]


@pytest.mark.parametrize("expression", [ws_abs(z), conjugate(z), asin(z)])
def test_nonholomorphic_and_unsupported_inverse_heads_fail_explicitly(expression):
    with pytest.raises(ValueError, match="unsupported|holomorphic"):
        viz.complex_lab(expression)


@pytest.mark.parametrize(
    "patch",
    [
        {"path": [1]},
        {"path": [1] * 33},
        {"path": [True, 1]},
        {"path": [float("nan"), 1]},
        {"sheet": 17},
        {"sheet": True},
        {"closed": 1},
        {"cursor": 1.1},
        {"cut_angle": 4},
        {"scan": "yes"},
        {"resolution": 129},
        {"scan_resolution": 25},
    ],
)
def test_malformed_paths_states_and_budgets_rejected(patch):
    with pytest.raises((ValueError, TypeError)):
        viz.complex_lab(log(z), **patch)


def test_core_hpl_seed_agrees_with_existing_core_hpl_evaluator():
    from wolfsymb import polylog

    adapter = viz.hpl_continuation([0, 1], base=0.4 + 0.2j).to_dict()
    assert adapter["factor"] == -1
    seed = complex(*adapter["initial"][0]) * adapter["factor"]
    assert abs(seed - polylog.hpl([0, 1], 0.4 + 0.2j, output="complex")) < 1e-13
    assert (
        "rounded" in adapter["seed"]["rounding"]
        and adapter["source"]["expression_hash"]
    )
    figure = viz.complex_lab(
        viz.hpl_continuation([0, 1], base=0.4 + 0.2j),
        path=[0.4 + 0.2j, 1j],
        closed=False,
    )
    assert figure.spec.to_dict()["complex_analysis"]["function"]["kind"] == "gpl"


def test_gpl_seed_anchor_and_letter_contract():
    adapter = viz.gpl_continuation([1 + 0.4j, -0.6], base=0.4 + 0.2j)
    for options in [{"path": [1, 1j]}, {"path": [0.4 + 0.2j, 1j], "scan": True}]:
        with pytest.raises(ValueError, match="seed"):
            viz.complex_lab(adapter, **options)
    with pytest.raises(ValueError, match="provide"):
        viz.complex_lab(adapter)
    for letters in [[], [0] * 7]:
        with pytest.raises(ValueError):
            viz.gpl_continuation(letters)
    with pytest.raises(ValueError):
        viz.hpl_continuation([2])
    with pytest.raises(ValueError):
        viz.gpl_continuation([0.4 + 0.2j], base=0.4 + 0.2j)


def test_json_rejects_hostile_opcode_and_corrupted_history_state():
    spec = viz.complex_lab(log(z)).spec.to_dict()
    bad = copy.deepcopy(spec)
    bad["complex_analysis"]["function"]["program"]["instructions"][0]["op"] = "eval"
    with pytest.raises(ValueError):
        viz.VisualSpec.from_dict(bad)
    state = {
        "domain": spec["domain"],
        "yrange": spec["yrange"],
        "parameters": {},
        "hidden": [],
        "revision": 0,
        "aspect": "auto",
        "complex": spec["complex_analysis"]["initial"],
    }
    state["complex"]["sheets"] = [999]
    bad["complex_analysis"] = copy.deepcopy(spec["complex_analysis"])
    bad["complex_analysis"]["initial"]["sheets"] = [0]
    bad["interaction_history"] = {
        "version": 1,
        "cursor": 0,
        "entries": [{"label": "bad", "state": state}],
    }
    with pytest.raises(ValueError):
        viz.Figure.from_json(json.dumps(bad))


def test_vector_labels_and_domain_raster_are_declared_and_deterministic():
    f = viz.complex_lab(log(z), resolution=32)
    svg = f.to_svg()
    assert "data-complex-analysis" in svg and "data-mml-node" in svg
    assert "complex:domain-colour" in f.diagnostics()["rasterized_layers"]
    assert "no enclosure" in svg and "<foreignObject" not in svg
    assert svg == f.to_svg()


def test_log_sqrt_nested_and_rational_analytical_fixtures():
    figures = runpy.run_path(
        str(Path(__file__).parents[2] / "examples/graphics_complex.py")
    )["figures"]()
    r = figures["log"].diagnostics()["complex"]
    assert r["status"] == "complete" and r["net_sheets"] == [2]
    assert abs(complex(*r["endpoint_delta"]) - 4j * math.pi) < 1e-11
    r = figures["sqrt"].diagnostics()["complex"]
    assert (
        r["net_sheets"] == [1]
        and abs(complex(*r["selected"]["value"]) + math.sqrt(1.2)) < 1e-11
    )
    r = figures["nested"].diagnostics()["complex"]
    assert (
        r["net_sheets"] == [1, 0]
        and abs(complex(*r["endpoint_delta"]) - 1j * math.pi) < 1e-11
    )
    scan = figures["zeros-poles"].diagnostics()["complex"]["scan"]
    assert sorted(v["order"] for v in scan["features"]) == [-2, 1, 1]
    for point, order in [(0.71 + 0.19j, 1), (-1.13 + 0.43j, 1), (0.23 - 0.61j, -2)]:
        assert any(
            v["order"] == order and abs(complex(*v["position"]) - point) < 2e-4
            for v in scan["features"]
        )


def test_core_seeded_li2_continues_around_one_with_expected_monodromy():
    import cmath

    figures = runpy.run_path(
        str(Path(__file__).parents[2] / "examples/graphics_complex.py")
    )["figures"]()
    r = figures["hpl"].diagnostics()["complex"]
    assert r["status"] == "complete"
    assert (
        abs(complex(*r["endpoint_delta"]) + 2j * math.pi * cmath.log(0.4 + 0.2j)) < 1e-5
    )
    assert len(r["selected"]["system"]) == 2 and r["estimated_error"] < 1e-5


@pytest.mark.parametrize("letters", [[0, 1], [1 + 0.4j, -0.6]])
def test_open_gpl_path_matches_independent_core_endpoint(letters):
    from wolfsymb import polylog

    base, target = 0.4 + 0.2j, 0.6 + 0.3j
    adapter = viz.gpl_continuation(letters, base=base)
    result = viz.complex_lab(adapter, path=[base, target], closed=False).diagnostics()[
        "complex"
    ]
    expected = polylog.G(letters, target, output="complex")
    assert result["status"] == "complete"
    assert abs(complex(*result["selected"]["value"]) - expected) < 1e-6


def test_annotations_and_documents_keep_complex_extension_and_overlay_rejects():
    tile = runpy.run_path(
        str(Path(__file__).parents[2] / "examples/graphics_primitives.py")
    )["raster_tile"]()
    f = viz.complex_lab(log(z)).with_primitives(
        viz.point((1, 1)), viz.image(tile, (0.2, 0.2), (0.4, 0.4))
    )
    svg = f.to_svg()
    metadata = json.loads(
        ET.fromstring(svg).find("{http://www.w3.org/2000/svg}metadata").text
    )
    assert set(metadata["rasterized_layers"]) == {"scene:1", "complex:domain-colour"}
    assert svg.index("data-scene-id") > svg.index("data-complex-domain")
    assert f.spec.to_dict()["complex_analysis"]
    document = viz.grid([f, f], columns=1, width=1132, height=1450, names=["A", "B"])
    assert all(
        p["figure"]["complex_analysis"] for p in document.spec.to_dict()["panels"]
    )
    assert "data-complex-analysis" in document.to_svg()
    assert all(
        p["complex"]["status"] == "complete" for p in document.diagnostics()["panels"]
    )
    with pytest.raises(ValueError, match="grid"):
        viz.overlay(f, f)


def test_json_schema_accepts_complex_extension_and_rejects_invalid_state():
    jsonschema = pytest.importorskip("jsonschema")
    schema = json.loads(
        (Path(__file__).parents[2] / "graphics/visualspec-v4.schema.json").read_text()
    )
    jsonschema.Draft202012Validator.check_schema(schema)
    spec = viz.complex_lab(log(z)).spec.to_dict()
    jsonschema.validate(spec, schema)
    spec["complex_analysis"]["initial"]["cursor"] = 2
    with pytest.raises(jsonschema.ValidationError):
        jsonschema.validate(spec, schema)


def test_tangent_path_does_not_bridge_a_pole_between_control_points():
    from wolfsymb import tan

    r = viz.complex_lab(tan(z), path=[0, 2], closed=False, scan=False).diagnostics()[
        "complex"
    ]
    assert r["status"] != "complete" and r["selected"]["z"][0] < math.pi / 2


def test_riemann_options_roundtrip_and_static_export():
    figure = viz.complex_lab(log(z), riemann=True, height_component="im", sheet_count=3)
    spec = figure.spec.to_dict()
    state = spec["complex_analysis"]["initial"]
    assert state["riemann"]["enabled"]
    assert state["riemann"]["component"] == "im"
    assert viz.Figure.from_json(figure.to_json()).spec.digest == figure.spec.digest
    svg = figure.to_svg()
    assert 'data-riemann-vector="true"' in svg
    assert 'data-riemann-path="true"' in svg
    root = ET.fromstring(svg)
    metadata = json.loads(root.find("{http://www.w3.org/2000/svg}metadata").text)
    assert "complex:domain-colour" not in metadata["rasterized_layers"]
    assert "Connected polar sheet mesh" in svg


@pytest.mark.parametrize(
    "patch",
    [
        {"riemann": 1},
        {"height_component": "arg"},
        {"sheet_count": 0},
        {"sheet_count": 6},
        {"sheet_count": True},
    ],
)
def test_riemann_options_are_bounded(patch):
    with pytest.raises(ValueError, match="Riemann"):
        viz.complex_lab(log(z), **patch)


def test_riemann_saved_camera_and_invalid_state():
    figure = viz.complex_lab(log(z), riemann=True)
    spec = figure.spec.to_dict()
    spec["complex_analysis"]["initial"]["riemann"]["camera"]["zoom"] = 2.1
    restored = viz.Figure.from_json(json.dumps(spec)).spec.to_dict()
    assert restored["complex_analysis"]["initial"]["riemann"]["camera"]["zoom"] == 2.1
    spec["complex_analysis"]["initial"]["riemann"]["sheets"] = 20
    with pytest.raises(ValueError):
        viz.Figure.from_json(json.dumps(spec))


def test_riemann_gallery_validates_against_leaf_and_document_schemas():
    jsonschema = pytest.importorskip("jsonschema")
    repo = Path(__file__).parents[2]
    figure = viz.complex_lab(log(z), riemann=True)
    leaf = figure.spec.to_dict()
    jsonschema.validate(
        leaf, json.loads((repo / "graphics/visualspec-v4.schema.json").read_text())
    )
    document = viz.grid(
        [figure, figure], columns=1, width=1132, height=1450
    ).spec.to_dict()
    jsonschema.validate(
        document, json.loads((repo / "graphics/visualspec-v3.schema.json").read_text())
    )
