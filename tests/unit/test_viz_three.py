"""Core 3D contracts: native programs, bounded geometry, static export and composition."""

import copy
import json
import math
from pathlib import Path
import pytest
from wolfsymb import symbols, sin, cos
from wolfsymb import viz

x, y, t, u, v, a = symbols("x y t u v a")


def figure():
    return viz.surface(
        sin(a * x) * cos(y),
        x=(-2, 2),
        y=(-2, 2),
        parameters={a: viz.slider(0.2, 3, value=1)},
        resolution=12,
    )


def test_surface_retains_native_program_parameters_and_projection():
    f = figure()
    s = f.spec.to_dict()
    n = s["three"]["nodes"][0]
    assert s["schema"] == "wolfsymb.visual/5"
    assert len(n["program"]["outputs"]) == 3
    assert len(n["program"]["variables"]) == 2
    assert n["program"]["sources"][2]["expression_hash"]
    assert n["program"]["dtype"] == "real"
    assert s["inputs"][1]["value"] == 1
    assert s["three"]["camera"]["projection"] == "perspective"
    assert viz.Figure.from_json(f.to_json()).to_json() == f.to_json()
    d = f.diagnostics()["three"]
    assert d["precision_bits"] == 53
    assert d["geometry"]["triangles"] == 288
    assert d["geometry"]["evaluations"] == 169


@pytest.mark.parametrize("projection", ["perspective", "orthographic"])
def test_vector_export_uses_svg_paths_math_glyphs_and_explicit_manifest(projection):
    f = viz.graphics3d(
        [
            viz.sphere(),
            viz.arrow3d((0, 0, 0), (0, 0, 2)),
            viz.text3d(r"\boldsymbol{r}_0", (0, 0, 1.2), occlude=False),
        ],
        camera=viz.camera3d(projection=projection),
        title=r"\alpha^2+\beta^2",
    )
    svg = f.to_svg()
    assert (
        "data-mml-node" in svg and "data-label3d" in svg and "data-three-vector" in svg
    )
    assert "<image" not in svg and "<foreignObject" not in svg
    import xml.etree.ElementTree as ET

    metadata = json.loads(
        ET.fromstring(svg).find("{http://www.w3.org/2000/svg}metadata").text
    )
    assert (
        metadata["backend"] == "projected-vector"
        and metadata["rasterized_layers"] == []
    )
    assert metadata["camera"]["projection"] == projection
    assert metadata["vector_limitations"]
    assert svg == f.to_svg()


def test_parametric_curves_and_surfaces_compile_declared_native_variables():
    c = viz.parametric3d([cos(t), sin(t), t], t=(t, 0, 3), resolution=64)
    p = viz.parametric_surface(
        [cos(u) * sin(v), sin(u) * sin(v), cos(v)],
        u=(u, 0, 6),
        v=(v, 0, 3),
        resolution=12,
    )
    assert (
        c.spec.to_dict()["three"]["nodes"][0]["program"]["variables"][0]["name"] == "t"
    )
    assert c.diagnostics()["three"]["geometry"]["triangles"] == 0
    assert p.diagnostics()["three"]["geometry"]["triangles"] > 200


def test_primitives_groups_affine_transforms_and_stable_identifiers():
    move = [1, 0, 0, 2, 0, 1, 0, 0, 0, 0, 1, 0, 0, 0, 0, 1]
    f = viz.graphics3d(
        [
            viz.group3d(
                viz.sphere(radius=0.5),
                viz.cuboid((-1, -1, -1), (1, 1, 1)),
                transform=move,
            ),
            viz.cylinder(),
            viz.cone(),
            viz.line3d([(0, 0, 0), (1, 1, 1)]),
            viz.point3d((0, 0, 0)),
            viz.polygon3d([(0, 0, 0), (1, 0, 0), (1, 1, 0), (0, 1, 0)]),
            viz.text3d("A", (0, 0, 1), math=False),
        ]
    )
    from wolfsymb.viz.three import _flatten

    ids = [n["id"] for n in _flatten(f.spec.to_dict()["three"]["nodes"])]
    assert len(ids) == len(set(ids))
    assert f.spec.to_dict()["three"]["bounds"][0][1] > 3
    assert f.diagnostics()["three"]["geometry"]["triangles"] > 600


def test_supplied_mesh_and_point_ids_are_retained():
    f = viz.mesh([(0, 0, 0), (1, 0, 0), (0, 1, 0)], [(0, 1, 2)], ids=["face:abc"])
    assert f.spec.to_dict()["three"]["nodes"][0]["ids"] == ["face:abc"]
    assert f.diagnostics()["three"]["geometry"]["triangles"] == 1
    g = viz.list_plot3d(
        [(0, 0, 0), (1, 1, 1)], ids=["left", "right"], color="#168574", size=7
    )
    assert g.spec.to_dict()["three"]["nodes"][0]["style"]["size"] == 7


@pytest.mark.parametrize(
    "edit",
    [
        lambda s: s["three"]["nodes"][0]["program"]["instructions"][0].update(
            op="eval"
        ),
        lambda s: s["three"]["nodes"][0].update(resolution=2000),
        lambda s: s["three"].update(bounds=[[1, 0], [-1, 1], [-1, 1]]),
        lambda s: s["three"]["camera"].update(position=[0, 0, 0]),
        lambda s: s["three"]["camera"].update(up=[0, 0, 0]),
        lambda s: s["three"]["camera"].update(zoom=0),
        lambda s: s["three"]["nodes"][0]["transform"].__setitem__(15, 2),
        lambda s: s["three"]["nodes"][0]["style"].update(
            color="url(https://example.invalid)"
        ),
        lambda s: s.update(hidden_layers=["missing"]),
        lambda s: s.update(selection3d="missing"),
        lambda s: s.update(schema="wolfsymb.visual/2"),
    ],
)
def test_import_rejects_malformed_geometry_cameras_and_programs(edit):
    s = figure().spec.to_dict()
    edit(s)
    with pytest.raises(ValueError):
        viz.VisualSpec.from_dict(s)


@pytest.mark.parametrize(
    "build",
    [
        lambda: viz.mesh([(0, 0, 0)] * 3, [(0, 1, 4)]),
        lambda: viz.mesh([(0, 0, 0)] * 3, [(0, 0, 1)]),
        lambda: viz.sphere(radius=-1),
        lambda: viz.cylinder((0, 0, 0), (0, 0, 0)),
        lambda: viz.line3d([(0, 0, 0)]),
        lambda: viz.list_plot3d([(0, 0, 0)] * 2, ids=["a", "a"]),
        lambda: viz.camera3d(position=(0, 0, 1), up=(0, 0, 1)),
        lambda: viz.graphics3d([viz.sphere()] * 129),
        lambda: viz.surface(sin(x), resolution=1),
    ],
)
def test_invalid_constructors_fail_before_browser_execution(build):
    with pytest.raises(ValueError):
        build()


def test_overlay_remaps_parameters_and_mixed_grid_shares_controls():
    f = figure()
    both = viz.overlay(f, f)
    s = both.spec.to_dict()
    assert len(s["inputs"]) == 2 and len(s["three"]["nodes"]) == 2
    assert s["inputs"][1]["id"].startswith("overlay3d:")
    assert len(viz.overlay(f, f, shared_parameters=False).spec.to_dict()["inputs"]) == 3
    section = viz.plot(
        sin(a * x), x=(-2, 2), parameters={a: viz.slider(0.2, 3, value=1)}
    )
    mixed = viz.grid([f, section], width=1100, height=600)
    assert len(mixed.spec.to_dict()["bindings"]) == 1
    svg = mixed.to_svg()
    assert "data-three-vector" in svg and "data-layer=" in svg
    with pytest.raises(ValueError):
        viz.grid([f, section], sharex=True)
    with pytest.raises(ValueError):
        viz.overlay(f, section)


def test_sampled_poles_leave_undefined_cells_and_degenerate_triangles_are_reported():
    d = viz.surface(
        1 / x, x=(-1, 1), y=(-1, 1), resolution=12, zrange=(-4, 4)
    ).diagnostics()["three"]["geometry"]
    assert d["invalid_samples"] > 0 and d["skipped_cells"] > 0
    d = viz.mesh([(0, 0, 0), (1, 1, 1), (2, 2, 2)], [(0, 1, 2)]).diagnostics()["three"][
        "geometry"
    ]
    assert d["triangles"] == 0 and d["degenerate_triangles"] == 1


def test_three_history_validates_camera_bounds_selection_and_native_control_values():
    s = figure().spec.to_dict()
    p = s["inputs"][1]
    state = {
        "revision": 0,
        "domain": s["domain"],
        "yrange": s["yrange"],
        "aspect": "auto",
        "parameters": {p["id"]: 1},
        "hidden": [],
        "interaction": {"selection": None, "probes": []},
        "camera3d": s["three"]["camera"],
        "bounds3d": s["three"]["bounds"],
        "selection3d": s["three"]["nodes"][0]["id"],
    }
    s["interaction_history"] = {
        "version": 1,
        "cursor": 0,
        "entries": [{"label": "Initial", "state": state}],
    }
    viz.VisualSpec.from_dict(s)
    for edit in [
        lambda v: v["camera3d"].update(zoom=-1),
        lambda v: v.update(selection3d="absent"),
        lambda v: v["bounds3d"].__setitem__(0, [0, 0]),
    ]:
        bad = copy.deepcopy(s)
        edit(bad["interaction_history"]["entries"][0]["state"])
        with pytest.raises(ValueError):
            viz.VisualSpec.from_dict(bad)


def test_constant_surface_is_retained_as_an_exact_native_program():
    f = viz.surface(1, resolution=4)
    assert (
        f.spec.to_dict()["three"]["nodes"][0]["program"]["sources"][2]["expression"]
        == "1"
    )
    assert f.diagnostics()["three"]["geometry"]["triangles"] == 32


def test_reference_gallery_conforms_to_v5_and_mixed_document_schemas():
    import runpy

    jsonschema = pytest.importorskip("jsonschema")
    root = Path(__file__).resolve().parents[2]
    for f in runpy.run_path(str(root / "examples/graphics_3d.py"))[
        "figures"
    ]().values():
        s = f.spec.to_dict()
        schema = json.loads(
            (
                root / f"graphics/visualspec-v{s['schema'].split('/')[-1]}.schema.json"
            ).read_text()
        )
        jsonschema.Draft202012Validator.check_schema(schema)
        jsonschema.Draft202012Validator(schema).validate(s)


def test_transform_helpers_compose_rightmost_first_and_fit_transformed_geometry():
    transform = viz.translate3d(2, 3, 4) @ viz.scale3d(2)
    assert (
        list(transform)[3] == 2 and list(transform)[7] == 3 and list(transform)[11] == 4
    )
    assert list(viz.rotate3d(math.pi / 2))[0] == pytest.approx(0, abs=1e-14)
    f = viz.surface(1, x=(-1, 1), y=(-1, 1), resolution=4, transform=transform)
    assert f.spec.to_dict()["three"]["bounds"][0][1] > 4
    with pytest.raises(ValueError):
        viz.rotate3d(1, (0, 0, 0))


def test_vector_point_glyphs_match_the_declared_screen_size_at_different_depths():
    import re

    svg = viz.list_plot3d(
        [(0, 0, 0), (1, 1, 1), (2, 1, 3)], size=3, axes=False
    ).to_svg()
    widths = [float(v) for v in re.findall(r"h([0-9.]+)", svg)]
    assert len(widths) >= 3
    assert all(abs(w - 6) < 0.01 for w in widths)


def test_real_coordinate_projections_allow_complex_intermediate_evaluation():
    from wolfsymb import re, exp, I

    f = viz.surface(re(exp(I * x)), x=(-2, 2), y=(-2, 2), resolution=8)
    assert f.spec.to_dict()["three"]["nodes"][0]["program"]["dtype"] == "complex"
    d = f.diagnostics()["three"]["geometry"]
    assert d["triangles"] == 128 and d["invalid_samples"] == 0


def test_colored_lights_are_portable_validated_and_keep_legacy_v5_readable():
    lights = [
        viz.light3d("ambient", intensity=0.2),
        viz.light3d(color="#ffbb77", position=(3, -4, 6), intensity=2),
        viz.light3d("point", color="#88bbff", position=(-2, 1, 3), intensity=8),
    ]
    f = viz.surface(sin(x + y), resolution=4, lights=lights)
    assert f.spec.to_dict()["three"]["lights"] == lights
    assert viz.overlay(f, f, lights=lights[:1]).spec.to_dict()["three"]["lights"] == lights[:1]
    lights[0]["intensity"] = 9
    assert f.spec.to_dict()["three"]["lights"][0]["intensity"] == 0.2
    assert f.diagnostics()["three"]["lights"][1]["color"] == "#ffbb77"
    s = f.spec.to_dict()
    del s["three"]["lights"]
    assert viz.VisualSpec.from_dict(s)
    for invalid in ([viz.light3d()] * 9, [{"kind": "shader"}]):
        bad = copy.deepcopy(s)
        bad["three"]["lights"] = invalid
        with pytest.raises(ValueError):
            viz.VisualSpec.from_dict(bad)
    with pytest.raises(ValueError):
        viz.light3d(intensity=-1)
    with pytest.raises(ValueError):
        viz.light3d(position=(0, 0, 0))
    with pytest.raises(ValueError):
        viz.light3d(color="url(https://example.com)")


def test_3d_curve_line_width_is_separate_from_figure_width():
    f = viz.parametric3d([cos(t), sin(t), t / 4], t=(t, 0, 6), line_width=4, width=900)
    s = f.spec.to_dict()
    assert s["width"] == 900 and s["three"]["nodes"][0]["style"]["width"] == 4
    assert "stroke-width:4" in f.to_svg()
