"""Advanced 3D contracts and retained native/data provenance."""

import copy
import json
from pathlib import Path
import runpy
import pytest
from wolfsymb import symbols, exp
from wolfsymb import viz

x, y, z, a = symbols("x y z a")


def test_plane_normalization_and_immutable_scene_clipping():
    p = viz.clip_plane((2, 0, 0), 1)
    assert p["normal"] == [1, 0, 0] and p["offset"] == 0.5
    f = viz.graphics3d(viz.cuboid(), clipping=[p])
    p["offset"] = 9
    assert f.spec.to_dict()["three"]["clipping"][0]["offset"] == 0.5
    with pytest.raises(ValueError):
        viz.clip_plane((0, 0, 0))
    with pytest.raises(ValueError):
        viz.clip_plane(enabled=1)
    with pytest.raises(ValueError):
        viz.graphics3d(viz.cuboid(), clipping=[viz.clip_plane()] * 5)


@pytest.mark.parametrize(
    "factory,expression,outputs",
    [
        (viz.implicit_plot3d, x * x + y * y + z * z - a, 1),
        (viz.slice_plot, x + y + z + a, 1),
        (viz.volume_plot, exp(-a * (x * x + y * y + z * z)), 1),
        (viz.vector_plot3d, [-y, x, a], 3),
        (viz.stream_plot3d, [-y, x, a], 3),
    ],
)
def test_native_field_programs_keep_all_spatial_symbols_and_parameters(
    factory, expression, outputs
):
    f = factory(expression, parameters={a: viz.slider(0.2, 2, value=1)}, resolution=4)
    s = f.spec.to_dict()
    n = s["three"]["nodes"][0]
    assert (
        len(n["program"]["variables"]) == 3 and len(n["program"]["outputs"]) == outputs
    )
    assert len(s["inputs"]) == 2
    assert n["program"]["sources"][0]["expression_hash"]
    assert viz.Figure.from_json(f.to_json()).to_json() == f.to_json()
    assert "<script" not in f.to_svg()


@pytest.mark.parametrize(
    "factory", [viz.list_volume_plot, viz.list_slice_plot, viz.list_isosurface]
)
def test_supplied_volumes_keep_row_order_mask_and_bounds(factory):
    values = [[[0, 1], [2, None]], [[4, 5], [6, 7]]]
    f = factory(
        values,
        x=(1, 2),
        y=(3, 4),
        z=(5, 6),
        resolution=4,
        color_scale=viz.colorbar(0, 7),
    )
    n = f.spec.to_dict()["three"]["nodes"][0]
    assert n["values"] == [0, 1, 2, None, 4, 5, 6, 7] and n["grid_size"] == [2, 2, 2]
    assert n["ranges"] == [[1, 2], [3, 4], [5, 6]] and "program" not in n
    values[0][0][0] = 99
    assert n["values"][0] == 0


@pytest.mark.parametrize(
    "data",
    [
        [[[0]]],
        [[[0, 1], [2, 3]], [[4, 5]]],
        [[[0, 1], [2, float("nan")]], [[4, 5], [6, 7]]],
    ],
)
def test_malformed_supplied_volumes_fail_before_rendering(data):
    with pytest.raises(ValueError):
        viz.list_volume_plot(data)


@pytest.mark.parametrize(
    "factory,kwargs",
    [
        (viz.implicit_plot3d, {"resolution": 25}),
        (viz.slice_plot, {"resolution": 65}),
        (viz.vector_plot3d, {"resolution": 11}),
        (viz.stream_plot3d, {"steps": 513}),
        (viz.volume_plot, {"resolution": 32}),
        (viz.volume_plot, {"mode": "shader"}),
        (viz.vector_plot3d, {"vector_scale": 0}),
    ],
)
def test_numeric_and_geometry_budgets_are_checked(factory, kwargs):
    expression = (
        [x, y, z] if factory in (viz.vector_plot3d, viz.stream_plot3d) else x + y + z
    )
    with pytest.raises(ValueError):
        factory(expression, **kwargs)


def test_volume_vector_export_explicitly_names_its_slice_preview():
    f = viz.volume_plot(
        exp(-x * x - y * y - z * z), resolution=6, color_scale=viz.colorbar(0, 1)
    )
    svg = f.to_svg()
    d = f.diagnostics()["three"]
    assert "Volume preview: three orthogonal slices" in svg
    assert d["volumes"][0]["scalar_texture_bits"] == 8
    assert d["volumes"][0]["size"] == [7, 7, 7]
    assert "not the volume projection" in d["volumes"][0]["vector_representation"]
    assert "<image" not in svg


def test_advanced_gallery_matches_leaf_and_document_schemas():
    jsonschema = pytest.importorskip("jsonschema")
    root = Path(__file__).resolve().parents[2]
    for f in runpy.run_path(str(root / "examples/graphics_advanced3d.py"))[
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


def test_shared_field_scale_and_overlay_clipping_keep_declarations():
    scale = viz.colorbar(-2, 2, label="f")
    f = viz.slice_plot(x + y + z, color_scale=scale, resolution=4)
    g = viz.grid([f, f], colorbars=[scale])
    assert g.spec.to_dict()["colorbars"][0]["domain"] == [-2, 2]
    combined = viz.overlay(f, f, clipping=[viz.clip_plane((1, 1, 1), 0)])
    assert len(combined.spec.to_dict()["three"]["nodes"]) == 2
    bad = copy.deepcopy(f.spec.to_dict())
    bad["three"]["nodes"][0]["grid_size"] = [99, 1, 2]
    bad["three"]["nodes"][0].pop("program")
    with pytest.raises(ValueError):
        viz.VisualSpec.from_dict(bad)


def test_projected_complex_intermediates_are_supported_on_real_scalar_slices():
    from wolfsymb import re, log

    f = viz.slice_plot(re(log(x)), x=(-2, -1), resolution=4)
    assert f.spec.to_dict()["three"]["nodes"][0]["program"]["dtype"] == "complex"
    assert f.diagnostics()["three"]["geometry"]["invalid_samples"] == 0


def test_field_group_transforms_and_volume_count_cannot_bypass_bounds():
    f = viz.implicit_plot3d(x * x + y * y + z * z - 1, resolution=4)
    s = f.spec.to_dict()
    group = viz.group3d(viz.sphere(), transform=viz.translate3d(1, 0, 0)).to_dict()
    group["id"] = "container"
    group["children"] = [s["three"]["nodes"][0]]
    s["three"]["nodes"] = [group]
    with pytest.raises(ValueError):
        viz.VisualSpec.from_dict(s)
    volume = viz.volume_plot(x + y + z, resolution=4)
    with pytest.raises(ValueError):
        viz.overlay(volume, volume, volume)


def test_numpy_volume_arrays_and_seed_arrays_use_the_declared_order():
    np = pytest.importorskip("numpy")
    data = np.arange(8, dtype=np.float64).reshape((2, 2, 2))
    f = viz.list_volume_plot(data, color_scale=viz.colorbar(0, 7), resolution=4)
    assert f.spec.to_dict()["three"]["nodes"][0]["values"] == list(map(float, range(8)))
    stream = viz.stream_plot3d([-y, x, 0], seeds=np.array([[1.0, 0.0, 0.0]]), steps=8)
    assert stream.spec.to_dict()["three"]["nodes"][0]["seeds"] == [[1.0, 0.0, 0.0]]
    with pytest.raises(ValueError):
        viz.stream_plot3d([-y, x, 0], seeds=[])
