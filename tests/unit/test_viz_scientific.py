"""Scientific plotting invariants, statistical definitions and portable contracts."""

import json
import math
from pathlib import Path
import subprocess
import shutil
import xml.etree.ElementTree as ET
import pytest
import wolfsymb as w
from wolfsymb import viz
from wolfsymb.viz.program import compile_program, evaluate_program, validate_program
from wolfsymb.viz.statistics import _delaunay

ROOT = Path(__file__).resolve().parents[2]
pytestmark = pytest.mark.skipif(
    shutil.which("node") is None, reason="Node required for renderer integration"
)
x, y, z, t, a = w.symbols("x y z t a")


def spec(f):
    return f.spec.to_dict()


def meta(f):
    return spec(f)["data_context"]


def node_result(program, values):
    if not (ROOT / "graphics/build/numeric.cjs").exists():
        pytest.skip("npm test builds the local numeric oracle adapter")
    js = "const fs=require('node:fs');const{execute}=require('./graphics/build/numeric.cjs');const p=JSON.parse(fs.readFileSync(0,'utf8'));console.log(JSON.stringify(execute(p.program,p.values)));"
    return json.loads(
        subprocess.check_output(
            ["node", "-e", js],
            input=json.dumps({"program": program, "values": values}),
            text=True,
            cwd=ROOT,
        )
    )


def test_shared_multivariate_program_and_native_parameter_identity():
    p = compile_program([w.sin(a * x) + y, w.cos(a * x) - y], [x, y], [a])
    validate_program(p, [w.digest(a)])
    ids = [n["id"] for n in p["instructions"] if n["op"] == "input"]
    assert set(ids) == {w.digest(v) for v in (x, y, a)}
    assert len(ids) == 3
    assert evaluate_program(p, {w.digest(x): 0, w.digest(y): 2, w.digest(a): 1}) == [
        2,
        -1,
    ]
    with pytest.raises(ValueError):
        compile_program([x], [x], [x])
    with pytest.raises(ValueError):
        compile_program([x + a], [x])


@pytest.mark.parametrize(
    "expression",
    [
        z,
        1 / z,
        w.exp(z),
        w.log(z),
        w.sqrt(z),
        w.sin(z),
        w.cos(z),
        w.tanh(z),
        w.asin(z),
        w.acos(z),
        w.atan(z),
        w.asinh(z),
        w.acosh(z),
        w.atanh(z),
        w.re(z) + w.I * w.im(z),
        w.conjugate(z),
        w.abs(z),
        w.arg(z),
    ],
)
def test_browser_complex_program_against_native_arb(expression):
    p = compile_program([expression], [z], complex=True)
    for value in [
        w.rational(3, 5) + w.rational(2, 7) * w.I,
        -2 + w.rational(1, 1000000) * w.I,
        -2 - w.rational(1, 1000000) * w.I,
    ]:
        ball = w.evaluate(
            w.substitute(expression, {z: value}), backend="arb", digits=30
        )
        expected = complex(float(ball.real), float(ball.imag) if ball.imag else 0)
        val = complex(float(w.re(value).to_python()), float(w.im(value).to_python()))
        actual = node_result(p, {w.digest(z): [val.real, val.imag]})
        assert actual is not None
        got = complex(*actual["outputs"][0])
        assert abs(got - expected) < 2e-10 * (1 + abs(expected))


def test_phase_zero_and_quadrants_are_explicit():
    p = compile_program([w.arg(z)], [z], complex=True)
    assert node_result(p, {w.digest(z): [0, 0]}) is None
    p = compile_program([w.atan2(y, x)], [x, y])
    assert node_result(p, {w.digest(x): -1, w.digest(y): 0})["outputs"][0][0] == math.pi


def test_masks_are_lazy_and_unsafe_programs_rejected():
    f = viz.region(viz.gt(x, 0) & viz.lt(w.log(x), 1), x=(-2, 2), y=(-2, 2))
    p = spec(f)["plots"][0]["program"]
    assert node_result(p, {w.digest(x): -1, w.digest(y): 0})["outputs"][0] == [0, 0]
    bad = json.loads(json.dumps(p))
    bad["instructions"][0] = {"op": "eval", "value": "process.exit()"}
    with pytest.raises(ValueError):
        validate_program(bad, [])
    p["instructions"][0] = {"op": "sin", "args": [200]}
    with pytest.raises(ValueError):
        validate_program(p, [])


def test_series_retains_gaps_ids_uncertainty_and_log_domain():
    f = viz.errorbar([(1, 2), None, (4, 8)], ids=["a", "gap", "c"], yerr=[0.2, 0.3, 2])
    p = spec(f)["plots"][0]
    assert p["ids"] == ["a", "gap", "c"] and p["data"][1] is None
    assert spec(f)["yrange"][1] > 10
    assert spec(viz.band([(0, -1, 5), (1, -2, 10)]))["yrange"][1] > 10
    f = viz.list_line([(-1, 1), (1, 2), (10, 4)], xscale="log")
    assert spec(f)["domain"][0] > 0
    with pytest.raises(ValueError):
        viz.list_line([(-1, 1)], xscale="log")


def test_irregular_grids_and_complex_sampled_values():
    p = spec(viz.heatmap([[1, 2], [3, None]], x=[0, 1, 4], y=[0, 2, 3]))["plots"][0]
    assert p["grid_axes"] == [[0, 1, 4], [0, 2, 3]] and p["interpolation"] == "nearest"
    with pytest.raises(ValueError):
        viz.heatmap([[1, 2]], x=[0, 1, 1])
    p = spec(viz.complex_heatmap([[1, 1j]]))["plots"][0]
    assert p["imag_grid"] == [[0, 1]]
    f = viz.vector_data([-1, 1], [-1, 1], [[1, 1], [1, 1]], [[0, 0], [0, 0]])
    assert spec(f)["plots"][0]["vector_grid"] == [[0, 0], [0, 0]]


def test_contour_field_and_principal_cut_export_provenance():
    f = viz.complex_plot(w.log(z), x=(-2, 2), y=(-2, 2), resolution=32)
    s = f.to_svg()
    root = ET.fromstring(s)
    m = json.loads(root.find("{http://www.w3.org/2000/svg}metadata").text)
    assert m["rasterized_layers"] and m["scientific"][0]["branch"].startswith(
        "principal"
    )
    assert (
        m["scientific"][0]["invalid_samples"] > 0
        and "<foreignObject" not in s
        and "data-mml-node" in s
    )
    assert s == f.to_svg()
    assert (
        len(root.findall(".//{http://www.w3.org/2000/svg}g[@data-scientific-colorbar]"))
        == 1
    )
    f = viz.contour(x * x + y * y, x=(-2, 2), y=(-2, 2), levels=[1])
    assert not f.diagnostics()["rasterized_layers"]


def test_region_records_open_and_closed_boundaries():
    p = spec(viz.region(viz.lt(x * x + y * y, 1) & viz.ge(x, 0), x=(-2, 2), y=(-2, 2)))[
        "plots"
    ][0]
    assert [b["closed"] for b in p["boundaries"]] == [False, True]
    assert "stroke-dasharray" in viz.region(viz.lt(x, 0), x=(-1, 1), y=(-1, 1)).to_svg()


def test_histogram_mass_density_and_boundary_ownership():
    f = viz.histogram(
        [0, 1, 2, 3, 4],
        bins=[0, 1, 2, 4],
        weights=[1, 2, 3, 4, 5],
        normalization="density",
    )
    m = meta(f)
    assert m["counts"] == [1, 2, 12] and m["excluded_weight"] == 0
    assert sum(
        h * (b - a) for h, a, b in zip(m["heights"], m["edges"], m["edges"][1:])
    ) == pytest.approx(1)
    m = meta(viz.histogram([0, 1, 3], bins=[0, 2]))
    assert m["counts"] == [2] and m["excluded_weight"] == 1
    with pytest.raises(ValueError):
        viz.histogram([], bins=2)


def test_empirical_cdf_ties_weights_survival():
    p = spec(viz.ecdf([1, 1, 2], weights=[1, 2, 1]))["plots"][0]
    assert p["data"][-1] == [2, 1] and p["data"][2] == [1, 0.75]
    assert spec(viz.survival([1, 2]))["plots"][0]["data"][-1][1] == 0


def test_kde_integrates_and_bandwidth_is_recorded():
    f = viz.kde([-1, 0, 1], bandwidth=0.4)
    p = spec(f)["plots"][0]["data"]
    integral = sum((b[0] - a[0]) * (b[1] + a[1]) / 2 for a, b in zip(p, p[1:]))
    assert integral == pytest.approx(1, abs=1e-4)
    assert meta(f)["bandwidth"] == 0.4
    with pytest.raises(ValueError):
        viz.kde([1, 2], bandwidth=-1)


def test_box_quantiles_covariance_and_degenerate_correlation():
    m = meta(viz.box([1, 2, 3, 4, 20]))["summaries"][0]
    assert m["median"] == 3 and m["q1"] == 2 and m["q3"] == 4 and m["outliers"] == [20]
    m = meta(viz.covariance_ellipse([(0, 0), (1, 2), (2, 4)]))
    assert m["center"] == [1, 2] and m["covariance"] == [[1, 2], [2, 4]]
    m = meta(viz.correlation({"a": [1, 2, 3], "b": [2, 4, 6], "constant": [1, 1, 1]}))
    assert m["matrix"][0][1] == pytest.approx(1) and m["matrix"][2][2] is None


def test_bivariate_bins_and_hexagons_conserve_weight():
    pts = [(0, 0), (1, 1), (2, 2), (1, 0.5)]
    m = meta(
        viz.histogram2d(pts, bins=2, weights=[1, 2, 3, 4], normalization="density")
    )
    assert sum(map(sum, m["counts"])) == 10
    xe, ye = m["xedges"], m["yedges"]
    assert sum(
        v * (xe[i + 1] - xe[i]) * (ye[j + 1] - ye[j])
        for j, row in enumerate(m["heights"])
        for i, v in enumerate(row)
    ) == pytest.approx(1)
    m = meta(viz.hexbin(pts, gridsize=4, weights=[1, 2, 3, 4]))
    assert sum(row[2] for row in m["bins"]) == 10


def test_categorical_areas_and_signed_stacks():
    f = viz.bar([[2, -1], [3, -2]], mode="stacked")
    assert spec(f)["yrange"][0] < -3
    f = viz.bar([[2, 1], [3, 4]], mode="normalized")
    assert [sum(v[i] for v in meta(f)["values"]) for i in (0, 1)] == [1, 1]
    m = meta(viz.mosaic([[1, 2], [3, 4]]))
    assert m["total"] == 10
    with pytest.raises(ValueError):
        viz.bar([[-1, 2]], mode="normalized")


def test_triangulation_area_and_declared_holes():
    pts = [(0, 0, 0), (1, 0, 1), (1, 1, 2), (0, 1, 1), (0.3, 0.4, 0.5)]
    tris = _delaunay(pts)
    area = sum(
        abs(
            (pts[b][0] - pts[a][0]) * (pts[c][1] - pts[a][1])
            - (pts[b][1] - pts[a][1]) * (pts[c][0] - pts[a][0])
        )
        / 2
        for a, b, c in tris
    )
    assert area == pytest.approx(1)
    f = viz.tripcolor(pts, triangles=[(0, 1, 4)])
    assert spec(f)["plots"][0]["triangles"] == [[0, 1, 4]]
    with pytest.raises(ValueError):
        _delaunay([(0, 0), (1, 0), (2, 0)])


def test_time_coordinates_and_projection_round_trip():
    assert (
        meta(viz.time_series([("1970-01-01T00:00:00+00:00", 1), ("1970-01-02", 2)]))[
            "time_unit"
        ]
        == "Unix seconds"
    )
    with pytest.raises(ValueError):
        viz.timeline([("bad", "2026-02-01", "2026-01-01")])
    with pytest.raises(ValueError):
        viz.ohlc([("2026-01-01", 1, 0, 2, 3)])
    for p in [(0, 0), (10, 50), (-73, 40)]:
        assert viz.project(
            viz.project(p, "mercator"), "mercator", inverse=True
        ) == pytest.approx(p)
    with pytest.raises(ValueError):
        viz.project((0, 90), "mercator")
    f = viz.ternary([(1, 1, 1)])
    assert spec(f)["plots"][0]["data"][0] == pytest.approx([0.5, math.sqrt(3) / 6])
    with pytest.raises(ValueError):
        viz.ternary([(1, -1, 2)])


def test_relations_check_topology_and_flow():
    m = meta(viz.sankey([("a", "b", 2), ("b", "c", 2)]))
    assert m["weight_to_height"] == 0.5
    with pytest.raises(ValueError):
        viz.sankey([("a", "b", 2), ("b", "c", 1)])
    with pytest.raises(ValueError):
        viz.sankey([("a", "b", 1), ("b", "a", 1)])
    with pytest.raises(ValueError):
        viz.tree([("a", "b"), ("b", "a")])
    with pytest.raises(ValueError):
        viz.chord([[0, 1], [2, 0]])
    assert (
        len(spec(viz.dendrogram([(0, 1, 0.4), (2, 3, 0.7), (4, 5, 1)]))["scene"]) == 3
    )


def test_spatial_holes_source_ids_and_projection():
    geometry = {
        "type": "Feature",
        "id": "region",
        "properties": {"value": 2},
        "geometry": {
            "type": "Polygon",
            "coordinates": [
                [[0, 0], [4, 0], [4, 4], [0, 4], [0, 0]],
                [[1, 1], [2, 1], [2, 2], [1, 2], [1, 1]],
            ],
        },
    }
    f = viz.choropleth(geometry, value_key="value")
    assert meta(f)["values"] == [2]
    assert sum(c[0] == "M" for c in spec(f)["scene"][0]["commands"]) == 2
    assert 'fill-rule="evenodd"' in f.to_svg()


def test_scientific_composition_parameter_links_and_reopening():
    c = {a: viz.slider(0.2, 3, value=1)}
    f = viz.grid(
        [
            viz.density(a * x + y, x=(-2, 2), y=(-2, 2), parameters=c),
            viz.contour(a * x + y, x=(-2, 2), y=(-2, 2), parameters=c),
        ],
        sharex=True,
    )
    s = spec(f)
    assert len(s["bindings"]) == 1 and len(s["bindings"][0]["targets"]) == 2
    assert all(p["figure"]["schema"] == "wolfsymb.visual/4" for p in s["panels"])
    assert viz.Figure.from_json(f.to_json()).to_json() == f.to_json()
    assert "scientific" in f.to_svg()
    with pytest.raises(ValueError):
        viz.grid(
            [
                viz.list_line([(1, 2), (2, 4)], xscale="log"),
                viz.list_line([(1, 2), (2, 4)]),
            ],
            sharex=True,
        )


@pytest.mark.parametrize(
    "mutate",
    [
        lambda s: s["plots"][0].update(mode="scatter"),
        lambda s: s["plots"][0].update(resolution=10000),
        lambda s: s["plots"][0]["program"]["instructions"].append({"op": "eval"}),
        lambda s: s["plots"][0].update(component="html"),
        lambda s: s.update(hidden_layers=["unknown"]),
        lambda s: s.update(ticks={"x": [[0, "x" * 5000]]}),
    ],
)
def test_scientific_payloads_validate_before_render(mutate):
    s = spec(viz.density(x + y, x=(-2, 2), y=(-2, 2)))
    mutate(s)
    with pytest.raises((ValueError, KeyError, TypeError)):
        viz.Figure(viz.VisualSpec.from_dict(s))


def test_reference_gallery_every_family_renders_and_reopens():
    import importlib.util

    loader = importlib.util.spec_from_file_location(
        "graphics_2d", ROOT / "examples/graphics_2d.py"
    )
    module = importlib.util.module_from_spec(loader)
    loader.loader.exec_module(module)
    groups = module.figures()
    assert sum(map(len, groups.values())) == 58
    for name, figures in groups.items():
        for f in figures:
            assert viz.Figure.from_json(f.to_json()).spec.digest == f.spec.digest
            assert "<svg" in f.to_svg()


def test_formal_scientific_and_document_schemas_accept_native_examples():
    jsonschema = pytest.importorskip("jsonschema")
    f = viz.grid(
        [
            viz.time_series([("2026-01-01", 1), ("2026-02-01", 2)]),
            viz.density(x + y, x=(-2, 2), y=(-2, 2)),
        ],
        legend="none",
    )
    jsonschema.Draft202012Validator(
        json.loads((ROOT / "graphics/visualspec-v3.schema.json").read_text())
    ).validate(spec(f))
    jsonschema.Draft202012Validator(
        json.loads((ROOT / "graphics/visualspec-v4.schema.json").read_text())
    ).validate(spec(viz.timeline([("a", "2026-01-01", "2026-02-01")])))


def test_new_projection_function_plots_and_log_range_estimates():
    f = viz.plot(w.arg(w.exp(w.I * x)), x=(-4, 4))
    assert spec(f)["schema"] == "wolfsymb.visual/4"
    f = viz.plot(w.exp(x), x=(-3, 3), yscale="log")
    assert spec(f)["yrange"][0] > 0
    assert spec(f)["plots"][0]["viewport_parameter"] is True


def test_categorical_and_hatched_region_contracts():
    f = viz.categorical_heatmap(
        [["a", None], ["b", "a"]], categories=["b", "a"], colors=["#3067c9", "#b94d31"]
    )
    p = spec(f)["plots"][0]
    assert p["grid"] == [[1, None], [0, 1]] and p["color_scale"]["labels"] == ["b", "a"]
    assert (
        p["color_scale"]["norm"] == "categorical"
        and "data-scientific-colorbar" in f.to_svg()
    )
    f = viz.region(viz.lt(x * x + y * y, 1), x=(-2, 2), y=(-2, 2), hatch=True)
    assert spec(f)["plots"][0]["hatch"] is True


def test_remaining_supplied_and_distribution_variants_render():
    figures = [
        viz.stem([1, 2, 1]),
        viz.area([1, 2, 1]),
        viz.bubble([(0, 1, 4), (1, 2, 9)]),
        viz.list_polar([(0, 1), (90, 1)], degrees=True),
        viz.complex_list([1, 1j, -1]),
        viz.abs_arg(w.exp(w.I * x), x=(-4, 4)),
        viz.list_contour([[0, 1], [1, 2]]),
        viz.list_contourf([[0, 1], [1, 2]]),
        viz.sparsity([[1, 0], [0, 1]]),
        viz.rug([1, 2, 3]),
        viz.quantile([1, 2, 3]),
        viz.pp([-1, 0, 1]),
        viz.residual([1, 3, 2], [1, 2, 2]),
        viz.kde2d([(0, 0), (1, 1), (2, 0)], resolution=16),
        viz.joint_plot([(0, 0), (1, 1), (2, 0)]),
        viz.bar([1, 2], horizontal=True),
        viz.stacked_curves([w.sin(x) ** 2, w.cos(x) ** 2], x=(-3, 3)),
    ]
    for f in figures:
        assert "<svg" in f.to_svg()


def test_numpy_datasets_and_integer_graph_ids():
    np = pytest.importorskip("numpy")
    f = viz.list_plot(np.array([[0, 1], [1, np.nan], [2, 3]], dtype=float))
    assert spec(f)["plots"][0]["data"][1][1] is None
    assert meta(viz.graph([0, 1], [(0, 1)]))["layout"] == "circle"


def test_nearly_constant_ranges_have_finite_editable_padding():
    f = viz.abs_arg(w.exp(w.I * x), x=(-4, 4))
    assert all(
        p["figure"]["yrange"][1] - p["figure"]["yrange"][0] > 1e-6
        for p in spec(f)["panels"]
    )
    f = viz.density(w.sin(x) ** 2 + w.cos(x) ** 2, x=(-3, 3), y=(-1, 1), norm="log")
    domain = spec(f)["plots"][0]["color_scale"]["domain"]
    assert domain[0] > 0 and domain[1] / domain[0] > 2
    assert spec(viz.list_plot([None, 1, None, 2]))["plots"][0]["data"][0] == [0, None]


def test_native_core_predicates_and_compatibility_conditions_share_semantics():
    predicate = w.and_(w.lt(x * x + y * y, 1), w.ge(x, 0))
    native = spec(viz.region(predicate, x=(-2, 2), y=(-2, 2)))["plots"][0]
    legacy = spec(
        viz.region(viz.lt(x * x + y * y, 1) & viz.ge(x, 0), x=(-2, 2), y=(-2, 2))
    )["plots"][0]
    assert native["program"]["sources"][0]["expression_hash"] == w.digest(predicate)
    assert native["program"] == legacy["program"]
    assert sorted(b["closed"] for b in native["boundaries"]) == [False, True]
    assert {h["head"] for h in native["program"]["function_semantics"]} >= {
        "and",
        "lt",
        "le",
    }
    for xx, yy, expected in [(0, 0, 1), (-0.5, 0, 0), (2, 0, 0)]:
        assert node_result(native["program"], {w.digest(x): xx, w.digest(y): yy})[
            "outputs"
        ][0] == [expected, 0]


def test_native_piecewise_is_lazy_in_browser_and_creation_range_estimates():
    expression = w.piecewise([(0, w.le(x, 0))], default=w.log(x))
    p = compile_program([expression], [x])
    validate_program(p, [])
    for value, expected in [(-1, 0), (0, 0), (2, math.log(2))]:
        assert evaluate_program(p, {w.digest(x): value})[0].real == pytest.approx(
            expected
        )
        assert node_result(p, {w.digest(x): value})["outputs"][0][0] == pytest.approx(
            expected
        )
    assert "select" in {n["op"] for n in p["instructions"]}
    assert spec(viz.plot(expression, x=(-2, 2)))["plots"][0]["viewport_parameter"]


def test_kleene_logic_handles_invalid_operand_before_dominating_false():
    expression = w.and_(w.lt(w.log(x), 1), w.gt(x, 0))
    p = compile_program([expression], [x])
    assert node_result(p, {w.digest(x): -1})["outputs"][0] == [0, 0]
    assert evaluate_program(p, {w.digest(x): -1}) == [0]
    expression = w.or_(w.lt(w.log(x), 1), w.le(x, 0))
    p = compile_program([expression], [x])
    assert node_result(p, {w.digest(x): -1})["outputs"][0] == [1, 0]


def test_complex_equality_and_native_capability_distinction():
    p = compile_program([w.eq(z, w.I), w.ne(z, w.I)], [z], complex=True)
    assert node_result(p, {w.digest(z): [0, 1]})["outputs"] == [[1, 0], [0, 0]]
    support = viz.function_support()
    assert support["piecewise"]["browser_float64"]
    assert (
        support["Gamma"]["evaluators"]["arb_complex"]
        and not support["Gamma"]["browser_float64"]
    )
    with pytest.raises(ValueError, match="implemented in the core"):
        viz.density(w.gamma(x), x=(1, 2), y=(-1, 1))


@pytest.mark.parametrize(
    "helper", [w.floor, w.ceil, w.sign, lambda q: w.min(q, 1), lambda q: w.max(q, -1)]
)
def test_native_real_scalar_helpers_lower_to_browser(helper):
    expression = helper(x)
    p = compile_program([expression], [x])
    for value in [w.rational(-3, 2), 0, w.rational(3, 2)]:
        expected = float(
            w.evaluate(w.substitute(expression, {x: value}), backend="arb").real
        )
        assert (
            node_result(
                p,
                {
                    w.digest(x): float(value.to_python())
                    if hasattr(value, "to_python")
                    else value
                },
            )["outputs"][0][0]
            == expected
        )
    assert spec(viz.plot(expression, x=(-2, 2)))["schema"] == "wolfsymb.visual/4"
