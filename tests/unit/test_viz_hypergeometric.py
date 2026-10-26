"""HG6 visual analysis of hypergeometric germs (wolfsymb.viz.hypergeometric): figure specs (kinds, layers, data),
checked without rendering."""

import cmath
import math

import numpy as np
import pytest

from wolfsymb import hypergeometric1F1, hypergeometric2F1, hypergeometricU, rational, symbol, viz
from wolfsymb.hypergeom import ContinuationPath, appell_f1, multi_eval
from wolfsymb.viz import hypergeometric as H

z = symbol("z")
F = hypergeometric2F1(1, 1, 2, z)                  # -log(1 - z)/z
G = hypergeometric2F1(rational(1, 3), rational(1, 2), rational(5, 4), z)
GOLD = 2 * math.log(2) - 4j * math.pi              # F(1/2) after one positive loop around z = 1


def scene(fig, kind=None):
    nodes = fig.spec.to_dict()["scene"]
    return [n for n in nodes if kind is None or n["metadata"].get("kind") == kind]


@pytest.fixture(scope="module")
def loop_path():
    return H.hyper_path(F, digits=20, samples=8)


def test_complex_plot_layers_cuts_and_singular_points():
    fig = H.hyper_complex_plot(F, x=(-2, 3), y=(-2, 2), resolution=40)
    spec = fig.spec.to_dict()
    p = spec["plots"][0]
    assert p["kind"] == "field" and p["mode"] == "domain-color"
    assert len(p["grid"]) == 32 and len(p["grid"][0]) == 40 and "imag_grid" in p
    ctx = spec["data_context"]
    assert ctx["status"]["fast"] + ctx["status"]["arb"] == 32 * 40
    assert "continuous from below" in ctx["branch"]
    cuts = scene(fig, "branch_cut")
    assert len(cuts) == 1 and cuts[0]["metadata"]["start"] == [1.0, 0.0] and cuts[0]["points"][1] == [3.0, 0.0]
    sing = {n["metadata"]["point"]: n["metadata"] for n in scene(fig, "singular_point")}
    assert set(sing) == {"0", "1"} and sing["1"]["branch_point"] and not sing["0"]["branch_point"]
    assert sing["1"]["local_exponents"] == ["0", "0"]          # resonant: c - a - b = 0 (a log at z = 1)
    # the values are those of -log(1 - z)/z (one cell)
    xs = -2 + (np.arange(40) + 0.5) * 5 / 40
    ys = -2 + (np.arange(32) + 0.5) * 4 / 32
    zc = xs[7] + 1j * ys[5]
    assert abs(complex(p["grid"][5][7], p["imag_grid"][5][7]) - (-cmath.log(1 - zc) / zc)) < 1e-12


def test_complex_plot_other_heads_and_components():
    u = H.hyper_complex_plot(hypergeometricU(rational(1, 3), rational(1, 2), z), resolution=24, component="abs")
    cut = scene(u, "branch_cut")[0]
    assert cut["metadata"]["direction"] == [-1.0, 0.0] and "from above" in cut["metadata"]["convention"]
    assert u.spec.to_dict()["plots"][0]["mode"] == "density"
    m = H.hyper_complex_plot(hypergeometric1F1(rational(1, 2), rational(3, 2), z), resolution=24)
    assert scene(m, "branch_cut") == [] and len(scene(m, "singular_point")) == 1
    line = H.hyper_plot(G, x=(-1, 0.9), samples=50)
    assert line.spec.to_dict()["schema"] == "wolfsymb.visual/4"


def test_path_golden_monodromy_value(loop_path):
    hp = loop_path
    assert hp.word == ((1, 1),) and r"\gamma_{1}" in hp.word_latex
    assert hp.sheet.describe().startswith("z = 1/2, g[1]")
    assert abs(hp.end_value - GOLD) < 1e-14 * abs(GOLD)
    assert hp.knot_relative.max() < 1e-15
    assert hp.dense_mismatch < 1e-7
    assert abs(hp.values[-1] - GOLD) < 1e-6 * abs(GOLD)
    assert hp.s[0] == 0 and abs(hp.s[-1] - 1) < 1e-12 and np.all(np.diff(hp.s) > 0)
    assert hp.germ != hp.start and hp.germ.point == hp.start.point


def test_plane_draws_path_word_and_certainty(loop_path):
    fig = H.hyper_plane(F, hp=loop_path, resolution=32)
    segs = scene(fig, "path_segment")
    assert len(segs) == len(loop_path.points) - 1
    assert all(s["style"]["stroke"] == "#168574" for s in segs)          # >= 20 digits everywhere: green
    assert scene(fig, "path_direction")
    word = scene(fig, "winding_word")[0]
    assert word["metadata"]["word"] == [[1, 1]] and word["text"] == loop_path.word_latex
    end = scene(fig, "path_end")[0]["metadata"]["value"]
    assert abs(complex(*end) - GOLD) < 1e-13
    assert fig.spec.to_dict()["data_context"]["path"]["sheet"].startswith("z = 1/2")
    assert viz.Figure.from_json(fig.to_json()).spec.digest == fig.spec.digest


def test_values_argument_and_certainty_panels(loop_path):
    values, argf = H.hyper_path_values(loop_path)
    vs = values.spec.to_dict()
    assert vs["schema"] == "wolfsymb.visual/4" and len(vs["plots"]) == 4
    im = vs["plots"][1]["data"]
    assert abs(im[-1][1] - GOLD.imag) < 1e-5
    arg = argf.spec.to_dict()["plots"][0]["data"]
    assert abs(arg[0][1]) < 1e-12 and abs(arg[-1][1] - cmath.phase(GOLD)) < 1e-6   # continuous arg ends at arg F
    cert = H.hyper_certainty(loop_path).spec.to_dict()
    assert cert["plots"][0]["mode"] == "lollipop" and len(cert["plots"][0]["data"]) == len(loop_path.points)


def test_monodromy_matrix_display():
    fig = H.hyper_monodromy_figure(F, 1)
    ctx = fig.spec.to_dict()["data_context"]
    M = np.array([[complex(e[0], e[1]) for e in row] for row in ctx["matrix"]])
    assert np.allclose(M, [[1, 2j * math.pi], [0, 1]], atol=1e-15)
    texts = [n["text"] for n in scene(fig, "monodromy_entry")]
    assert texts == ["1", r"2\pi i", "0", "1"]
    Mg = H.hyper_monodromy_figure(G, 1).spec.to_dict()["data_context"]["matrix"]
    lam = complex(*Mg[1][1][:2])                                       # e^(2 pi i (c - a - b)), c - a - b = 5/12
    assert abs(lam - cmath.exp(2j * math.pi * 5 / 12)) < 1e-15
    with pytest.raises(ValueError):
        H.hyper_monodromy_figure(hypergeometric1F1(1, 2, z))


def test_sheets_after_loops():
    fig = H.hyper_sheets(F, 1, loops=2)
    ctx = fig.spec.to_dict()["data_context"]
    for k in range(-2, 3):
        v = complex(*ctx["values"][str(k)][:2])
        assert abs(v - (2 * math.log(2) - 4j * math.pi * k)) < 1e-14 * max(1, abs(v))
    step = scene(fig, "constant_step")[0]
    assert step["text"] == r"\Delta = -4\pi i"
    assert len(scene(fig, "sheet")) == 5


def test_riemann_reuses_the_complex_laboratory_for_closed_forms():
    fig = H.hyper_riemann(F, path=ContinuationPath.circle(centre=1, through=rational(1, 2), vertices=12))
    spec = fig.spec.to_dict()
    assert spec["data_context"]["method"] == "complex_lab" and spec["data_context"]["closed_form"] == "-log(1 - z) / z"
    assert spec["complex_analysis"]["initial"]["riemann"]["enabled"] is True
    assert len(spec["complex_analysis"]["initial"]["path"]) == 12


def test_riemann_transport_sheets_and_sheet_values():
    pts = np.array([0.5 + 0.5j, -0.5 + 0.7j, 2 + 1j, 0.3 - 0.8j])
    vals = H.sheet_values(F, pts, (0, 1, -1))
    for k, v in vals.items():
        exact = -(np.log(1 - pts) + 2j * math.pi * k) / pts
        assert np.max(np.abs(v - exact) / np.abs(exact)) < 1e-6
    fig = H.hyper_riemann(G, method="transport", sheets=2, resolution=17,
                          path=ContinuationPath.circle(centre=1, through=rational(1, 2), vertices=8))
    spec = fig.spec.to_dict()
    assert spec["schema"] == "wolfsymb.visual/5"
    nodes = spec["three"]["nodes"]
    meshes = [n for n in nodes if n["kind"] == "mesh"]
    assert [m["metadata"]["loops"] for m in meshes] == [0, 1]
    assert any(n["metadata"].get("kind") == "lifted_path" for n in nodes)
    ctx = spec["data_context"]
    assert ctx["method"] == "transport" and ctx["slits"] == [[0.0, 0.0, -1.0, 0.0], [1.0, 0.0, 1.0, 0.0]]
    # no face straddles a slit: every face lies on one side of the real axis outside (0, 1)
    v = np.array(meshes[0]["vertices"])
    for f in meshes[0]["faces"]:
        ys = v[f, 1]
        xs = v[f, 0]
        if ys.min() < 0 < ys.max():
            assert np.all((xs > 0) & (xs < 1))


def test_explorer_document():
    doc = H.hyper_explorer(F, resolution=24, samples=4)
    spec = doc.spec.to_dict()
    assert spec["schema"] == "wolfsymb.visual/3"
    names = [p.get("name") for p in spec["panels"]]
    for n in ("plane", "values", "argument", "certainty", "sheets", "monodromy"):
        assert n in names
    entire = H.hyper_explorer(hypergeometric1F1(rational(1, 2), rational(3, 2), z), resolution=16, samples=4)
    assert "monodromy" not in [p.get("name") for p in entire.spec.to_dict()["panels"]]


def test_appell_f1_slice_values_and_locus():
    X = np.array([0.5, -0.7, 0.9])
    Y = np.array([-1 / 3, 0.4, 0.2])
    V, ok = H.appell_f1_values(1 / 3, 1 / 2, 1 / 4, 3 / 2, X, Y)
    Hs = appell_f1(rational(1, 3), rational(1, 2), rational(1, 4), rational(3, 2))
    for x, y, v in zip(X, Y, V):
        ref = complex(multi_eval(Hs, (rational(*float(x).as_integer_ratio()), rational(*float(y).as_integer_ratio())),
                                 digits=20).value)
        assert abs(v - ref) < 1e-13 * abs(ref)
    assert ok.all()
    doc = H.appell_f1_slice(1 / 3, 1 / 2, 1 / 4, 3 / 2, resolution=21)
    panels = doc.spec.to_dict()["panels"]
    assert [p["name"] for p in panels] == ["real slice", "complex x-plane"]
    real = panels[0]["figure"]
    locus = sorted(n["metadata"]["component"] for n in real["scene"] if n["metadata"].get("kind") == "singular_locus")
    assert locus == ["x = 0", "x = 1", "x = y", "y = 0", "y = 1"]
    assert real["data_context"]["singular_locus"] == ["x", "y", "x - 1", "y - 1", "x - y"]
    cx = panels[1]["figure"]
    pts = [n["metadata"]["point"] for n in cx["scene"] if n["metadata"].get("kind") == "singular_point"]
    assert pts == ["x = 0", "x = 1", "x = y0"]


def test_complex_plot_and_plot_delegate_hypergeometric_heads():
    """Gap 8: viz.complex_plot / complex_density / plot of one hypergeometric head with numeric parameters are drawn
    from fast-path samples (the browser cannot evaluate the heads); 3F2 fills the plane (gap 1)."""
    from wolfsymb import hypergeometricPFQ, viz
    fig = viz.complex_plot(hypergeometric2F1(1, 1, 2, z), x=(-2, 2), y=(-2, 2), resolution=30)
    ctx = fig.spec.to_dict()["data_context"]
    assert ctx["delegated_from"] == "viz.complex_plot" and ctx["status"]["fast"] == 900
    P = hypergeometricPFQ([rational(1, 3), rational(1, 2), rational(1, 4)], [rational(3, 2), rational(7, 4)], z)
    ctx = viz.complex_density(P, x=(-3, 3), y=(-3, 3), resolution=30, norm="log").spec.to_dict()["data_context"]
    assert ctx["delegated_from"] == "viz.complex_density" and ctx["status"]["fast"] == 900
    assert {"inv_z", "ode"} <= set(ctx["methods"])
    line = viz.plot(hypergeometric2F1(1, 1, 2, z), z=(-2, 3))
    d = line.spec.to_dict()
    assert d["data_context"]["delegated_from"] == "viz.plot" and len(d["plots"]) == 2    # Re and Im (cut z > 1)
    assert len(viz.plot(hypergeometric2F1(1, 1, 2, z), z=(-2, 0.9)).spec.to_dict()["plots"]) == 1
    with pytest.raises(ValueError, match="unsupported options: levels"):
        viz.complex_plot(hypergeometric2F1(1, 1, 2, z), x=(-2, 2), y=(-2, 2), levels=5)
    with pytest.raises(ValueError, match="browser lowering"):       # not a single head: unchanged behaviour
        viz.complex_plot(hypergeometric2F1(1, 1, 2, z) + z, x=(-2, 2), y=(-2, 2))
