"""Fixes from the reference agents' reports (heatmap options, error bars, kde2d, series sides, matrixExp)."""

import io

import pytest

import wolfsymb as w
from wolfsymb import viz
from wolfsymb.script import run_text


def one(src):
    out = io.StringIO()
    run_text(src + "\n", out=out)
    return out.getvalue().strip().splitlines()[-1].strip()


def test_heatmap_labels_and_mask():
    p = viz.heatmap([[1, 2], [3, 4]], mode="contour", labels=True, mask=[[False, True], [False, False]]).spec.to_dict()["plots"][0]
    assert p["contour_labels"] is True and p["grid"][0][1] is None
    with pytest.raises(ValueError, match="shape"):
        viz.heatmap([[1, 2]], mask=[[True]])


def test_list_plot_error_bars_from_a_list():
    p = viz.list_plot([1, 2, 3], errors=[0.1, 0.2, (0.1, 0.3)]).spec.to_dict()["plots"][0]
    assert p["errors"] == {"y": [[0.1, 0.1], [0.2, 0.2], [0.1, 0.3]]}


def test_kde2d_resolution_message():
    with pytest.raises(ValueError, match="between 16 and 64"):
        viz.kde2d([(0, 0), (1, 1), (2, 0)], resolution=8)


def test_atan_series_from_the_left():
    x = w.symbol("x")
    assert str(w.series(w.atan(1 / x), x, 0, 3, side=-1)).startswith("-pi / 2")
    assert str(w.series(w.atan(1 / x**2), x, 0, 3, side=-1)).startswith("pi / 2")
    assert w.limit(w.atan(1 / x), x, 0, direction="-") == -w.pi / 2


def test_matrix_exp_without_radicals_for_square_discriminants():
    assert one("matrixExp({{0, w}, {-w, 0}})") == "{{cos(w), sin(w)}, {-sin(w), cos(w)}}"
    assert one("eigenvalues({{0, w}, {-w, 0}})") == "{-I * w, I * w}"
    assert one("eigenvalues({{a, b}, {b, a}})") == "{a - b, a + b}"


def test_divergent_endpoint_is_reported_not_returned():
    x = w.symbol("x")
    with pytest.raises(w.errors.UnsupportedDomainError, match="diverges at 0"):
        w.integrate(w.log(x) / x, x, 0, 1)
    assert w.integrate(w.log(x), x, 0, 1) == -1
