"""Set-valued evaluation over boxes (GFX-CORE-007), kept apart from point evaluation."""

import numpy as np

import wolfsymb as w

x, y, z = w.symbols("x y z")
r, I, pi = w.rational, w.I, w.pi
S = {name: k for k, name in enumerate(w.BOX_STATUS)}


def sample(e, var_ranges, n=41):
    """Values of e on a grid (exact rational points) for containment checks."""
    vals = []
    grids = [[lo + (hi - lo) * r(k, n - 1) for k in range(n)] for lo, hi in var_ranges]
    for a in grids[0]:
        for b in (grids[1] if len(grids) > 1 else [None]):
            sub = {x: a} if b is None else {x: a, y: b}
            vals.append(float(w.evaluate(w.substitute(e, sub), backend="arb", digits=15).real))
    return np.array(vals)


def test_polynomial_boxes_enclose_and_tighten_under_subdivision():
    p = x ** 3 - 2 * x * y + y ** 2
    box = [(r(-1, 2), 1), (0, r(3, 2))]
    res = w.evaluate_box([p], [x, y], [box])
    assert res.status_name(0, 0) == "certified"
    lo, hi = res.bounds(0, 0)
    v = sample(p, [(r(-1, 2), 1), (0, r(3, 2))])
    assert lo <= v.min() and v.max() <= hi
    width = hi - lo
    cells = [[(r(-1, 2) + r(3, 8) * i, r(-1, 2) + r(3, 8) * (i + 1)), (r(3, 8) * j, r(3, 8) * (j + 1))]
             for i in range(4) for j in range(4)]
    sub = w.evaluate_box([p], [x, y], cells)
    assert (sub.status == S["certified"]).all()
    assert min(sub.lower[:, 0]) >= lo and max(sub.upper[:, 0]) <= hi        # the union is inside the whole
    assert max(sub.upper[:, 0] - sub.lower[:, 0]) < width / 2              # each piece is tighter


def test_point_boxes_agree_with_point_evaluation():
    e = w.exp(x) * w.sin(y) + w.atan2(y, x)
    res = w.evaluate_box([e], [x, y], [[r(1, 3), r(2, 5)]])
    lo, hi = res.bounds(0, 0)
    v = float(w.evaluate(w.substitute(e, {x: r(1, 3), y: r(2, 5)}), backend="arb").real)
    assert lo <= v <= hi and hi - lo < 1e-15


def test_denominator_zero_crossings_are_unknown_not_values():
    res = w.evaluate_box([1 / (x - y), 1 / (x - y)], [x, y], [[(0, 1), (r(1, 2), 2)], [(0, 1), (2, 3)]])
    assert res.status_name(0, 0) == "unknown" and "pole" in res.message(0, 0)
    assert res.status_name(1, 0) == "certified"
    lo, hi = res.bounds(1, 0)
    assert lo <= -1 / 1 and -1 / 3 <= hi and hi < 0                          # 1/(x - y) in [-1, -1/3]
    res = w.evaluate_box([w.log(x), w.arg(x)], [x], [[(-1, 1)]])
    assert res.status.tolist() == [[S["unknown"], S["unknown"]]]             # log(0), arg(0) in the box


def test_complex_cuts_enclose_both_sides():
    res = w.evaluate_box([w.log(z), w.arg(z), w.sqrt(z)], [z], [[(-2 - 1j, -1 + 1j)], [(1 + 1j, 2 + 2j)]])
    (re_lo, re_hi), (im_lo, im_hi) = res.bounds(0, 0)
    assert im_lo <= -np.pi + 1e-9 and np.pi - 1e-9 <= im_hi                  # across the cut: both sides
    lo, hi = res.bounds(0, 1)
    assert lo <= -2.6 and 2.6 <= hi
    (re_lo, re_hi), (im_lo, im_hi) = res.bounds(1, 0)                         # away from the cut: tight
    assert 0.34 < re_lo and re_hi < 1.04 and 0.46 < im_lo and im_hi < 1.11


def test_dependency_overestimation_is_flagged():
    res = w.evaluate_box([x * (1 - x), x * y], [x, y], [[(0, 1), (0, 1)]])
    assert res.dependency == [True, False]
    lo, hi = res.bounds(0, 0)
    assert lo <= 0 and 0.25 <= hi and hi - lo > 0.25 * 2                     # true range [0, 1/4]


def test_piecewise_floor_and_sign_give_hulls():
    pw = w.piecewise([(-1, w.lt(x, 0))], default=x)
    res = w.evaluate_box([pw, w.floor(x), w.round(x), w.sign(x), w.unitStep(x)], [x],
                         [[(-1, 1)], [(r(1, 4), r(3, 4))], [(0, 1)]])
    lo, hi = res.bounds(0, 0)                                                # both branches may be chosen
    assert -1 - 1e-8 < lo <= -1 and 1 <= hi < 1 + 1e-8                       # (outward by an ulp)
    assert res.bounds(0, 1) == (-1.0, 1.0) and res.bounds(0, 3) == (-1.0, 1.0) and res.bounds(0, 4) == (0.0, 1.0)
    assert res.bounds(1, 1) == (0.0, 0.0) and res.bounds(1, 2) == (0.0, 1.0) and res.bounds(1, 3) == (1.0, 1.0)
    assert res.bounds(2, 1) == (0.0, 1.0) and res.bounds(2, 3) == (0.0, 1.0)


def test_corner_signs_do_not_certify_a_cell():
    f = (x - r(1, 2)) ** 2 - r(1, 100)                                      # positive at both ends of [0, 1]
    corners = [float(w.substitute(f, {x: v}).to_python()) for v in (0, 1)]
    assert min(corners) > 0
    lo, hi = w.evaluate_box([f], [x], [[(0, 1)]]).bounds(0, 0)
    assert lo <= 0 <= hi                                                     # the bound cannot exclude a zero
    lo, hi = w.evaluate_box([f], [x], [[(r(8, 10), 1)]]).bounds(0, 0)
    assert lo > 0                                                            # a certified zero-free cell


def test_resource_exhaustion_and_unsupported():
    cells = [[(r(k, 1000), r(k + 1, 1000))] for k in range(1, 900)]
    res = w.evaluate_box([w.hpl(x, 0, 1, 1)], [x], cells, time_limit=0.05)
    c = res.counts()
    assert c["unresolved"] > 0 and c["certified"] > 0
    st = res.status[:, 0]
    k = int((st == S["certified"]).sum())
    assert (st[:k] == S["certified"]).all() and (st[k:] == S["unresolved"]).all()
    f = w.function("f", 1)
    res = w.evaluate_box([f(x), w.floor(z)], [x, z], [[(0, 1), (1 + 1j, 2 + 2j)]])
    assert res.status_name(0, 0) == "unsupported" and res.status_name(0, 1) == "domainInvalid"
