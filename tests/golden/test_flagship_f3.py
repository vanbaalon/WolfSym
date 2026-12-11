"""Flagship F3 (PLAN-V4 §2.6, §3.13): the Gauss-Bonnet (Lanczos) tensor vanishes identically in D = 4 and not in
symbolic D, with evidence both ways.

H_ab = R R_ab - 2 R_ac R^c_b - 2 R_acbd R^cd + R_acde R_b^cde - 1/4 g_ab (R^2 - 4 R_cd R^cd + R_cdef R^cdef)
(Lanczos 1938; Lovelock 1971). Below five dimensions it is a consequence of antisymmetrising over D + 1 indices, so
tensor_equal returns a checked certificate; in D = 5 and in symbolic D it returns a witness: an exact algebraic
curvature tensor (sums of Kulkarni-Nomizu products, every Riemann symmetry and the first Bianchi identity) with a
nonzero component. The Gauss-Bonnet scalar itself is zero only up to D = 3.
"""

from fractions import Fraction
from itertools import product

import pytest

from wolfsymb import api
from wolfsymb.tensor import (check_certificate, cyclic_identity, index_space, riemann_symmetry, symmetric,
                             tensor_components, tensor_equal, tensor_head, tensor_reduce, tensor_witness)
from wolfsymb.tensor import _random_curvature

D = api.symbol("D")


def setup(dim):
    space = index_space("L", dim=dim)
    R = tensor_head("R", [space] * 4, riemann_symmetry(), identities=[cyclic_identity()])
    return space, R


def lanczos(space, R):
    g = space.metric
    a, b, c, d, e, f, p, q, r, s = space.indices("a b c d e f p q r s")
    ric = lambda i, j, k: R(k, i, -k, j)
    return (R(r, s, -r, -s) * ric(-a, -b, c) - 2 * ric(-a, -c, d) * ric(c, -b, e)
            - 2 * R(-a, -c, -b, -d) * ric(c, d, e) + R(-a, -c, -d, -e) * R(-b, c, d, e)
            - Fraction(1, 4) * g(-a, -b) * (R(p, q, -p, -q) * R(r, s, -r, -s)
                                            - 4 * ric(-c, -d, e) * ric(c, d, f) + R(c, d, e, f) * R(-c, -d, -e, -f)))


def gauss_bonnet_scalar(space, R):
    c, d, e, f, p, q, r, s = space.indices("c d e f p q r s")
    ric = lambda i, j, k: R(k, i, -k, j)
    return (R(p, q, -p, -q) * R(r, s, -r, -s) - 4 * ric(-c, -d, e) * ric(c, d, f)
            + R(c, d, e, f) * R(-c, -d, -e, -f))


@pytest.mark.parametrize("dim", [2, 3, 4])
def test_lanczos_vanishes_with_a_certificate(dim):
    space, R = setup(dim)
    H = lanczos(space, R)
    r = tensor_equal(H)
    assert r["equal"] is True and r["trust"] == "certified"
    assert check_certificate(H, tensor_reduce(H), r["certificate"])
    if dim == 4:      # one antisymmetrisation over five indices does it
        assert any(desc[0] == "dimension" for _, _, desc in r["certificate"])


@pytest.mark.parametrize("dim", [5, D])
def test_lanczos_does_not_vanish_with_a_witness(dim):
    space, R = setup(dim)
    H = lanczos(space, R)
    r = tensor_equal(H)
    assert r["equal"] is False
    w = r["witness"]
    assert w["dimension"] == 5 and w["value"] != 0
    # the witness checked independently: rebuild the arrays from its seed, check the curvature identities, recompute
    import random
    arr = _random_curvature(5, random.Random(w["seed"]))
    n = 5
    for i, j, k, l in product(range(n), repeat=4):
        assert arr[i][j][k][l] == -arr[j][i][k][l] == -arr[i][j][l][k] == arr[k][l][i][j]
        assert arr[i][j][k][l] + arr[i][k][l][j] + arr[i][l][j][k] == 0           # first Bianchi identity
    space5, R5 = setup(5)
    comps = tensor_components(lanczos(space5, R5), {"R": arr}, 5, [[int(i == j) for j in range(5)] for i in range(5)])
    assert comps[w["component"]] == w["value"]


def test_gauss_bonnet_scalar():
    for dim in (2, 3):
        space, R = setup(dim)
        assert tensor_equal(gauss_bonnet_scalar(space, R))["equal"] is True
    for dim in (4, D):
        space, R = setup(dim)
        r = tensor_equal(gauss_bonnet_scalar(space, R))
        assert r["equal"] is False and r["witness"]["dimension"] == 4


def test_soundness_no_witness_for_true_identities():
    """True identities (cyclic, pair symmetry inside a contraction) are proved and never get a witness."""
    space, R = setup(D)
    a, b, c, d = space.indices("a b c d")
    cyclic = R(a, b, c, d) + R(a, c, d, b) + R(a, d, b, c)
    assert tensor_equal(cyclic)["equal"] is True
    assert tensor_witness(cyclic) is None
    space4, R4 = setup(4)
    assert tensor_witness(lanczos(space4, R4)) is None


def test_unknown_when_no_sampler():
    """A head with a multi-term identity the sampler does not handle: never a false "not equal"."""
    space = index_space("L", dim=4)
    T = tensor_head("T", [space] * 3, None, identities=[[(1, (0, 1, 2)), (1, (1, 2, 0)), (1, (2, 0, 1))]])
    a, b, c = space.indices("a b c")
    r = tensor_equal(T(a, b, c) - T(b, a, c))
    assert r["equal"] in (None, True)
    S = tensor_head("S", [space] * 2, symmetric(2))
    r2 = tensor_equal(S(a, b) - S(b, a))
    assert r2["equal"] is True
    A = tensor_head("A", [space] * 2)
    r3 = tensor_equal(A(a, b) - A(b, a))
    assert r3["equal"] is False and r3["witness"]["dimension"] == 4
