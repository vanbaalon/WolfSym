"""Integer-relation discovery: candidates, proofs and rejections are distinct."""

import pytest

import wolfsymb as ws
from wolfsymb.relations import check_relation, find_integer_relation, identify, prove_relation

z = ws.zeta
pi = ws.pi


@pytest.mark.parametrize("method", ["lll", "pslq"])
def test_zeta21_is_found_and_proved(method):
    r = find_integer_relation([z(2, 1), z(3)], digits=50, method=method)
    assert r.status == "candidate" and r.coefficients == [1, -1]
    assert prove_relation([z(2, 1), z(3)], r.coefficients).status == "proved"
    with pytest.raises(TypeError):
        bool(r)  # a candidate is not a truth value


def test_identify_with_proof():
    e, rel, proof = identify(z(4, 2), [z(3) ** 2, pi**6], digits=60)
    assert e == z(3) ** 2 - 4 * pi**6 / 2835 and rel.status == "candidate" and proof.status == "proved"
    e, rel, proof = identify(ws.mzv(-2, 1), [z(3)], digits=40)
    assert e == z(3) / 8 and proof.status == "proved"


def test_irreducible_has_no_relation():
    # zeta(5, 3) is a Data Mine basis element: no relation with zeta(3) zeta(5) and pi^8
    e, rel, proof = identify(z(5, 3), [z(3) * z(5), pi**8], digits=80)
    assert e is None and rel.status == "not_found"


def test_gaussian_coefficients():
    v = [ws.parse("eta(I, 3, 2)"), z(3, 2)]
    assert find_integer_relation(v, digits=40).status == "not_found"
    r = find_integer_relation(v, digits=40, gaussian=True)
    assert r.status == "candidate" and prove_relation(v, r.coefficients).status == "proved"


def test_insufficient_precision_is_reported():
    vals = [z(w) for w in range(2, 14)]
    assert find_integer_relation(vals, digits=20, max_coeff=10**12).status == "insufficient_precision"


def test_rejection_is_a_proof_of_inequality():
    assert check_relation([z(2, 1), z(3)], [1, -2]).status == "rejected"
    assert check_relation([z(2, 1), z(3)], [1, -1]).status == "consistent"


def test_unproved_is_not_rejected():
    p = prove_relation([pi, ws.E], [1, -1])
    assert p.status == "unproved" and p.residual is not None
