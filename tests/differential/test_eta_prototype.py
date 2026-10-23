"""η-module against the Mathematica prototype QSCWeakCoupling2.m: Sigma and
stuffle on random inputs (tests/differential/eta_proto). The prototype's
outputs are produced locally (proto.wl) and not distributed; without them the
test is skipped."""

import pytest

from tests.differential.eta_proto.cases import HERE, check

pytestmark = pytest.mark.skipif(not (HERE / "proto_out.json").exists(), reason="prototype outputs not available")


def test_agrees_with_prototype():
    agree, zero_modes, outside, bad = check()
    assert not bad
    assert agree >= 90
