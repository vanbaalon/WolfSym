"""zeta_reduce against the Data Mine reductions through weight 13 (the z13 table
of the QSC prototype packages QSCToolsV7-V9, where z[s1, ..., sk] is written in
reverse index order: z[1, 1, 4, 6] = zeta(6, 4, 1, 1)).

The table is not distributed with WolfSymb; set WOLFSYMB_Z13 to its path (the
default is the prototype's location) or the test is skipped.
"""

import os
import re

import pytest

import wolfsymb as ws

Z13 = os.environ.get(
    "WOLFSYMB_Z13",
    os.path.expanduser("~/Dropbox/IntegrabilityProjects/2025 Fishnet Regge/Simon/HigherLandM/z13.m"),
)

pytestmark = pytest.mark.skipif(not os.path.exists(Z13), reason="z13 table not available")


def _mma(rhs: str) -> str:
    def word(m):
        s = list(reversed(m.group(1).split(",")))
        return f"Zeta[{s[0]}]" if len(s) == 1 else "MZV[" + ",".join(s) + "]"
    return re.sub(r"z\[([\d,]+)\]", word, rhs)


def _rules():
    text = open(Z13).read().strip()
    assert text[0] == "{" and text[-1] == "}"
    out = []
    for rule in re.split(r",(?=z\[)", text[1:-1]):
        lhs, rhs = rule.split("->", 1)
        w = tuple(reversed([int(x) for x in re.match(r"z\[([\d,]+)\]", lhs).group(1).split(",")]))
        if w[0] < 2 or "z[1]" in rhs:  # divergent words (stuffle-regularised in the table)
            continue
        out.append((w, rhs))
    return out


def test_reductions_match_datamine():
    rules = _rules()
    assert len(rules) > 2000
    bad = []
    for w, rhs in rules:
        ours = ws.zeta_reduce(ws.zeta(*w), even_basis="zeta")
        theirs = ws.zeta_reduce(ws.from_mathematica(_mma(rhs)), even_basis="zeta")
        if ws.expand(ours - theirs) != 0:
            bad.append((w, ours, theirs))
    assert not bad, bad[:3]


def test_basis_is_datamine():
    assert [w for w in ws.zeta_basis(13)] == [(2,), (3,), (5,), (7,), (5, 3), (9,), (7, 3), (11,), (5, 3, 3), (9, 3),
                                              (6, 4, 1, 1), (13,), (7, 3, 3), (5, 5, 3)]
