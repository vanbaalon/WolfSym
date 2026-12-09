"""Very long sums: parsed without deep recursion (a 23 MB sum used to overflow the stack), and added by merging
the sorted term runs (same result as a full sort)."""

from wolfsymb import api, symbol


def test_long_sums_parse_in_both_dialects():
    n = 200_000
    mma = " + ".join(f"{k}*x^{k}" for k in range(1, n)) + " - y"
    e = api.from_mathematica(mma)
    assert len(api.to_mathematica(e)) > len(mma) // 2
    surf = " + ".join(f"{k} * x^{k}" for k in range(1, 3000)) + " - y"
    assert api.parse(surf, "surface") == api.from_mathematica(" + ".join(f"{k}*x^{k}" for k in range(1, 3000)) + " - y")


def test_adding_sums_merges_runs_in_canonical_order():
    x, y = symbol("x"), symbol("y")
    a = sum((k * x**k for k in range(1, 400)), api.from_mathematica("0"))
    b = sum((k * y**k for k in range(1, 300)), api.from_mathematica("0"))
    s1 = a + b + x * y
    s2 = api.from_mathematica(api.to_mathematica(s1))
    assert s1 == s2 and api.to_mathematica(s1) == api.to_mathematica(s2)
    assert (a + b) - a == b
