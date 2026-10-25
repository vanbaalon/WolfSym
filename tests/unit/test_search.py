"""Help search quality (reference.search: exact names and aliases, BM25 with stems and synonyms, typos)."""

import pytest

import wolfsymb as w


@pytest.mark.parametrize("query, expected, within", [
    ("Integrate", "integrate", 1),             # a Mathematica name
    ("integrat", "integrate", 1),              # a typo
    ("natural logarithm", "log", 1),
    ("partial fractions", "apart", 1),
    ("definite integral", "integrate", 1),
    ("matrix exponential", "matrixExp", 1),
    ("solve ode", "dsolve", 3),                # a synonym
    ("differential equation", "dsolve", 1),
    ("plot a surface", "plot3d", 2),
    ("histogram", "viz.histogram", 1),
    ("gamma function", "gamma", 1),
    ("taylor series", "series", 5),
])
def test_search_ranks_the_expected_function(query, expected, within):
    names = [n for n, _ in w.search(query, limit=within)]
    assert expected in names, (query, names)
