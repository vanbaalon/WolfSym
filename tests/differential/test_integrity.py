"""Recorded Mathematica results answer exactly the current cases (audit A8)."""

import pytest

from .integrity import HERE, PAIRS, load_results


@pytest.mark.parametrize("cases,results", PAIRS)
def test_results_are_stamped_and_complete(cases, results):
    load_results(HERE / results, HERE / cases)
