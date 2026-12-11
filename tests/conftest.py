import pytest

from wolfsymb import function, symbols


@pytest.fixture
def scalars():
    x, y, z = symbols("x y z")
    return dict(x=x, y=y, z=z, f=function("f", 1), h=function("h", 2))


@pytest.fixture(autouse=True, scope="module")
def _isolated_mpmath_precision():
    """Every test module leaves mpmath's precision as it found it (a module whose tests set mp.dps would otherwise
    change the numbers of the modules after it, e.g. test_konishi after test_golden). Module scope: a module may set
    the precision once for all its tests."""
    try:
        import mpmath
    except ImportError:
        yield
        return
    saved = (mpmath.mp.prec, mpmath.mp.pretty)
    try:
        yield
    finally:
        mpmath.mp.prec, mpmath.mp.pretty = saved
