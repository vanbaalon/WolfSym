import pytest

from wolfsymb import function, symbols


@pytest.fixture
def scalars():
    x, y, z = symbols("x y z")
    return dict(x=x, y=y, z=z, f=function("f", 1), h=function("h", 2))
