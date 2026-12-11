"""Term streams (open-items plan A2/A5, cpp/stream/terms.cpp): the same L0 result as the dense expansion, and the
automatic switch in expand() for expressions with many generators."""

import random

import pytest

from wolfsymb import _core, api

CASES = ["(1+x)^5", "(x+y)*(x-y)", "(1+x)^3*(1-x)^2/y", "(a+b)^2/(1+x)^2 + (x+1)^3", "(f(1)+f(2)*x)^4*(g(x)+1)",
         "(sqrt(2)+sqrt(3))^4", "(sqrt(x)+1)^3", "(1+I*x)^4", "(x^(1/3)+y)^3", "x*(x+1)^-1*(y+2)^2",
         "(exp(x)+log(y)+sin(z))^3", "(2*x+3/4*y)^6 - (2*x+3/4*y)^6", "((x+y)^2+1)^2", "(x+y+z)^7*(x-1)",
         "pi*(1+pi)^2", "(x^-1+y)^3", "(a*b+c)^3*(a-b)", "f(x+1)*(1+x)^2", "(x+y)^2*(x+y)^-1", "3", "x",
         "(1+2*I)*(x+I)^3", "0*(x+1)^2", "(x - x)*(y+1)"]


@pytest.mark.parametrize("text", CASES)
def test_stream_equals_dense(text):
    e = api.parse(text)
    r, st = _core.stream_expand(e)
    assert api.digest(r) == api.digest(api.expand(e))
    assert {"atoms", "terms", "peak_terms", "products", "bytes", "seconds_streams", "seconds_output"} <= set(st)


def test_random_sums_against_dense():
    rnd = random.Random(11)
    atoms = ["x", "y", "z", "f(1)", "g(x)", "log(y)", "sqrt(z)", "1/(1+x)", "I", "pi"]
    for _ in range(120):
        def summand():
            return "+".join(f"{rnd.randint(-3, 3)}/{rnd.randint(1, 4)}*{rnd.choice(atoms)}^{rnd.randint(-2, 3)}"
                            for _ in range(rnd.randint(1, 4)))
        text = "*".join(f"({summand()})^{rnd.randint(1, 3)}" for _ in range(rnd.randint(1, 3)))
        e = api.parse(text)
        assert api.digest(_core.stream_expand(e)[0]) == api.digest(api.expand(e)), text


def test_expand_switches_to_streams_for_many_generators():
    """(Σ_i f(i) x^i)(Σ_j g(j) y^j) over 400 atoms: the dense path needed kilobytes per term."""
    f, g = api.function("f", 1), api.function("g", 1)
    x, y = api.symbol("x"), api.symbol("y")
    n = 200
    a = api.add(*[f(api.number(i)) * x ** i for i in range(n)])
    b = api.add(*[g(api.number(j)) * y ** j for j in range(n)])
    r = api.expand(a * b)
    assert api.term_count(r) == n * n
    assert api.digest(r) == api.digest(_core.stream_expand(a * b)[0])
    # few generators stay on the dense kernels: same result either way
    s = api.parse("(1+x+y+z)^12")
    assert api.digest(api.expand(s)) == api.digest(_core.stream_expand(s)[0])


def test_same_result_for_every_thread_count():
    """A3: parallel multiplication (hash shards) and the parallel direct output give the same L0 sum at 1 and 8
    threads, also with a constant term and repeated monomials that must merge."""
    f, g = api.function("f", 1), api.function("g", 1)
    x, y = api.symbol("x"), api.symbol("y")
    n = 300
    a = api.add(*[f(api.number(i)) * x ** i for i in range(n)])
    b = api.add(*[g(api.number(j)) * y ** (j % 37) for j in range(n)] + [api.number(3)])
    e = a * b + api.parse("7 + log(x)")
    digests = set()
    before = _core.get_threads()
    try:
        for th in (1, 2, 8):
            _core.set_threads(th)
            digests.add(api.digest(_core.stream_expand(e)[0]))
    finally:
        _core.set_threads(before)
    assert len(digests) == 1
    # an atom sharing a base with another (x and sqrt(x)) takes the general path: still the dense result
    s = api.add(*[f(api.number(i)) * api.parse("sqrt(x)") ** (i % 3) * api.symbol("x") ** (i % 5) for i in range(5000)])
    t = s * (1 + api.symbol("x"))
    assert api.digest(_core.stream_expand(t)[0]) == api.digest(api.expand(t))
