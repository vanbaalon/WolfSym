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


@pytest.mark.parametrize("text", ["(1+x+y)^12*(1-x+2*y)^3", "(f(1)+f(2)*x+sqrt(z))^6*(1+I*x)", "(a+b)^5 + (a-b)^5 + 3",
                                  "(x+y)^3 - (x+y)^3", "(x^(1/3)+y)^5*(y-1)", "x*(x+1)^-1*(y+2)^4", "7"])
@pytest.mark.parametrize("fmt", ["text", "mathematica"])
def test_expand_to_file_spills_and_merges(tmp_path, text, fmt):
    """A4: with a tiny memory limit the terms go to sorted run files and are merged; the file sums to expand()."""
    e = api.parse(text)
    out = tmp_path / "terms.txt"
    r = api.expand_to_file(e, out, memory=200, format=fmt)
    assert api.digest(api.load_terms(out, format=fmt)) == api.digest(api.expand(e))
    if text.startswith("(1+x+y)^12"):
        assert r["runs"] > 1 and r["spilled_terms"] > r["terms"]       # merged runs, equal monomials added
    assert not [p for p in tmp_path.iterdir() if p.name.startswith("wolfsymb-run")]   # run files removed


def test_expand_to_file_large(tmp_path):
    """10^5 terms over 400 atoms through a 1 MB limit: several runs, the same sum as in memory."""
    f, g = api.function("f", 1), api.function("g", 1)
    x, y = api.symbol("x"), api.symbol("y")
    a = api.add(*[f(api.number(i)) * x ** i for i in range(320)])
    b = api.add(*[g(api.number(j)) * y ** j for j in range(320)])
    r = api.expand_to_file(a * b, tmp_path / "big.txt", memory="1MB")
    assert r["terms"] == 320 * 320 and r["runs"] >= 2
    assert api.digest(api.load_terms(tmp_path / "big.txt")) == api.digest(api.expand(a * b))


def test_paging_and_collect_scale():
    """A5: terms() pages without listing every term; collect groups in linear time (hash per power)."""
    import time
    f = api.function("f", 1)
    x, y = api.symbol("x"), api.symbol("y")
    s = api.add(api.number(3), *[f(api.number(i)) * x ** i + f(api.number(-i)) * y * x ** i for i in range(1, 60001)])
    assert [str(t) for t in api.terms(s, 0, 2)] == [str(t) for t in list(s.args)[:2]]
    assert [str(t) for t in api.terms(s, api.term_count(s) - 2, 5)] == [str(t) for t in list(s.args)[-2:]]
    assert api.terms(api.parse("3 + x + 2*y"), 1, 1) == [api.parse("x")]
    t0 = time.perf_counter()
    c = api.collect(s, [x])
    assert time.perf_counter() - t0 < 5 and api.term_count(c) == 60001
    assert api.describe(s)["preview"].endswith("...")
