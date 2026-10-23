"""Property-based invariants (PLAN-V4 §10.6 items 9, 11, 12 and the L0 contract)."""

import hashlib
import os
import subprocess
import sys
import textwrap
import threading

from hypothesis import HealthCheck, assume, given, settings

import wolfsymb as ws
from wolfsymb.errors import DivisionByZeroError, NumericalPrecisionError, UnsupportedDomainError

from .strategies import X, Y, Z, expressions, rational_expressions

settings.register_profile("ci", max_examples=300, deadline=None, derandomize=True,
                          suppress_health_check=[HealthCheck.too_slow])
settings.load_profile("ci")

POINT = {X: ws.rational(3, 7), Y: ws.rational(-5, 4), Z: ws.number(2)}


def numerically_equal(a, b, digits=30):
    """a == b at POINT, exactly when possible, otherwise in ball arithmetic."""
    try:
        va = ws.substitute(a, POINT)
        vb = ws.substitute(b, POINT)
    except DivisionByZeroError:
        assume(False)
    if va == vb:
        return True
    try:
        v = ws.evaluate(va - vb, backend="arb", digits=digits)
    except (UnsupportedDomainError, NumericalPrecisionError, DivisionByZeroError):
        assume(False)
    return abs(complex(v)) < 1e-20


@given(expressions())
def test_canonical_is_idempotent(e):
    assert ws.canonical(e) == e


@given(expressions())
def test_projection_round_trips(e):
    for p in ("surface", "strict", "core", "object"):
        assert ws.parse(ws.to_text(e, p), p) == e, (p, ws.to_text(e, p))


@given(expressions())
def test_mathematica_round_trip(e):
    assert ws.from_mathematica(ws.to_mathematica(e)) == e
    assert ws.from_mathematica(ws.to_mathematica(e, full_form=True)) == e


@given(expressions())
def test_serialization_round_trip_is_stable(e):
    data = ws.serialize(e)
    assert ws.deserialize(data) == e
    assert ws.serialize(ws.deserialize(data)) == data


@given(expressions())
def test_expand_preserves_value(e):
    assert numerically_equal(ws.expand(e), e)


@given(expressions())
def test_expand_is_idempotent_and_canonical(e):
    x = ws.expand(e)
    assert ws.expand(x) == x
    assert ws.canonical(x) == x  # already in L0 form, terms in canonical order


def _terms(e):
    return e.args if e.kind == "add" else [e]


def _distribute(a, b):
    return sum((s * t for s in _terms(a) for t in _terms(b)), ws.number(0))


def _naive_expand(e):
    """Independent oracle: distribute term lists with the L0 builders only."""
    if e.kind == "add":
        return sum((_naive_expand(t) for t in e.args), ws.number(0))
    if e.kind == "mul":
        result = ws.number(1)
        for f in e.args:
            result = _distribute(result, _naive_expand(f))
        return result
    if e.kind == "pow" and e.args[0].kind == "add" and e.args[1].is_number():
        k = e.args[1].to_python()
        if isinstance(k, int) and k > 0:
            base = _naive_expand(e.args[0])
            result = ws.number(1)
            for _ in range(k):
                result = _distribute(result, base)
            return result
    return e


@given(rational_expressions())
def test_expand_matches_naive_distribution(e):
    assert ws.expand(e) == _naive_expand(e)


@given(expressions())
def test_together_preserves_value(e):
    try:
        t = ws.together(e)
    except DivisionByZeroError:
        assume(False)
    assert numerically_equal(t, e)


@given(rational_expressions(), rational_expressions())
def test_together_is_canonical(a, b):
    # Equal rational functions have identical canonical forms.
    try:
        lhs = ws.together(a * b + a)
        rhs = ws.together(ws.expand(a * (b + 1)))
    except DivisionByZeroError:
        assume(False)
    assert lhs == rhs


@given(rational_expressions())
def test_equivalent_agrees_with_canonical_form(e):
    try:
        assert ws.equivalent(e, ws.together(e)) is True
        assert ws.equivalent(ws.expand(e * e), e * e) is True
    except DivisionByZeroError:
        assume(False)


@given(expressions(), expressions())
def test_leibniz_rule(a, b):
    lhs = ws.diff(a * b, X)
    rhs = ws.diff(a, X) * b + a * ws.diff(b, X)
    assert numerically_equal(lhs, rhs)


@given(expressions())
def test_add_and_mul_are_grouping_independent(e):
    assert (e + X) + Y == e + (X + Y)
    assert (e * X) * Y == e * (X * Y)
    assert e * 2 * (X + 1) == e * (2 * (X + 1))


def _digest_script():
    return textwrap.dedent(
        """
        import hashlib, wolfsymb as ws
        x, y, z = ws.symbols("x y z")
        f = ws.function("f", 1)
        es = [ws.expand((x + y + 1)**6), ws.together(1/(x + ws.I) + 1/(y - 2)),
              ws.diff(ws.sin(x*y)**3 * f(x**2), x, 3), ws.sqrt(12)*x + ws.exp(x)*ws.exp(y),
              ws.factor(x**4 - y**4)]
        h = hashlib.sha256()
        for e in es:
            h.update(ws.serialize(e))
            h.update(ws.to_text(e, "core").encode())
        print(h.hexdigest())
        """
    )


def test_determinism_across_processes():
    digests = set()
    for seed in ("0", "1", "12345"):
        env = dict(os.environ, PYTHONHASHSEED=seed)
        out = subprocess.run([sys.executable, "-c", _digest_script()], env=env, capture_output=True,
                             text=True, check=True)
        digests.add(out.stdout.strip())
    assert len(digests) == 1


def test_determinism_across_threads():
    def work():
        x, y = ws.symbols("x y")
        e = ws.expand((x + y + ws.I) ** 12) - ws.together(1 / (x + 1) - 1 / (y + 1))
        return ws.serialize(e)

    reference = work()
    results = [None] * 8

    def run(i):
        results[i] = work()

    threads = [threading.Thread(target=run, args=(i,)) for i in range(8)]
    for t in threads:
        t.start()
    for t in threads:
        t.join()
    assert all(r == reference for r in results)
    assert hashlib.sha256(reference).hexdigest() == hashlib.sha256(work()).hexdigest()


def test_results_do_not_depend_on_thread_count():
    x, y, z, t = ws.symbols("x y z t")
    f = (1 + x + y + z + t) ** 12
    g = (x + ws.I * y + ws.rational(1, 3)) ** 40
    saved = ws.get_threads()
    try:
        outputs = set()
        for n in (1, 2, 4):
            ws.set_threads(n)
            outputs.add(ws.serialize(ws.expand(f * (f + 1))) + ws.serialize(ws.expand(g)))
        assert len(outputs) == 1
    finally:
        ws.set_threads(saved)


# --------------------------------------------------------------------- series

from hypothesis import strategies as st  # noqa: E402

from wolfsymb.errors import WolfSymbError  # noqa: E402


def _analytic(e):
    """Taylor series at 0 to order 5, or skip when the point is singular."""
    try:
        s = ws.series(e, X, 0, 5)
    except (WolfSymbError, DivisionByZeroError):
        assume(False)
    assume(s.prefactor == 1 and s.valuation >= 0)
    return s


@settings(max_examples=150)
@given(expressions(), expressions())
def test_series_of_product_is_product_of_series(a, b):
    sa, sb = _analytic(a), _analytic(b)
    try:
        sab = ws.series(a * b, X, 0, 5)
    except WolfSymbError:
        assume(False)
    # The product may be known to a higher order; compare through order 5.
    d = ws.series((sa * sb).truncate() - sab.truncate(), X, 0, 5).truncate()
    assert ws.equivalent(d, 0) is not False


@settings(max_examples=150)
@given(expressions())
def test_series_derivative_commutes(e):
    s = _analytic(e)
    try:
        ds = ws.series(ws.diff(e, X), X, 0, 4)
    except WolfSymbError:
        assume(False)
    d = ws.series(s.diff().truncate() - ds.truncate(), X, 0, 4).truncate()
    assert ws.equivalent(d, 0) is not False


@settings(max_examples=150)
@given(expressions())
def test_series_approximates_the_function(e):
    """|f(h) - S(h)| = O(h^6): halving h shrinks the error by about 2^6."""
    s = _analytic(e)
    assume(not (ws.free_symbols(e) - {X}))
    t = s.truncate()
    errs = []
    for h in (ws.rational(1, 200), ws.rational(1, 400)):
        try:
            v = ws.evaluate(ws.substitute(e - t, {X: h}), backend="arb", digits=40)
        except (WolfSymbError, DivisionByZeroError):
            assume(False)
        errs.append(abs(complex(v)))
    assert errs[1] <= errs[0] / 16 + 1e-30


@settings(max_examples=200)
@given(expressions())
def test_fast_and_lazy_series_agree(e):
    """Order 30 takes the FLINT fast path (when eligible), order 10 the lazy engine."""
    # The fast path only takes numeric expressions in x; symbolic ones (such as
    # exp(exp(x) pf(x + 3)), whose order-30 coefficient has ~10^5 terms) are
    # covered at low order elsewhere.
    assume(ws.free_symbols(e) <= {X} and "pf(" not in ws.to_text(e))
    try:
        hi = ws.series(e, X, 0, 30)
        lo = ws.series(e, X, 0, 10)
    except (WolfSymbError, DivisionByZeroError):
        assume(False)
    assert hi.prefactor == lo.prefactor
    d = ws.series(hi.truncate() - lo.truncate(), X, 0, 10).truncate() if hi.prefactor == 1 else 0
    assert ws.equivalent(d, 0) is not False


# --------------------------------------------------------------------- search tools

def _args_leaf_count(e):
    """The neural module's LeafCount (wolfsymb_neural.measures) on the rational fragment."""
    if e.kind == "number":
        v = e.to_python()
        return 1 if getattr(v, "denominator", 1) == 1 else 3
    if e.kind == "symbol":
        return 1
    return 1 + sum(_args_leaf_count(a) for a in e.args)


@given(rational_expressions())
def test_leaf_count_matches_neural_module_definition(e):
    assume(not ws.stats(e)["gaussian"])
    assert ws.leaf_count(e) == _args_leaf_count(e)


@given(rational_expressions())
def test_apart_and_collect_preserve_value_and_are_idempotent(e):
    try:
        p = ws.apart(e, X)
        c = ws.collect(e, [X, Y])
    except (WolfSymbError, DivisionByZeroError):
        assume(False)
    assert ws.equivalent(p, e) is True
    assert ws.is_apart(p, X)
    assert ws.equivalent(c, e) is True
    assert ws.is_collected(c, [X, Y])


@given(rational_expressions(), st.data())
def test_merge_terms_and_factor_terms_preserve_value(e, data):
    assume(e.kind == "add" and len(e.args) >= 2)
    k = len(e.args)
    pick = data.draw(st.lists(st.integers(0, k - 1), min_size=2, max_size=k, unique=True))
    op = data.draw(st.sampled_from(["together", "cancel", "expand", "factor_terms"]))
    try:
        m = ws.merge_terms(e, pick, op)
    except (WolfSymbError, DivisionByZeroError):
        assume(False)
    assert ws.equivalent(m, e) is True
    assert ws.equivalent(ws.factor_terms(e), e) is True


@given(rational_expressions(), st.lists(st.integers(-50, 50), min_size=3, max_size=3))
def test_modular_evaluation_agrees_with_exact_values(e, values):
    from fractions import Fraction

    assume(not ws.stats(e)["gaussian"])
    p = 1000003
    point = dict(zip([X, Y, Z], values))
    try:
        exact = ws.substitute(e, point)
    except DivisionByZeroError:
        assume(False)
    assume(exact.is_number())
    v = Fraction(exact.to_python())
    assume(v.denominator % p != 0)
    (mod,) = ws.evaluate_mod(e, [X, Y, Z], [values], p)
    if mod is None:  # a denominator vanished mod p but not over Q: possible only for multiples of p
        return
    assert mod == v.numerator * pow(v.denominator, -1, p) % p


@given(expressions())
def test_paths_round_trip(e):
    def paths(node, prefix, depth):
        yield prefix
        if depth < 3:
            for i, a in enumerate(node.args):
                yield from paths(a, prefix + [i], depth + 1)

    for path in paths(e, [], 0):
        assert ws.replace_at(e, path, ws.subexpr(e, path)) == e
    assert ws.digest(e) == ws.digest(ws.deserialize(ws.serialize(e)))


@given(expressions())
@settings(max_examples=150)
def test_nth_derivative_matches_repeated_derivatives(e):
    # diff(e, x, n) uses Leibniz' rule and ODE recurrences; it must agree
    # with n first derivatives in value.
    r = e
    for _ in range(3):
        r = ws.diff(r, X)
    assert numerically_equal(ws.diff(e, X, 3), r)


@given(expressions(polynomial=True))
@settings(max_examples=150)
def test_collect_preserves_value(e):
    for vs in ([X], [X, Y], [Y, X, Z]):
        assert ws.expand(ws.collect(e, vs)) == ws.expand(e)


@given(expressions())
@settings(max_examples=150)
def test_reverse_mode_gradient_matches_forward(e):
    g = ws.gradient(e, [X, Y, Z])
    for gi, v in zip(g, [X, Y, Z]):
        assert numerically_equal(gi, ws.diff(e, v))
    h = ws.hessian(e, [X, Y])
    assert numerically_equal(h[0][1], ws.diff(ws.diff(e, X), Y))
    assert numerically_equal(h[1][1], ws.diff(e, Y, 2))


def test_parallel_expand_matches_serial():
    x, y, z = ws.symbols("x y z")
    e = ws.add([(x + y + k) ** 5 * (z - k) for k in range(100)])
    saved = ws.get_threads() if hasattr(ws, "get_threads") else 4
    ws.set_threads(1)
    a = ws.expand(e)
    ws.set_threads(8)
    b = ws.expand(e)
    ws.set_threads(saved)
    assert a == b and ws.serialize(a) == ws.serialize(b)
