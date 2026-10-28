"""Differential tests of the C++ zero tests, sign/interval oracle, trigonometric identity decisions and sum cancellation
(cpp/zerotest, core plan wave 10, W10-2) against their Python references (zerotest.py, assumptions.py, trig.py,
simprules.holds, simpsearch.cancel_sums).

pytest runs a few hundred generated cases per function. The full fuzz (>= 20 000 cases per function, in parallel):

    .venv/bin/python tests/unit/test_cpp_zerotest_parity.py --cases 20000 --jobs 12 [--out report.json]

Every case is evaluated with the C++ path on and with the Python reference (wolfsymb._native.set_enabled(False)), the
per-call caches cleared before each side. A difference in verdict (True/False/None, rung, returned expression) is a
failure; a case where C++ says True and the Python reference does not is reported separately.
"""
from __future__ import annotations

import json
import random
import sys
import time

import pytest

import wolfsymb as w
from wolfsymb import _native, api
from wolfsymb import simprules, simpsearch, trig, zerotest
from wolfsymb.assumptions import Assumptions
from wolfsymb.errors import AssumptionError

pytestmark = pytest.mark.skipif(not hasattr(w._core, "zt_zero_test"), reason="extension without cpp/zerotest")

# ------------------------------------------------------------------------------------------------ generators

SYMS = {
    "x": api.symbol("x"),
    "y": api.symbol("y", real=True),
    "p": api.symbol("p", positive=True),
    "n": api.symbol("n", negative=True),
    "k": api.symbol("k", integer=True),
    "q": api.symbol("q", nonnegative=True),
    "u": api.symbol("u", nonzero=True, real=True),
    "a": api.symbol("a"),
    "b": api.symbol("b"),
    "c": api.symbol("c"),
}
ATOMS = ["x", "y", "p", "n", "k", "q", "u", "a", "b", "c", "1", "2", "3", "1/2", "-1", "I", "pi", "sqrt(2)", "sqrt(3)",
         "2^(1/3)", "sqrt(5)"]
UNARY = ["sin", "cos", "tan", "exp", "log", "sinh", "cosh", "tanh", "sqrt", "abs", "sec", "cot", "csc", "atan"]
TRIG_ARGS = ["X", "Y", "2*X", "X + Y", "X - Y", "3*Y", "pi/3", "pi/5", "pi/7", "X + pi/4", "2*pi/9", "I*X", "X/2"]
# identities (zero) and near-identities in the placeholders X, Y
TEMPLATES = ["sin(X)^2 + cos(X)^2 - 1", "cos(2*X) - cos(X)^2 + sin(X)^2", "tan(X)*cos(X) - sin(X)",
             "cosh(X)^2 - sinh(X)^2 - 1", "sin(X + Y) - sin(X)*cos(Y) - cos(X)*sin(Y)", "exp(X)*exp(Y) - exp(X + Y)",
             "log(X*Y) - log(X) - log(Y)", "sqrt(X^2) - X", "sec(X)^2 - tan(X)^2 - 1", "2*sin(X)*cos(X) - sin(2*X)",
             "cos(pi/5) - (1 + sqrt(5))/4", "sin(pi/7)*sin(2*pi/7)*sin(3*pi/7) - sqrt(7)/8",
             "(sqrt(2) + sqrt(3))^2 - 5 - 2*sqrt(6)", "Gamma(X + 1) - X*Gamma(X)", "atan(1) - pi/4",
             "exp(I*X) - cos(X) - I*sin(X)", "cot(X) - cos(X)/sin(X)", "tanh(X) - sinh(X)/cosh(X)",
             "cos(X)^4 - sin(X)^4 - cos(2*X)", "sin(3*X) - 3*sin(X) + 4*sin(X)^3", "cos(pi/9)*cos(2*pi/9)*cos(4*pi/9) - 1/8",
             "sqrt(3 - sqrt(5)) + sqrt(3 + sqrt(5)) - sqrt(10)", "abs(X*Y) - abs(X)*abs(Y)", "exp(log(X)) - X",
             "log(exp(X)) - X", "sin(pi/12) - (sqrt(6) - sqrt(2))/4", "(X^2 - Y^2)/(X - Y) - X - Y",
             "cos(X - Y) - cos(X)*cos(Y) - sin(X)*sin(Y)", "csc(X)^2 - cot(X)^2 - 1", "2^(1/3)*3^(1/3) - 6^(1/3)"]


def _expr(rng, depth, syms):
    r = rng.random()
    if depth <= 0 or r < 0.25:
        a = rng.choice(ATOMS)
        return a if a not in SYMS or a in syms else rng.choice(syms)
    if r < 0.5:
        f = rng.choice(UNARY)
        if f in ("sin", "cos", "tan", "sec", "cot", "csc", "sinh", "cosh", "tanh") and rng.random() < 0.6:
            arg = rng.choice(TRIG_ARGS).replace("X", rng.choice(syms)).replace("Y", rng.choice(syms))
            return f"{f}({arg})"
        return f"{f}({_expr(rng, depth - 1, syms)})"
    op = rng.choice(["+", "-", "*", "/", "^"])
    if op == "^":
        return f"({_expr(rng, depth - 1, syms)})^{rng.choice(['2', '3', '-1', '1/2', '-2'])}"
    return f"({_expr(rng, depth - 1, syms)}) {op} ({_expr(rng, depth - 1, syms)})"


def _parse(text):
    return api.parse(text, symbols=SYMS)


_TRANSFORMS = [api.expand, api.together, trig.trig_expand, trig.trig_reduce, trig.trig_to_exp, api.factor,
               lambda e: api.expand(trig.trig_expand(e))]


def gen_difference(rng):
    """A random expression; often an identity A - T(A) (T an exact rewrite), sometimes perturbed, sometimes closed."""
    syms = rng.sample(sorted(SYMS), rng.choice([0, 1, 1, 2, 2, 3]))
    if not syms:
        syms = ["x"]
    closed = rng.random() < 0.25
    text = _expr(rng, rng.choice([1, 2, 2, 3]), syms)
    if closed:
        for s in syms:
            text = text.replace(s, rng.choice(["1/3", "2", "pi/6", "sqrt(2)", "3/4"]))
    try:
        a = _parse(text)
    except Exception:  # noqa: BLE001
        return None
    r = rng.random()
    try:
        if r < 0.35:
            d = 0
            for _ in range(rng.choice([1, 1, 2, 3])):
                vals = syms if not closed else ["1/3", "sqrt(2)", "pi/6", "2", "sqrt(3) - 1", "1/2 + sqrt(5)"]
                t = rng.choice(TEMPLATES).replace("X", f"({rng.choice(vals)})").replace("Y", f"({rng.choice(vals)})")
                c = _parse(rng.choice(["1", "2", "-3", "1/2", "x", "sin(y)", "sqrt(2)", "p + 1"]))
                d = d + c * _parse(t)
            if rng.random() < 0.3:
                d = d + _parse(rng.choice(["1/1000", "x - x^2", "sin(y)/10^6", "pi - 22/7", "3/2"]))
            if rng.random() < 0.3:
                d = rng.choice(_TRANSFORMS)(d)
            return d
        if r < 0.65:
            b = rng.choice(_TRANSFORMS)(a)
            d = a - b
            if rng.random() < 0.15:
                d = d + api.rational(1, rng.choice([7, 1000, 10**9]))
            return d
        if r < 0.7:
            return a - _parse(_expr(rng, 1, syms))
        return a
    except Exception:  # noqa: BLE001
        return None


PREDS = ["x > 0", "y < 1", "y > -2", "element(y, reals)", "element(a, reals)", "a > 0", "b > 0", "a < b", "c > 1",
         "b <= 3", "element(k, integers)", "k > 2", "y != 0", "a != 1", "element(c, integers)", "c <= 5", "b < c",
         "x >= 1/2", "x^2 < 4", "a + b > 1", "q < 7"]


def gen_facts(rng):
    picks = rng.sample(PREDS, rng.choice([0, 1, 2, 3, 4]))
    try:
        return Assumptions([_parse(p) for p in picks]) if picks else Assumptions()
    except (AssumptionError, ValueError):
        return None


def gen_poly(rng, syms):
    terms = []
    for _ in range(rng.choice([1, 1, 2, 3])):
        c = rng.choice(["1", "2", "-1", "3/2", "-1/3", "5"])
        m = "*".join(rng.choice(syms) + (f"^{rng.choice([1, 2, 3])}" if rng.random() < 0.3 else "")
                     for _ in range(rng.choice([0, 1, 1, 2])))
        terms.append(f"{c}*{m}" if m else c)
    return " + ".join(terms)


def gen_predicate(rng):
    syms = rng.sample(sorted(SYMS), 2)
    r = rng.random()
    if r < 0.6:
        op = rng.choice(["<", "<=", ">", ">=", "==", "!="])
        lhs, rhs = gen_poly(rng, syms), rng.choice(["0", "1", "-1", gen_poly(rng, syms)])
        if op == "==":
            return api.eq(_parse(lhs), _parse(rhs))
        if op == "!=":
            return api.ne(_parse(lhs), _parse(rhs))
        return _parse(f"{lhs} {op} {rhs}")
    if r < 0.75:
        return api.function("element", 2)(_parse(rng.choice(syms + ["2", "1/2", "I", gen_poly(rng, syms)])),
                                          api.symbol(rng.choice(["reals", "integers", "complexes"])))
    if r < 0.85:
        return api.not_(_parse(f"{gen_poly(rng, syms)} < {gen_poly(rng, syms)}"))
    a, b = _parse(f"{rng.choice(syms)} > 0"), _parse(f"{gen_poly(rng, syms)} <= 1")
    return api.or_(a, b) if rng.random() < 0.5 else api.and_(a, b)


def gen_real_expr(rng):
    syms = rng.sample(sorted(SYMS), rng.choice([1, 2, 3]))
    if rng.random() < 0.6:
        return _parse(gen_poly(rng, syms)) / (_parse(gen_poly(rng, syms)) if rng.random() < 0.3 else 1)
    try:
        return _parse(_expr(rng, 2, syms))
    except Exception:  # noqa: BLE001
        return None


# ------------------------------------------------------------------------------------------------ the two sides

def _clear():
    zerotest._NZ_CACHE.clear()
    w._core.zt_clear_caches()
    trig._CONSTANTS.clear()
    simprules._ASKS.clear()
    simprules._HOLDS.clear()


def _both(fn):
    """(C++ result, Python result) of fn() with the caches cleared before each side; exceptions become ('raise',
    type name)."""
    out = []
    for flag in (True, False):
        _native.set_enabled(flag)
        _clear()
        try:
            out.append(fn())
        except Exception as ex:  # noqa: BLE001
            out.append(("raise", type(ex).__name__))
    _native.set_enabled(True)
    return out


def _norm(v):
    if isinstance(v, api.Expr):
        return ("expr", str(v))
    if isinstance(v, tuple):
        return tuple(_norm(x) for x in v)
    if isinstance(v, float) and v != v:
        return "nan"
    return v


def _sides(name, rng):
    """(case text, C++ value, Python value) for one generated case of the function ``name``; None to skip."""
    if name in ("zero_test", "proved_zero", "point_nonzero", "point_nonconstant", "trig_identity", "fourier_constant",
                "constant_value"):
        d = gen_difference(rng)
        if d is None:
            return None
        if name == "zero_test":
            f = lambda: zerotest.zero_test(d, 20.0)                                    # noqa: E731
        elif name == "proved_zero":
            f = lambda: zerotest.proved_zero(d, 20.0)                                  # noqa: E731
        elif name == "point_nonzero":
            f = lambda: zerotest.point_nonzero(d)                                      # noqa: E731
        elif name == "point_nonconstant":
            f = lambda: zerotest.point_nonconstant(d)                                  # noqa: E731
        elif name == "trig_identity":
            f = lambda: trig.trig_identity(d)                                          # noqa: E731
        elif name == "fourier_constant":
            f = lambda: trig.fourier_constant(d)                                       # noqa: E731
        else:
            f = lambda: trig._constant_value(d)                                        # noqa: E731
        a, b = _both(f)
        if name == "fourier_constant":
            a, b = ("NOT_CONSTANT" if a is trig.NOT_CONSTANT else a), ("NOT_CONSTANT" if b is trig.NOT_CONSTANT else b)
        return str(d), _norm(a), _norm(b)
    facts = gen_facts(rng)
    if facts is None:
        return None
    if name in ("ask", "holds"):
        p = gen_predicate(rng)
        if name == "ask":
            a, b = _both(lambda: facts.ask(p))
        else:
            n = facts._native_core()
            a = n.holds(p) if n is not None else None
            _native.set_enabled(False)
            _clear()
            try:
                b = simprules._holds(facts, p)
            except Exception as ex:  # noqa: BLE001
                b = ("raise", type(ex).__name__)
            _native.set_enabled(True)
        return f"{facts.predicates} |- {p}", _norm(a), _norm(b)
    if name == "cancel_sums":
        e = gen_sum(rng)
        if e is None:
            return None
        lim = simpsearch.FULL if rng.random() < 0.5 else simpsearch.SIMPLE
        res = []
        for flag in (True, False):
            _native.set_enabled(flag)
            _clear()
            signs = {}
            try:
                v = simpsearch.cancel_sums(e, facts, simpsearch._Clock(1000.0), lim, api.together, signs)
                res.append((str(v), sorted((str(k), s) for k, s in signs.items())))
            except Exception as ex:  # noqa: BLE001
                res.append(("raise", type(ex).__name__))
        _native.set_enabled(True)
        return f"{facts.predicates} : {e}", _norm(res[0]), _norm(res[1])
    e = gen_real_expr(rng)
    if e is None:
        return None
    if name == "interval":
        a, b = _both(lambda: facts.interval(e))
    elif name == "sign":
        a, b = _both(lambda: facts._sign(e, 0))
    elif name == "real":
        a, b = _both(lambda: facts.real(e))
    else:  # search_sign: simpsearch._sign (through Assumptions.ask)
        n = facts._native_core()
        a = n.search_sign(e) if n is not None else None
        _native.set_enabled(False)
        _clear()
        b = simpsearch._sign(e, facts)
        _native.set_enabled(True)
    return f"{facts.predicates} : {e}", _norm(a), _norm(b)


def gen_sum(rng):
    syms = rng.sample(["x", "y", "p", "a", "b", "c", "n"], 2)
    pieces = []
    for _ in range(rng.choice([2, 3, 4, 5, 6])):
        r = rng.random()
        try:
            if r < 0.35:
                t = _parse(_expr(rng, 2, syms))
                b = rng.choice(_TRANSFORMS)(t)
                pieces += [t, -b]
            elif r < 0.5:
                u = gen_poly(rng, syms)
                pieces += [_parse(f"sqrt(({u})^2)"), _parse(f"-({u})")]
            elif r < 0.6:
                pieces += [_parse(rng.choice([f"factorial({syms[0]})", f"erfc({syms[0]})", f"abs({syms[0]}*{syms[1]})",
                                              f"binomial({syms[0]}, 2)", f"erf(-{syms[1]})"])),
                           _parse(rng.choice([f"-Gamma({syms[0]} + 1)", "-1", f"erf({syms[0]})", f"abs({syms[0]})",
                                              f"-abs({syms[0]})*abs({syms[1]})", f"erf({syms[1]})"]))]
            else:
                pieces.append(_parse(_expr(rng, 2, syms)))
        except Exception:  # noqa: BLE001
            continue
    if not pieces:
        return None
    rng.shuffle(pieces)
    return api.add(*pieces) * (_parse(rng.choice(["1", "x", "sin(y)"])) if rng.random() < 0.3 else 1)


FUNCTIONS = ["zero_test", "proved_zero", "point_nonzero", "point_nonconstant", "trig_identity", "fourier_constant",
             "constant_value", "ask", "interval", "sign", "real", "holds", "search_sign", "cancel_sums"]


def run_cases(name, seed, count):
    """(cases run, differences, C++-True-only cases) for ``count`` generated cases from ``seed``."""
    rng = random.Random(seed)
    run, diffs, true_only = 0, [], []
    while run < count:
        try:
            got = _sides(name, rng)
        except Exception as ex:  # noqa: BLE001  (a generator failure, not a parity result)
            got = None
        if got is None:
            continue
        run += 1
        text, a, b = got
        if a != b:
            diffs.append({"case": text, "cpp": repr(a), "python": repr(b)})
            if a is True or (isinstance(a, tuple) and a and a[0] is True):
                true_only.append(text)
    return run, diffs, true_only


# ------------------------------------------------------------------------------------------------ pytest

@pytest.mark.parametrize("name", FUNCTIONS)
def test_parity_sample(name):
    n = 60 if name in ("zero_test", "proved_zero", "cancel_sums", "constant_value") else 200
    run, diffs, true_only = run_cases(name, 1000 + FUNCTIONS.index(name), n)
    assert run == n
    assert not diffs, diffs[:3]
    assert not true_only


def test_python_random_matches():
    r = random.Random(0x5EED)
    ranges = [(1, 7), (-20, 20), (0, 33), (-300, 300), (1, 1000)] * 40
    assert [r.randint(a, b) for a, b in ranges] == w._core.zt_pyrandom(0x5EED, ranges)


def test_switch_selects_reference():
    d = _parse("sin(x)^2 + cos(x)^2 - 1")
    old = _native.set_enabled(False)
    try:
        assert zerotest.zero_test(d) == (True, "exponential form of the trigonometric functions")
    finally:
        _native.set_enabled(old)
    assert zerotest.zero_test(d) == (True, "exponential form of the trigonometric functions")


def test_known_verdicts():
    cases = {"log(2) + log(3) - log(6)": True, "pi - 355/113": False, "sqrt(2) + sqrt(3) - sqrt(5 + 2*sqrt(6))": True,
             "cos(pi/9)*cos(2*pi/9)*cos(4*pi/9) - 1/8": True, "Gamma(1/2)^2 - pi": True, "x - 1": False,
             "sqrt(x^2) - x": False, "tan(x) - sin(x)/cos(x)": True}
    for text, want in cases.items():
        assert zerotest.is_zero(_parse(text)) is want, text


# ------------------------------------------------------------------------------------------------ the full fuzz

def _worker(args):
    name, seed, count = args
    t = time.perf_counter()
    run, diffs, true_only = run_cases(name, seed, count)
    return name, run, diffs, true_only, time.perf_counter() - t


def main(argv):
    import argparse
    from concurrent.futures import ProcessPoolExecutor
    ap = argparse.ArgumentParser()
    ap.add_argument("--cases", type=int, default=20000)
    ap.add_argument("--jobs", type=int, default=8)
    ap.add_argument("--chunk", type=int, default=250)
    ap.add_argument("--only", default="")
    ap.add_argument("--out", default="")
    a = ap.parse_args(argv)
    names = a.only.split(",") if a.only else FUNCTIONS
    tasks = [(nm, 7919 * (FUNCTIONS.index(nm) + 1) + i, a.chunk) for nm in names
             for i in range((a.cases + a.chunk - 1) // a.chunk)]
    summary = {nm: {"cases": 0, "differences": 0, "cpp_true_only": 0, "seconds": 0.0, "examples": []} for nm in names}
    with ProcessPoolExecutor(a.jobs) as ex:
        for nm, run, diffs, true_only, sec in ex.map(_worker, tasks):
            s = summary[nm]
            s["cases"] += run
            s["differences"] += len(diffs)
            s["cpp_true_only"] += len(true_only)
            s["seconds"] += sec
            s["examples"] += diffs[: max(0, 5 - len(s["examples"]))]
    for nm, s in summary.items():
        print(f"{nm:18s} cases {s['cases']:6d}  differences {s['differences']:4d}  C++-only True {s['cpp_true_only']:3d}"
              f"  ({s['seconds']:.0f} s cpu)")
        for x in s["examples"]:
            print("    ", json.dumps(x)[:400])
    if a.out:
        with open(a.out, "w") as fh:
            json.dump(summary, fh, indent=1)


if __name__ == "__main__":
    main(sys.argv[1:])
