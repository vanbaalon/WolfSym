"""The function catalogue against the dispatch (GFX-CORE-004): every evaluator the catalogue claims is
called, every one it denies must raise."""

import json

import numpy as np
import pytest

import wolfsymb as w
from wolfsymb import codegen
from wolfsymb.catalogue import function_catalogue


def has_derivative_head(e) -> bool:
    """True when an unevaluated derivative head (f', fderiv(...)) occurs in e (structurally, not by
    printed text)."""
    stack = [e]
    while stack:
        n = stack.pop()
        if n.kind == "call" and n.head.orders:
            return True
        stack.extend(n.args)
    return False


r, I = w.rational, w.I
CAT = function_catalogue()

# head -> (constructor, real sample arguments, non-real sample arguments or None)
SAMPLES = {
    "exp": (w.exp, [r(1, 3)], [r(1, 3) + I / 2]), "log": (w.log, [r(3, 2)], [r(-1, 2) + I]),
    "sin": (w.sin, [r(1, 3)], [r(1, 3) + I / 2]), "cos": (w.cos, [r(1, 3)], [r(1, 3) + I / 2]),
    "tan": (w.tan, [r(1, 3)], [r(1, 3) + I / 2]), "sinh": (w.sinh, [r(1, 3)], [r(1, 3) + I / 2]),
    "cosh": (w.cosh, [r(1, 3)], [r(1, 3) + I / 2]), "tanh": (w.tanh, [r(1, 3)], [r(1, 3) + I / 2]),
    "asin": (w.asin, [r(1, 3)], [r(1, 3) + I / 2]), "acos": (w.acos, [r(1, 3)], [r(1, 3) + I / 2]),
    "atan": (w.atan, [r(1, 3)], [r(1, 3) + I / 2]), "asinh": (w.asinh, [r(1, 3)], [r(1, 3) + I / 2]),
    "acosh": (w.acosh, [r(3, 2)], [r(3, 2) + I / 2]), "atanh": (w.atanh, [r(1, 3)], [r(1, 3) + I / 2]),
    "Gamma": (w.gamma, [r(7, 3)], [r(7, 3) + I / 2]), "zeta": (w.zeta, [r(5, 2)], [r(5, 2) + I / 2]),
    "re": (w.re, [r(7, 3)], [r(7, 3) + I / 2]), "im": (w.im, [r(7, 3)], [r(7, 3) + I / 2]),
    "conjugate": (w.conjugate, [r(7, 3)], [r(7, 3) + I / 2]), "abs": (w.modulus, [r(-7, 3)], [r(7, 3) + I / 2]),
    "arg": (w.arg, [r(-7, 3)], [r(7, 3) + I / 2]), "atan2": (w.atan2, [r(1, 3), r(-1, 2)], [r(1, 3) + I / 2, r(-1, 2)]),
    "lt": (w.lt, [r(1, 3), r(1, 2)], [r(1, 3) + I / 2, r(1, 2)]), "le": (w.le, [r(1, 3), r(1, 2)], [r(1, 3) + I / 2, r(1, 2)]),
    "eq": (w.eq, [r(1, 3), r(1, 2)], [r(1, 3) + I / 2, r(1, 2)]), "ne": (w.ne, [r(1, 3), r(1, 2)], [r(1, 3) + I / 2, r(1, 2)]),
    "floor": (w.floor, [r(7, 3)], [r(7, 3) + I / 2]), "ceil": (w.ceil, [r(7, 3)], [r(7, 3) + I / 2]),
    "truncate": (w.truncate, [r(-7, 3)], [r(7, 3) + I / 2]), "round": (w.round, [r(7, 3)], [r(7, 3) + I / 2]),
    "fractionalPart": (w.fractionalPart, [r(-7, 3)], [r(7, 3) + I / 2]),
    "sign": (w.sign, [r(-7, 3)], [r(7, 3) + I / 2]), "unitStep": (w.unitStep, [r(-7, 3)], [r(7, 3) + I / 2]),
    "erf": (w.erf, [r(1, 3)], [r(1, 3) + I / 2]), "erfc": (w.erfc, [r(1, 3)], [r(1, 3) + I / 2]),
    "airyAi": (w.airyAi, [r(1, 3)], [r(1, 3) + I / 2]), "airyBi": (w.airyBi, [r(1, 3)], [r(1, 3) + I / 2]),
    "airyAiPrime": (w.airyAiPrime, [r(1, 3)], [r(1, 3) + I / 2]),
    "airyBiPrime": (w.airyBiPrime, [r(1, 3)], [r(1, 3) + I / 2]),
    "ellipticK": (w.ellipticK, [r(1, 3)], [r(1, 3) + I / 2]), "ellipticE": (w.ellipticE, [r(1, 3)], [r(1, 3) + I / 2]),
    "expIntegralEi": (w.expIntegralEi, [r(1, 3)], [r(1, 3) + I / 2]),
    "sec": (w.sec, [r(1, 3)], [r(1, 3) + I / 2]), "csc": (w.csc, [r(1, 3)], [r(1, 3) + I / 2]),
    "cot": (w.cot, [r(1, 3)], [r(1, 3) + I / 2]), "sech": (w.sech, [r(1, 3)], [r(1, 3) + I / 2]),
    "csch": (w.csch, [r(1, 3)], [r(1, 3) + I / 2]), "coth": (w.coth, [r(1, 3)], [r(1, 3) + I / 2]),
    "min": (w.minimum, [r(7, 3), r(1, 2)], [r(7, 3) + I / 2, r(1, 2)]),
    "max": (w.maximum, [r(7, 3), r(1, 2)], [r(7, 3) + I / 2, r(1, 2)]),
}


def ok(f):
    try:
        f()
        return True
    except Exception:  # noqa: BLE001 - the claim is about success or failure
        return False


def to_float(a):
    return float(w.evaluate(w.api._as_expr(a), backend="arb").real)


def to_complex(a):
    a = w.api._as_expr(a)
    return complex(to_float(w.re(a)), to_float(w.im(a)))


def check_function(name, ctor, real_args, complex_args):
    ev = CAT[name]["evaluators"]
    n = len(real_args)
    xs = [w.symbol(f"x{k}", real=True) for k in range(n)]
    zs = [w.symbol(f"z{k}") for k in range(n)]
    got = {
        "arb_real": ok(lambda: w.evaluate(ctor(*real_args), backend="arb", digits=20)),
        "arb_complex": ok(lambda: w.evaluate(ctor(*complex_args), backend="arb", digits=20)),
        "codegen_real": ok(lambda: codegen.compile([ctor(*xs)], xs)(np.array([[to_float(a) for a in real_args]]))),
        "codegen_complex": ok(lambda: codegen.compile([ctor(*zs)], zs, complex=True)(
            np.array([[to_complex(a) for a in complex_args]]))),
    }
    t = w.symbol("t")
    got["series"] = ok(lambda: w.series(ctor(*[a + t for a in real_args[:1]] + list(real_args[1:])), t, 0, 2))
    def closed(var, args):
        """True: a closed form; "head": an unevaluated derivative head; False: raises."""
        try:
            text = w.to_text(w.diff(ctor(*args), var))
        except Exception:  # noqa: BLE001
            return False
        return "head" if has_derivative_head(w.diff(ctor(*args), var)) else True
    plain = w.symbol("p")
    d_real, d_plain = closed(xs[0], xs), closed(plain, [plain] + xs[1:])
    got["diff"] = (False if d_real is False else "derivative head" if d_real == "head"
                   else "real-variable" if d_plain != True else True)
    for backend, value in got.items():
        assert value == ev[backend], f"{name}.{backend}: catalogue says {ev[backend]!r}, dispatch gives {value!r}"


@pytest.mark.parametrize("name", sorted(SAMPLES))
def test_builtin_claims_match_the_dispatch(name):
    ctor, real_args, complex_args = SAMPLES[name]
    check_function(name, ctor, real_args, complex_args)


def test_polygamma_and_variadic_heads():
    x = w.symbol("x", real=True)
    assert ok(lambda: w.evaluate(w.polygamma(1, r(7, 3)), backend="arb"))
    assert not ok(lambda: codegen.compile([w.polygamma(1, x)], [x]))
    assert ok(lambda: w.evaluate(w.hpl(r(1, 2), 0, 1), backend="arb"))
    assert not ok(lambda: codegen.compile([w.hpl(x, 0, 1)], [x]))
    pw = w.piecewise([(0, w.le(x, 0))], default=w.log(x))
    assert ok(lambda: codegen.compile([pw], [x])) and ok(lambda: w.diff(pw, x))
    assert not ok(lambda: w.series(w.piecewise([(0, w.le(x, 0))], default=x), x, 1, 2))
    assert not ok(lambda: w.evaluate(w.function("f", 1)(r(1, 2)), backend="arb"))      # declared: symbolic only


def test_variadic_claims():
    u = w.symbol("u", real=True)
    t = w.symbol("t")
    probes = {
        ("eta", "arb_real"): lambda: w.evaluate(w.eta(r(1, 2), 2, 1), backend="arb"),
        ("eta", "arb_complex"): lambda: w.evaluate(w.eta(r(1, 2) + I, 2, 1), backend="arb"),
        ("eta", "series"): lambda: w.series(w.eta(u + t, 2), t, 0, 2),
        ("eta", "diff"): lambda: w.diff(w.eta(u, 2), u),
        ("mzv", "arb_real"): lambda: w.evaluate(w.zeta(3, 2), backend="arb"),
        ("hpl", "arb_real"): lambda: w.evaluate(w.hpl(r(1, 2), 0, 1), backend="arb"),
        ("hpl", "arb_complex"): lambda: w.evaluate(w.hpl(r(1, 2) + I / 3, 0, 1), backend="arb"),
        ("hpl", "series"): lambda: w.series(w.hpl(t, 0, 1), t, 0, 3),
        ("hpl", "diff"): lambda: w.diff(w.hpl(u, 0, 1), u),
        ("mpl", "arb_real"): lambda: w.evaluate(w.mpl(r(1, 2), 1, 2), backend="arb"),
        ("mpl", "arb_complex"): lambda: w.evaluate(w.mpl(r(1, 2) + I / 3, 1, 2), backend="arb"),
        ("mpl", "series"): lambda: w.series(w.mpl(t, 1, 2), t, 0, 3),
        ("mpl", "diff"): lambda: w.diff(w.mpl(u, 1, 2), u),
        ("and", "arb_real"): lambda: w.evaluate(w.and_(w.lt(1, w.pi), w.lt(w.pi, 4)), backend="arb"),
        ("and", "codegen_real"): lambda: codegen.compile([w.and_(w.lt(u, 1), w.lt(0, u))], [u]),
    }
    for (name, backend), f in probes.items():
        assert ok(f) == bool(CAT[name]["evaluators"][backend]), f"{name}.{backend}"


@pytest.mark.parametrize("name", ["besselJ", "besselY", "besselI", "besselK", "expIntegralE"])
def test_order_argument_functions(name):
    """(order, argument) families: the claims concern the argument z; integer orders for C jn/yn."""
    ctor = getattr(w, name)
    ev = CAT[name]["evaluators"]
    z, xr, t = w.symbol("z"), w.symbol("x", real=True), w.symbol("t")
    assert ok(lambda: w.evaluate(ctor(r(1, 3), r(3, 2)), backend="arb")) == ev["arb_real"]
    assert ok(lambda: w.evaluate(ctor(r(1, 3), r(3, 2) + I / 2), backend="arb")) == ev["arb_complex"]
    assert ok(lambda: codegen.compile([ctor(2, xr)], [xr])(np.array([[1.5]]))) == bool(ev["codegen_real"])
    assert not ok(lambda: codegen.compile([ctor(r(1, 3), xr)], [xr]))                  # never a non-integer order
    assert ok(lambda: codegen.compile([ctor(2, z)], [z], complex=True)) == ev["codegen_complex"]
    assert ok(lambda: w.series(ctor(2, r(3, 2) + t), t, 0, 2)) == ev["series"]
    assert not has_derivative_head(w.diff(ctor(r(1, 3), z), z))                        # closed form in z
    assert has_derivative_head(w.diff(ctor(z, r(3, 2)), z))                            # the order: a head


def test_catalogue_is_json_and_covers_the_builtins():
    data = json.loads(json.dumps(CAT))
    for name in ["exp", "log", "Gamma", "re", "arg", "atan2", "lt", "eq", "not", "true", "and", "or", "floor",
                 "round", "sign", "unitStep", "min", "max",
                 "piecewise", "eta", "mzv", "hpl", "mpl", "ncmul", "declared"]:
        assert name in data and "evaluators" in data[name]
    assert data["atan2"]["mathematica"] == "ArcTan" and "y first" in data["atan2"]["branch"]
    assert data["Gamma"]["evaluators"]["codegen_complex"] is False
    assert w.capabilities()["function_catalogue"] == "wolfsymb.function_catalogue()"


HYPERGEOMETRIC = {   # head -> (constructor taking (params..., z), parameters)
    "hypergeometric0F1": (w.hypergeometric0F1, [r(1, 3)]),
    "hypergeometric0F1Regularized": (w.hypergeometric0F1Regularized, [r(1, 3)]),
    "hypergeometric1F1": (w.hypergeometric1F1, [r(1, 3), r(2, 5)]),
    "hypergeometric1F1Regularized": (w.hypergeometric1F1Regularized, [r(1, 3), r(2, 5)]),
    "hypergeometricU": (w.hypergeometricU, [r(1, 3), r(2, 5)]),
    "hypergeometric2F1": (w.hypergeometric2F1, [r(1, 3), r(1, 2), r(2, 5)]),
    "hypergeometric2F1Regularized": (w.hypergeometric2F1Regularized, [r(1, 3), r(1, 2), r(2, 5)]),
    "hypergeometricPFQ": (lambda *a: w.hypergeometricPFQ(a[:2], a[2:-1], a[-1]), [r(1, 3), r(1, 2), r(2, 5), r(7, 4)]),
    "hypergeometricPFQRegularized": (lambda *a: w.hypergeometricPFQRegularized(a[:2], a[2:-1], a[-1]),
                                     [r(1, 3), r(1, 2), r(2, 5), r(7, 4)]),
}


@pytest.mark.parametrize("name", sorted(HYPERGEOMETRIC))
def test_hypergeometric_heads(name):
    """Parameters first, the argument z last: the claims concern z (HG-01)."""
    ctor, params = HYPERGEOMETRIC[name]
    ev = CAT[name]["evaluators"]
    z, xr, t, p = w.symbol("z"), w.symbol("x", real=True), w.symbol("t"), w.symbol("p")
    assert ok(lambda: w.evaluate(ctor(*params, r(1, 3)), backend="arb")) == ev["arb_real"]
    assert ok(lambda: w.evaluate(ctor(*params, r(1, 3) + I / 2), backend="arb")) == ev["arb_complex"]
    assert ok(lambda: codegen.compile([ctor(*params, xr)], [xr])(np.array([[0.25]]))) == bool(ev["codegen_real"])
    assert ok(lambda: codegen.compile([ctor(*params, z)], [z], complex=True)) == ev["codegen_complex"]
    # at z = 0 from the series coefficients (U has a branch point there: refused), elsewhere from d/dz
    assert ok(lambda: w.series(ctor(*params, t), t, 0, 3)) == (bool(ev["series"]) and name != "hypergeometricU")
    assert ok(lambda: w.series(ctor(*params, r(1, 4) + t), t, 0, 2)) == bool(ev["series"])
    assert not has_derivative_head(w.diff(ctor(*params, z), z))                        # closed form in z
    if CAT[name]["arity"] > 0:
        assert has_derivative_head(w.diff(ctor(p, *params[1:], z), p))                # a parameter: a head
    assert w.capabilities() and CAT[name]["mathematica"].startswith("Hypergeometric")
