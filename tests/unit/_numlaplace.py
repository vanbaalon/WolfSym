"""Numeric helpers for the transform tests: evaluate a WolfSymb expression with mpmath and check an inverse
Laplace pair by integrating f(t) exp(-s0 t) over (0, oo) at a real point s0."""
import mpmath as mp

from wolfsymb import api

_FN = {"exp": mp.exp, "log": mp.log, "sin": mp.sin, "cos": mp.cos, "sinh": mp.sinh, "cosh": mp.cosh, "atan": mp.atan,
       "atanh": mp.atanh, "erf": mp.erf, "erfc": mp.erfc, "erfi": mp.erfi, "Gamma": mp.gamma, "besselJ": mp.besselj,
       "besselI": mp.besseli, "abs": abs, "sqrt": mp.sqrt}


def num(e, env):
    k = e.kind
    if k == "number":
        st = str(e)
        return mp.mpmathify(complex(st.replace("I", "j").replace(" ", ""))) if "I" in st else mp.mpf(mp.mpmathify(
            __import__("fractions").Fraction(st).numerator)) / __import__("fractions").Fraction(st).denominator
    if k == "constant":
        return {"pi": mp.pi, "EulerGamma": mp.euler, "e": mp.e}[str(e)]
    if k == "symbol":
        return env[str(e)]
    if k == "add":
        return sum(num(a, env) for a in e.args)
    if k == "mul":
        r = mp.mpf(1)
        for a in e.args:
            r *= num(a, env)
        return r
    if k == "pow":
        return num(e.args[0], env) ** num(e.args[1], env)
    if k == "call":
        return _FN[e.name](*[num(a, env) for a in e.args])
    raise ValueError(f"num: {e}")


def laplace_check(f, F, t, s, params=None, s0=2.3, tol=1e-8):
    """True when int_0^oo f exp(-s0 t) dt equals F(s0) (parameters at the given values)."""
    params = dict(params or {})
    mp.mp.dps = 20
    try:
        env = {str(s): mp.mpf(s0), **{k: mp.mpf(v) for k, v in params.items()}}
        lhs = mp.quad(lambda tv: num(f, {**env, str(t): tv}) * mp.exp(-s0 * tv), [0, 1, mp.inf])
        rhs = num(F, env)
        return abs(lhs - rhs) < tol * max(1, abs(rhs))
    finally:
        mp.mp.dps = 15
