"""Shared helpers for the simplification corpus: assumption mini-language, conversion, sampling and a
standalone mpmath evaluator over WolfSymb expressions (independent of the kernel's own numeric evaluation)."""
from __future__ import annotations

import random
import re

# ------------------------------------------------------------------ assumption mini-language
# Items are comma separated: relations `lhs OP rhs` (OP in > < >= <=, Mathematica syntax on both sides),
# and `v:R` (real), `v:Z` (integer), `v:P` (positive integer), `v:C` (complex).
KINDS = {"R": "Reals", "Z": "Integers", "P": "Integers", "C": "Complexes"}


def split_items(assume: str | None):
    return [s.strip() for s in (assume or "").split(",") if s.strip()]


def to_mma(assume: str | None) -> str:
    out = []
    for it in split_items(assume):
        m = re.fullmatch(r"(\w+):([RZPC])", it)
        if m:
            out.append(f"Element[{m.group(1)}, {KINDS[m.group(2)]}]")
            if m.group(2) == "P":
                out.append(f"{m.group(1)} > 0")
        else:
            out.append(it)
    return " && ".join(out)


_NATIVE = {"Beta(": "beta(", "LambertW(": "productLog(", "EulerGamma": "eulerGamma", "Fibonacci(": "fibonacci(",
           "DirichletEta(": "dirichletEta(", "SphericalBesselJ(": "sphericalBesselJ("}   # heads the converter leaves capitalised


def convert_expr(text: str, conv) -> str:
    ws = conv(text)
    ws = "\n".join(ln for ln in ws.splitlines() if not ln.startswith("#")).strip()
    for k, v in _NATIVE.items():
        ws = ws.replace(k, v)
    return ws


def to_ws(assume: str | None, conv) -> str:
    out = []
    for it in split_items(assume):
        m = re.fullmatch(r"(\w+):([RZPC])", it)
        if m:
            out.append(f"element({m.group(1)}, {KINDS[m.group(2)]})")
            if m.group(2) == "P":
                out.append(f"{m.group(1)} > 0")
        else:
            out.append(convert_expr(it, conv))
    return " && ".join(out)


# ------------------------------------------------------------------ evaluator
def _mp():
    import mpmath
    mpmath.mp.dps = 30
    return mpmath


def _parse_number(s: str):
    mp = _mp()
    s = s.strip()
    t = re.sub(r"(\d+)/(\d+)", lambda m: f"(mp.mpf({m.group(1)})/{m.group(2)})", s)
    t = re.sub(r"\bI\b", "1j", t)
    t = re.sub(r"(?<![\w.)])(\d+)(?![\w./(])", lambda m: f"mp.mpf({m.group(1)})", t)
    return mp.mpmathify(eval(t, {"mp": mp}))


_CONST = {"pi": lambda mp: mp.pi, "eulerGamma": lambda mp: mp.euler, "goldenRatio": lambda mp: mp.phi,
          "catalan": lambda mp: mp.catalan, "i": lambda mp: mp.mpc(0, 1), "degree": lambda mp: mp.pi / 180,
          "infinity": lambda mp: mp.inf}


def _sign(mp, z):
    return mp.mpf(0) if z == 0 else z / abs(z)


def _frac(mp, x):
    if mp.im(x) != 0:
        raise ValueError("complex frac")
    x = mp.re(x)
    return x - mp.floor(x) if x >= 0 else x - mp.ceil(x)


def _ucall(name, a, mp):
    f = {
        "sqrt": mp.sqrt, "exp": mp.exp, "sin": mp.sin, "cos": mp.cos, "tan": mp.tan, "cot": mp.cot, "sec": mp.sec,
        "csc": mp.csc, "sinh": mp.sinh, "cosh": mp.cosh, "tanh": mp.tanh, "coth": mp.coth, "sech": mp.sech,
        "csch": mp.csch, "asin": mp.asin, "acos": mp.acos, "atan": mp.atan, "acot": lambda z: mp.atan(1 / z),
        "asec": lambda z: mp.acos(1 / z), "acsc": lambda z: mp.asin(1 / z), "asinh": mp.asinh, "acosh": mp.acosh,
        "atanh": mp.atanh, "abs": abs, "arg": mp.arg, "mmaRe": mp.re, "mmaIm": mp.im, "re": mp.re, "im": mp.im,
        "mmaConjugate": mp.conj, "conjugate": mp.conj, "sign": lambda z: _sign(mp, z), "floor": lambda z: mp.floor(mp.re(z)),
        "ceiling": lambda z: mp.ceil(mp.re(z)), "round": lambda z: mp.floor(mp.re(z) + mp.mpf(1) / 2) if mp.re(z) - mp.floor(mp.re(z)) != 0.5 else 2 * mp.nint(mp.re(z) / 2),
        "fractionalPart": lambda z: _frac(mp, z), "gamma": mp.gamma, "Gamma": mp.gamma, "ceil": lambda z: mp.ceil(mp.re(z)), "factorial": lambda z: mp.gamma(z + 1), "zeta": mp.zeta,
        "erf": mp.erf, "erfc": mp.erfc, "erfi": mp.erfi, "lambertW": lambda z: mp.lambertw(z), "productLog": lambda z: mp.lambertw(z),
        "harmonicNumber": mp.harmonic, "fibonacci": mp.fib, "unitStep": lambda z: 1 if mp.re(z) >= 0 else 0,
        "heavisideTheta": lambda z: 1 if mp.re(z) > 0 else 0, "digamma": mp.digamma, "log": mp.log,
        "factorial2": lambda z: mp.fac2(z), "ellipticK": mp.ellipk, "ellipticE": mp.ellipe, "dirichletEta": mp.altzeta, "truncate": lambda z: mp.floor(mp.re(z)) if mp.re(z) >= 0 else mp.ceil(mp.re(z)),
    }.get(name)
    return f(a) if f else None


def _bcall(name, a, b, mp):
    f = {
        "log": lambda base, z: mp.log(z) / mp.log(base), "atan": lambda x, y: mp.atan2(y, x), "pochhammer": mp.rf,
        "binomial": mp.binomial, "beta": mp.beta, "polygamma": lambda n, z: mp.polygamma(int(n), z),
        "besselJ": mp.besselj, "besselI": mp.besseli, "besselK": mp.besselk, "besselY": mp.bessely,
        "mod": lambda x, m: x - m * mp.floor(mp.re(x / m)), "max": max, "min": min, "gamma": lambda s, z: mp.gammainc(s, z), "Gamma": lambda s, z: mp.gammainc(s, z),
        "harmonicNumber": lambda n, r: mp.harmonic(n), "hurwitzZeta": mp.zeta, "polyLog": mp.polylog,
        "sphericalBesselJ": lambda n, z: mp.sqrt(mp.pi / (2 * z)) * mp.besselj(n + mp.mpf(1) / 2, z),
    }.get(name)
    return f(a, b) if f else None


class NoEval(Exception):
    pass


def evaluate(e, pt: dict):
    """Numeric value (mpmath) of a WolfSymb Expr at the point pt (name -> mpmath number). Raises NoEval for
    heads this evaluator does not know and ZeroDivisionError/ValueError for singular points."""
    mp = _mp()
    k = e.kind
    if k == "number":
        return _parse_number(str(e))
    if k == "constant":
        f = _CONST.get(str(e))
        if f is None:
            raise NoEval(str(e))
        return f(mp)
    if k == "symbol":
        n = str(e)
        if n in pt:
            return pt[n]
        if n in _CONST:
            return _CONST[n](mp)
        raise NoEval("free symbol " + n)
    args = e.args
    if k == "add":
        return mp.fsum([evaluate(a, pt) for a in args])
    if k == "mul":
        r = mp.mpf(1)
        for a in args:
            r = r * evaluate(a, pt)
        return r
    if k == "pow":
        b, x = evaluate(args[0], pt), evaluate(args[1], pt)
        if b == 0 and mp.re(x) <= 0:
            raise ZeroDivisionError("0^nonpositive")
        return b ** x
    if k == "call":
        vals = [evaluate(a, pt) for a in args]
        name = e.name
        if name == "piecewise":
            raise NoEval("piecewise")
        r = _ucall(name, vals[0], mp) if len(vals) == 1 else _bcall(name, vals[0], vals[1], mp) if len(vals) == 2 else None
        if r is None:
            raise NoEval("head " + name)
        return mp.mpmathify(r)
    raise NoEval("kind " + k)


def free_symbols(e):
    out = set()

    def walk(x):
        if x.kind == "symbol":
            if str(x) not in _CONST:
                out.add(str(x))
        for a in x.args:
            walk(a)
    walk(e)
    return sorted(out)


def parse_relation(text: str, conv, parse):
    """Relation text (Mathematica) -> (lhs Expr, op, rhs Expr)."""
    m = re.fullmatch(r"(.*?)\s*(>=|<=|>|<)\s*(.*)", text.strip())
    lhs, op, rhs = m.groups()
    return parse(convert_expr(lhs, conv)), op, parse(convert_expr(rhs, conv))


def bounds(items, conv, parse):
    """Per-variable (kind, lo, hi, relational) from the assumption items."""
    info = {}
    rel = []
    for it in items:
        m = re.fullmatch(r"(\w+):([RZPC])", it)
        if m:
            info.setdefault(m.group(1), {})["kind"] = m.group(2)
            continue
        lhs, op, rhs = parse_relation(it, conv, parse)
        rel.append((lhs, op, rhs))
        for a, b, flip in ((lhs, rhs, False), (rhs, lhs, True)):
            if a.kind == "symbol" and b.kind == "number":
                try:
                    v = float(_parse_number(str(b)).real)
                except Exception:
                    continue
                o = op
                if flip:
                    o = {">": "<", "<": ">", ">=": "<=", "<=": ">="}[op]
                d = info.setdefault(str(a), {})
                if o in (">", ">="):
                    d["lo"] = max(d.get("lo", -1e9), v)
                else:
                    d["hi"] = min(d.get("hi", 1e9), v)
            elif a.kind == "symbol":
                info.setdefault(str(a), {})["wide"] = True
    return info, rel


def sample_points(variables, items, conv, parse, count=8, seed=1234):
    """Random points (dict name -> mpmath number) satisfying the assumption items."""
    mp = _mp()
    R = random.Random(seed)
    info, rel = bounds(items, conv, parse)
    variables = sorted(set(variables) | set(info) | {v for r in rel for x in (r[0], r[2]) for v in free_symbols(x)})
    if not variables:
        return [{}]
    pts, tries = [], 0
    while len(pts) < count and tries < 4000:
        tries += 1
        pt = {}
        for v in variables:
            d = info.get(v, {})
            kind = d.get("kind")
            lo, hi = d.get("lo"), d.get("hi")
            if kind in ("Z", "P"):
                a = int(lo) + 1 if lo is not None else (1 if kind == "P" else -4)
                b = int(hi) - 1 if hi is not None else a + 6
                pt[v] = mp.mpf(R.randint(a, max(a, b)))
            elif kind == "C" or (kind is None and lo is None and hi is None and not d.get("wide")):
                pt[v] = mp.mpc(R.uniform(-2, 2), R.uniform(-4, 4)) if (kind == "C" or v not in info) else mp.mpf(R.uniform(-3, 3))
            else:
                w = 10 if d.get("wide") else 3
                a = lo + 0.05 if lo is not None else (hi - w if hi is not None else -w)
                b = hi - 0.05 if hi is not None else a + w
                if lo is not None and hi is not None:
                    a, b = lo + (hi - lo) * 0.03, hi - (hi - lo) * 0.03
                pt[v] = mp.mpf(R.uniform(a, b))
        ok = True
        for lhs, op, rhs in rel:
            try:
                x, y = mp.re(evaluate(lhs, pt)), mp.re(evaluate(rhs, pt))
            except Exception:
                ok = False
                break
            ok = ok and {">": x > y, "<": x < y, ">=": x >= y, "<=": x <= y}[op]
        if ok:
            pts.append(pt)
    return pts
