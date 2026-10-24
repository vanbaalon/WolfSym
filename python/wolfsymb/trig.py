"""Trigonometric identities: expansion, reduction, exponential forms and a decision
procedure for equivalence.

>>> x, y = symbols("x y")
>>> trig_expand(sin(2*x))
2 * cos(x) * sin(x)
>>> trig_reduce(sin(x)**2)
1/2 - cos(2 * x) / 2
>>> equivalent(cos(x + y), cos(x)*cos(y) - sin(x)*sin(y))
True

The decision procedure (``trig_identity``, used by ``equivalent``) writes every sin, cos, tan,
sinh, cosh, tanh and exp through exponentials of the atoms of their arguments: an argument is a
Q(i)-linear combination of monomials (x, y, x^2, log(x), ...) plus a constant, and each monomial m
gets variables w = exp(m/L) and z = exp(i m/L) (L making every exponent an integer). The
expression becomes a rational function of these variables; when it is zero, the identity holds
(the substitution respects every operation, so this proof needs no independence assumption).
Constant parts that are multiples of i*pi/2 take their exact values (+-1, +-i).
"""

from __future__ import annotations

from fractions import Fraction
from functools import lru_cache
from math import comb, lcm

from . import _core
from ._core import Expr
from .api import I, _as_expr, cos, exp, expand, free_symbols, number, pi, rebuild, sin, symbol, together

__all__ = ["trig_expand", "trig_reduce", "trig_to_exp", "exp_to_trig", "trig_simplify", "trig_identity"]

_TRIG = ("sin", "cos", "tan", "sinh", "cosh", "tanh", "exp")


# ---------------------------------------------------------------- numbers and linear arguments

def _gauss(n: Expr):
    """(re, im) as Fractions of a Gaussian rational number."""
    return _gauss_text(str(n))


@lru_cache(maxsize=4096)
def _gauss_text(s: str):
    s = s.replace(" ", "")
    if "I" not in s:
        return Fraction(s), Fraction(0)
    re_part, im_part = Fraction(0), None
    body = s
    # split "a+b*I" / "a-b*I" at the last sign that is not at the start
    cut = max(body.rfind("+", 1), body.rfind("-", 1))
    if cut > 0 and "I" in body[cut:] and "I" not in body[:cut]:
        re_part = Fraction(body[:cut])
        body = body[cut:]
    body = body.replace("*I", "").replace("I", "1" if body.endswith("I") and not body.endswith("*I") else "")
    if body in ("", "+"):
        body = "1"
    elif body == "-":
        body = "-1"
    im_part = Fraction(body)
    return re_part, im_part


def _split_term(t: Expr):
    """(numeric coefficient, rest or None) of a product term."""
    if t.is_number():
        return t, None
    if t.kind == "mul":
        coef, rest = number(1), []
        for f in t.args:
            if f.is_number():
                coef = coef * f
            else:
                rest.append(f)
        r = rest[0]
        for f in rest[1:]:
            r = r * f
        return coef, r
    return number(1), t


def _linear(arg: Expr):
    """({monomial: coefficient}, constant, pi coefficient) of a Q(i)-linear argument."""
    parts, const, pic = {}, number(0), number(0)
    arg = expand(arg)  # i*(x + y) stays a product until expanded
    for t in (arg.args if arg.kind == "add" else [arg]):
        c, m = _split_term(t)
        if m is None:
            const = const + c
        elif m == pi:
            pic = pic + c
        else:
            parts[m] = parts.get(m, number(0)) + c
    return {m: c for m, c in parts.items() if c != 0}, const, pic


# ---------------------------------------------------------------- expansion

def _chebyshev(c, s, n):
    """(cos(n t), sin(n t)) from c = cos t, s = sin t, n >= 0."""
    cp, sp = number(1), number(0)     # k = 0
    if n == 0:
        return cp, sp
    ck, sk = c, s                     # k = 1
    for _ in range(n - 1):
        ck, cp = expand(2 * c * ck - cp), ck
        sk, sp = expand(2 * c * sk - sp), sk
    return ck, sk


def _exact_pi(q: Fraction):
    """(cos(q pi), sin(q pi)) when q is a multiple of 1/2, else None."""
    if (2 * q).denominator != 1:
        return None
    k = int(2 * q) % 4
    return [(number(1), number(0)), (number(0), number(1)), (number(-1), number(0)), (number(0), number(-1))][k]


def _cos_sin(arg: Expr):
    """(cos(arg), sin(arg)) expanded by the addition formulas and integer multiples."""
    parts, const, pic = _linear(arg)
    C, S = number(1), number(0)

    def add(c2, s2):
        nonlocal C, S
        C, S = expand(C * c2 - S * s2), expand(S * c2 + C * s2)

    for m, q in sorted(parts.items(), key=lambda kv: str(kv[0])):
        re_q, im_q = _gauss(q)
        if im_q or re_q.denominator != 1:
            add(cos(q * m), sin(q * m))
            continue
        n = int(re_q)
        c1, s1 = _chebyshev(cos(m), sin(m), abs(n))
        add(c1, s1 if n >= 0 else expand(-s1))
    if pic != 0:
        re_p, im_p = _gauss(pic)
        ex = _exact_pi(re_p) if not im_p else None
        add(*(ex if ex is not None else (cos(pic * pi), sin(pic * pi))))
    if const != 0:
        add(cos(const), sin(const))
    return C, S


def trig_expand(expr):
    """sin, cos and tan of sums and integer multiples written through sin and cos of the
    atoms (Mathematica: TrigExpand); tan = sin/cos. Rational non-integer multiples stay."""
    e = _as_expr(expr)
    memo = {}

    def walk(x):
        if x in memo:
            return memo[x]
        if x.kind == "call" and x.head.name in ("sin", "cos", "tan") and len(x.args) == 1:
            arg = walk(x.args[0])
            c, s = _cos_sin(arg)
            out = {"sin": s, "cos": c, "tan": s / c}[x.head.name]
        elif x.args and x.kind in ("add", "mul", "pow", "call"):
            out = rebuild(x, [walk(a) for a in x.args])
        else:
            out = x
        memo[x] = out
        return out

    return expand(walk(e))


# ---------------------------------------------------------------- exponential forms

def trig_to_exp(expr):
    """sin, cos, tan (and sinh, cosh, tanh) written through exp (Mathematica: TrigToExp)."""
    e = _as_expr(expr)
    memo = {}

    def walk(x):
        if x in memo:
            return memo[x]
        if x.kind == "call" and x.head.name in ("sin", "cos", "tan", "sinh", "cosh", "tanh") and len(x.args) == 1:
            a = walk(x.args[0])
            name = x.head.name
            if name in ("sin", "cos", "tan"):
                ep, em = exp(I * a), exp(-I * a)
                out = {"sin": (ep - em) / (2 * I), "cos": (ep + em) / 2, "tan": (ep - em) / (I * (ep + em))}[name]
            else:
                ep, em = exp(a), exp(-a)
                out = {"sinh": (ep - em) / 2, "cosh": (ep + em) / 2, "tanh": (ep - em) / (ep + em)}[name]
        elif x.args and x.kind in ("add", "mul", "pow", "call"):
            out = rebuild(x, [walk(a) for a in x.args])
        else:
            out = x
        memo[x] = out
        return out

    return walk(e)


def exp_to_trig(expr):
    """Sums of exponentials exp(i phi) combined into cos and sin (Mathematica: ExpToTrig, for
    purely imaginary exponents): c+ exp(i phi) + c- exp(-i phi) = (c+ + c-) cos(phi) + i (c+ - c-) sin(phi)."""
    e = expand(_as_expr(expr))
    groups, other = {}, number(0)
    seen = {}  # exp factor -> (oriented phase, sign) or None when not an imaginary exponential

    def analyse(f):
        if f not in seen:
            arg = expand(f.args[0] / I)
            parts, const, pic = _linear(arg)
            coeffs = list(parts.values()) + [const, pic]
            if not parts or any(_gauss(c)[1] != 0 for c in coeffs):
                seen[f] = None
            else:
                lead = sorted(parts.items(), key=lambda kv: str(kv[0]))[0][1]
                seen[f] = (expand(-arg), -1) if _gauss(lead)[0] < 0 else (arg, 1)
        return seen[f]

    for t in (e.args if e.kind == "add" else [e]):
        factors = list(t.args) if t.kind == "mul" else [t]
        phase, rest = None, number(1)
        for f in factors:
            if f.kind == "call" and f.head.name == "exp" and phase is None and analyse(f) is not None:
                phase = analyse(f)
            else:
                rest = rest * f
        if phase is None:
            other = other + t
            continue
        key, sign = phase
        g = groups.setdefault(key, [number(0), number(0)])
        g[0 if sign > 0 else 1] = g[0 if sign > 0 else 1] + rest
    out = other
    for phi, (cp, cm) in groups.items():
        out = out + expand(cp + cm) * cos(phi) + expand(I * (cp - cm)) * sin(phi)
    return expand(out)


def _purely_real_coefficients(arg: Expr) -> bool:
    parts, const, pic = _linear(arg)
    return all(_gauss(c)[1] == 0 for c in list(parts.values()) + [const, pic])


def _orient(phi: Expr):
    """(phi or -phi, +1 or -1): the representative whose first monomial has a positive coefficient."""
    parts, const, pic = _linear(phi)
    items = sorted(parts.items(), key=lambda kv: str(kv[0]))
    lead = items[0][1] if items else (pic if pic != 0 else const)
    if _gauss(lead)[0] < 0:
        return expand(-phi), -1
    return phi, 1


def _fourier_reduce(e: Expr):
    """trig_reduce for a polynomial in sin and cos of Q-linear arguments (other factors as
    coefficients): Fourier coefficients on frequency vectors with exact complex rationals.
    None when the expression has another shape."""
    atoms = {}
    terms = []
    for t in (e.args if e.kind == "add" else [e]):
        coef, rest = number(1), number(1)
        spec = []
        for f in (list(t.args) if t.kind == "mul" else [t]):
            base, k = (f.args[0], f.args[1]) if f.kind == "pow" else (f, number(1))
            if base.kind == "call" and base.head.name in ("sin", "cos") and len(base.args) == 1:
                if not (k.is_number() and _gauss(k)[1] == 0 and _gauss(k)[0].denominator == 1 and _gauss(k)[0] > 0):
                    return None
                parts, const, pic = _linear(base.args[0])
                if const != 0 or pic != 0:
                    return None
                freq = {}
                for m, c in parts.items():
                    re_c, im_c = _gauss(c)
                    if im_c:
                        return None
                    atoms.setdefault(m, len(atoms))
                    freq[m] = re_c
                spec.append((base.head.name, freq, int(_gauss(k)[0])))
            elif f.is_number():
                coef = coef * f
            else:
                if any(x.kind == "call" and x.head.name in _TRIG for x in _calls(f)):
                    return None
                rest = rest * f
        terms.append((coef, rest, spec))
    if not atoms:
        return None
    order = sorted(atoms, key=str)
    idx = {m: i for i, m in enumerate(order)}
    n = len(order)
    # Integer frequencies: atom i scaled by scale[i] (the lcm of its denominators).
    scale = [1] * n
    for _, _, spec in terms:
        for _, freq, _ in spec:
            for m, c in freq.items():
                scale[idx[m]] = lcm(scale[idx[m]], c.denominator)

    def mul(A, B):
        out = {}
        for fa, (ar, ai) in A.items():
            for fb, (br, bi) in B.items():
                f = tuple(x + y for x, y in zip(fa, fb))
                cr, ci = out.get(f, (Fraction(0), Fraction(0)))
                out[f] = (cr + ar * br - ai * bi, ci + ar * bi + ai * br)
        return {f: c for f, c in out.items() if c != (0, 0)}

    total = {}  # (frequency, rest) -> complex coefficient times the numeric coefficient (as Expr later)
    for coef, rest, spec in terms:
        D = {(0,) * n: (Fraction(1), Fraction(0))}
        for name, freq, k in spec:
            v = [0] * n
            for m, c in freq.items():
                v[idx[m]] = int(c * scale[idx[m]])
            # cos^k = 2^-k sum_j C(k,j) e^{i(k-2j)v}; sin^k = (2i)^-k sum_j (-1)^j C(k,j) e^{i(k-2j)v}
            F = {}
            unit = [(1, 0), (0, -1), (-1, 0), (0, 1)][k % 4] if name == "sin" else (1, 0)  # i^-k for sin
            for j in range(k + 1):
                f = tuple((k - 2 * j) * x for x in v)
                c = Fraction(comb(k, j) * ((-1) ** j if name == "sin" else 1), 2 ** k)
                cr, ci = F.get(f, (Fraction(0), Fraction(0)))
                F[f] = (cr + c * unit[0], ci + c * unit[1])
            F = {f: c for f, c in F.items() if c != (0, 0)}
            D = mul(D, F)
        for f, c in D.items():
            key = (f, rest)
            prev = total.get(key, [])
            prev.append((coef, c))
            total[key] = prev
    def num(q: Fraction) -> Expr:
        return number(q.numerator) / number(q.denominator) if q.denominator != 1 else number(q.numerator)

    def combine(contribs):
        """sum of k * c as (re, im) Fractions when every k is a real rational, else None."""
        re, im = Fraction(0), Fraction(0)
        for k, (cr, ci) in contribs:
            kr, ki = _gauss(k)
            if ki:
                return None
            re, im = re + kr * cr, im + kr * ci
        return re, im

    pieces = []
    done = set()
    for (f, rest), contribs in total.items():
        if (f, rest) in done:
            continue
        g = tuple(-x for x in f)
        done.add((f, rest))
        done.add((g, rest))
        other = total.get((g, rest), []) if g != f else []
        if all(x == 0 for x in f):
            c = combine(contribs)
            if c is None:
                return None
            pieces.append((num(c[0]) + I * num(c[1])) * rest)
            continue
        if next(x for x in f if x != 0) < 0:  # orient: first nonzero frequency positive
            f, g, contribs, other = g, f, other, contribs
        cp, cm = combine(contribs), combine(other)
        if cp is None or cm is None:
            return None
        # cp e^{i phi} + cm e^{-i phi} = (cp + cm) cos(phi) + i (cp - cm) sin(phi)
        ccos = (cp[0] + cm[0], cp[1] + cm[1])
        csin = (-(cp[1] - cm[1]), cp[0] - cm[0])
        phi = None
        for c, fn in ((ccos, cos), (csin, sin)):
            if c == (0, 0):
                continue
            if phi is None:
                phi = expand(sum((num(Fraction(x, scale[i])) * order[i] for i, x in enumerate(f) if x), number(0)))
            pieces.append((num(c[0]) + I * num(c[1])) * fn(phi) * rest)
    return sum(pieces, number(0)) if pieces else number(0)


def _calls(e: Expr):
    stack, out = [e], []
    while stack:
        x = stack.pop()
        if x.kind == "call":
            out.append(x)
        if x.kind in ("add", "mul", "pow", "call"):
            stack.extend(x.args)
    return out


def trig_reduce(expr):
    """Products and powers of sin and cos written as sums of sin and cos of multiple angles
    (Mathematica: TrigReduce)."""
    e = _as_expr(expr)
    fast = _fourier_reduce(expand(e))
    if fast is not None:
        return fast
    memo = {}

    def walk(x):
        if x in memo:
            return memo[x]
        if x.kind == "call" and x.head.name in ("sin", "cos") and len(x.args) == 1:
            a = walk(x.args[0])
            ep, em = exp(I * a), exp(-I * a)
            out = (ep - em) / (2 * I) if x.head.name == "sin" else (ep + em) / 2
        elif x.args and x.kind in ("add", "mul", "pow", "call"):
            out = rebuild(x, [walk(a) for a in x.args])
        else:
            out = x
        memo[x] = out
        return out

    return exp_to_trig(walk(e))


# ---------------------------------------------------------------- decision procedure

def _exp_variables(expr):
    """The expression with every sin, cos, tan, sinh, cosh, tanh and exp of a Q(i)-linear argument
    written as a rational function of variables w_m = exp(m/L), z_m = exp(i m/L); None when
    there is nothing to substitute."""
    e = _as_expr(expr)
    args = []

    def collect(x):
        if x.kind == "call" and x.head.name in _TRIG and len(x.args) == 1:
            args.append((x.head.name, x.args[0]))
        for a in x.args if x.kind in ("add", "mul", "pow", "call") else ():
            collect(a)

    collect(e)
    if not args:
        return None
    # Denominators per monomial and direction (real for exp/sinh..., imaginary for sin...).
    dens = {}
    def note(m, kind, q: Fraction):
        dens[(m, kind)] = lcm(dens.get((m, kind), 1), q.denominator)
    for name, arg in args:
        parts, const, pic = _linear(arg)
        trig = name in ("sin", "cos", "tan")
        for m, c in list(parts.items()) + ([(number(1), const)] if const != 0 else []):
            re_c, im_c = _gauss(c)
            # exponent of exp is i*arg (trig) or arg (hyperbolic, exp)
            er, ei = (-im_c, re_c) if trig else (re_c, im_c)
            if er:
                note(m, "w", er)
            if ei:
                note(m, "z", ei)
        if pic != 0:
            re_p, im_p = _gauss(pic)
            er, ei = (-im_p, re_p) if trig else (re_p, im_p)
            if er:
                note(pi, "w", er)
            if ei and (2 * ei).denominator != 1:
                note(pi, "z", ei)
    taken = {str(s) for s in free_symbols(e)}
    names, var = {}, {}
    k = 0
    for key in dens:
        while f"tz{k}" in taken:
            k += 1
        var[key] = symbol(f"tz{k}")
        k += 1

    def E(beta: Expr) -> Expr:
        """exp(beta) as a product of the variables (beta Q(i)-linear)."""
        parts, const, pic = _linear(beta)
        out = number(1)
        for m, c in list(parts.items()) + ([(number(1), const)] if const != 0 else []):
            re_c, im_c = _gauss(c)
            for kind, q in (("w", re_c), ("z", im_c)):
                if q:
                    L = dens[(m, kind)]
                    out = out * var[(m, kind)] ** int(q * L)
        if pic != 0:
            re_p, im_p = _gauss(pic)
            if re_p:
                out = out * var[(pi, "w")] ** int(re_p * dens[(pi, "w")])
            if im_p:
                if (2 * im_p).denominator == 1:
                    out = out * [number(1), I, number(-1), -I][int(2 * im_p) % 4]
                else:
                    out = out * var[(pi, "z")] ** int(im_p * dens[(pi, "z")])
        return out

    memo = {}

    def walk(x):
        if x in memo:
            return memo[x]
        if x.kind == "call" and x.head.name in _TRIG and len(x.args) == 1:
            a = x.args[0]
            name = x.head.name
            if name in ("sin", "cos", "tan"):
                ep, em = E(I * a), E(-I * a)
                out = {"sin": (ep - em) / (2 * I), "cos": (ep + em) / 2, "tan": (ep - em) / (I * (ep + em))}[name]
            elif name == "exp":
                out = E(a)
            else:
                ep, em = E(a), E(-a)
                out = {"sinh": (ep - em) / 2, "cosh": (ep + em) / 2, "tanh": (ep - em) / (ep + em)}[name]
        elif x.args and x.kind in ("add", "mul", "pow", "call"):
            out = rebuild(x, [walk(a) for a in x.args])
        else:
            out = x
        memo[x] = out
        return out

    return walk(e)


def trig_identity(lhs, rhs=0):
    """True when lhs = rhs follows from the exponential forms (see the module docstring),
    else None (undecided here: not a proof of inequality)."""
    d = _as_expr(lhs) - _as_expr(rhs)
    if d == 0 or together(d) == 0:
        return True
    r = _exp_variables(d)
    if r is None:
        return None
    try:
        return True if together(r) == 0 else None
    except Exception:
        return None


def trig_simplify(expr):
    """The smallest of the expression, its expansion and its reduction (by leaf count);
    0 when the expression is an identity."""
    from .api import leaf_count
    e = _as_expr(expr)
    if trig_identity(e) is True:
        return number(0)
    cands = [e]
    for f in (trig_expand, trig_reduce):
        try:
            cands.append(f(e))
        except Exception:
            pass
    return min(cands, key=lambda c: (leaf_count(c), str(c)))
