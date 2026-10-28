"""Domain and branch metadata of a retained expression (GFX-CORE-006).

``domain_info(expr, real=False)`` walks the expression DAG and reports what is known about where it is
defined and where its principal branches jump. Each entry is a dict:

- ``kind``: ``denominator``, ``realLog``, ``realPower``, ``realInverse`` (asin/acos/acosh/atanh in the
  real view), ``pole``, ``undefined`` (a point without a value: arg(0), log(0), atan(±I)),
  ``realArgument`` (a real-only function or ordering in the complex view), ``cut`` (a branch cut or a
  jump of a principal value), ``branchPoint``, ``boundary`` (a piecewise or predicate boundary, where the
  value may jump), ``assumption`` (a symbol's declared assumption) or ``unknown``;
- ``condition``: a typed predicate that holds wherever the expression is defined, or ``set``: a
  predicate describing a special set (cuts, poles, branch points, boundaries);
- ``provenance``: ``known`` (a restriction of the retained expression), ``candidate`` (it applies only
  where a piecewise branch is chosen, or the set is a superset, as for multiple polylogarithms) or
  ``unknown`` (no information, e.g. a declared function);
- ``source``: the subexpression it comes from; ``note``: the convention in words.

The real view (``real=True``) treats the variables as real: log(f) needs f > 0, f^(1/2) needs f >= 0,
asin needs -1 <= f <= 1. The complex view (the default) uses the principal branches of the kernel and
reports their cuts with the side that the value on the cut takes (log(-1) = I pi: from above).

Restrictions removed before the expression was built cannot be recovered: x/x is 1 and together()
cancels common factors, so their exclusions are not reported (``DomainInfo.notes`` says so). Crossing a
cut never switches sheets here: values are always principal; continuation is not provided.
"""

from __future__ import annotations

from . import api
from ._core import Expr

__all__ = ["domain_info", "DomainInfo"]

_NOTES = ("Only restrictions of the retained expression are reported: exclusions removed before it was built "
          "(x/x = 1, cancellation by together) are not recoverable; keep them from the source.",
          "Values are principal: crossing a cut gives the principal value on the other side, never another sheet.")

_REAL, _POSITIVE, _NEGATIVE, _NONNEGATIVE, _INTEGER = 1 << 0, 1 << 1, 1 << 2, 1 << 3, 1 << 5
_FROM_ABOVE = "principal: the value on the cut is the limit from Im > 0 (as Mathematica and C99)"


class DomainInfo:
    """The entries of ``domain_info`` (a list of dicts, see the module docstring) with helpers:
    ``conditions(provenance)`` lists predicates, ``mask(provenance)`` is their conjunction,
    ``to_json()`` gives a JSON-compatible form with predicates as text."""

    def __init__(self, expr, real, entries):
        self.expr, self.real, self.entries, self.notes = expr, real, entries, list(_NOTES)

    def __iter__(self):
        return iter(self.entries)

    def __len__(self):
        return len(self.entries)

    def kinds(self) -> list:
        return [e["kind"] for e in self.entries]

    def conditions(self, provenance=("known",)) -> list:
        return [e["condition"] for e in self.entries if "condition" in e and e["provenance"] in provenance]

    def sets(self, kind=None) -> list:
        return [e["set"] for e in self.entries if "set" in e and (kind is None or e["kind"] == kind)]

    def mask(self, provenance=("known",)):
        """The conjunction of the conditions (true when there are none): a predicate for truth(),
        evaluate_batch or codegen.compile."""
        return api.and_(*self.conditions(provenance))

    def to_json(self) -> dict:
        def item(e):
            d = {k: v for k, v in e.items() if k not in ("condition", "set", "source")}
            for k in ("condition", "set", "source"):
                if k in e:
                    d[k] = api.to_text(e[k])
            return d
        return {"real": self.real, "entries": [item(e) for e in self.entries], "notes": list(self.notes)}

    def __repr__(self):
        return f"DomainInfo({len(self.entries)} entries: {', '.join(sorted(set(self.kinds())))})"


def _nodes(root, skip_branches):
    """Post-order nodes; with skip_branches, the values of piecewise are not entered (only conditions)."""
    out, seen, stack = [], set(), [(root, False)]
    while stack:
        n, done = stack.pop()
        if done:
            out.append(n)
            continue
        if n in seen:
            continue
        seen.add(n)
        stack.append((n, True))
        args = list(n.args)
        if skip_branches and n.kind == "call" and n.name == "piecewise":
            args = args[1:-1:2]
        stack.extend((a, False) for a in reversed(args))
    return out


def domain_info(expr, real: bool = False) -> DomainInfo:
    """Domain restrictions, cuts, poles and boundaries of ``expr`` (see the module docstring)."""
    e = api._as_expr(expr)
    ctx = e.context
    zero, one = api.number(0, ctx), api.number(1, ctx)
    I = api.import_(api.I, ctx)
    eq, ne, lt, le, and_, or_, re, im = api.eq, api.ne, api.lt, api.le, api.and_, api.or_, api.re, api.im
    entries, seen = [], set()
    outside = set(_nodes(e, skip_branches=True))

    def add(kind, source, provenance, note, condition=None, set_=None, **extra):
        pred = condition if condition is not None else set_
        if condition is not None and pred == api.true and kind != "assumption":
            return                      # holds everywhere (e.g. an assumption already decides it)
        if source not in outside and provenance == "known":
            provenance = "candidate"
            note += "; applies where its piecewise branch is chosen"
        key = (kind, pred, provenance) + ((source, extra.get("assumption")) if pred == api.true else ())
        if key in seen:
            return
        seen.add(key)
        d = {"kind": kind, "provenance": provenance, "source": source, "note": note, **extra}
        if condition is not None:
            d["condition"] = condition
        else:
            d["set"] = set_
        entries.append(d)

    def real_axis_below(f, bound):          # f real and f < bound: a cut along the real axis
        return and_(eq(im(f), 0), lt(re(f), bound))

    def is_real_number(v):
        return v.kind == "number" and api.im(v) == 0

    for n in _nodes(e, skip_branches=False):
        kind = n.kind
        if kind == "symbol":
            # Declared assumptions (bits as in cpp/expr/expr.hpp). The kernel uses them, so their predicates
            # on the symbol itself fold to true; "assumption" names them for samplers (an integer n).
            a = n.assumptions
            for bit, word in ((_POSITIVE, "positive"), (_NEGATIVE, "negative"), (_NONNEGATIVE, "nonnegative"),
                              (_INTEGER, "integer"), (_REAL, "real")):
                implied = (word == "real" and a & ~_REAL) or (word == "nonnegative" and a & _POSITIVE)
                if a & bit and not implied:
                    add("assumption", n, "known", f"declared {word}", api.true, assumption=word)
            continue
        if kind == "pow":
            base, ex = n.args
            if not is_real_number(ex):
                if base.kind in ("number", "constant"):
                    continue              # c^f = exp(f log c): entire in f for a constant c != 0
                add("cut", n, "known", _FROM_ABOVE + " for f^g = exp(g log f)", set_=real_axis_below(base, 0))
                add("undefined", n, "known", "f^g at f = 0 is not defined for a symbolic exponent", ne(base, 0))
                continue
            negative = ex.is_number() and bool(api.truth(lt(ex, 0)))
            integer = ex == api.floor(ex)
            if integer:
                if negative:
                    add("denominator", n, "known", "a denominator of the retained expression", ne(base, 0))
                continue
            if real:
                add("realPower", n, "known", "the principal power f^(p/q) is real only for f >= 0 (f > 0 for a "
                    "negative exponent); (-8)^(1/3) is not -2", lt(0, base) if negative else le(0, base))
            else:
                add("cut", n, "known", _FROM_ABOVE + "; (-1)^(1/2) = I", set_=real_axis_below(base, 0))
                add("branchPoint", n, "known", "f = 0", set_=eq(base, 0))
                if negative:
                    add("denominator", n, "known", "a negative power: f != 0", ne(base, 0))
            continue
        if kind != "call":
            continue
        name, args = n.name, n.args
        f = args[0] if args else None
        if n.head.orders:
            add("unknown", n, "unknown", f"a derivative head of '{name}': its restrictions are not analysed (at least "
                f"those of {name} apply)", set_=api.true)
            continue
        if name == "log":
            if real:
                add("realLog", n, "known", "the real logarithm needs f > 0", lt(0, f))
            else:
                add("undefined", n, "known", "log(0) is not defined", ne(f, 0))
                add("cut", n, "known", _FROM_ABOVE + ": log(-1) = I pi", set_=real_axis_below(f, 0))
        elif name in ("asin", "acos"):
            if real:
                add("realInverse", n, "known", f"real {name} needs -1 <= f <= 1", and_(le(-1, f), le(f, 1)))
            else:
                add("cut", n, "known", "principal, cuts (-inf, -1) and (1, inf) on the real axis (as Arb and C99)",
                    set_=and_(eq(im(f), 0), or_(lt(re(f), -1), lt(1, re(f)))))
        elif name == "acosh":
            if real:
                add("realInverse", n, "known", "real acosh needs f >= 1", le(1, f))
            else:
                add("cut", n, "known", "principal, cut (-inf, 1) on the real axis (as Arb and C99)",
                    set_=real_axis_below(f, 1))
        elif name == "atanh":
            if real:
                add("realInverse", n, "known", "real atanh needs -1 < f < 1", and_(lt(-1, f), lt(f, 1)))
            else:
                add("undefined", n, "known", "atanh(±1) is not defined", and_(ne(f, 1), ne(f, -1)))
                add("cut", n, "known", "principal, cuts (-inf, -1] and [1, inf) on the real axis (as Arb and C99)",
                    set_=and_(eq(im(f), 0), or_(le(re(f), -1), le(1, re(f)))))
        elif name in ("atan", "asinh") and not real:
            if name == "atan":
                add("undefined", n, "known", "atan(±I) is not defined", and_(ne(f, I), ne(f, -I)))
            add("cut", n, "known", f"principal, {name} has cuts on the imaginary axis beyond ±I (as Arb and C99)",
                set_=and_(eq(re(f), 0), or_(lt(im(f), -1), lt(1, im(f)))))
        elif name == "tan" or (name == "tanh" and not real):
            c = api.cos(f) if name == "tan" else api.cosh(f)
            add("pole", n, "known", f"{name} has poles where {'cos' if name == 'tan' else 'cosh'}(f) = 0", ne(c, 0))
        elif name in ("sec", "csc", "cot", "csch", "coth") or (name == "sech" and not real):
            den = {"sec": api.cos, "csc": api.sin, "cot": api.sin, "sech": api.cosh, "csch": api.sinh,
                   "coth": api.sinh}[name]
            add("pole", n, "known", f"{name} has poles where {den.__name__}(f) = 0", ne(den(f), 0))
        elif name in ("Gamma", "gammaRegularized") and len(args) == 2:   # upper incomplete Gamma(a, z), Q(a, z)
            order, arg = args
            if name == "Gamma":
                add("undefined", n, "candidate", "Gamma(a, z) is singular at z = 0 for Re(a) <= 0", ne(arg, 0))
            add("cut", n, "known", "principal, cut z in (-inf, 0], as Mathematica", set_=real_axis_below(arg, 0))
        elif name in ("Gamma", "polygamma"):
            z = args[-1]
            poles = (and_(le(z, 0), eq(api.fractionalPart(z), 0)) if real else
                     and_(eq(im(z), 0), le(re(z), 0), eq(api.fractionalPart(re(z)), 0)))
            add("pole", n, "known", "poles at the non-positive integers", set_=poles)
            add("pole", n, "known", "not a non-positive integer", api.not_(poles))
        elif name == "barnesG":
            pass  # entire; log(barnesG(z)) has its own logarithmic restrictions
        elif name == "harmonicNumber":
            z=args[0]+1
            poles=and_(eq(im(z),0),le(re(z),0),eq(api.fractionalPart(re(z)),0))
            add("pole",n,"known" if len(args)==1 else "candidate","harmonic continuation may be singular at negative integer n",api.not_(poles))
            if len(args)>1:
                add("cut",n,"candidate","noninteger order: shifted Hurwitz-zeta principal cut",set_=real_axis_below(z,0))
        elif name in ("hurwitzZeta","stieltjesGamma") and len(args)==2:
            z=args[1]
            poles=and_(eq(im(z),0),le(re(z),0),eq(api.fractionalPart(re(z)),0))
            certain = name=="stieltjesGamma" or api.truth(lt(0,re(args[0]))) is True
            add("pole",n,"known" if certain else "candidate","potential singular non-positive integer shift",api.not_(poles))
            if name=="hurwitzZeta":add("pole",n,"known","simple pole at s=1",ne(args[0],1))
            add("cut",n,"known","principal cut of the shift",set_=real_axis_below(z,0))
        elif name == "ellipticTheta":
            q=args[-1]
            add("undefined",n,"known","nome requires abs(q)<1",lt(api.modulus(q),1))
            if args[0] in (api.number(1),api.number(2)):
                add("cut",n,"known","principal fourth root of q",set_=real_axis_below(q,0))
        elif name == "zeta" and len(args) == 1:
            add("pole", n, "known", "a pole at s = 1", ne(f, 1))
        elif name == "arg":
            add("undefined", n, "known", "arg(0) is not defined", ne(f, 0))
            add("cut", n, "known", "a jump across the negative real axis; arg(-1) = pi (the upper side)",
                set_=real_axis_below(f, 0))
        elif name == "atan2":
            yy, xx = args
            add("undefined", n, "known", "atan2(0, 0) is not defined", or_(ne(yy, 0), ne(xx, 0)))
            add("cut", n, "known", "a jump on y = 0, x < 0; atan2(0, x < 0) = pi (the upper side)",
                set_=and_(eq(yy, 0), lt(xx, 0)))
            if not real:
                for a in args:
                    add("realArgument", n, "known", "atan2 takes real arguments", eq(im(a), 0))
        elif name in ("floor", "ceil", "truncate", "round", "fractionalPart", "sign", "unitStep", "min", "max",
                      "lt", "le"):
            if not real:
                for a in args:
                    add("realArgument", n, "known", f"{name} takes real values", eq(im(a), 0))
            if name in ("lt", "le"):
                add("boundary", n, "known", "a predicate boundary: values may jump here", set_=eq(args[0], args[1]))
        elif name in ("eq", "ne"):
            add("boundary", n, "known", "a predicate boundary: values may jump here", set_=eq(args[0], args[1]))
        elif name == "hpl":
            word = args[1:]
            note = "harmonic polylogarithm: branch points at x = 0 (trailing zeros), 1 and -1 (letters ±1)"
            letters = {str(a) for a in word}
            if "1" in letters:
                add("branchPoint", n, "known", note, set_=eq(f, 1))
                add("cut", n, "known", "on the cut x > 1 the value is read at x + i0 (the catalogue's side "
                    "convention)", set_=and_(eq(im(f), 0), lt(1, re(f))))
            if "-1" in letters:
                add("branchPoint", n, "known", note, set_=eq(f, -1))
                add("cut", n, "candidate", "letter -1: a cut x < -1 (side not specified by the catalogue)",
                    set_=real_axis_below(f, -1))
            if word and str(word[-1]) == "0":
                add("branchPoint", n, "known", note, set_=eq(f, 0))
                add("cut", n, "candidate", "trailing zeros: log x behaviour, a cut x < 0 (side as log)",
                    set_=real_axis_below(f, 0))
        elif name == "mpl":
            word = args[1:]
            for a in {a for a in word if a != zero}:
                add("branchPoint", n, "known", "G(...; y) is singular where y equals a letter", set_=eq(f, a))
                add("cut", n, "candidate", "a cut along the ray from the letter away from 0 (y/a real, >= 1); a "
                    "letter on the path is passed as y + i0", set_=and_(eq(im(f / a), 0), le(1, re(f / a))))
            if word and word[-1] == zero:
                add("branchPoint", n, "known", "trailing zeros: singular at y = 0", set_=eq(f, 0))
        elif name == "eta":
            u = args[0]
            poles = and_(eq(re(u), 0), le(im(u), 0), eq(api.fractionalPart(im(u)), 0))
            add("pole", n, "candidate", "eta(u, ...) sums (u + I n)^(-s): possible poles at u = -I n, n = 0, 1, ...",
                set_=poles)
        elif name in ("besselJ", "besselY", "besselI", "besselK"):
            order, arg = args
            integer = order.is_number() and order == api.floor(order)
            if name in ("besselY", "besselK"):
                add("undefined", n, "known", f"{name} is singular at z = 0", ne(arg, 0))
            if name in ("besselY", "besselK") or not integer:
                add("cut", n, "known", "principal, cut z in (-inf, 0] (values on it as Mathematica and Arb)",
                    set_=real_axis_below(arg, 0))
        elif name in ("ellipticK", "ellipticE") and len(args) == 1:
            if name == "ellipticK":
                add("undefined", n, "known", "K(1) is infinite", ne(f, 1))
            add("cut", n, "known", "cut m in (1, inf) (values on it as Mathematica)",
                set_=and_(eq(im(f), 0), lt(1, re(f))))
        elif name in ("ellipticE", "ellipticF", "ellipticPi") and len(args) >= 2:
            if name == "ellipticPi" and len(args) == 2:
                add("undefined", n, "known", "Pi(n|m) is infinite at n = 1", ne(args[0], 1))
                add("cut", n, "known", "cut m in (1, inf); n > 1: the Cauchy principal value",
                    set_=and_(eq(im(args[1]), 0), lt(1, re(args[1]))))
            else:
                amp, par = args[-2], args[-1]
                d = 1 - par * api.sin(amp) ** 2
                add("cut", n, "known", "branch points where 1 - m sin^2 phi = 0 (values as Mathematica)",
                    set_=and_(eq(im(d), 0), le(re(d), 0)))
                if name == "ellipticPi":
                    add("pole", n, "known", "1 - n sin^2 phi = 0: a logarithmic singularity",
                        set_=eq(1 - args[0] * api.sin(amp) ** 2, 0))
        elif name.startswith("carlsonR"):
            add("cut", n, "candidate", "principal: arguments on (-inf, 0] (principal values for R_C, R_J)",
                set_=or_(*[real_axis_below(v, 0) for v in args]))
        elif name in ("jacobiSN", "jacobiCN", "jacobiDN"):
            add("pole", n, "known", "poles at u = 2 j K(m) + (2 k + 1) I K(1 - m), shared by sn, cn and dn",
                set_=eq(api.jacobiSN(args[0], args[1]) ** -1, 0))
        elif name == "jacobiAmplitude":
            add("cut", n, "candidate", "am(u|m): branch points where dn(u|m) = 0; continuous along real u for real m < 1",
                set_=eq(api.jacobiDN(args[0], args[1]), 0))
        elif name.startswith("weierstrass"):
            add("pole", n, "known", "poles at the lattice points of the invariants (u = 0 included)"
                if name != "weierstrassSigma" else "sigma is entire; zeros at the lattice points", set_=eq(args[0], 0))
            add("undefined", n, "known", "degenerate invariants g2^3 = 27 g3^2", ne(args[1] ** 3 - 27 * args[2] ** 2, 0))
        elif name == "expIntegralEi":
            add("undefined", n, "known", "Ei(0) is infinite", ne(f, 0))
            add("cut", n, "known", "cut z in (-inf, 0), as Mathematica", set_=real_axis_below(f, 0))
        elif name in ("cosIntegral", "coshIntegral"):
            add("undefined", n, "known", f"{name}(0) is infinite", ne(args[0], 0))
            add("cut", n, "known", "cut z in (-inf, 0], as Mathematica", set_=real_axis_below(args[0], 0))
        elif name == "logIntegral":
            add("undefined", n, "known", "li(1) is infinite", ne(args[0], 1))
            add("cut", n, "known", "cut z in (-inf, 0], as Mathematica", set_=real_axis_below(args[0], 0))
        elif name == "polyLog":
            order, arg = args
            add("cut", n, "known", "cut z in (1, inf) (Li_s(1) infinite for s <= 1)",
                set_=and_(eq(im(arg), 0), lt(1, re(arg))))
        elif name.startswith("hypergeometric"):
            # HG-01: the cuts in z and the lower-parameter poles of the ordinary functions
            if name.startswith("hypergeometricPFQ"):
                p, q = int(args[0].to_python()), int(args[1].to_python())
                upper, lower, arg = args[2:2 + p], args[2 + p:-1], args[-1]
            elif name.startswith("hypergeometric0F1"):
                upper, lower, arg = [], [args[0]], args[1]
            elif name == "hypergeometricU" or name.startswith("hypergeometric1F1"):
                upper, lower, arg = [args[0]], [args[1]], args[2]
            else:
                upper, lower, arg = list(args[:2]), [args[2]], args[3]
            def _nonpos_int(v):
                try:
                    q = v.to_python() if v.kind == "number" else None
                except TypeError:          # a non-real number
                    q = None
                return q is not None and q <= 0 and q == int(q)
            terminating = any(_nonpos_int(a) for a in upper)
            if name == "hypergeometricU":
                add("cut", n, "known", "principal, cut z in (-inf, 0] (values on it as Mathematica)",
                    set_=real_axis_below(arg, 0))
                add("branchPoint", n, "known", "z = 0 (U is finite there only for Re(b) < 1)", set_=eq(arg, 0))
            elif len(upper) == len(lower) + 1 and not terminating:
                add("cut", n, "known", "cut z in (1, inf), continuous from below (as Mathematica)",
                    set_=and_(eq(im(arg), 0), lt(1, re(arg))))
                add("branchPoint", n, "known", "z = 1 (finite there only when Re(sum b - sum a) > 0)", set_=eq(arg, 1))
            elif len(upper) > len(lower) + 1 and not terminating:
                add("undefined", n, "known", "p > q + 1: a divergent series without a stated summation", api.false)
            if not name.endswith("Regularized") and name != "hypergeometricU" and not terminating:
                for b in lower:
                    add("pole", n, "known", "a lower parameter at 0, -1, -2, ... is a pole of the ordinary function "
                        "(the Regularized form is finite)", set_=eq(api.gamma(b) ** -1, 0))
        elif name == "expIntegralE":
            order, arg = args
            add("undefined", n, "candidate", "E_n(z) is singular at z = 0 for n <= 1", ne(arg, 0))
            add("cut", n, "known", "principal, cut z in (-inf, 0], as Mathematica", set_=real_axis_below(arg, 0))
        elif name == "piecewise":
            for c in args[1:-1:2]:
                if c.kind == "call" and c.name in ("lt", "le", "eq", "ne"):
                    add("boundary", n, "known", "a piecewise boundary: the value may jump here", set_=eq(c.args[0], c.args[1]))
        elif name not in ("exp", "sin", "cos", "sinh", "cosh", "re", "im", "conjugate", "abs", "not", "and", "or",
                          "true", "false", "mzv", "ncmul", "stieltjesGamma", "tanh", "atan", "asinh", "erf",
                          "erfc", "airyAi", "airyBi", "airyAiPrime", "airyBiPrime", "sinIntegral", "sinhIntegral",
                          "erfi", "fresnelS", "fresnelC", "sech"):
            add("unknown", n, "unknown", f"no domain information for '{name}' (a declared function or derivative "
                "head): its restrictions are not known", set_=api.true)
    return DomainInfo(e, real, entries)
