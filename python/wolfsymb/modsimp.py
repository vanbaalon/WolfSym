"""Simplification modulo equations (core plan C3.2).

The equations ``p_i = q_i`` generate an ideal I of Q[generators]. The target is mapped to a rational function of
generators (sin, cos, ... of an argument, exp(base) and its inverse, radicals of rational numbers and any other
non-polynomial atom become new variables, with the relations sin^2 + cos^2 = 1, cosh^2 - sinh^2 = 1,
exp(a) exp(-a) = 1 and r^q = b^p added to the ideal), numerator and denominator are reduced by a Groebner basis of I,
and the result is mapped back. Several monomial orders are tried (lex with each generator last, and degrevlex); the
normal form with the smallest leaf count wins. A normal form equal to the input only counts when no order changes
the input, so that equations are always used when they can be (``x^2 + y`` modulo ``x^2 + y^2 = 1`` is
``-y^2 + y + 1``, as in the plan; Mathematica leaves it alone).

>>> from wolfsymb import parse
>>> simplify_modulo(parse('sin(x)^2'), ['cos(x) == 1/2'])
3/4
>>> simplify_modulo(parse('x^4 + x^2 + x'), ['x^3 == 1'])
x * (x + 2)

``variables=[...]`` keeps those variables last in the elimination order (lex, so they are the ones that survive).
``equations`` accepts strings ``"lhs == rhs"``, ``Equation`` objects, ``eq(lhs, rhs)`` expressions, pairs and
expressions (meaning expr = 0).
"""

from __future__ import annotations

from fractions import Fraction

from . import api
from .errors import BudgetExceeded, UnsupportedDomainError, WolfSymbError

__all__ = ["simplify_modulo", "normal_form", "SCRIPT_FUNCTIONS"]

_CIRCULAR = {"sin", "cos", "tan", "sec", "csc", "cot"}
_HYPER = {"sinh", "cosh", "tanh", "sech", "csch", "coth"}


# ------------------------------------------------------------------------------------------------ equations

def _split_string(s: str):
    if "==" in s:
        l, r = s.split("==", 1)
    elif "=" in s and not any(t in s for t in ("<=", ">=", "!=")):
        l, r = s.split("=", 1)
    else:
        return api.parse(s)
    return api.parse(l) - api.parse(r)


def _zero_form(eq):
    """The expression whose vanishing is the equation."""
    from .calculus import Equation
    if isinstance(eq, str):
        return _split_string(eq)
    if isinstance(eq, Equation):
        return api._as_expr(eq.lhs) - api._as_expr(eq.rhs)
    if isinstance(eq, (tuple, list)) and len(eq) == 2:
        a = api._as_expr(eq[0])
        return a - api._as_expr(eq[1], a.context)
    e = api._as_expr(eq)
    if e.kind == "call" and e.head.name == "eq" and len(e.args) == 2:
        return e.args[0] - e.args[1]
    return e


# ------------------------------------------------------------------------------------------------ atomisation

class _Atoms:
    def __init__(self, exprs):
        self.taken = {str(s) for e in exprs for s in api.free_symbols(e)}
        self.back: dict = {}          # generator -> original expression
        self.relations: list = []
        self.keys: dict = {}
        self.aux: list = []           # generators in creation order
        self.trig_args: set = set()
        self.k = 0

    def fresh(self, tag):
        while True:
            name = f"ms{tag}{self.k}"
            self.k += 1
            if name not in self.taken:
                self.taken.add(name)
                return api.symbol(name)

    def gen(self, key, orig, tag):
        if key not in self.keys:
            g = self.fresh(tag)
            self.keys[key] = g
            self.back[g] = orig
            self.aux.append(g)
        return self.keys[key]

    def trig(self, name, arg):
        """(sin(arg) or sinh(arg) generator, cos or cosh generator) with their Pythagorean relation."""
        hyper = name in _HYPER
        s_name, c_name = ("sinh", "cosh") if hyper else ("sin", "cos")
        s = self.gen((s_name, arg), getattr(api, s_name)(arg), "s")
        c = self.gen((c_name, arg), getattr(api, c_name)(arg), "c")
        if (hyper, arg) not in self.trig_args:
            self.trig_args.add((hyper, arg))
            self.relations.append(c * c - s * s - 1 if hyper else s * s + c * c - 1)
        return s, c

    def exp(self, arg):
        """exp(arg) as a product of powers of exp(base_term) generators (and their inverses)."""
        terms = list(arg.args) if arg.kind == "add" else [arg]
        out = api.number(1)
        for t in terms:
            k, base = 1, t
            if t.kind == "mul" and t.args[0].kind == "number":
                v = t.args[0].to_python() if hasattr(t.args[0], "to_python") else None
                try:
                    fv = Fraction(v)
                except (TypeError, ValueError):
                    fv = None
                if fv is not None and fv.denominator == 1 and fv != 0:
                    k = int(fv)
                    rest = t.args[1:]
                    base = rest[0] if len(rest) == 1 else api.rebuild(t, list(rest))
            if base.kind == "number" and base.to_python() == 0 if base.kind == "number" and hasattr(base, "to_python") else False:
                continue
            u = self.gen(("exp", base), api.exp(base), "u")
            wkey = ("expinv", base)
            if wkey not in self.keys:
                w = self.gen(wkey, api.exp(-base), "w")
                self.relations.append(u * w - 1)
            out = out * (u ** k if k >= 0 else self.keys[wkey] ** (-k))
        return out


def _conv(e, A: _Atoms, memo):
    if e in memo:
        return memo[e]
    k = e.kind
    if k in ("add", "mul"):
        out = api.rebuild(e, [_conv(a, A, memo) for a in e.args])
    elif k == "pow":
        b, x = e.args
        if x.kind == "number" and x.to_python() is not None and Fraction(x.to_python()).denominator == 1:
            out = _conv(b, A, memo) ** int(Fraction(x.to_python()))
        elif x.kind == "number" and b.kind == "number":
            fx = Fraction(x.to_python())
            q = fx.denominator
            if q > 6 or b.to_python() is None or Fraction(b.to_python()) <= 0:
                out = A.gen(("atom", e), e, "a")
            else:
                r = A.gen(("rad", b, q), b ** api.number(Fraction(1, q).__str__()) if False else api.parse(f"{b}^(1/{q})"), "r")
                if (b, q) not in getattr(A, "_rad", set()):
                    A._rad = getattr(A, "_rad", set()) | {(b, q)}
                    A.relations.append(r ** q - b)
                out = r ** int(fx.numerator)
        else:
            out = A.gen(("atom", e), e, "a")
    elif k == "constant":
        out = A.gen(("atom", e), e, "k")
    elif k == "call":
        name = e.head.name
        if len(e.args) == 1 and name in _CIRCULAR | _HYPER:
            arg = e.args[0]
            s, c = A.trig(name, arg)
            out = {"sin": s, "cos": c, "tan": s / c, "sec": 1 / c, "csc": 1 / s, "cot": c / s,
                   "sinh": s, "cosh": c, "tanh": s / c, "sech": 1 / c, "csch": 1 / s, "coth": c / s}[name]
        elif len(e.args) == 1 and name == "exp":
            out = A.exp(e.args[0])
        else:
            out = A.gen(("atom", e), e, "a")
    else:
        out = e
    memo[e] = out
    return out


# ------------------------------------------------------------------------------------------------ reduction

def _orders(gens, targets, variables):
    """The (generator list, monomial order) candidates, first generator largest."""
    n = len(gens)
    out = []
    if variables:
        last = [g for g in gens if g in variables]
        first = [g for g in gens if g not in variables]
        return [(first + last, "lex")]
    out.append((list(gens), "lex"))
    tset = set().union(*[api.free_symbols(t) for t in targets]) if targets else set()
    cand = [g for g in gens if g in tset] or list(gens)
    for g in cand[:4]:
        order = [h for h in gens if h != g] + [g]
        if (order, "lex") not in out:
            out.append((order, "lex"))
    out.append((list(gens), "degrevlex"))
    return out[:7] if n <= 8 else out[:2] + [(list(gens), "degrevlex")]


def _reduce_one(f, basis, gens, order):
    from .polytools import polynomial_reduce
    return polynomial_reduce(f, basis, gens, order=order)[1]


def _inverse(d, basis, gens, taken):
    """h with d h = 1 modulo the ideal (a polynomial in gens), or None."""
    from .algebra import groebner_basis
    k = 0
    while f"msinv{k}" in taken:
        k += 1
    t = api.symbol(f"msinv{k}")
    try:
        gb = groebner_basis(list(basis) + [d * t - 1], [t] + list(gens), order="lex")
    except Exception:
        return None
    h = _reduce_one(t, gb, [t] + list(gens), "lex")
    return None if t in api.free_symbols(h) else h


def _in_call_args(e, sym):
    stack = [(e, False)]
    while stack:
        x, inside = stack.pop()
        if x == sym:
            if inside:
                return True
            continue
        if x.kind in ("add", "mul", "pow", "call"):
            stack.extend((a, inside or x.kind == "call") for a in x.args)
    return False


def _substitute_linear(e, eqs):
    """Options (expression, equations) after solving an equation that is linear in a symbol occurring inside function
    arguments (b = 2 a, a + c = pi/2) and substituting it before the atoms are mapped, so that sin(b) becomes
    sin(2 a) and trig_expand applies. The first option is the input; one option per symbol that can be eliminated."""
    out = [(e, list(eqs))]
    for i, q in enumerate(eqs):
        for sym in sorted(api.free_symbols(q), key=str):
            if not any(_in_call_args(x, sym) for x in [e] + list(eqs[:i]) + list(eqs[i + 1:])):
                continue
            try:
                at0 = api.expand(api.substitute(q, {sym: api.number(0)}))
                c = api.expand(api.substitute(q, {sym: api.number(1)}) - at0)
                if c.kind != "number" or c == 0 or api.expand(q - c * sym - at0) != 0 or sym in api.free_symbols(at0):
                    continue
                val = api.expand(-at0 / c)
                rest = [api.substitute(x, {sym: val}) for j, x in enumerate(eqs) if j != i]
                out.append((api.substitute(e, {sym: val}), rest))
            except WolfSymbError:
                continue
    return out


def _candidates(v):
    """v and its collected / factored variants."""
    out = [v]
    try:
        out.append(api.factor(v))
        for g in sorted(api.free_symbols(v), key=str)[:3]:
            out.append(api.collect(v, [g]))
    except WolfSymbError:
        pass
    return out


def normal_form(expr, equations, variables=None):
    """The simplified form of ``expr`` modulo ``equations`` (see the module docstring); ``expr`` itself when no
    order changes it. Raises ``ValueError`` for inconsistent equations and ``UnsupportedDomainError`` when an equation
    is not rational in its atoms."""
    e = api._as_expr(expr)
    eqs = [_zero_form(q) for q in (equations if isinstance(equations, (list, tuple)) else [equations])]
    best = None
    for e1, eqs1 in _substitute_linear(e, eqs):
        r = _normal_form(e, e1, eqs1, variables)
        if best is None or api.leaf_count(r) < api.leaf_count(best):
            best = r
        if variables:
            break
    return best


def _normal_form(e0, e, eqs, variables):
    """Normal form of e (e0 is the user's input, e the substituted expression) modulo eqs."""
    from .algebra import groebner_basis
    if any(api._has_trig(x) for x in [e] + eqs):
        from .trig import trig_expand
        e, eqs = trig_expand(e), [trig_expand(q) for q in eqs]
    A = _Atoms([e] + eqs)
    memo: dict = {}
    polys = []
    for q in eqs:
        t = api.together(_conv(q, A, memo))
        polys.append(api.expand(api.numerator(t)))
    tgt = api.together(_conv(e, A, memo))
    num, den = api.expand(api.numerator(tgt)), api.expand(api.denominator(tgt))
    polys += [api.expand(r) for r in A.relations]
    polys = [p for p in polys if p != 0]
    gens_set = set()
    for p in polys + [num, den]:
        gens_set |= api.free_symbols(p)
    var_set = set()
    if variables:
        vs = variables if isinstance(variables, (list, tuple)) else [variables]
        # a preferred user symbol stays; preferred expressions map to their generators
        for v in vs:
            v = api._as_expr(v)
            var_set |= {A.keys[key] for key in A.keys if key[-1] == v or (len(key) > 1 and key[1] == v)} | (
                {v} if v in gens_set else set())
    aux = [g for g in A.aux if g in gens_set]
    plain = sorted((g for g in gens_set if g not in A.back), key=str)
    gens = aux + plain
    if not gens:
        return e if e != e0 and api.leaf_count(e) < api.leaf_count(e0) else e0
    best = None
    if e != e0:  # after substitution of linear relations and trig_expand
        best = (api.leaf_count(e), e)
    variants = [(polys, {}, _orders(gens, [num, den], var_set))]
    if not variables and not aux and 2 <= len(plain) <= 3 and polys:
        # symmetric-type results (x^3 + y^3 modulo x + y = 3 is 27 - 9 x y): products of pairs as extra variables
        prods = {}
        for ia in range(len(plain)):
            for ib in range(ia + 1, len(plain)):
                m = A.fresh("m")
                prods[m] = plain[ia] * plain[ib]
        pp = polys + [m - xy for m, xy in prods.items()]
        variants.append((pp, prods, [(plain + list(prods), "lex")]))
    for polys_v, extra_back, order_list in variants:
      for order_gens, order in order_list:
        basis = groebner_basis(polys_v, order_gens, order=order) if polys_v else []
        if any(b == 1 or b == api.number(1) for b in basis):
            raise ValueError("simplify_modulo: the equations are inconsistent")
        n2 = _reduce_one(num, basis, order_gens, order) if basis else num
        d2 = _reduce_one(den, basis, order_gens, order) if basis else den
        if d2 == 0:
            continue
        if order == "lex" and basis and d2.kind != "number" and len(order_gens) <= 6:
            inv = _inverse(d2, basis, order_gens, A.taken)
            if inv is not None:
                n2, d2 = _reduce_one(api.expand(n2 * inv), basis, order_gens, order), api.number(1)
        val = api.together(n2 / d2) if d2 != 1 else n2
        val = api.expand(val) if d2 == 1 else val
        val = api.substitute(val, {**A.back, **extra_back})
        for cand in (_candidates(val) if not variables else [val]):
            c = api.leaf_count(cand)
            if best is None or c < best[0]:
                best = (c, cand)
    if best is None:
        return e0
    if variables:
        return best[1]
    return best[1] if best[0] < api.leaf_count(e0) else e0


def _has_radical(e):
    from .simplifyext import scan
    return scan(e)[0]


def _radicands(e, equations, variables):
    """``e`` with every non-integer power of a sum or product replaced by the power of the radicand's normal form
    (sqrt(E0^2 - p^2) -> sqrt(m^2) modulo E0^2 = p^2 + m^2): equal on the variety, and the root is then an atom."""
    if not e.args:
        return e
    args = [_radicands(a, equations, variables) for a in e.args]
    if e.kind == "pow" and args[0].kind in ("add", "mul") and args[1].kind == "number":
        try:
            frac = Fraction(args[1].to_python()).denominator != 1
        except (TypeError, ValueError):
            frac = False
        if frac:
            nf = normal_form(args[0], equations, variables)
            if api.leaf_count(nf) < api.leaf_count(args[0]):
                args[0] = nf
    return api.rebuild(e, args) if any(a is not b for a, b in zip(args, e.args)) else e


def simplify_modulo(expr, equations, variables=None, seconds=30.0):
    """``expr`` simplified modulo ``equations``; see :func:`normal_form`. ``seconds`` is a cooperative time budget
    (None for none); when it runs out the input is returned."""
    def run():
        e = api._as_expr(expr)
        if not variables and _has_radical(e):
            e = _radicands(e, equations, variables)
        return normal_form(e, equations, variables)

    if seconds is None:
        return run()
    try:
        with api.time_limit(seconds):
            return run()
    except BudgetExceeded:
        return api._as_expr(expr)


SCRIPT_FUNCTIONS = {
    "simplifyModulo": lambda e, eqs, *vs: simplify_modulo(
        e, list(eqs) if isinstance(eqs, (list, tuple)) else [eqs], list(vs[0]) if vs and isinstance(vs[0], (list, tuple)) else None),
}
