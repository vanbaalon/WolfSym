"""Pattern matching for rules in scripts: e /. f(?x, ?y...) -> g(x, y).

A pattern is a script tree (FacetIR object form) in which meta-variables stand for parts of an
expression: ?x (one expression), ?x... (one or more, a sequence) and ?x...? (zero or more);
cond(p, test) adds a condition. Matching is structural on WolfSymb expressions, with sums and
products matched as orderless and flat (a + ?r matches x + y + z with r = y + z) and calls of the
same name matched argument by argument (sequences take runs of arguments). Literal parts of a
pattern are evaluated by the interpreter.
"""

from __future__ import annotations

from itertools import permutations

from ._core import Expr
from .api import number

__all__ = ["PatternRule", "has_meta", "Sequence", "replace_all"]


class Sequence(list):
    """The value of a sequence variable (spliced into calls)."""


class PatternRule:
    def __init__(self, lhs, rhs, env, evaluate):
        self.lhs, self.rhs, self.env, self.evaluate = lhs, rhs, env, evaluate

    def __repr__(self):
        return "pattern rule"


def has_meta(t) -> bool:
    if not isinstance(t, dict) or "head" not in t:
        return False
    if t["head"] == "meta":
        return True
    return any(has_meta(a) for a in t["args"])


def _kind(t):
    k = (t.get("attrs") or {}).get("kind")
    return k["value"] if isinstance(k, dict) and "value" in k else "one"


def _name(t):
    return t["args"][0]["value"]


class Matcher:
    def __init__(self, rule: PatternRule):
        self.rule = rule
        self.literals = {}

    def literal(self, t):
        key = id(t)
        if key not in self.literals:
            self.literals[key] = self.rule.evaluate(t, self.rule.env)
        return self.literals[key]

    # every function returns a list of binding dicts (all ways to match), possibly empty
    def match(self, p, e, b):
        if not isinstance(p, dict):
            return []
        if "head" in p and p["head"] == "meta":
            name = _name(p)
            if name in ("_", ""):
                return [b]
            if name in b:
                return [b] if _equal(b[name], e) else []
            return [{**b, name: e}]
        if "head" in p and p["head"] == "cond":
            out = []
            for bb in self.match(p["args"][0], e, b):
                from .script import Scope
                ok = self.rule.evaluate(p["args"][1], Scope(self.rule.env, bb))
                if ok is True or (isinstance(ok, Expr) and ok == 1):
                    out.append(bb)
            return out
        if "atom" in p:
            v = self.literal(p)
            return [b] if _equal(v, e) else []
        head = p["head"]
        if head == "list":
            if not isinstance(e, list):
                return []
            return self.match_seq(p["args"], list(e), b)
        if not isinstance(e, Expr):
            return []
        if head in ("+", "*"):
            kind = "add" if head == "+" else "mul"
            return self.match_ac(p["args"], e, kind, b)
        if head == "^":
            if e.kind == "pow":
                out = []
                for bb in self.match(p["args"][0], e.args[0], b):
                    out += self.match(p["args"][1], e.args[1], bb)
                return out
            return []
        if head == "neg":
            return self.match(p["args"][0], -e, b)
        if head in ("-", "/") and len(p["args"]) == 2:
            v = self.literal(p) if not has_meta(p) else None
            return [b] if v is not None and _equal(v, e) else []
        # a call f(args)
        if not has_meta(p):
            return [b] if _equal(self.literal(p), e) else []
        if e.kind != "call" or e.name != head:
            return []
        return self.match_seq(p["args"], list(e.args), b)

    def match_seq(self, ps, es, b):
        if not ps:
            return [b] if not es else []
        p = ps[0]
        if isinstance(p, dict) and p.get("head") == "meta" and _kind(p) in ("seq", "seq?"):
            lo = 1 if _kind(p) == "seq" else 0
            out = []
            for k in range(lo, len(es) - _min_len(ps[1:]) + 1):
                name = _name(p)
                val = Sequence(es[:k])
                if name in ("_", ""):              # anonymous: binds nothing (x___ twice need not agree)
                    out += self.match_seq(ps[1:], es[k:], b)
                    continue
                if name in b:
                    if not _equal_seq(b[name], val):
                        continue
                    bb = b
                else:
                    bb = {**b, name: val}
                out += self.match_seq(ps[1:], es[k:], bb)
            return out
        if not es:
            return []
        out = []
        for bb in self.match(p, es[0], b):
            out += self.match_seq(ps[1:], es[1:], bb)
        return out

    def match_ac(self, ps, e, kind, b):
        """Orderless, flat matching of a sum or product: fixed parts are tried against the terms
        in every assignment, a sequence or the last single variable takes the rest."""
        terms = list(e.args) if e.kind == kind else [e]
        seqs = [p for p in ps if isinstance(p, dict) and p.get("head") == "meta" and _kind(p) in ("seq", "seq?")]
        fixed = [p for p in ps if p not in seqs]
        if not seqs and fixed and fixed[-1].get("head") == "meta":
            seqs, fixed = [fixed[-1]], fixed[:-1]   # the last plain variable takes the remaining terms
            rest_one = True
        else:
            rest_one = False
        if len(seqs) > 1 or len(fixed) > len(terms) or len(terms) > 8:
            return []
        out = []
        for chosen in permutations(range(len(terms)), len(fixed)):
            bs = [b]
            for p, k in zip(fixed, chosen):
                bs = [bb2 for bb in bs for bb2 in self.match(p, terms[k], bb)]
                if not bs:
                    break
            rest = [terms[k] for k in range(len(terms)) if k not in chosen]
            for bb in bs:
                if seqs:
                    if not rest and (rest_one or _kind(seqs[0]) == "seq"):
                        continue
                    value = _combine(rest, kind)
                    name = _name(seqs[0])
                    if name in bb and not _equal(bb[name], value):
                        continue
                    out.append({**bb, name: value})
                elif not rest:
                    out.append(bb)
        return out


def _min_len(ps):
    return sum(0 if (isinstance(p, dict) and p.get("head") == "meta" and _kind(p) == "seq?") else 1 for p in ps)


def _combine(terms, kind):
    out = number(0 if kind == "add" else 1)
    for t in terms:
        out = out + t if kind == "add" else out * t
    return out


def _equal(a, b):
    if isinstance(a, list) or isinstance(b, list):
        return isinstance(a, list) and isinstance(b, list) and len(a) == len(b) and all(map(_equal, a, b))
    try:
        return bool(a == b)
    except Exception:
        return False


def _equal_seq(a, b):
    return len(a) == len(b) and all(map(_equal, a, b))


def _rebuild(e: Expr, args):
    from .calculus import rebuild_node
    return rebuild_node(e, args)


def replace_all(value, rules, evaluate_rhs):
    """Mathematica's ReplaceAll: the first rule that matches a subexpression (tried from the top)
    replaces it; replaced parts are not searched again. evaluate_rhs(rule, bindings) gives the
    replacement."""
    def go(v):
        for r in rules:
            if isinstance(r, PatternRule):
                if isinstance(v, list) and r.lhs.get("head") != "list":
                    continue
                hit = Matcher(r).match(r.lhs, v, {})
                if hit:
                    return evaluate_rhs(r, hit[0])
            elif _equal(r[0], v):
                return r[1]
        if isinstance(v, list):
            return [go(x) for x in v]
        if not isinstance(v, Expr):
            return v
        if not v.args:
            return v
        return _rebuild(v, [go(a) for a in v.args])
    return go(value)
