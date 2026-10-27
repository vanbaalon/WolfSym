"""Exact univariate rational sign charts and finite integer witness searches.

Denominators must be defined throughout a Boolean predicate. Cancelled source
poles can be supplied through ``excluded`` or the converter's source-domain scope.
No CAD, symbolic-parameter case splitting, or unbounded Diophantine search.
"""
from dataclasses import dataclass
from fractions import Fraction
from functools import cmp_to_key
from time import monotonic
from math import lcm
from . import api
from .algebraic import roots, to_algnum, from_algnum, algebraic_compare, _poly_coeffs
from .errors import UnsupportedDomainError


def _positive_int(n, name):
    if isinstance(n, bool) or not isinstance(n, int) or n < 1:
        raise ValueError(name + ' must be a positive integer')


def _conditions(condition, parameters, excluded):
    from .assumptions import _SOURCE_DOMAIN
    if isinstance(condition, (list, tuple)): condition = api.and_(*condition)
    if condition is True: condition = api.true
    if condition is False: condition = api.false
    condition = api.and_(condition, *excluded, *_SOURCE_DOMAIN.get())
    if parameters:
        for v in parameters.values():
            if isinstance(v,(float,complex,bool)):raise UnsupportedDomainError('parameters must have exact rational values')
            try: Fraction(api._as_expr(v).to_python())
            except (TypeError, ValueError): raise UnsupportedDomainError('parameters must have exact rational values') from None
        condition = api.substitute(condition, parameters)
    return condition


def _tree(condition, atom):
    if not isinstance(condition, api.Expr) or condition.kind != 'call':
        raise UnsupportedDomainError('expected a Boolean combination of polynomial relations')
    name = condition.name
    if name in ('true', 'false'): return (name,)
    if name in ('and', 'or', 'not'):
        return (name, *(_tree(a, atom) for a in condition.args))
    if name not in ('lt', 'le', 'eq', 'ne'):
        raise UnsupportedDomainError('unsupported relation: ' + name)
    return (name, atom(*condition.args))


def _truth(tree, sign):
    op = tree[0]
    if op == 'true': return True
    if op == 'false': return False
    if op == 'and': return all(_truth(t, sign) for t in tree[1:])
    if op == 'or': return any(_truth(t, sign) for t in tree[1:])
    if op == 'not': return not _truth(tree[1], sign)
    s = sign(tree[1])
    return {'lt': s < 0, 'le': s <= 0, 'eq': s == 0, 'ne': s != 0}[op]


@dataclass(frozen=True)
class RealInterval:
    """None endpoints mean negative/positive infinity; equal closed endpoints are a point."""
    lower: object
    upper: object
    lower_closed: bool = False
    upper_closed: bool = False


@dataclass(frozen=True)
class RealSet:
    variable: object
    intervals: tuple
    excluded: tuple = ()
    exact: bool = True

    def contains(self, value):
        value = api._as_expr(value)
        if not to_algnum(value).is_real(): return False
        for r in self.intervals:
            lo = 1 if r.lower is None else algebraic_compare(value, r.lower)
            hi = -1 if r.upper is None else algebraic_compare(value, r.upper)
            if (lo > 0 or lo == 0 and r.lower_closed) and (hi < 0 or hi == 0 and r.upper_closed): return True
        return False

    @property
    def condition(self):
        rows = []
        for r in self.intervals:
            if r.lower is not None and r.upper is not None and algebraic_compare(r.lower, r.upper) == 0:
                rows.append(api.eq(self.variable, r.lower)); continue
            sides = []
            if r.lower is not None: sides.append((api.le if r.lower_closed else api.lt)(r.lower, self.variable))
            if r.upper is not None: sides.append((api.le if r.upper_closed else api.lt)(self.variable, r.upper))
            rows.append(api.and_(*sides))
        return api.or_(*rows)

    def witnesses(self, count=1):
        _positive_int(count, 'count')
        points = []
        for r in self.intervals:
            if r.lower is not None and r.upper is not None and algebraic_compare(r.lower, r.upper) == 0:
                points.append(r.lower)
            else:
                # Deterministic distinct exact interior points, also for half-lines.
                for i in range(1, count - len(points) + 1):
                    if r.lower is None and r.upper is None: p = api.number(i - 1)
                    elif r.lower is None: p = r.upper - i
                    elif r.upper is None: p = r.lower + i
                    else: p = r.lower + (r.upper-r.lower)*api.rational(i, count+1)
                    points.append(p)
            if len(points) >= count: break
        return tuple(points[:count])


def reduce_real(condition, variable, *, parameters=None, excluded=(), max_degree=64, max_atoms=128):
    """Exact real solution set for Boolean rational-polynomial constraints over Q.

    Parameters must be explicitly assigned rational values. The sign chart uses
    FLINT QQbar comparisons, including at repeated and irrational roots. Source
    denominators are excluded even if rational simplification cancels them.
    """
    _positive_int(max_degree, 'max_degree'); _positive_int(max_atoms, 'max_atoms')
    if not isinstance(variable, api.Expr) or variable.kind != 'symbol': raise ValueError('variable must be a symbol')
    if parameters and variable in parameters:raise ValueError('the solved variable cannot be assigned as a parameter')
    condition = _conditions(condition, parameters, excluded)
    polynomials = {}; denominators = set(); atoms = []
    def poly(p):
        p = api.expand(p)
        if p not in polynomials:
            try:
                terms=api.coefficients(p,variable)
                if any(not isinstance(k,int) or k<0 for k in terms):raise ValueError('nonpolynomial exponent')
                cs = _poly_coeffs(p, variable)
            except (ValueError, TypeError, UnsupportedDomainError):
                raise UnsupportedDomainError('constraints require rational polynomial coefficients and one real variable') from None
            if len(cs)-1 > max_degree: raise UnsupportedDomainError('constraint polynomial exceeds max_degree')
            polynomials[p] = tuple((str(c.numerator), str(c.denominator)) for c in cs)
        return p
    def capture(e):
        if e.kind == 'pow':
            base, power = e.args
            try: n = Fraction(power.to_python())
            except (TypeError, ValueError): n = 0
            if n < 0:
                bn,bd=api.fraction(api.together(base))
                denominators.add(poly(bn));denominators.add(poly(bd))
        for a in e.args: capture(a)
    def atom(a, b):
        if len(atoms) >= max_atoms: raise UnsupportedDomainError('constraint exceeds max_atoms')
        capture(a); capture(b)
        n, d = api.fraction(api.together(a-b))
        pair = (poly(n), poly(d)); denominators.add(pair[1]); atoms.append(pair)
        return pair
    tree = _tree(condition, atom)
    critical = []
    for p in polynomials:
        api.check_abort()
        if len(polynomials[p]) > 1:
            critical.extend(to_algnum(r) for r, _ in roots(p, variable, radicals=False) if to_algnum(r).is_real())
    critical.sort(key=cmp_to_key(lambda a,b: a.compare_real(b)))
    distinct = []
    for r in critical:
        if not distinct or r.compare_real(distinct[-1]): distinct.append(r)
    endpoints = [from_algnum(r, degree_two_radicals=False) for r in distinct]
    def valid(point):
        cache = {}
        def sign(p):
            if p not in cache: cache[p] = point.evaluate_rational_poly(polynomials[p]).sign()
            return cache[p]
        if any(sign(d) == 0 for d in denominators): return False
        return _truth(tree, lambda pair: sign(pair[0])*sign(pair[1]))
    one = to_algnum(api.number(1)); two = to_algnum(api.number(2))
    pieces = []
    for i in range(len(distinct)+1):
        left = endpoints[i-1] if i else None
        right = endpoints[i] if i < len(distinct) else None
        sample = (distinct[i-1].add(distinct[i]).div(two) if left is not None and right is not None
                  else distinct[i-1].add(one) if left is not None
                  else distinct[i].sub(one) if right is not None else one)
        if valid(sample): pieces.append(RealInterval(left, right))
        if right is not None and valid(distinct[i]): pieces.append(RealInterval(right, right, True, True))
    merged = []
    for r in pieces:
        if merged and merged[-1].upper is not None and r.lower is not None and algebraic_compare(merged[-1].upper, r.lower) == 0 and (merged[-1].upper_closed or r.lower_closed):
            prev = merged.pop(); merged.append(RealInterval(prev.lower, r.upper, prev.lower_closed, r.upper_closed))
        else: merged.append(r)
    return RealSet(variable, tuple(merged), tuple(api.ne(d, 0) for d in denominators if len(polynomials[d])>1))


@dataclass(frozen=True)
class WitnessResult:
    witnesses: tuple
    status: str
    exhaustive: bool
    candidates_checked: int
    bounds: tuple | None
    domain: str
    # exhaustive refers only to the stated domain and finite bounds, never all Z^n.


def find_instance(condition, variables, *, domain='reals', bounds=None, count=1,
                  parameters=None, excluded=(), max_candidates=100000, time_limit=None):
    """Find exact witnesses; finite integer searches distinguish exhaustion from budgets.

    Real searches support one variable; integer searches require inclusive finite
    integer bounds for every variable and rational polynomial predicates.
    """
    _positive_int(count, 'count'); _positive_int(max_candidates, 'max_candidates')
    if time_limit is not None and (not isinstance(time_limit,(int,float)) or not 0 <= time_limit < float('inf')): raise ValueError('time_limit must be finite and nonnegative')
    variables = (variables,) if isinstance(variables, api.Expr) else tuple(variables)
    if not variables or len(set(variables)) != len(variables) or any(v.kind != 'symbol' for v in variables): raise ValueError('distinct symbolic variables required')
    if parameters and any(v in parameters for v in variables):raise ValueError('solved variables cannot be assigned as parameters')
    if domain == 'reals':
        if len(variables) != 1 or bounds is not None or time_limit is not None:
            raise UnsupportedDomainError('real witness search supports one variable, with bounds in its predicate and no time budget')
        region = reduce_real(condition, variables[0], parameters=parameters, excluded=excluded)
        points = region.witnesses(count)
        rows = tuple({variables[0]:p} for p in points)
        return WitnessResult(rows, 'found' if len(rows)==count else 'exhausted', len(rows)<count, 0, None, domain)
    if domain != 'integers': raise UnsupportedDomainError('domain must be reals or integers')
    if bounds is None or len(bounds)!=len(variables): raise ValueError('one finite integer bound pair per variable is required')
    bounds = tuple(tuple(b) for b in bounds)
    if any(len(b)!=2 or any(isinstance(x,bool) or not isinstance(x,int) for x in b) or b[0]>b[1] for b in bounds): raise ValueError('bounds must be ordered integer pairs')
    condition = _conditions(condition, parameters, excluded)
    def atom(a,b):
        try:
            terms = api.coefficients(api.expand(a-b), list(variables))
            if any(any(not isinstance(k,int) or k<0 for k in powers) for powers in terms):
                raise UnsupportedDomainError('negative or noninteger polynomial exponents')
            rational_terms=[(powers,Fraction(c.to_python())) for powers,c in terms.items()]
            scale=lcm(*(c.denominator for _,c in rational_terms))
            return tuple((powers,int(c*scale)) for powers,c in rational_terms)
        except (ValueError, TypeError, UnsupportedDomainError): raise UnsupportedDomainError('integer search requires rational polynomial predicates') from None
    tree = _tree(condition, atom); start = monotonic(); checked = 0; rows = []
    def points():
        p=[lo for lo,hi in bounds]
        while True:
            yield tuple(p)
            for i in range(len(p)-1,-1,-1):
                if p[i]<bounds[i][1]:p[i]+=1;break
                p[i]=bounds[i][0]
            else:return
    for point in points():
        if checked%64==0:api.check_abort()
        if time_limit is not None and monotonic()-start >= time_limit: status = 'time_limit'; break
        if checked >= max_candidates: status = 'candidate_limit'; break
        def sign(terms):
            total = 0
            for powers,c in terms:
                for x,p in zip(point,powers): c *= x**p
                total += c
            return (total>0)-(total<0)
        checked += 1
        if _truth(tree, sign):
            rows.append(dict(zip(variables, map(api.number, point))))
            if len(rows) == count: status = 'found'; break
    else: status = 'exhausted'
    return WitnessResult(tuple(rows), status, status=='exhausted', checked, bounds, domain)
