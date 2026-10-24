"""Original seed constructions for automatic search (seeds, not solved problems).

Each family performs an actual exact calculation over Q (a remainder sequence, a
Cramer solve, a recursion, a substitution, a derivative-based invariant, ...)
and keeps the resulting representation before any global simplifier is called.
Every divisor introduced by the construction is captured through Dom before
normalization. No notebook, research or Mathematica expression and no frozen
evaluation input is used. Ancestry components declare genuine shared
construction mechanisms; topic tags are separate and carry no ancestry meaning.
"""
from contextvars import ContextVar
from functools import lru_cache
import itertools
import math
import random

from .. import kernel
from .authored_extra_families import Dom, E, R, S, V, add, det, minor, mul, poch

ws = kernel.ws
VERSION = 'search-seed-families/1'
_VARIANT = ContextVar('owned_constructor_variant', default=0)
diff, sub = kernel.differentiate, ws.substitute


def rng_for(*parts): return random.Random('|'.join(map(str, parts)))


def seed(key, params, rng_seed, build): return {'key': key, 'params': params, 'rng_seed': rng_seed, 'build': build}


def grid(name, params_list, maker):
    out = []
    for i, params in enumerate(params_list):
        rng_seed = f'{name}|{i}|{sorted(params.items())}'
        if _VARIANT.get():rng_seed += f'|owned-variant:{_VARIANT.get()}'
        def build(params=params, rng_seed=rng_seed): return maker(random.Random(rng_seed), **params)
        out.append(seed(f'{name}:' + ','.join(f'{k}={v}' for k, v in sorted(params.items())), params, rng_seed, build))
    return out


def cramer(M, b, dom):
    D = det(M)
    return [dom.div(det([[b[r] if c == j else M[r][c] for c in range(len(M))] for r in range(len(M))]), D) for j in range(len(M))]


# ======================================================= Euclidean remainders

def _poly(rng, x, a, degree):
    return add((rng.randint(-3, 3)+(rng.randint(0, 1)*a if i % 2 else 0))*x**i for i in range(degree))+x**degree


def _leading(p, x):
    d = ws.degree(p, x); return d, ws.coeff(ws.expand(p), x**d) if d else ws.expand(p)


def _remainders(f, g, x, dom, steps):
    """Euclid over Q(a): each division step keeps its unsimplified leading-coefficient quotient."""
    out = [f, g]
    for _ in range(steps):
        r, d = out[-2], out[-1]
        dn, dd_ = ws.fraction(ws.together(d)); dn = ws.expand(dn)
        if dn == 0 or ws.degree(dn, x) == 0: break
        ddeg, dlead = ws.degree(dn, x), dom.div(ws.coeff(dn, x**ws.degree(dn, x)), dd_)
        for _ in range(16):
            rn, rd = ws.fraction(ws.together(r)); rn = ws.expand(rn)
            if rn == 0 or ws.degree(rn, x) < ddeg: break
            rdeg = ws.degree(rn, x); rlead = dom.div(ws.coeff(rn, x**rdeg), rd)
            r = r-dom.div(rlead, dlead)*x**(rdeg-ddeg)*d
        out.append(r)
    return out


def fam_remainder_sequence():
    def make(rng, deg, steps):
        x, a = V('x a'); dom = Dom(); f, g = _poly(rng, x, a, deg), _poly(rng, x, a, deg-1)
        seq = _remainders(f, g, x, dom, steps)
        return seq[-1], dom
    return grid('remainder', [{'deg': d, 'steps': s} for d in (5, 6, 7, 8, 9, 10) for s in (2, 3, 4, 5)], make)


def fam_sturm_chain():
    def make(rng, deg, member):
        x, a = V('x a'); dom = Dom(); f = _poly(rng, x, a, deg)
        seq = _remainders(f, diff(f, x), x, dom, member)
        return dom.div(seq[-1], seq[-2]) if member > 1 else seq[-1], dom
    return grid('sturm', [{'deg': d, 'member': m} for d in (5, 6, 7, 8, 9, 10) for m in (2, 3, 4, 5)], make)


# ================================================== reconstruction/elimination

def fam_pade_reconstruction():
    def make(rng, L, M, extra):
        x, a = V('x a'); dom = Dom()
        P = add((rng.randint(-2, 2)+(a if i == 1 else 0))*x**i for i in range(L+1))+1
        Q = 1+add((rng.randint(-2, 2)+(a if i == M else 0))*x**i for i in range(1, M+1))
        f = P/Q; order = L+M+extra
        series = ws.series(f, x, point=0, order=order)
        c = [series.coefficient(k) for k in range(order+1)]
        # denominator coefficients q_1..q_M from the Toeplitz system, then numerator by convolution
        T = [[c[L+i-j] if L+i-j >= 0 else E(0) for j in range(1, M+1)] for i in range(1, M+1)]
        q = cramer(T, [-c[L+i] for i in range(1, M+1)], dom)
        qq = [E(1)]+q
        p = [add(qq[j]*c[i-j] for j in range(0, min(i, M)+1)) for i in range(L+1)]
        return dom.div(add(p[i]*x**i for i in range(L+1)), add(qq[j]*x**j for j in range(M+1))), dom
    return grid('pade', [{'L': L, 'M': M, 'extra': e} for L in (2, 3, 4, 5) for M in (2, 3, 4, 5) for e in (0, 1)], make)


def fam_linear_elimination():
    def make(rng, deg, nested):
        x, y, a = V('x y a'); dom = Dom()
        A = x+rng.randint(1, 3)*a; B = x*x-rng.randint(1, 3)*a*x+rng.randint(-2, 2)
        yv = dom.div(-B, A)
        P = add(add(rng.randint(-2, 2)*x**i for i in range(deg-j+1))*y**j for j in range(deg+1))
        val = sub(P, {y: yv})
        if nested:
            z = S('z'); P2 = z**2+x*z+a; val = sub(P2, {z: val})*1
        return val, dom
    return grid('elim', [{'deg': d, 'nested': n} for d in (4, 5, 6, 7, 8, 9, 10, 11) for n in (False, True)], make)


def fam_cayley_bezout_quotient():
    def make(rng, deg, pair):
        x, y, a = V('x y a'); dom = Dom()
        f = lambda t: add((rng.randint(-2, 2)+(a if i == 0 else 0))*t**i for i in range(deg))+t**deg
        rng2 = random.Random(rng.random())
        g = lambda t: add((rng2.randint(-2, 2)+(a if i == 1 else 0))*t**i for i in range(deg-pair))+t**(deg-pair)
        return dom.div(f(x)*g(y)-f(y)*g(x), x-y), dom
    return grid('bezout', [{'deg': d, 'pair': p} for d in (5, 6, 7, 8, 9, 10, 11) for p in (0, 2, 3)], make)


# ====================================================== symmetric recursions

def fam_newton_girard():
    def make(rng, n, k, shift):
        xs = V('x1 x2 x3 x4')[:n]
        p = [None]+[add((x+shift)**i for x in xs) for i in range(1, k+1)]
        e = [E(1)]
        for m in range(1, k+1): e.append(R(1, m)*add((-1)**(i-1)*e[m-i]*p[i] for i in range(1, m+1)))
        return e[k], Dom()
    return grid('newton', [{'n': n, 'k': k, 'shift': s} for n in (3, 4) for k in (5, 6, 7, 8, 9, 10, 11) for s in (0, 1)], make)


def fam_principal_specialisation():
    def make(rng, n, shape):
        q = S('q'); lam = list(shape)+[0]*(n-len(shape)); dom = Dom()
        num = det([[q**((i)*(lam[j]+n-1-j)) for j in range(n)] for i in range(n)])
        den = det([[q**((i)*(n-1-j)) for j in range(n)] for i in range(n)])
        return dom.div(num, den), dom
    shapes = {4: ((3, 2, 1), (3, 3), (4, 2, 1), (4, 3, 1), (5, 3, 1)), 5: ((2, 1), (3, 2, 1), (3, 1, 1), (2, 2, 1, 1), (4, 2, 1), (4, 3, 2, 1)), 6: ((2, 1), (3, 2, 1), (2, 2, 1, 1), (3, 3, 2))}
    return grid('principal', [{'n': n, 'shape': s} for n, ss in shapes.items() for s in ss], make)


def fam_moment_cumulant():
    def make(rng, kind, order):
        t, p, r = V('t p r'); dom = Dom()
        if kind == 'negative_binomial': pgf = dom.div((1-p)**2, (1-p*t)**2)
        elif kind == 'geometric_mix': pgf = dom.div(r*(1-p), 1-p*t)+(1-r)*t
        elif kind == 'shifted_geometric': pgf = dom.div(t*(1-p), 1-p*t)
        else: pgf = dom.div(1-p, 1-p*t)*dom.div(1+r*t, 1+r)
        m = [E(1)]; g = pgf
        for _ in range(order): g = t*diff(g, t); m.append(sub(g, {t: 1}))   # factorial-free raw moments E[X^k]
        kappa = [None]
        for n in range(1, order+1):
            kappa.append(m[n]-add(math.comb(n-1, j-1)*kappa[j]*m[n-j] for j in range(1, n)))
        return kappa[order], dom
    return grid('cumulant', [{'kind': k, 'order': o} for k in ('negative_binomial', 'geometric_mix', 'product', 'shifted_geometric') for o in (3, 4, 5, 6, 7, 8, 9)], make)


# =========================================================== graph recursions

def _canon(n, edges):
    return (n, tuple(sorted(tuple(sorted(e)) for e in edges)))


def _contract(n, edges, e):
    u, v = e; mapping = {w: (u if w == v else w) for w in range(n)}; keep = sorted(set(mapping.values())); idx = {w: i for i, w in enumerate(keep)}
    out = []
    for a, b in edges:
        if (a, b) == e or (b, a) == e: continue
        a2, b2 = idx[mapping[a]], idx[mapping[b]]
        if a2 != b2: out.append((a2, b2))
    return len(keep), out


def _deletion_contraction(n, edges, q, memo, flow=False):
    key = _canon(n, edges)
    if key in memo: return memo[key]
    if not edges: value = (q**n if not flow else E(1))
    else:
        e = edges[0]; rest = [x for x in edges if x != e]
        if flow:
            value = _deletion_contraction(*_contract(n, edges, e), q, memo, True)-_deletion_contraction(n, rest, q, memo, True)
        else:
            value = _deletion_contraction(n, rest, q, memo)-_deletion_contraction(*_contract(n, edges, e), q, memo)
    memo[key] = value
    return value


GRAPHS = {'triangle': (3, [(0, 1), (1, 2), (0, 2)]), 'square': (4, [(0, 1), (1, 2), (2, 3), (3, 0)]),
          'diamond': (4, [(0, 1), (1, 2), (2, 3), (3, 0), (0, 2)]), 'k4': (4, list(itertools.combinations(range(4), 2))),
          'house': (5, [(0, 1), (1, 2), (2, 3), (3, 4), (4, 0), (1, 4)]), 'wheel5': (5, [(0, k) for k in range(1, 5)]+[(1, 2), (2, 3), (3, 4), (4, 1)]),
          'prism': (6, [(0, 1), (1, 2), (2, 0), (3, 4), (4, 5), (5, 3), (0, 3), (1, 4), (2, 5)]), 'k23': (5, [(i, j) for i in range(2) for j in range(2, 5)]),
          'pentagon_chord': (5, [(0, 1), (1, 2), (2, 3), (3, 4), (4, 0), (0, 2)]),
          'k5': (5, list(itertools.combinations(range(5), 2))), 'cube': (8, [(a, b) for a in range(8) for b in range(a+1, 8) if bin(a ^ b).count('1') == 1]),
          'k33': (6, [(i, j) for i in range(3) for j in range(3, 6)]), 'wheel6': (6, [(0, k) for k in range(1, 6)]+[(k, k % 5+1) for k in range(1, 6)])}


def fam_chromatic_ratio():
    def make(rng, graph, other):
        q = S('q'); dom = Dom(); memo = {}
        n1, e1 = GRAPHS[graph]; n2, e2 = GRAPHS[other]
        # glue along the edge (0,1) of both graphs: vertices of the second graph shift by n1-2
        shift = lambda v: v if v < 2 else v+n1-2
        glued = list(e1)+[(shift(a), shift(b)) for a, b in e2 if {a, b} != {0, 1}]
        P1 = _deletion_contraction(n1, list(e1), q, memo); P2 = _deletion_contraction(n2, list(e2), q, memo)
        Pg = _deletion_contraction(n1+n2-2, glued, q, memo)
        dom.guard(P1*P2)
        return dom.div(Pg*q*(q-1), P1*P2), dom
    small = ('triangle', 'square', 'diamond', 'k4', 'house', 'pentagon_chord', 'k23')
    return grid('chromatic', [{'graph': g, 'other': o} for g in small for o in small if g <= o], make)


def fam_flow_polynomial():
    def make(rng, graph, scale):
        q = S('q'); n, edges = GRAPHS[graph]; memo = {}
        F = _deletion_contraction(n, list(edges), q, memo, flow=True)
        return F*(q+scale)-sub(F, {q: q+1})*scale if scale else F, Dom()
    return grid('flow', [{'graph': g, 'scale': s} for g in GRAPHS for s in (0, 1)], make)


def fam_matching_polynomial():
    def make(rng, graph, weighted, quantity):
        x, w = V('x w'); n, edges = GRAPHS[graph]; memo = {}; dom = Dom()
        def m(vertices):
            # vertex recursion m(G) = x m(G-v) - w sum_{u~v} m(G-v-u); products with x stay unexpanded
            if vertices in memo: return memo[vertices]
            if not vertices: value = E(1)
            else:
                v, rest = vertices[0], vertices[1:]
                nbrs = [u for u in rest if (u, v) in edges or (v, u) in edges]
                value = x*m(rest)-(w if weighted else 1)*add(m(tuple(z for z in rest if z != u)) for u in nbrs) if nbrs else x*m(rest)
            memo[vertices] = value; return value
        whole = m(tuple(range(n)))
        if quantity == 'polynomial': return whole, dom
        dom.guard(whole)
        return dom.div(m(tuple(range(1, n))), whole), dom   # vertex resolvent m(G-v)/m(G)
    return grid('matching', [{'graph': g, 'weighted': b, 'quantity': q} for g in GRAPHS for b in (False, True) for q in ('polynomial', 'resolvent')], make)


def fam_fortuin_kasteleyn():
    def make(rng, graph, ratio):
        q, v = V('q v'); n, edges = GRAPHS[graph]; dom = Dom()
        if len(edges) > 12: return None
        def components(subset):
            parent = list(range(n))
            def find(a):
                while parent[a] != a: parent[a] = parent[parent[a]]; a = parent[a]
                return a
            for a, b in subset: parent[find(a)] = find(b)
            return len({find(a) for a in range(n)})
        Z = add(v**len(s)*q**components(s) for r in range(len(edges)+1) for s in itertools.combinations(edges, r))
        dom.guard(Z)
        if ratio == 'energy': return dom.div(v*diff(Z, v), Z), dom
        if ratio == 'specific_heat': return v*diff(dom.div(v*diff(Z, v), Z), v), dom
        return Z, dom
    return grid('fk', [{'graph': g, 'ratio': r} for g in GRAPHS for r in ('energy', 'specific_heat') if len(GRAPHS[g][1]) <= 12], make)


# ================================================================== stat mech

def fam_lattice_gas_density():
    def make(rng, graph, n, two_activity):
        lam, mu = V('l m')
        if graph == 'path':
            Z = [E(1), 1+lam]
            for k in range(2, n+1): Z.append(Z[-1]+(mu if two_activity and k % 2 == 0 else lam)*Z[-2])
            Zn = Z[-1]
        else:   # ladder: transfer over rungs with states (empty, top, bottom)
            a, b, c = E(1), lam, (mu if two_activity else lam)
            for _ in range(n-1): a, b, c = a+b+c, lam*(a+c), (mu if two_activity else lam)*(a+b)
            Zn = a+b+c
        dom = Dom(); dom.guard(Zn)
        return dom.div(lam*diff(Zn, lam), Zn), dom
    return grid('lattice_gas', [{'graph': g, 'n': n, 'two_activity': t} for g in ('path', 'ladder') for n in (5, 7, 9, 11, 13, 15) for t in (False, True)], make)


def fam_dimer_ladder():
    def make(rng, n, ratio):
        a, b = V('a b'); Z = [E(1), b]
        for k in range(2, n+1): Z.append(b*Z[-1]+a*a*Z[-2])
        dom = Dom()
        return (dom.div(Z[-1], Z[-2]) if ratio else Z[-1]*Z[-3]-Z[-2]**2), dom
    return grid('dimer', [{'n': n, 'ratio': r} for n in range(5, 17) for r in (True, False)], make)


def fam_partition_function_moments():
    def make(rng, levels, which):
        x, g = V('x g'); dom = Dom()
        Z = add((g if i == 1 else rng.randint(1, 3))*x**(i*rng.randint(1, 2)) for i in range(levels))
        dom.guard(Z)
        U = dom.div(x*diff(Z, x), Z)
        C = x*diff(U, x)
        return (C if which == 'heat_capacity' else x*diff(C, x)), dom
    return grid('thermo_moments', [{'levels': l, 'which': w} for l in range(3, 15) for w in ('heat_capacity', 'third_cumulant')], make)


# ========================================================== Markov linear solves

def _ctmc(rng, n, rates):
    Q = [[E(0)]*n for _ in range(n)]
    for i in range(n):
        for j in range(n):
            if i != j and (abs(i-j) == 1 or rng.random() < .4): Q[i][j] = rates[(i+2*j) % len(rates)]*rng.randint(1, 2)
        Q[i][i] = -add(Q[i][j] for j in range(n) if j != i)
    return Q


def fam_markov_stationary():
    def make(rng, n, quantity, variant, draw):
        a, b, c, d = V('a b c d'); dom = Dom(); Q = _ctmc(rng, n, [a, b, c, d][:3+variant])
        M = [[Q[j][i] for j in range(n)] for i in range(n-1)]+[[E(1)]*n]
        pi = cramer(M, [E(0)]*(n-1)+[E(1)], dom)
        if quantity == 'ratio': return dom.div(pi[0], pi[1]), dom
        if quantity == 'flux': return add(pi[i]*Q[i][i+1] for i in range(n-1)), dom
        return add((i+1)*pi[i] for i in range(n)), dom
    return grid('stationary', [{'n': n, 'quantity': qn, 'variant': v, 'draw': d} for n in (4, 5, 6) for qn in ('ratio', 'mean', 'flux') for v in (0, 1) for d in (0, 1)], make)


def fam_hitting_probability():
    def make(rng, n, target, draw):
        a, b, c = V('a b c'); dom = Dom()
        W = [[(a if (i+j) % 3 == 0 else b if (i+j) % 3 == 1 else c)*rng.randint(1, 2) if i != j else E(0) for j in range(n)] for i in range(n)]
        interior = list(range(1, n-1))
        out = [add(W[i][k] for k in range(n)) for i in range(n)]
        M = [[(out[i] if i == j else -W[i][j]) for j in interior] for i in interior]
        rhs = [W[i][n-1] if target == 'absorb' else W[i][n-1]+W[i][0] for i in interior]
        h = cramer(M, rhs, dom)
        return (h[0] if target == 'absorb' else add(h)), dom
    return grid('hitting', [{'n': n, 'target': t, 'draw': d} for n in (5, 6, 7) for t in ('absorb', 'either') for d in (0, 1, 2, 3)], make)


# ========================================================= probabilistic recursions

def fam_hoppe_urn():
    def make(rng, n, k):
        th = S('t'); dom = Dom()
        @lru_cache(maxsize=None)
        def p(m, j):
            if m == 1: return E(1 if j == 1 else 0)
            if j < 1 or j > m: return E(0)
            return dom.div(m-1, th+m-1)*p(m-1, j)+dom.div(th, th+m-1)*p(m-1, j-1)
        return p(n, k), dom
    return grid('hoppe', [{'n': n, 'k': k} for n in (8, 10, 12, 14, 16, 18) for k in (3, 4, 5, 6) if k < n], make)


def fam_bayes_net_posterior():
    def make(rng, depth, evidence):
        p, q, r, s = V('p q r s'); dom = Dom()
        # chain A -> B -> C (-> D); CPTs use a few symbols; posterior P(A=1 | last=evidence) by enumeration
        def prob(values):
            pr = p if values[0] else 1-p
            for i in range(1, len(values)):
                t = (r if values[i-1] else s) if i % 2 else (q if values[i-1] else r)
                pr *= t if values[i] else 1-t
            return pr
        states = list(itertools.product((0, 1), repeat=depth))
        num = add(prob(v) for v in states if v[0] == 1 and v[-1] == evidence)
        den = add(prob(v) for v in states if v[-1] == evidence)
        return dom.div(num, den), dom
    return grid('bayesnet', [{'depth': d, 'evidence': e} for d in range(3, 12) for e in (0, 1)], make)


def fam_hmm_forward():
    def make(rng, T, quantity):
        p, q, e, f = V('p q e f'); dom = Dom()
        A = [[1-p, p], [q, 1-q]]; B = [[e, 1-e], [1-f, f]]
        obs = [rng.randint(0, 1) for _ in range(T)]
        alpha = [R(1, 2)*B[0][obs[0]], R(1, 2)*B[1][obs[0]]]
        for o in obs[1:]: alpha = [B[j][o]*(alpha[0]*A[0][j]+alpha[1]*A[1][j]) for j in range(2)]
        total = alpha[0]+alpha[1]
        if quantity == 'predictive':   # P(next observation = 1 | observations)
            return dom.div(add(alpha[i]*A[i][j]*B[j][1] for i in range(2) for j in range(2)), total), dom
        return (dom.div(alpha[0], total) if quantity == 'posterior' else total), dom
    return grid('hmm', [{'T': T, 'quantity': qn} for T in range(3, 10) for qn in ('posterior', 'likelihood', 'predictive')], make)


def fam_binomial_expectation():
    def make(rng, n, f):
        p, a = V('p a'); dom = Dom()
        def g(k):
            if f == 'reciprocal': return R(1, k+1)
            if f == 'shifted_ratio': return dom.div(k+a, k+1)
            if f == 'factorial_moment': return k*(k-1)
            return (-1)**k
        return add(math.comb(n, k)*p**k*(1-p)**(n-k)*g(k) for k in range(n+1)), dom
    return grid('binexp', [{'n': n, 'f': f} for n in (16, 24, 32, 48, 64, 90, 120) for f in ('reciprocal', 'shifted_ratio', 'factorial_moment')], make)


# ================================================================ physics/chemistry

def fam_rayleigh_schrodinger():
    def make(rng, n, order):
        Es = V('e1 e2 e3 e4')[:min(n, 4)]+[E(k+5) for k in range(max(0, n-4))]; l = S('l'); dom = Dom()
        Vm = [[rng.randint(-2, 2) or 1 for _ in range(n)] for _ in range(n)]
        Vm = [[Vm[min(i, j)][max(i, j)] for j in range(n)] for i in range(n)]
        g = lambda k: dom.inv(Es[0]-Es[k])
        e2 = add(Vm[0][k]**2*g(k) for k in range(1, n))
        if order == 2: return Vm[0][0]+l*e2, dom
        e3 = add(Vm[0][k]*Vm[k][m]*Vm[m][0]*g(k)*g(m) for k in range(1, n) for m in range(1, n))-Vm[0][0]*add(Vm[0][k]**2*g(k)**2 for k in range(1, n))
        return Vm[0][0]+l*e2+l*l*e3, dom
    return grid('rspt', [{'n': n, 'order': o} for n in range(5, 21) for o in (2, 3)], make)


def fam_radical_chain():
    def make(rng, mechanism, quantity):
        k1, k2, k3, km, m = V('k1 k2 k3 km m'); dom = Dom()
        if mechanism == 'lindemann_two_step':
            M = [[km*m+k2, -k3*0], [-k2, k3+km]]; b = [k1*m, E(0)]
        elif mechanism == 'branching':
            M = [[k2+km, -k3], [-k2, k3+km*m]]; b = [k1, k1*m]
        elif mechanism == 'three_intermediate':
            M = [[k2+km, -k3, E(0)], [-k2, k3+km, -k1], [E(0), -k3, k1+km*m]]; b = [k1*m, E(0), E(0)]
        elif mechanism == 'cyclic_three':
            M = [[k1+km, E(0), -k3], [-k1, k2+km*m, E(0)], [E(0), -k2, k3+km]]; b = [k1*m, km, E(0)]
        elif mechanism == 'chain_with_return':
            M = [[k1+km, -k2, E(0), E(0)], [-k1, k2+k3, -km, E(0)], [E(0), -k3, km+k1*m, -k2], [E(0), E(0), -k1*m, k2+km]]; b = [k3*m, E(0), E(0), k1]
        else:
            M = [[k2+km, -k3, E(0), E(0)], [-k2, k3+km, -k1, E(0)], [E(0), -k3, k1+km*m, -k2], [-k1, E(0), -k1, k2+k3]]; b = [k1*m, E(0), E(0), k3]
        conc = cramer(M, b, dom)
        rate = k3*conc[-1] if quantity == 'rate' else dom.div(conc[0], add(conc)) if quantity == 'fraction' else dom.div(conc[0], conc[-1])
        return rate, dom
    return grid('radicals', [{'mechanism': mm, 'quantity': qn} for mm in ('lindemann_two_step', 'branching', 'three_intermediate', 'cyclic_three', 'chain_with_return', 'four_intermediate') for qn in ('rate', 'fraction', 'ratio')], make)


def fam_mixed_equilibrium():
    def make(rng, n, payoff, draw):
        a, b, c = V('a b c'); dom = Dom()
        U = [[(a if (i+j) % 3 == 0 else b if (i+j) % 3 == 1 else c)+rng.randint(-2, 2) for j in range(n)] for i in range(n)]
        # opponent mixes y so that every pure row gives the same payoff: U y = v 1, sum y = 1
        M = [[U[i][j]-U[0][j] for j in range(n)] for i in range(1, n)]+[[E(1)]*n]
        y = cramer(M, [E(0)]*(n-1)+[E(1)], dom)
        value = add(U[0][j]*y[j] for j in range(n))
        return (value if payoff == 'value' else dom.div(y[0], y[-1])), dom
    return grid('nash', [{'n': n, 'payoff': p, 'draw': d} for n in (3, 4, 5, 6) for p in ('value', 'odds') for d in (0, 1, 2)], make)


def fam_quadratic_programme():
    def make(rng, n, constrained, draw):
        a, b, c = V('a b c'); dom = Dom()
        A = [[E(0)]*n for _ in range(n)]
        for i in range(n):
            for j in range(i, n): A[i][j] = A[j][i] = ((a if i == j else b)+rng.randint(0, 2)) if (i+j) % 2 == 0 else c+rng.randint(-1, 1)
        g = [rng.randint(-2, 2)+(a if i == 0 else 0) for i in range(n)]
        if constrained:
            M = [[2*A[i][j] for j in range(n)]+[E(1)] for i in range(n)]+[[E(1)]*n+[E(0)]]
            sol = cramer(M, [-gi for gi in g]+[E(1)], dom); xs = sol[:n]
        else:
            xs = cramer([[2*A[i][j] for j in range(n)] for i in range(n)], [-gi for gi in g], dom)
        return add(A[i][j]*xs[i]*xs[j] for i in range(n) for j in range(n))+add(g[i]*xs[i] for i in range(n)), dom
    return grid('qp', [{'n': n, 'constrained': cst, 'draw': d} for n in (3, 4) for cst in (False, True) for d in range(6)], make)


def fam_mason_gain():
    def make(rng, loops, paths):
        g, h, k = V('g h k'); dom = Dom()
        L = [dom.div(-(g if i % 2 == 0 else h)*rng.randint(1, 2), k+rng.randint(1, 3)) for i in range(loops)]
        touching = lambda i, j: abs(i-j) <= 1
        delta = 1-add(L)+add(L[i]*L[j] for i in range(loops) for j in range(i+1, loops) if not touching(i, j)) \
            - add(L[i]*L[j]*L[m] for i, j, m in itertools.combinations(range(loops), 3) if not (touching(i, j) or touching(j, m) or touching(i, m)))
        P = [dom.div(g*h*rng.randint(1, 2), k+i+1) for i in range(paths)]
        delta_k = [1-add(L[j] for j in range(loops) if j > i+1) for i in range(paths)]
        return dom.div(add(P[i]*delta_k[i] for i in range(paths)), delta), dom
    return grid('mason', [{'loops': l, 'paths': p} for l in (6, 7, 8, 9, 10, 11, 12) for p in (1, 2, 3)], make)


def fam_bridge_impedance():
    def make(rng, topology, output, draw):
        s, r, l, c = V('s r l c'); dom = Dom()
        Z = {'R': r, 'L': s*l, 'C': dom.inv(s*c)}
        kinds = ['R', 'L', 'C']
        y = lambda: dom.inv(Z[rng.choice(kinds)]*rng.randint(1, 2))
        n = {'bridged_t': 3, 'lattice': 4, 'random4': 4, 'random5': 5}[topology]
        Y = [[E(0)]*n for _ in range(n)]
        for i, j in itertools.combinations(range(n), 2):
            if topology == 'lattice' or rng.random() < .8:
                yy = y(); Y[i][j] -= yy; Y[j][i] -= yy; Y[i][i] += yy; Y[j][j] += yy
        for i in range(n): Y[i][i] += dom.inv(r*(i+2))
        V_ = cramer(Y, [E(1)]+[E(0)]*(n-1), dom)
        return (dom.div(V_[-1], V_[0]) if output == 'transfer' else V_[0]), dom
    return grid('bridge', [{'topology': t, 'output': o, 'draw': d} for t in ('bridged_t', 'lattice', 'random4', 'random5') for o in ('transfer', 'input') for d in (0, 1, 2)], make)


def fam_secular_determinant():
    def make(rng, graph, masses):
        w, k, m = V('w k m'); dom = Dom()
        n, edges = {'triangle': (3, [(0, 1), (1, 2), (0, 2)]), 'square_diag': (4, [(0, 1), (1, 2), (2, 3), (3, 0), (0, 2)]),
                    'tetra': (4, list(itertools.combinations(range(4), 2))), 'star': (4, [(0, 1), (0, 2), (0, 3), (1, 2)]),
                    'pentagon_star': (5, [(0, 1), (1, 2), (2, 3), (3, 4), (4, 0), (0, 2), (0, 3)]), 'prism5': (6, [(0, 1), (1, 2), (2, 0), (3, 4), (4, 5), (5, 3), (0, 3), (1, 4)]),
                    'path4': (4, [(0, 1), (1, 2), (2, 3)]), 'k5': GRAPHS['k5'], 'house': GRAPHS['house'], 'wheel5': GRAPHS['wheel5']}[graph]
        K = [[E(0)]*n for _ in range(n)]
        for i, j in edges:
            kk = k*(1+(i+j) % 2); K[i][j] -= kk; K[j][i] -= kk; K[i][i] += kk; K[j][j] += kk
        M = [m*(1+(i % 2 if masses else 0)) for i in range(n)]
        D = [[dom.div(K[i][j], M[i])-(w if i == j else 0) for j in range(n)] for i in range(n)]
        return det(D), dom
    return grid('secular', [{'graph': g, 'masses': mm} for g in ('triangle', 'square_diag', 'tetra', 'star', 'pentagon_star', 'prism5', 'path4', 'k5', 'house', 'wheel5') for mm in (False, True)], make)


# ========================================================= differential geometry

def fam_ricci_scalar():
    def make(rng, metric, dimension):
        r, a, b = V('r a b'); dom = Dom()
        f = {'schwarzschild_like': 1-dom.div(a, r), 'charged': 1-dom.div(a, r)+dom.div(b, r*r), 'desitter_like': 1-a*r*r,
             'rational_horizon': dom.div(r-a, r+b)}[metric]
        # 2D metric ds^2 = -f dt^2 + dr^2/f : R = -f''
        R2 = -diff(diff(f, r), r)
        # 3D warped: ds^2 = -f dt^2 + dr^2/f + r^2 dphi^2 : R = -f'' - 2 f'/r
        R3 = -diff(diff(f, r), r)-2*dom.div(diff(f, r), r)
        # 4D static spherically symmetric: R = -f'' - 4 f'/r + 2 (1 - f)/r^2
        R4 = -diff(diff(f, r), r)-4*dom.div(diff(f, r), r)+2*dom.div(1-f, r*r)
        # Kretschmann-like quadratic invariant of the 4D metric (sum of squared curvature components)
        K4 = diff(diff(f, r), r)**2+2*dom.div(diff(f, r), r)**2*2+4*dom.div(1-f, r*r)**2
        return {2: R2, 3: R3, 4: R4, 5: K4}[dimension], dom
    return grid('ricci', [{'metric': m, 'dimension': d} for m in ('schwarzschild_like', 'charged', 'desitter_like', 'rational_horizon') for d in (3, 4, 5)], make)


def fam_gaussian_curvature():
    def make(rng, surface, which):
        x, y, a = V('x y a'); dom = Dom()
        f = {'saddle_quotient': dom.div(x*y, 1+a*x), 'paraboloid_shift': x*x+a*y*y+x*y, 'rational_bump': dom.div(1, 1+x*x+a*y*y),
             'monkey': x**3-3*x*y*y+a*x, 'quotient_saddle': dom.div(x*x-y*y, 1+a*x*y), 'enneper_graph': x**3/3-x*y*y+a*y,
             'quartic_mix': x**4+a*y**4+x*y, 'rational_tent': dom.div(x+y, 1+x*y)*a, 'scherk_rational': dom.div(a*x*x, 1+y*y), 'cubic_cross': x**3+a*x*y*y+y}[surface]
        fx, fy = diff(f, x), diff(f, y); fxx, fyy, fxy = diff(fx, x), diff(fy, y), diff(fx, y)
        W = 1+fx**2+fy**2
        K = dom.div(fxx*fyy-fxy**2, W**2)
        H2num = ((1+fy**2)*fxx-2*fx*fy*fxy+(1+fx**2)*fyy)**2
        return (K if which == 'gauss' else dom.div(H2num, 4*W**3)), dom
    return grid('gausscurv', [{'surface': s, 'which': w} for s in ('saddle_quotient', 'paraboloid_shift', 'rational_bump', 'monkey', 'quotient_saddle', 'enneper_graph', 'quartic_mix', 'rational_tent', 'scherk_rational', 'cubic_cross') for w in ('gauss', 'mean_squared')], make)


def fam_evolute():
    def make(rng, curve, coordinate):
        t, a = V('t a'); dom = Dom()
        X, Y = {'parabola': (t, a*t*t), 'cubic': (t, t**3+a*t), 'folium_param': (dom.div(3*a*t, 1+t**3), dom.div(3*a*t*t, 1+t**3)),
                'rational_circle': (dom.div(1-t*t, 1+t*t)*a, dom.div(2*t, 1+t*t)*a),
                'lemniscate': (dom.div(t*(1+t*t), 1+t**4)*a, dom.div(t*(1-t*t), 1+t**4)), 'nodal': (t*t-a, t*(t*t-a)),
                'cissoid': (dom.div(a*t*t, 1+t*t), dom.div(a*t**3, 1+t*t)), 'witch': (2*a*t, dom.div(2*a, 1+t*t)),
                'strophoid': (dom.div(a*(t*t-1), t*t+1), dom.div(a*t*(t*t-1), t*t+1)), 'quartic': (t, t**4-a*t*t)}[curve]
        x1, y1 = diff(X, t), diff(Y, t); x2, y2 = diff(x1, t), diff(y1, t)
        k = dom.div(x1**2+y1**2, x1*y2-y1*x2)
        if coordinate == 'radius_squared': return dom.div((x1**2+y1**2)**3, (x1*y2-y1*x2)**2), dom
        return (X-y1*k if coordinate == 'x' else Y+x1*k), dom
    return grid('evolute', [{'curve': c, 'coordinate': o} for c in ('parabola', 'cubic', 'folium_param', 'rational_circle', 'lemniscate', 'nodal', 'cissoid', 'witch', 'strophoid', 'quartic') for o in ('x', 'y', 'radius_squared')], make)


# ================================================================ curve geometry

def fam_parametrisation_residual():
    def make(rng, curve, shift):
        t, a = V('t a'); dom = Dom(); x, y = V('x y')
        F, X, Y = {'nodal_cubic': (y*y-x*x*(x+a), t*t-a, t*(t*t-a)), 'cissoid': (y*y*(a-x)-x**3, dom.div(a*t*t, 1+t*t), dom.div(a*t**3, 1+t*t)),
                   'strophoid': (y*y*(a-x)-x*x*(a+x), dom.div(a*(t*t-1), t*t+1), dom.div(a*t*(t*t-1), t*t+1)),
                   'folium': (x**3+y**3-3*a*x*y, dom.div(3*a*t, 1+t**3), dom.div(3*a*t*t, 1+t**3)),
                   'conic': (x*x+a*y*y-1, dom.div(1-a*t*t, 1+a*t*t), dom.div(2*t, 1+a*t*t)),
                   'lemniscate': ((x*x+y*y)**2-a*(x*x-y*y), dom.div(t*(1+t*t), 1+t**4), dom.div(t*(1-t*t), 1+t**4)),
                   'trifolium': ((x*x+y*y)**2-a*x*(x*x-3*y*y), dom.div(a*(1-3*t*t), (1+t*t)**2), dom.div(a*t*(1-3*t*t), (1+t*t)**2))}[curve]
        Xs = sub(X, {t: t+shift}) if shift else X; Ys = sub(Y, {t: t+shift}) if shift else Y
        tangent = diff(F, x)*diff(Xs, t)+diff(F, y)*diff(Ys, t)
        return sub(F+t*tangent, {x: Xs, y: Ys}), dom
    return grid('param_residual', [{'curve': c, 'shift': s} for c in ('nodal_cubic', 'cissoid', 'strophoid', 'folium', 'conic', 'lemniscate', 'trifolium') for s in (0, 1, 3)], make)


def fam_six_points_on_conic():
    def make(rng, conic, numeric):
        t, a = V('t a'); dom = Dom()
        P = {'unit': lambda u: (dom.div(1-u*u, 1+u*u), dom.div(2*u, 1+u*u)), 'ellipse': lambda u: (dom.div(1-u*u, 1+u*u), a*dom.div(2*u, 1+u*u)),
             'hyperbola': lambda u: (dom.div(1+u*u, 2*u), dom.div(1-u*u, 2*u)*a), 'parabola': lambda u: (u, a*u*u+u),
             'shifted_circle': lambda u: (dom.div(1-u*u, 1+u*u)+a, dom.div(2*u, 1+u*u)-1)}[conic]
        params = [E(v) for v in (2, 3, R(1, 2), -1, R(-1, 3))][:numeric]+[t+k for k in range(5-numeric)]+[t*t+1]
        rows = [[X*X, X*Y, Y*Y, X, Y, E(1)] for X, Y in (P(u) for u in params)]
        return det(rows), dom
    return grid('conic6', [{'conic': c, 'numeric': n} for c in ('unit', 'ellipse', 'hyperbola', 'parabola', 'shifted_circle') for n in (5, 4, 3)], make)


def fam_inscribed_polygon_area():
    def make(rng, sides, symbolic):
        dom = Dom(); base = V('t1 t2 t3 t4')[:symbolic]; ts = [base[k % symbolic]+k//symbolic for k in range(sides)]
        pts = [(dom.div(1-u*u, 1+u*u), dom.div(2*u, 1+u*u)) for u in ts]
        return add(pts[i][0]*pts[(i+1) % sides][1]-pts[(i+1) % sides][0]*pts[i][1] for i in range(sides))*R(1, 2), dom
    return grid('polyarea', [{'sides': s, 'symbolic': y} for s in (4, 5, 6, 7, 8, 9, 10, 12) for y in (2, 3, 4) if y <= s], make)


# ======================================================= polynomial transforms

def fam_macwilliams():
    codes = {'repetition5': {0: 1, 5: 1}, 'hamming7': {0: 1, 3: 7, 4: 7, 7: 1}, 'parity6': {0: 1, 2: 15, 4: 15, 6: 1}, 'golay_like12': {0: 1, 6: 16, 12: 1}}
    def make(rng, code, alphabet):
        x, y, q = V('x y q'); weights = codes[code]; n = max(weights)
        W = lambda u, v: add(cnt*u**(n-w)*v**w for w, cnt in weights.items())
        size = sum(weights.values()); dom = Dom()
        if alphabet == 'binary': return W(x+y, x-y)*R(1, size), dom
        if alphabet == 'q_ary': return dom.div(W(x+(q-1)*y, x-y), q**2), dom
        return dom.div(W(x+(q-1)*y, x-y)+W(x-y, x+(q-1)*y), q), dom
    return grid('macwilliams', [{'code': c, 'alphabet': a} for c in codes for a in ('binary', 'q_ary', 'q_symmetric')], make)


def fam_stirling_basis_change():
    def make(rng, n, shift):
        x, a = V('x a')
        def stirling2(n, k):
            return sum((-1)**i*math.comb(k, i)*(k-i)**n for i in range(k+1))//math.factorial(k)
        fall = lambda k: mul(x+shift*a-i for i in range(k))
        return add(stirling2(n, k)*fall(k) for k in range(n+1)), Dom()
    return grid('stirling', [{'n': n, 'shift': s} for n in range(10, 36, 3) for s in (0, 1)], make)


def fam_bernstein_operator():
    def make(rng, n, moment):
        x, a = V('x a')
        f = lambda u: u**moment+a*u if moment > 1 else u+a
        return add(math.comb(n, k)*f(R(k, n))*x**k*(1-x)**(n-k) for k in range(n+1)), Dom()
    return grid('bernstein_op', [{'n': n, 'moment': m} for n in (16, 24, 32, 48, 64, 80) for m in (1, 2, 3)], make)


def fam_bspline():
    def make(rng, degree, identity):
        x, a = V('x a'); dom = Dom()
        knots = [E(0), E(1), a, a+1, a+2, 2*a+2, 2*a+3, 3*a+3, 3*a+4, 3*a+5, 4*a+5, 4*a+6, 5*a+6, 5*a+7, 6*a+7, 6*a+8][:2*degree+2]
        @lru_cache(maxsize=None)
        def N(i, p):
            if p == 0: return E(1 if i == degree else 0)   # the span [t_degree, t_degree+1]
            zero = lambda e: e.kind == 'number' and kernel.rational_value(e) == 0
            left = E(0) if zero(N(i, p-1)) else dom.div(x-knots[i], knots[i+p]-knots[i])*N(i, p-1)
            right = E(0) if zero(N(i+1, p-1)) else dom.div(knots[i+p+1]-x, knots[i+p+1]-knots[i+1])*N(i+1, p-1)
            return left+right
        if identity == 'partition': return add(N(i, degree) for i in range(0, degree+1)), dom
        if identity == 'single': return N(degree//2, degree), dom
        if identity == 'knot_average': return add(R(1, degree)*add(knots[i+j] for j in range(1, degree+1))*N(i, degree) for i in range(degree+1))-x, dom
        y = S('y')
        psi = lambda i: mul(y-knots[i+j] for j in range(1, degree+1))
        return add(psi(i)*N(i, degree) for i in range(0, degree+1)), dom
    return grid('bspline', [{'degree': d, 'identity': i} for d in (2, 3, 4, 5, 6, 7) for i in ('partition', 'marsden', 'single', 'knot_average')], make)


# ================================================================ special/series

def fam_hypergeometric_contiguous():
    def make(rng, n, relation):
        z, b, c = V('z b c'); dom = Dom(); a = -n
        F = lambda bb, cc: add(dom.div(poch(a, k)*poch(bb, k), poch(cc, k)*math.factorial(k))*z**k for k in range(n+1))
        if relation == 'c_contiguous':
            expr = c*(c-1)*(z-1)*F(b, c-1)+c*(c-1-(2*c-a-b-1)*z)*F(b, c)+(c-a)*(c-b)*z*F(b, c+1)
        else:
            expr = (c-b)*F(b-1, c)+(2*b-c-z*b+a*z)*F(b, c)+b*(z-1)*F(b+1, c)
        return expr, dom
    return grid('contiguous', [{'n': n, 'relation': r} for n in (5, 6, 7, 8, 9, 10, 12, 14, 16) for r in ('c_contiguous', 'b_contiguous')], make)


def fam_annuity_sums():
    def make(rng, n, stages):
        r, g = V('r g'); dom = Dom(); v = dom.inv(1+r)
        flows = [(1+g)**k if stages == 1 or k < n//2 else (1+g)**(n//2)*(1+2*g)**(k-n//2) for k in range(n)]
        return add(flows[k]*v**(k+1) for k in range(n)), dom
    return grid('annuity', [{'n': n, 'stages': s} for n in (8, 12, 16, 20, 26, 32, 40, 48, 64, 90, 120) for s in (1, 2)], make)


# ===================================================== added constructions

def fam_inclusion_exclusion():
    def make(rng, n, symbolic):
        ps = V('p1 p2 p3 p4')[:symbolic]+[R(1, k+2) for k in range(n-symbolic)]
        total = add((-1)**(len(sub_)+1)*mul(ps[i] for i in sub_) for r in range(1, n+1) for sub_ in itertools.combinations(range(n), r))
        return total, Dom()
    return grid('inclexcl', [{'n': n, 'symbolic': s_} for n in (5, 6, 7, 8, 9) for s_ in (3, 4)], make)


def fam_reynolds_average():
    def make(rng, n, form, group):
        xs = V('x1 x2 x3 x4')[:n]; dom = Dom()
        def f(v):
            if form == 'ratio': return dom.div(v[0]+2*v[1], v[1]+v[2]+1)
            if form == 'pole_pair': return dom.div(v[0]*v[1], (v[0]-v[1]+2)*(v[2]+3))
            if form == 'cross': return dom.div((v[0]-v[1])*(v[2]+1), v[0]+v[2]+2)
            if form == 'reciprocal_sum': return dom.inv(v[0]+1)+dom.div(v[1], v[0]*v[2]+1)
            return dom.div(v[0]**2, v[1]+v[2]*(1 if n < 4 else v[3]))+v[1]
        perms = list(itertools.permutations(xs)) if group == 'symmetric' else [xs[k:]+xs[:k] for k in range(n)]
        return R(1, len(perms))*add(f(list(p)) for p in perms), dom
    return grid('reynolds', [{'n': n, 'form': f, 'group': g} for n in (3, 4) for f in ('ratio', 'pole_pair', 'mixed', 'cross', 'reciprocal_sum') for g in ('symmetric', 'cyclic')], make)


def fam_barycentric_reconstruction():
    def make(rng, frame, quantity):
        x, y, a, b = V('x y a b'); dom = Dom()
        if frame == 'anchored': P = [(E(0), E(0)), (a, E(0)), (b, a+b)]
        elif frame == 'rational': P = [(E(0), E(1)), (dom.div(a, 1+a), E(0)), (b, dom.div(1, 1+b))]
        elif frame == 'skew': P = [(a, b), (b, a), (E(1), a*b)]
        elif frame == 'parabolic': P = [(a, a*a), (b, b*b), (a+b, (a+b)**2+1)]
        else: P = [(a, E(1)), (E(2), b), (a+b, a-b)]
        area = lambda A, B, C: (B[0]-A[0])*(C[1]-A[1])-(C[0]-A[0])*(B[1]-A[1])
        Q = (x, y); T = area(*P)
        lam = [dom.div(area(Q, P[1], P[2]), T), dom.div(area(P[0], Q, P[2]), T), dom.div(area(P[0], P[1], Q), T)]
        if quantity == 'x_reconstruction': return add(lam[i]*P[i][0] for i in range(3))-x, dom
        if quantity == 'sum': return add(lam), dom
        if quantity == 'ratio': return dom.div(lam[0], lam[1]+lam[2]), dom
        return add(lam[i]*P[i][0]*P[i][1] for i in range(3)), dom
    return grid('barycentric', [{'frame': f, 'quantity': q} for f in ('anchored', 'rational', 'general', 'skew', 'parabolic') for q in ('x_reconstruction', 'sum', 'quadratic', 'ratio')], make)


def fam_buzen_convolution():
    def make(rng, customers, stations, quantity):
        rhos = V('r1 r2 r3 r4')[:stations]; dom = Dom()
        G = [[E(1)]*(stations+1)]+[[E(0)]*(stations+1) for _ in range(customers)]
        for n in range(1, customers+1):
            for m in range(1, stations+1): G[n][m] = G[n][m-1]+rhos[m-1]*G[n-1][m]
        last = [G[n][stations] for n in range(customers+1)]
        if quantity == 'throughput': return dom.div(last[-2], last[-1]), dom
        return rhos[0]*dom.div(last[-2], last[-1])*(1+dom.div(rhos[0]*last[-3], last[-2])), dom
    return grid('buzen', [{'customers': c, 'stations': st, 'quantity': q} for c in (4, 6, 8, 10, 12) for st in (3, 4) for q in ('throughput', 'utilisation')], make)


def fam_least_squares_fit():
    def make(rng, points, degree, quantity):
        a, b = V('a b'); dom = Dom()
        xs = [a*i+b*(i % 2) for i in range(1, points+1)] if points % 2 else [a+i for i in range(points)]
        ys = [rng.randint(-3, 3)+(i*i if degree > 1 else i) for i in range(points)]
        cols = degree+1
        G = [[add(x**(i+j) for x in xs) for j in range(cols)] for i in range(cols)]
        h = [add(y*x**i for x, y in zip(xs, ys)) for i in range(cols)]
        c = cramer(G, h, dom)
        fit = lambda x: add(c[i]*x**i for i in range(cols))
        if quantity == 'slope': return c[1], dom
        if quantity == 'prediction': return fit(a+b), dom
        return add((y-fit(x))**2 for x, y in zip(xs, ys)), dom
    return grid('lsq', [{'points': p, 'degree': d, 'quantity': q} for p in (3, 4, 5, 6, 7, 8) for d in (1, 2) for q in ('slope', 'residual', 'prediction') if p > d+1], make)


def fam_polya_urn():
    def make(rng, n, k):
        al, be = V('a b'); dom = Dom()
        p = {(0, 0): E(1)}
        for m in range(n):
            nxt = {}
            for j in range(m+2):
                stay = p.get((m, j), E(0))*dom.div(be+m-j, al+be+m) if (m, j) in p else E(0)
                move = p.get((m, j-1), E(0))*dom.div(al+j-1, al+be+m) if (m, j-1) in p else E(0)
                nxt[(m+1, j)] = stay+move
            p.update(nxt)
        return p[(n, k)], dom
    return grid('polya', [{'n': n, 'k': k} for n in (9, 13, 17, 21, 25, 31) for k in (1, 2, 4) if k < n], make)


def fam_integrator_steps():
    def make(rng, method, steps, rhs):
        t, y0, h = V('t y h'); dom = Dom()
        f = {'logistic_rational': lambda tt, yy: dom.div(yy*(1-yy), 1+tt), 'riccati': lambda tt, yy: yy*yy-dom.div(tt, 1+yy),
             'rational_decay': lambda tt, yy: -dom.div(yy, 1+tt*yy), 'cubic_damping': lambda tt, yy: tt-yy**3}[rhs]
        tt, yy = t, y0
        for _ in range(steps):
            if method == 'euler': yy = yy+h*f(tt, yy)
            else:
                k1 = f(tt, yy); k2 = f(tt+h, yy+h*k1); yy = yy+h*R(1, 2)*(k1+k2)
            tt = tt+h
        return yy, dom
    return grid('integrator', [{'method': m_, 'steps': s_, 'rhs': r} for m_, s_ in (('euler', 2), ('euler', 3), ('euler', 4), ('euler', 5), ('heun', 2), ('heun', 3)) for r in ('logistic_rational', 'riccati', 'rational_decay', 'cubic_damping')], make)


# ===================================================== interpolation tables

def _zero(e): return ws.cancel(e) == 0


def fam_thiele_interpolation():
    def make(rng, points, target):
        x, a = V('x a'); dom = Dom()
        f = {'cubic_over_quadratic': lambda u: dom.div(u**3+a*u+1, u*u+a), 'shifted_pole': lambda u: dom.inv(u+a)+u*u,
             'quartic': lambda u: u**4-a*u+2}[target]
        xs = [E(k) for k in range(points)]
        rho = {(i, 0): f(xs[i]) for i in range(points)}
        for k in range(1, points):   # reciprocal differences
            for i in range(points-k):
                d = rho[(i, k-1)]-rho[(i+1, k-1)]
                if _zero(d): return None
                rho[(i, k)] = dom.div(xs[i]-xs[i+k], d)+(rho[(i+1, k-2)] if k >= 2 else 0)
        coef = [rho[(0, 0)], rho[(0, 1)]]+[rho[(0, k)]-rho[(0, k-2)] for k in range(2, points)]
        tail = coef[-1]
        for k in range(points-2, -1, -1):   # Thiele continued fraction, innermost first
            if _zero(tail): return None
            tail = coef[k]+dom.div(x-xs[k], tail)
        return tail, dom
    return grid('thiele', [{'points': n, 'target': t} for n in (3, 4, 5, 6, 7) for t in ('cubic_over_quadratic', 'shifted_pole', 'quartic')], make)


def fam_divided_differences():
    def make(rng, order, kind):
        x, h, c = V('x h c'); dom = Dom()
        f = {'reciprocal': lambda u: dom.inv(u+c), 'square_reciprocal': lambda u: dom.inv((u+c)**2), 'mobius': lambda u: dom.div(u-c, u+c+1)}[kind]
        nodes = [x+k*h for k in range(order+1)]
        table = [f(u) for u in nodes]
        for k in range(1, order+1):
            table = [dom.div(table[i+1]-table[i], nodes[i+k]-nodes[i]) for i in range(len(table)-1)]
        return table[0], dom
    return grid('divdiff', [{'order': o, 'kind': k} for o in range(3, 13) for k in ('reciprocal', 'square_reciprocal', 'mobius')], make)


# ======================================================= elimination determinants

def fam_sylvester_resultant():
    def make(rng, m, n, quantity):
        x, a, b = V('x a b'); dom = Dom()
        fc = [rng.randint(-2, 2)+(a if i == 1 else 0) for i in range(m)]+[E(1)]
        gc = [rng.randint(-2, 2)+(b if i == 0 else a if i == n-1 else 0) for i in range(n)]+[E(1)+(b if quantity == 'leading' else 0)]
        if quantity == 'discriminant':
            gc = [(i+1)*fc[i+1] for i in range(m)]; n = m-1
        size = m+n
        rows = [[(fc[m-(c-r)] if 0 <= c-r <= m else E(0)) for c in range(size)] for r in range(n)]
        rows += [[(gc[n-(c-r)] if 0 <= c-r <= n else E(0)) for c in range(size)] for r in range(m)]
        res = det(rows)
        return (dom.div(res, gc[n]**m) if quantity == 'leading' else res), dom
    return grid('sylvester', [{'m': m, 'n': n, 'quantity': q} for m in (2, 3, 4) for n in (2, 3, 4) for q in ('resultant', 'leading', 'discriminant')
                              if m+n <= 7 and (q != 'discriminant' or n == 2)], make)


def fam_wronskian():
    def make(rng, size, basis):
        x, a = V('x a'); dom = Dom()
        fs = {'poles': [dom.inv(x+a+k) for k in range(size)], 'weighted_powers': [x**k*dom.inv(1+a*x) for k in range(size)],
              'shifted_squares': [dom.div((x+k)**2, x+a+k) for k in range(size)], 'mixed': [x**k+dom.inv(x-a-k) for k in range(size)]}[basis]
        rows = [fs]
        for _ in range(size-1): rows.append([diff(f, x) for f in rows[-1]])
        return det(rows), dom
    return grid('wronskian', [{'size': n, 'basis': b} for n in (2, 3, 4, 5) for b in ('poles', 'weighted_powers', 'shifted_squares', 'mixed')], make)


# ==================================================== iterated rational maps

def fam_newton_iteration():
    def make(rng, poly, method, steps):
        x, a, t = V('x a t'); dom = Dom()
        F = {'cubic': t**3-a*t-1, 'quartic': t**4-a, 'quintic': t**5-a*t*t+1, 'depressed_cubic': t**3+a*t+a}[poly]
        F1 = diff(F, t); F2 = diff(F1, t); u = x
        for _ in range(steps):
            f0, f1, f2 = (sub(g, {t: u}) for g in (F, F1, F2))
            u = u-(dom.div(f0, f1) if method == 'newton' else dom.div(2*f0*f1, 2*f1*f1-f0*f2))
        return u, dom
    return grid('newton_iter', [{'poly': p_, 'method': m_, 'steps': s_} for p_ in ('cubic', 'quartic', 'quintic', 'depressed_cubic')
                                for m_, s_ in (('newton', 1), ('newton', 2), ('newton', 3), ('halley', 1), ('halley', 2))], make)


def fam_erlang_recursion():
    def make(rng, servers, quantity):
        A = S('A'); dom = Dom(); B = E(1)
        for n in range(1, servers+1): B = dom.div(A*B, n+A*B)
        if quantity == 'blocking': return B, dom
        if quantity == 'waiting': return dom.div(servers*B, servers-A*(1-B)), dom   # Erlang C from Erlang B
        return A*(1-B)+dom.div(A*B, servers), dom
    return grid('erlang', [{'servers': n, 'quantity': q} for n in (4, 6, 8, 10, 12, 14, 16, 20) for q in ('blocking', 'waiting', 'carried')], make)


def fam_kalman_riccati():
    def make(rng, steps, form, quantity):
        p, q, r, f = V('p q r f'); dom = Dom(); P = p
        for _ in range(steps):
            K = dom.div(P, P+r)
            P = f*f*((1-K)*P if form == 'standard' else (1-K)**2*P+K*K*r)+q   # Joseph form keeps the gain squared
        return (dom.div(P, P+r) if quantity == 'gain' else P), dom
    return grid('kalman', [{'steps': n, 'form': fm, 'quantity': qn} for n in (2, 3, 4, 5, 6) for fm in ('standard', 'joseph') for qn in ('variance', 'gain')], make)


# ======================================================= network determinants

def fam_effective_resistance():
    def make(rng, graph, pair):
        n, edges = GRAPHS[graph]; dom = Dom()
        if n > 6: return None
        g = V('g1 g2 g3')
        L = [[E(0)]*n for _ in range(n)]
        for k, (i, j) in enumerate(edges):
            c = g[k % 3]*(1+k % 2); L[i][j] -= c; L[j][i] -= c; L[i][i] += c; L[j][j] += c
        u, v = (0, n-1) if pair == 'far' else (0, 1)
        drop = lambda M, idx: [[M[i][j] for j in range(n) if j not in idx] for i in range(n) if i not in idx]
        return dom.div(det(drop(L, {u, v})), det(drop(L, {u}))), dom   # Kirchhoff: R_uv = det L[uv] / det L[u]
    return grid('resistance', [{'graph': g, 'pair': p} for g in GRAPHS for p in ('far', 'adjacent') if GRAPHS[g][0] <= 6], make)


def fam_two_port_cascade():
    def make(rng, sections, load, quantity):
        s, r, l, c = V('s r l c'); dom = Dom()
        Z = [r, s*l, dom.inv(s*c)]
        M = [[E(1), E(0)], [E(0), E(1)]]
        for k in range(sections):
            z = Z[(k+rng.randint(0, 2)) % 3]*(1+k % 2)
            T = [[E(1), z], [E(0), E(1)]] if k % 2 == 0 else [[E(1), E(0)], [dom.inv(z), E(1)]]
            M = [[M[i][0]*T[0][j]+M[i][1]*T[1][j] for j in range(2)] for i in range(2)]
        ZL = {'resistive': r, 'inductive': r+s*l, 'capacitive': dom.inv(s*c)+r}[load]
        if quantity == 'input': return dom.div(M[0][0]*ZL+M[0][1], M[1][0]*ZL+M[1][1]), dom
        return dom.div(ZL, M[0][0]*ZL+M[0][1]), dom
    return grid('twoport', [{'sections': n, 'load': ld, 'quantity': q} for n in (3, 4, 5, 6, 7, 8) for ld in ('resistive', 'inductive', 'capacitive') for q in ('input', 'transfer')], make)


# ========================================================= orthogonalisation

def fam_gram_schmidt():
    def make(rng, degree, weight, quantity):
        x, a = V('x a'); dom = Dom()
        mu = {'linear_tilt': lambda k: R(1, k+1)+a*R(1, k+2), 'jacobi_like': lambda k: dom.inv(k+a+1),
              'two_point': lambda k: E(1)+a**k}[weight]
        inner = lambda p, q: add(p[i]*q[j]*mu(i+j) for i in range(len(p)) for j in range(len(q)))
        basis = []
        for k in range(degree+1):
            v = [E(0)]*k+[E(1)]
            for b in basis:
                cf = dom.div(inner(v, b), inner(b, b))
                v = [(v[i] if i < len(v) else 0)-cf*(b[i] if i < len(b) else 0) for i in range(max(len(v), len(b)))]
            basis.append(v)
        top = basis[-1]
        if quantity == 'norm': return inner(top, top), dom
        return add(top[i]*x**i for i in range(len(top))), dom
    # A two-point functional supports orthogonal polynomials only up to degree 2: degree 3 would divide by a zero norm.
    return grid('gram_schmidt', [{'degree': d, 'weight': w, 'quantity': q} for d in (2, 3, 4) for w in ('linear_tilt', 'jacobi_like', 'two_point')
                                 for q in ('polynomial', 'norm') if w != 'two_point' or d == 2], make)


# ========================================================== derivative towers

def fam_derivative_tower():
    def make(rng, inner, quantity, order):
        x, a = V('x a'); dom = Dom()
        g = {'mobius': dom.div(x+a, 1-a*x), 'quadratic_ratio': dom.div(x*x+a, x+1), 'cubic': x**3+a*x}[inner]
        if quantity == 'schwarzian':
            g1 = diff(g, x); g2 = diff(g1, x); g3 = diff(g2, x)
            return dom.div(g3, g1)-R(3, 2)*dom.div(g2, g1)**2, dom
        h = dom.inv(1+g*g) if quantity == 'arctan_derivative' else dom.div(g, 1+a*g)
        for _ in range(order): h = diff(h, x)
        return h, dom
    return grid('dtower', [{'inner': i, 'quantity': q, 'order': o} for i in ('mobius', 'quadratic_ratio', 'cubic')
                           for q, o in (('schwarzian', 3), ('arctan_derivative', 1), ('arctan_derivative', 2), ('arctan_derivative', 3), ('composite', 2), ('composite', 3))], make)


FAMILIES = {
    # name: (ancestry component, topic tags, explanation, expected phenomena, maker, related existing lineages)
    'remainder_sequence': ('euclidean_remainders', ('polynomial_gcd', 'coefficient_swell'), 'Euclidean remainder over Q(a) with unsimplified leading-coefficient quotients.', ('content_extraction', 'nested_quotient_merge', 'parameter_factor_cancellation'), fam_remainder_sequence, ()),
    'sturm_chain': ('euclidean_remainders', ('polynomial_gcd', 'real_roots'), 'Sturm chain of a parametric polynomial; ratio of consecutive members.', ('content_extraction', 'cancellation_after_regrouping'), fam_sturm_chain, ()),
    'pade_reconstruction': ('series_reconstruction', ('series', 'linear_solve'), 'Pade approximant from series coefficients via a Toeplitz Cramer solve; reconstructs a rational function.', ('hidden_collapse', 'determinant_cancellation', 'temporary_growth'), fam_pade_reconstruction, (('rational_generating_series', 'validation', 'shared_theme'),)),
    'linear_elimination': ('elimination_theory', ('elimination', 'substitution'), 'One variable eliminated by substituting the solution of a linear equation.', ('common_denominator_then_factor', 'collect_in_x'), fam_linear_elimination, (('resultant_product', 'authored_extra', 'shared_theme'),)),
    'cayley_bezout_quotient': ('elimination_theory', ('elimination', 'exact_division'), "Cayley's Bezoutian quotient (f(x)g(y)-f(y)g(x))/(x-y): an exact but hidden division.", ('hidden_exact_division', 'collect_in_x_then_factor'), fam_cayley_bezout_quotient, (('resultant_product', 'authored_extra', 'shared_theme'),)),
    'newton_girard_recursion': ('symmetric_recursions', ('symmetric_functions', 'recursion'), 'Newton-Girard recursion from power sums of n <= 4 shifted variables to e_k with k > n, which vanishes identically (hidden zero).', ('shared_subexpression_expansion', 'hidden_zero'), fam_newton_girard, (('reciprocal_symmetric', 'authored_extra', 'shared_theme'),)),
    'principal_specialisation': ('q_alternants', ('q_series', 'determinants'), 'Bialternant at x_i = q^(i-1): ratio of two q-Vandermonde-type determinants.', ('factor_numerator_denominator', 'cyclotomic_cancellation'), fam_principal_specialisation, (('schur_bialternant', 'authored_extra', 'special_case'),)),
    'moment_cumulant_recursion': ('moment_recursions', ('probability', 'recursion', 'derivatives'), 'Cumulants from raw moments of a rational probability generating function by recursion.', ('merge_terms_with_shared_poles', 'factor_numerators'), fam_moment_cumulant, ()),
    'matching_polynomial': ('graph_polynomial_recursions', ('graph_polynomials', 'recursion'), 'Matching polynomial by the vertex recursion m(G)=x m(G-v)-w sum m(G-v-u); polynomial or vertex resolvent.', ('expand_shared_recursion', 'collect_in_x'), fam_matching_polynomial, ()),
    'fortuin_kasteleyn_sum': ('graph_polynomial_recursions', ('graph_polynomials', 'statistical_mechanics'), 'Random-cluster partition function by subset enumeration; energy ratio v Z_v / Z.', ('factor_shared_polynomials', 'cancel_ratio'), fam_fortuin_kasteleyn, ()),
    'lattice_gas_density': ('transfer_recursions', ('statistical_mechanics', 'derivatives'), 'Hard-core lattice gas on a path or ladder; density l Z_l / Z from a transfer recursion.', ('derivative_of_shared_recursion', 'merge_and_cancel'), fam_lattice_gas_density, ()),
    'dimer_ladder': ('transfer_recursions', ('statistical_mechanics', 'recursion'), 'Dimer coverings of a 2 x n ladder by recursion; ratio or Casoratian-type combination.', ('expand_recursion', 'hidden_factorisation'), fam_dimer_ladder, (('ising_transfer_matrix', 'authored_extra', 'shared_theme'),)),
    'partition_function_moments': ('thermal_moments', ('statistical_mechanics', 'derivatives'), 'Heat capacity and third cumulant from a finite partition function in x = exp(-beta).', ('merge_terms_over_Z_powers', 'factor'), fam_partition_function_moments, ()),
    'markov_stationary': ('markov_linear_solves', ('markov_chains', 'linear_solve'), 'Stationary distribution of a small continuous-time chain via Cramer; ratio or mean.', ('determinant_cancellation', 'content_extraction'), fam_markov_stationary, (('matrix_tree', 'authored_extra', 'shared_theme'),)),
    'hitting_probability': ('markov_linear_solves', ('markov_chains', 'linear_solve'), 'Absorption probabilities of a weighted random walk by a Cramer solve.', ('determinant_cancellation', 'factor'), fam_hitting_probability, ()),
    'bayes_net_posterior': ('probabilistic_enumeration', ('probability', 'enumeration'), 'Posterior in a chain-structured Bayes net by brute-force enumeration.', ('factor_common_cpt_terms', 'cancel'), fam_bayes_net_posterior, (('sequential_bayes', 'authored_extra', 'shared_theme'),)),
    'hmm_forward': ('probabilistic_enumeration', ('probability', 'recursion'), 'HMM forward recursion; likelihood or filtered posterior.', ('expand_recursion', 'collect_in_parameters'), fam_hmm_forward, ()),
    'binomial_expectation': ('probabilistic_enumeration', ('probability', 'sums'), 'Expectations of rational functions of a binomial count, written as the defining sum.', ('hidden_closed_form', 'collect_in_p'), fam_binomial_expectation, ()),
    'rayleigh_schrodinger': ('perturbation_theory', ('quantum_mechanics', 'pole_structures'), 'Second/third-order Rayleigh-Schrodinger corrections with symbolic unperturbed energies.', ('pole_bucket_merge', 'partial_fractions_in_energy'), fam_rayleigh_schrodinger, ()),
    'radical_chain_steady_state': ('kinetic_linear_solves', ('chemical_kinetics', 'linear_solve'), 'Steady-state intermediates of a reaction mechanism by Cramer; rate or fraction.', ('determinant_cancellation', 'factor_rate_constants'), fam_radical_chain, (('enzyme_kinetics', 'authored_extra', 'shared_theme'),)),
    'mixed_equilibrium': ('indifference_solves', ('game_theory', 'linear_solve'), 'Mixed Nash equilibrium from indifference conditions; value or odds.', ('determinant_cancellation', 'factor'), fam_mixed_equilibrium, ()),
    'quadratic_programme': ('optimisation_substitution', ('optimisation', 'linear_solve', 'substitution'), 'Optimum of a quadratic objective (optionally with a Lagrange constraint) substituted back into the objective.', ('substitute_then_cancel', 'merge_terms'), fam_quadratic_programme, (('gram_inverse_contraction', 'multistep', 'shared_theme'),)),
    'mason_gain_formula': ('signal_flow', ('control', 'pole_structures'), "Mason's gain formula with non-touching loop products.", ('nested_denominators', 'merge_and_factor'), fam_mason_gain, ()),
    'bridge_impedance': ('nodal_solves', ('circuits', 'linear_solve'), 'Nodal analysis of RLC bridge networks in s by Cramer; transfer or input quantity.', ('determinant_cancellation', 'collect_in_s'), fam_bridge_impedance, ()),
    'secular_determinant': ('vibration_determinants', ('mechanics', 'determinants'), 'Secular determinant of a small mass-spring network (non-chain topology).', ('symmetry_factorisation', 'collect_in_w'), fam_secular_determinant, ()),
    'gaussian_curvature': ('curvature_from_derivatives', ('geometry', 'derivatives'), 'Gaussian or squared mean curvature of a rational graph surface.', ('common_denominator', 'factor_metric_powers'), fam_gaussian_curvature, ()),
    'evolute': ('curvature_from_derivatives', ('geometry', 'derivatives'), 'Evolute coordinates (centres of curvature) of rational curves.', ('merge_terms', 'cancel'), fam_evolute, ()),
    'parametrisation_residual': ('curve_parametrisations', ('algebraic_curves', 'substitution'), 'Implicit equation plus t times its derivative along a rational parametrisation; both vanish on the curve (hidden zero).', ('hidden_zero', 'collect_in_t'), fam_parametrisation_residual, (('stereographic', 'authored_extra', 'shared_theme'),)),
    'six_points_on_conic': ('curve_parametrisations', ('algebraic_curves', 'determinants'), 'Conic determinant through six rational points of a conic (hidden zero).', ('hidden_zero', 'determinant_cancellation'), fam_six_points_on_conic, (('incidence_theorems', 'authored_extra', 'shared_theme'),)),
    'inscribed_polygon_area': ('curve_parametrisations', ('geometry', 'substitution'), 'Shoelace area of a polygon inscribed in the unit circle via half-angle points.', ('hidden_factorisation', 'merge_denominators'), fam_inscribed_polygon_area, (('half_angle_addition', 'authored_extra', 'shared_theme'),)),
    'stirling_basis_change': ('basis_changes', ('combinatorics', 'polynomial_bases'), 'x^n expanded in falling factorials with Stirling numbers (hidden collapse).', ('expand_then_collect', 'hidden_collapse'), fam_stirling_basis_change, ()),
    'bernstein_operator': ('basis_changes', ('approximation', 'polynomial_bases'), 'Bernstein operator applied to a polynomial with a symbolic coefficient.', ('expand_then_collect', 'factor_content'), fam_bernstein_operator, (('degree_elevation', 'authored_extra', 'shared_theme'),)),
    'bspline_identities': ('spline_recursions', ('splines', 'recursion'), 'Cox-de Boor recursion with symbolic knots: partition of unity (= 1), knot-average identity (= 0), Marsden identity, or one basis function.', ('merge_shared_knot_denominators', 'hidden_collapse', 'hidden_constant'), fam_bspline, (('rational_bezier', 'authored_extra', 'shared_theme'), ('interpolation_divided_differences', 'test', 'shared_theme'))),
    'hypergeometric_contiguous': ('hypergeometric_relations', ('special_functions', 'sums'), 'Contiguous relation among terminating 2F1 polynomials (hidden zero).', ('collect_in_z', 'merge_pochhammer_terms'), fam_hypergeometric_contiguous, (('chu_vandermonde', 'authored_extra', 'shared_theme'),)),
    'reynolds_average': ('group_averaging', ('symmetry', 'pole_structures'), 'Average of a rational function over all variable permutations (Reynolds operator).', ('merge_permutation_images', 'common_denominator_symmetry'), fam_reynolds_average, (('crossing_orbit', 'multistep', 'shared_theme'),)),
    'barycentric_reconstruction': ('area_ratio_coordinates', ('geometry', 'determinants'), 'Barycentric coordinates as area ratios; reconstruction (= 0), normalisation (= 1), quadratic moment and coordinate ratio.', ('hidden_zero', 'merge_over_common_area'), fam_barycentric_reconstruction, (('ceva_menelaus_routh', 'authored_extra', 'shared_theme'),)),
    'buzen_convolution': ('queueing_network_recursions', ('queueing', 'recursion'), "Buzen's convolution algorithm for a closed product-form network; throughput and utilisation ratios.", ('expand_shared_recursion', 'cancel_common_factors'), fam_buzen_convolution, (('queue_occupancy', 'authored_extra', 'shared_theme'),)),
    'least_squares_fit': ('normal_equation_solves', ('statistics', 'linear_solve'), 'Least-squares polynomial fit through points with symbolic abscissae; slope or residual sum of squares.', ('determinant_cancellation', 'merge_residual_terms'), fam_least_squares_fit, (('gram_inverse_contraction', 'multistep', 'shared_theme'),)),
    'integrator_steps': ('rational_map_iterates', ('numerical_analysis', 'recursion', 'substitution'), 'Explicit Euler/Heun steps of a rational ODE with a symbolic step size; stages share subexpressions.', ('merge_nested_quotients', 'collect_in_h'), fam_integrator_steps, ()),
    'thiele_interpolation': ('interpolation_tables', ('interpolation', 'continued_fractions'), 'Thiele continued-fraction interpolant built from reciprocal differences at integer nodes.', ('nested_quotient_collapse', 'hidden_reconstruction'), fam_thiele_interpolation, (('pade_reconstruction', 'search_seeds', 'shared_theme'),)),
    'divided_differences': ('interpolation_tables', ('interpolation', 'recursion'), 'Newton divided-difference table of a rational function on equispaced symbolic nodes.', ('telescoping_merge', 'hidden_product_form'), fam_divided_differences, (('interpolation_divided_differences', 'test', 'same_construction'),)),
    'sylvester_resultant': ('elimination_theory', ('elimination', 'determinants'), 'Sylvester-matrix resultant or discriminant with parametric coefficients (sparse Leibniz expansion).', ('expand_then_factor', 'collect_in_parameters'), fam_sylvester_resultant, (('resultant_product', 'authored_extra', 'shared_theme'),)),
    'wronskian': ('wronskian_determinants', ('differential_equations', 'determinants', 'derivatives'), 'Wronskian of rational functions: determinant of the derivative matrix.', ('common_denominator', 'factor_pole_products'), fam_wronskian, ()),
    'newton_iteration': ('rational_map_iterates', ('numerical_analysis', 'root_finding'), 'Newton or Halley root-finding iterates for parametric polynomials from a symbolic start.', ('merge_nested_quotients', 'factor'), fam_newton_iteration, ()),
    'erlang_recursion': ('rational_map_iterates', ('queueing', 'recursion'), 'Erlang-B blocking by its rational-map recursion; Erlang-C and carried traffic from it.', ('merge_nested_quotients', 'hidden_closed_form'), fam_erlang_recursion, (('queue_occupancy', 'authored_extra', 'shared_theme'),)),
    'kalman_riccati': ('rational_map_iterates', ('estimation', 'recursion'), 'Scalar Kalman-filter Riccati recursion (standard or Joseph form) for variance or gain.', ('merge_nested_quotients', 'collect_in_parameters'), fam_kalman_riccati, ()),
    'effective_resistance': ('nodal_solves', ('circuits', 'graph_laplacians', 'determinants'), 'Effective resistance as a ratio of Laplacian minors (Kirchhoff).', ('determinant_cancellation', 'factor'), fam_effective_resistance, (('matrix_tree', 'authored_extra', 'shared_theme'),)),
    'two_port_cascade': ('two_port_cascades', ('circuits', 'matrix_products'), 'ABCD-matrix cascade of series and shunt RLC sections; input impedance or voltage transfer.', ('nested_denominators', 'collect_in_s'), fam_two_port_cascade, ()),
    'gram_schmidt': ('orthogonalisation', ('orthogonal_polynomials', 'inner_products'), 'Gram-Schmidt on monomials under a parametric moment functional; top polynomial or its norm.', ('merge_nested_quotients', 'factor_content'), fam_gram_schmidt, (('gram_inverse_contraction', 'multistep', 'shared_theme'),)),
    'derivative_tower': ('derivative_towers', ('derivatives', 'composition'), 'Repeated derivatives of compositions with a rational inner map, and Schwarzian derivatives.', ('common_denominator', 'factor_powers', 'hidden_zero'), fam_derivative_tower, ()),
    'annuity_sums': ('discounted_sums', ('finance', 'sums'), 'Present value of growing cash flows with discount factor 1/(1+r).', ('geometric_collapse', 'factor'), fam_annuity_sums, (('queue_occupancy', 'authored_extra', 'shared_theme'),)),
}


# Constructions screened and excluded, with the reason:
EXCLUDED = {
    'chromatic_ratio': 'deletion-contraction polynomials are combined into expanded forms that stay < 100 leaves for every graph pair tried',
    'polya_urn_recursion': 'core normalization combines the urn recursion into its closed Pochhammer-product form',
    'hoppe_urn_recursion': 'core normalization combines the recursion into its closed form (no simplification structure survives)',
    'flow_polynomial': 'deletion-contraction outputs are combined into short expanded polynomials (< 100 leaves)',
    'ricci_scalar': 'derivative formulas collapse to < 100 leaves for every metric tried',
    'macwilliams_transform': 'iterated transforms cancel under core normalization; single transforms stay < 100 leaves',
    'inclusion_exclusion': 'signed products combine into a short expanded polynomial (< 100 leaves)'}


def candidates(family):
    items = FAMILIES[family][4]()
    if len({c['key'] for c in items}) != len(items): raise ValueError(f'duplicate keys in {family}')
    return items


def candidate(family, key):
    return next(c for c in candidates(family) if c['key'] == key)


def candidate_variant(family, key, variant=0):
    """Explicit new coefficient instances; family/ancestry never changes.

    Variant zero is byte-compatible with the historical constructor. Source
    identity still changes and requires a fresh annotation job, never repinning
    a historical export. The context is restored even if construction fails.
    """
    if type(variant) is not int or not 0<=variant<=100000:raise ValueError('constructor variant bound')
    token=_VARIANT.set(variant)
    try:return candidate(family,key)
    finally:_VARIANT.reset(token)
