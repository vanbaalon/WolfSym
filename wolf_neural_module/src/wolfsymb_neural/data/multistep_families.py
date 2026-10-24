"""Multi-step simplification constructions inspired by research-notebook motifs.

Inspiration only. The motif catalogue (built by held, evaluation-free reading of
100 arXiv hep-th notebook attachments; local/arxiv-motif-extraction-v1) records
WHICH calculations and simplification routes occur. No notebook expression,
coefficient or formula is copied: every input is an original exact rational
construction over Q with the assistant's own parameters, produced by actually
performing the inspiring kind of calculation (a solve, an inverse, a series
coefficient, a residue, a substitution, ...) and keeping its raw output.

Candidates carry no reference. A bounded teacher search over the replayable v2
action catalogue (plus an optional authored hint) supplies the multi-step trace;
admission requires that the trace beats every one-shot root operation and every
single catalogue action (see authored_multistep).
"""
import itertools
import math
import random

from .. import kernel
from .authored_extra_families import Dom, E, R, S, V, add, det, mul, minor, parse_written, poch
from .multistep_strategy import den_factors

ws = kernel.ws
VERSION = 'multistep-families/2'
diff, sub = kernel.differentiate, ws.substitute


def cand(key, params, phenomenon, build, motifs):
    return {'key': key, 'params': params, 'phenomenon': phenomenon, 'build': build, 'motifs': list(motifs)}


def made(inp, dom, construction, hint=None):
    return {'input': inp, 'dom': dom, 'construction': construction, 'hint': hint}


def rng_for(*parts):
    return random.Random('|'.join(map(str, parts)))


def lin(rng, xs, lo=-3, hi=3, const=True):
    while True:
        c = [rng.randint(lo, hi) for _ in xs]
        if c[0] != 0: break
    return add(ci*x for ci, x in zip(c, xs))+(rng.choice([-3, -2, -1, 1, 2, 3]) if const else 0)


def poly1(rng, x, degree, lo=-3, hi=3):
    coefficients = [rng.randint(lo, hi) for _ in range(degree)]+[rng.choice([1, 2, -1, 3])]
    return add(c*x**i for i, c in enumerate(coefficients))


def instances(name, count, phenomenon, motifs, maker, **fixed):
    out = []
    for k in range(count):
        def build(k=k): return maker(rng_for(name, k), k)
        out.append(cand(f'k={k}', {'instance': k, **fixed}, phenomenon, build, motifs))
    return out


# ------------------------------------------------------------ coefficients

def fam_basis_mixed_forms():
    def maker(rng, k):
        s, t, d = V('s t d'); masters = V('m1 m2 m3 m4')[:2+k % 3]; dom = Dom(); pieces = []
        for j, m in enumerate(masters):
            a, b = lin(rng, [s, t]), lin(rng, [t, s])
            if j % 2 == 0: c = dom.div((d-rng.randint(2, 5))*lin(rng, [t, s], const=False), (d-4)*a*b)
            else: c = dom.div(rng.randint(1, 5)*(d-3), a)+dom.div(rng.randint(1, 5), b)
            pieces.append(c*m)
        return made(ws.together(add(pieces)), dom, 'reduction output: master coefficients over one common denominator')
    return instances('basis', 28, 'Solver output over one denominator; master coefficients want different forms.', [0, 3, 20, 62, 101, 139, 74], maker)


def fam_eps_orders_mixed():
    def maker(rng, k):
        e, x, y = V('ep x y'); dom = Dom(); parts = []
        for p in range(-1-k % 2, 1+k % 2):
            a, b = lin(rng, [x, y]), lin(rng, [y, x])
            c = dom.div(rng.randint(1, 4)*lin(rng, [y, x], const=False), a*b) if p % 2 else dom.div(rng.randint(1, 3), a)+dom.div(rng.randint(1, 3), b)
            parts.append(c*e**p)
        return made(ws.together(add(parts)), dom, 'Laurent expansion in ep returned as a single quotient')
    return instances('eps', 30, 'Collect by order in ep, then simplify each order separately.', [1, 18, 76, 134, 0], maker)


def fam_marker_fields():
    def maker(rng, k):
        f, g, h, p, q = V('f g h p q'); dom = Dom(); markers = [f, g, h][:2+k % 2]; total = E(0)
        for m in markers:
            a = lin(rng, [p, q]); total += m*dom.div(lin(rng, [q, p], const=False)*(p+rng.randint(1, 3)), a*(q-rng.randint(1, 2)))
        if k % 3 == 0: total += f*g*dom.div(rng.randint(1, 3), p+q)
        return made(ws.expand(ws.together(total)) if k % 2 else ws.together(total), dom, 'equations of motion linear in field markers, coefficients over common denominators')
    return instances('marker', 28, 'Isolate marker-field coefficients and simplify each one.', [100, 103, 114, 20], maker)


def fam_graded_scaling_split():
    def maker(rng, k):
        x, y, lam, a = V('x y lam a'); dom = Dom(); f = E(0)
        for deg in range(1, 3+k % 2):
            f += lam**deg*dom.div(lin(rng, [x, y], const=False)**deg*(a+rng.randint(1, 3)), x+rng.randint(1, 3)*y+a)
        return made(ws.together(f), dom, 'scaling variable inserted to separate homogeneous components, combined form')
    return instances('graded', 22, 'Homogeneous components separated by a scaling variable, each factored.', [28, 144, 145], maker)


def fam_nested_content_collect():
    def maker(rng, k):
        x, y, z = V('x y z'); total = E(0)
        for i in range(2+k % 3):
            content = rng.choice([2, 3, 4, 6])*y**rng.randint(0, 2)*(z+rng.randint(1, 2))**rng.randint(1, 2)
            total += x**i*content*lin(rng, [y, z])
        return made(ws.expand(total), Dom(), 'expanded polynomial whose x-coefficients carry factorable content')
    return instances('content', 20, 'Collect in x, then pull content and factors from each coefficient.', [175, 108, 101, 8], maker)


def fam_quadratic_form_substitution():
    def maker(rng, k):
        u, v, w, a = V('u v w a'); x = lin(rng, [u, v], const=False); y = lin(rng, [v, w], const=False); z = lin(rng, [w, u], const=False)
        Q = (x+a*y)**2+rng.randint(1, 3)*(y-z)**2+(a-1)*x*z
        return made(ws.expand(Q), Dom(), 'quadratic form after a linear change of variables, expanded')
    return instances('quadform', 18, 'Recover a structured quadratic form: collect in chosen variables with factored coefficients.', [25, 68, 160], maker)


# ------------------------------------------------------------------- poles

def fam_channel_partial_fractions():
    def maker(rng, k):
        s, t, m = V('s t m'); dom = Dom()
        rs = (lin(rng, [t, m], const=False)+rng.randint(1, 4))*(t+rng.randint(1, 3))
        rt = lin(rng, [s, m], const=False)*(s-rng.randint(1, 3))
        amp = dom.div(rs, s-rng.randint(1, 5)*m)+dom.div(rt, t-rng.randint(1, 5)*m)+rng.randint(1, 3)*(s+t)
        if k % 3 == 2: amp += dom.div(rng.randint(1, 4)*m, s+t-2*m)
        return made(ws.together(amp), dom, 'tree amplitude over a common denominator')
    return instances('channel', 30, 'Channel decomposition: partial fractions in s and t, factored residues.', [98, 99, 11, 57], maker)


def fam_pole_bucket_merge():
    def maker(rng, k):
        z, a, b = V('z a b'); dom = Dom(); poles = [z-a, z-b, z+a+b, z-2*a+1][:2+k % 3]; terms = []
        for p in poles:
            for _ in range(2+rng.randint(0, 1)): terms.append(dom.div(lin(rng, [a, b], const=False)+rng.randint(-2, 2), p))
        if k % 2: terms.append(dom.div(rng.randint(1, 3), (z-a)*(z-b)))
        return made(add(terms), dom, 'residues collected from several sources, unsorted')
    return instances('bucket', 24, 'Residues at the same pole merged bucket by bucket.', [113, 84, 161, 49], maker)


def fam_spurious_pole_pairs():
    def maker(rng, k):
        x, y, z = V('x y z'); dom = Dom(); terms = []
        for _ in range(2+k % 3):
            u, v = lin(rng, [x, y, z]), lin(rng, [z, x, y])
            gy = dom.div(sub(u, {x: y}), sub(v, {x: y})); gx = dom.div(sub(u, {y: x}), sub(v, {y: x}))
            terms.append(dom.div(gy, x-y)-dom.div(gx, x-y))
        terms.append(dom.div(rng.randint(1, 3), z+rng.randint(1, 3)))
        return made(add(terms), dom, 'divided-difference-like pairs with a spurious pole at x=y')
    return instances('spurious', 30, 'Spurious poles cancel inside matched pairs only.', [11, 49, 2, 95], maker)


def fam_region_sum():
    def maker(rng, k):
        e, s, m = V('ep s m'); dom = Dom(); n = 2+k % 3; A = lin(rng, [s, m], const=False); terms = []
        weights = [rng.choice([1, 2, 3]) for _ in range(n-1)]; weights.append(-sum(weights))   # poles cancel in total
        for j, w in enumerate(weights):
            d = s+j*m+rng.randint(1, 3)
            terms.append(dom.div(w*A*d, e*(s+m*j+rng.randint(4, 6)))+dom.div(w*A, e))
            terms.append(dom.div(lin(rng, [m, s]), d))
        return made(add(terms), dom, 'region-by-region contributions, each with 1/ep poles')
    return instances('region_sum', 30, 'Pole terms cancel only after combining regions; merge the ep-pole bucket.', [15, 1, 76], maker)


def fam_molien_residues():
    def maker(rng, k):
        z, t, y = V('z t y'); plus = 1+k % 3; minus = 1+(k//3) % 2; flavour = k % 2 == 1
        tt = t*y if flavour else t
        # integrand: 1/(z (1-t z)^plus (1-tt/z)^minus); only z=tt lies inside |z|<1 (order = minus)
        f = 1/(z*(1-t*z)**plus*((z-tt)/z)**minus)
        g = ws.cancel(f*(z-tt)**minus)
        for _ in range(minus-1): g = diff(g, z)
        residue = sub(g, {z: tt})*R(1, math.factorial(minus-1))
        dom = Dom(); dom.guard(1-t*tt); dom.guard(1-t**2*(y if flavour else 1))
        return made(residue, dom, f'Molien-Weyl residue for charges (+1)^{plus}(-1)^{minus}{" with flavour fugacity" if flavour else ""}')
    return instances('molien', 18, 'Hilbert series from an iterated residue; canonical numerator over (1-t^d) factors.', [84, 161, 162, 163], maker)


def fam_brion_cones():
    polygons = [[(0, 0), (2, 0), (0, 2)], [(0, 0), (3, 0), (0, 3)], [(0, 0), (2, 0), (2, 1), (0, 1)], [(0, 0), (1, 0), (2, 1), (0, 1)],
                [(0, 0), (3, 0), (3, 2), (0, 2)], [(0, 0), (2, 0), (2, 2), (0, 2)], [(0, 0), (3, 0), (1, 2), (0, 2)], [(0, 0), (1, 0), (1, 1), (0, 1)]]
    def maker(rng, k):
        x, y = V('x y'); P = polygons[k % len(polygons)]; dom = Dom(); terms = []
        def mono(v): return x**v[0]*y**v[1]
        for i, v in enumerate(P):
            e1 = (P[(i+1) % len(P)][0]-v[0], P[(i+1) % len(P)][1]-v[1]); e2 = (P[i-1][0]-v[0], P[i-1][1]-v[1])
            g1, g2 = math.gcd(*map(abs, e1)), math.gcd(*map(abs, e2)); e1 = (e1[0]//g1, e1[1]//g1); e2 = (e2[0]//g2, e2[1]//g2)
            if abs(e1[0]*e2[1]-e1[1]*e2[0]) != 1: return None
            terms.append(dom.div(mono(v), (1-mono(e1))*(1-mono(e2))))
        scale = 1+k//len(polygons)
        if scale > 1: terms = [ws.substitute(t_, {x: x**scale}) for t_ in terms]
        return made(add(terms), dom, f'Brion vertex-cone sum for a lattice polygon {P}')
    return [c for c in instances('brion', 24, 'Vertex cone terms cancel pairwise to a lattice-point generating polynomial.', [49, 150, 51], maker)]


# ----------------------------------------------------------------- matrices

def _adj_inverse(M, dom):
    n = len(M); D = det(M)
    return [[dom.div((-1)**(i+j)*det(minor(M, j, i)), D) for j in range(n)] for i in range(n)]


def _virasoro_gram(level):
    """Gram matrix of the level-N Verma module, basis L_{-a1}...L_{-ar}|h> over partitions."""
    from functools import lru_cache
    h, c = V('h c')
    def partitions(n, largest=None):
        largest = largest or n
        if n == 0: yield (); return
        for p in range(min(n, largest), 0, -1):
            for rest in partitions(n-p, p): yield (p,)+rest
    @lru_cache(maxsize=None)
    def ev(word):
        """<h| L_{w0} L_{w1} ... |h> by moving annihilators to the right."""
        if not word: return E(1)
        if word[-1] > 0 or word[0] < 0: return E(0)
        if word[-1] == 0: return h*ev(word[:-1])
        if word[0] == 0: return h*ev(word[1:])
        i = next(i for i in range(len(word)-1) if word[i] > 0 and word[i+1] <= 0)
        m, n = word[i], word[i+1]
        value = ev(word[:i]+(n, m)+word[i+2:])+(m-n)*ev(word[:i]+(m+n,)+word[i+2:])
        if m+n == 0: value += c*R(m*(m*m-1), 12)*ev(word[:i]+word[i+2:])
        return value
    basis = list(partitions(level))
    G = [[ws.expand(ev(tuple(reversed(a))+tuple(-q for q in b))) for b in basis] for a in basis]
    return basis, G


def fam_virasoro_gram_inverse():
    def maker(rng, k):
        level = 2+k % 2; basis, G = _virasoro_gram(level); dom = Dom(); n = len(basis)
        inv = _adj_inverse(G, dom)
        v = [rng.randint(-2, 3) for _ in range(n)]; w = [rng.randint(-2, 3) for _ in range(n)]
        if not any(v): v[0] = 1
        if not any(w): w[-1] = 1
        return made(add(v[i]*inv[i][j]*w[j] for i in range(n) for j in range(n)), dom,
                    f'Kac-Gram matrix at level {level}, inverse by adjugate, contracted with integer vectors')
    return instances('kac', 22, 'Inverse Gram (Kac) matrix contracted with vectors; Kac-determinant factors cancel.', [88, 169, 58], maker)


def fam_gram_inverse_contraction():
    def maker(rng, k):
        s, t, m = V('s t m'); dom = Dom()
        n = 2+k % 2
        G = [[E(0)]*n for _ in range(n)]
        forms = [lin(rng, [s, t, m]) for _ in range(n*(n+1)//2)]; it = iter(forms)
        for i in range(n):
            for j in range(i, n): G[i][j] = G[j][i] = next(it)
        inv = _adj_inverse(G, dom); v = [rng.randint(-2, 2) or 1 for _ in range(n)]
        return made(add(v[i]*inv[i][j]*G[j][(j+1) % n] for i in range(n) for j in range(n)), dom, 'symmetric kinematic Gram matrix, adjugate inverse, contraction')
    return instances('gram', 26, 'Gram inverse contraction collapses after the determinant cancels.', [58, 117, 118], maker)


def fam_gauge_transform():
    def maker(rng, k):
        x, e = V('x ep'); dom = Dom()
        A0 = [[rng.randint(-2, 2) for _ in range(2)] for _ in range(2)]; A1 = [[rng.randint(-2, 2) for _ in range(2)] for _ in range(2)]
        B = [[e*(dom.div(A0[i][j], x)+dom.div(A1[i][j], x-1)) for j in range(2)] for i in range(2)]
        a = rng.randint(1, 3)
        T = [[E(1), a*x+rng.randint(0, 2)], [E(0), E(1)]] if k % 2 == 0 else [[E(1), E(0)], [a*x*x+rng.randint(-1, 1)*x, E(1)]]
        Tinv = _adj_inverse(T, dom); Tp = [[diff(T[i][j], x) for j in range(2)] for i in range(2)]
        mm = lambda P, Q: [[add(P[i][l]*Q[l][j] for l in range(2)) for j in range(2)] for i in range(2)]
        A = [[mm(mm(T, B), Tinv)[i][j]+mm(Tp, Tinv)[i][j] for j in range(2)] for i in range(2)]
        i, j = (k//2) % 2, (k//4) % 2
        back = mm(mm(Tinv, A), T); corr = mm(Tinv, Tp)
        return made(back[i][j]-corr[i][j], dom, f'gauge transform of a DE matrix back to canonical form, entry ({i},{j})')
    return instances('gauge', 18, 'Transformed DE-matrix entry collapses to an ep-factorised dlog form.', [16, 140, 143, 77], maker)


def fam_jacobian_parametrisation():
    def maker(rng, k):
        u, v, a = V('u v a'); dom = Dom()
        X = dom.div(u*v+rng.randint(0, 2)*a, u+v+rng.randint(1, 3)); Y = dom.div(lin(rng, [u, v]), u-v+a) if k % 2 else dom.div(u, v+rng.randint(1, 3))*(a+1)
        J = det([[diff(X, u), diff(X, v)], [diff(Y, u), diff(Y, v)]])
        return made(J, dom, 'Jacobian determinant of a rational parametrisation')
    return instances('jacobian', 22, 'Jacobian of a rational chart change: factor numerator and cancel.', [37, 126, 165, 157], maker)


def fam_cramer_projection():
    def maker(rng, k):
        N = S('N'); dom = Dom(); n = 2+k % 2
        M = [[rng.choice([1, 2, -1])*N**rng.randint(0, 2)+rng.randint(-2, 2) for _ in range(n)] for _ in range(n)]
        b = [N**2-rng.randint(1, 4) for _ in range(n)]
        D = det(M); i = k % n
        Mi = [[b[r] if c == i else M[r][c] for c in range(n)] for r in range(n)]
        return made(dom.div(det(Mi), D)*(N**2-1), dom, 'projection coefficient from a Cramer solve, times a normalisation')
    return instances('cramer', 16, 'Cramer quotient in a group-rank parameter: factor numerator and denominator, cancel.', [3, 93, 102], maker)


# ------------------------------------------------------------------ series

def fam_pochhammer_eps():
    def maker(rng, k):
        e, a, b, c = V('ep a b c'); n = 1+k % 4; dom = Dom()
        s1, s2, s3 = rng.randint(0, 2), rng.randint(-1, 1), rng.choice([1, 2])
        lower = (c+e) if k % 3 == 2 else (s3+e)
        num = poch(a+s1+e, n)*poch(b-s2*e+s2, n); den = poch(a+b+e, n)*poch(lower, n)
        dom.guard(sub(den, {e: 0})); f = num/den   # the ep=0 denominator is the actual condition
        return made(sub(diff(f, e), {e: 0}), dom, f'first ep-coefficient of a ratio of Pochhammer symbols, n={n}')
    return instances('poch', 26, 'The ep-coefficient of a Pochhammer ratio is the ratio times a harmonic-type sum.', [55, 33, 154, 136], maker)


def fam_coincident_point():
    def maker(rng, k):
        x1, x2, d = V('x1 x2 d'); dom = Dom()
        g = dom.div(lin(rng, [x1, x2]), x1+x2+rng.randint(1, 3)); h = dom.div(lin(rng, [x2, x1]), x1*x2+rng.randint(1, 2))
        F = dom.div(g-sub(g, {x2: x1}), x2-x1)*h
        shifted = sub(F, {x2: x1+d})
        series = ws.series(shifted, d, point=0, order=1)
        return made(series.coefficient(0), dom, 'finite part at coincident points via a shift and series')
    return instances('coincident', 16, 'Finite part at coincident points: combine and factor the leading coefficient.', [95, 112], maker)


def fam_relative_correction():
    def maker(rng, k):
        g, x, a = V('g x a'); dom = Dom()
        A = dom.div(1+g*lin(rng, [x, a])+g**2*(x+rng.randint(1, 2)), 1+g*(a+rng.randint(1, 3))*x)
        order = 1+k % 3
        return made(ws.series(A, g, point=0, order=order).coefficient(order), dom, f'order-g^{order} coefficient of a reparametrised ratio')
    return instances('relcorr', 16, 'Series coefficient in the coupling, then factor.', [107, 47, 97], maker)


def fam_frobenius_recursion():
    def maker(rng, k):
        a, b, c = V('a b c'); n = 2+k % 5; coefficient = E(1)
        for j in range(n):
            P = ws.expand((a+j)*(b+j)); Q = ws.expand((c+j)*(j+1))
            coefficient = coefficient*P/Q if k % 2 else ws.together(coefficient*P/Q)
        dom = Dom(); dom.guard(poch(c, n))
        return made(coefficient, dom, f'order-{n} Frobenius coefficient from a two-term recursion with expanded factors')
    return instances('frob', 18, 'Recursion output with expanded factors: factor numerator and denominator into Pochhammer form.', [65, 70, 53, 156], maker)


def fam_log_derivative():
    def maker(rng, k):
        x = S('x'); dom = Dom(); factors = []
        for i in range(2+k % 3):
            q = x**2+rng.randint(-2, 2)*x+rng.randint(1, 4) if i % 2 else x-rng.randint(-3, 3)
            factors.append(q**rng.randint(1, 3))
        P = ws.expand(mul(factors)); dom.guard(P)
        return made(dom.div(diff(P, x), P), dom, 'logarithmic derivative of an expanded product')
    return instances('logder', 18, 'Logarithmic derivative: factor and split into per-factor terms.', [105, 73, 154], maker)


# ------------------------------------------------------- substitution

def fam_extremal_double_root():
    def maker(rng, k):
        r, a, q = V('r a q'); dom = Dom()
        b = a+q if k % 2 else a
        P = ws.expand((r-a)*(r-b)*(r+rng.randint(1, 3)*a+rng.randint(0, 2)))
        expr = dom.div(P, (r-a)**2*(r+rng.randint(1, 2)))
        if k % 2: expr = sub(expr, {q: 0})
        return made(expr, dom, 'horizon polynomial at an extremal configuration (double root)')
    return instances('extremal', 16, 'After specialising to extremality the numerator acquires the double root and cancels.', [124, 102], maker)


def fam_degenerate_limit():
    def maker(rng, k):
        m1, dl, s = V('m1 dl s'); dom = Dom()
        f = lambda m: dom.div(lin(rng, [s])*m+rng.randint(1, 3), m**2+s+rng.randint(1, 2))
        F = dom.div(f(m1+dl)-f(m1), dl)
        return made(F, dom, 'difference quotient near a degenerate mass point (m2 = m1 + dl)')
    return instances('degenerate', 16, 'Difference variable makes the removable singularity explicit; factor and cancel.', [86, 151], maker)


def fam_rationalising_substitution():
    def maker(rng, k):
        w, a = V('w a'); dom = Dom()
        c, s = dom.div(1-w*w, 1+w*w), dom.div(2*w, 1+w*w)
        r1, r2, r3 = rng.randint(1, 3), rng.randint(1, 3), rng.randint(-2, 2)
        X = (a+r3*c)*(r1-c)+r2*s*s
        expr = dom.div(X, (1+c)*(a-r1*c)+rng.choice([1, 2])*s) if k % 2 else dom.div(X+r3*s*c, r1-c*c)
        return made(expr, dom, 'expression in a root after a rationalising half-angle substitution')
    return instances('rationalise', 28, 'Rationalised square roots leave nested quotients that factor neatly.', [13, 112, 159, 85], maker)


def fam_hidden_factor_specialisation():
    def maker(rng, k):
        x, p, q = V('x p q'); dom = Dom()
        r1 = rng.randint(1, 3); P = ws.expand((x-p)*(x+q)*(x+rng.randint(1, 3)))
        D = ws.expand((x-r1*q)*(x+q+rng.randint(1, 2)))
        expr = dom.div(sub(P, {p: r1*q}), D)
        return made(expr, dom, 'specialised parameter makes a hidden common factor appear')
    return instances('hidden', 16, 'Specialisation creates a common factor hidden in expanded polynomials.', [135, 172, 124, 129], maker)


def fam_zhukovsky_symmetric():
    def maker(rng, k):
        x = S('x'); dom = Dom(); u = x+dom.inv(x)
        expr = dom.div(u**2+rng.randint(-2, 2)*u+rng.randint(1, 3), u+rng.choice([3, -3, 4]))*(u-rng.randint(1, 2))
        return made(ws.together(expr) if k % 2 else expr, dom, 'function of a Zhukovsky variable x + 1/x')
    return instances('zhukovsky', 14, 'Symmetric functions of x + 1/x: factor palindromic polynomials.', [177, 170], maker)


def fam_conformal_prefactor():
    def maker(rng, k):
        x1, x2, x3, x4 = V('x1 x2 x3 x4'); dom = Dom()
        xij = lambda a, b: a-b
        chi = dom.div(xij(x1, x2)*xij(x3, x4), xij(x1, x3)*xij(x2, x4))
        r1, r2, r3 = rng.randint(1, 3), rng.randint(1, 3), rng.choice([2, 3, -1])
        f = dom.div(chi**2+r1*chi+r2, r3-chi) if k % 2 else chi*(r1+r2*chi)+dom.div(r1, r3-chi)
        pref = dom.div(1, xij(x1, x2)**2*xij(x3, x4)**2)
        G = ws.together(pref*f)
        return made(G*xij(x1, x2)**2*xij(x3, x4)**2, dom, 'four-point function with the conformal prefactor stripped from a combined form')
    return instances('conformal', 14, 'Strip the prefactor and recognise the cross-ratio structure.', [96, 98, 35], maker)


def fam_crossing_orbit():
    def maker(rng, k):
        z = S('z'); dom = Dom()
        images = [z, 1-z, dom.div(z, z-1), dom.inv(z), dom.div(z-1, z), dom.inv(1-z)][:2+k % 5]
        base = rng.randint(1, 3)
        g = lambda w: dom.div(w*w+base, w+rng.choice([2, 3, 5]))
        return made(add(g(w) for w in images), dom, 'sum over crossing images of a rational function of the cross-ratio')
    return instances('crossing', 22, 'Crossing orbit sum: merge images pairwise and cancel spurious poles.', [98, 99, 11], maker)


def fam_discriminant_collapse():
    def maker(rng, k):
        x, a, b, c = V('x a b c'); dom = Dom()
        P = a*x**2+b*x+c; Pp = diff(P, x)
        num = ws.expand(Pp**2-4*a*P) if k % 2 else Pp**2-4*a*P
        return made(dom.div(num*(x+rng.randint(1, 3)), ws.expand(P*(x+rng.randint(1, 3)))-P*(x+rng.randint(4, 6))+(b*b-4*a*c)), dom,
                    'derivative combination whose x-dependence collapses to the discriminant')
    return instances('discriminant', 14, 'A derivative combination collapses to the discriminant; expand, factor, cancel.', [59, 119], maker)


def fam_pole_recursion_block():
    def maker(rng, k):
        h, b = V('h b'); dom = Dom()
        Q = b+dom.inv(b); terms = []
        for (m, n) in [(1, 2), (2, 1), (1, 3), (3, 1), (2, 2)][:2+k % 4]:
            hmn = R(1, 4)*(Q**2-(m*b+n*dom.inv(b))**2)
            residue = rng.choice([1, -1, 2])*(m*b-n*dom.inv(b))**2*R(1, m*n)
            terms.append(dom.div(residue, h-hmn))
        return made(ws.together(add(terms)) if k % 2 else add(terms), dom, 'truncated pole expansion of a block in h with degenerate pole positions')
    return instances('poleblock', 28, 'Pole sum in h with residues rational in b: separate and factor per pole.', [36, 128, 44, 170], maker)


def fam_operator_coordinate_change():
    def maker(rng, k):
        x, y, a = V('x y a'); dom = Dom()
        p = dom.div(lin(rng, [a])*x+rng.randint(1, 3), x*(x-1)); q = dom.div(a*rng.randint(1, 3), x*x*(x-1))
        phi = dom.inv(y) if k % 2 == 0 else dom.div(y, y-1)
        d1 = diff(phi, y); d2 = diff(d1, y)
        # f'' + p f' + q f in x = phi(y), normalised: f_yy + (p(phi) phi' - phi''/phi') f_y + q(phi) phi'^2 f
        new_p = sub(p, {x: phi})*d1-dom.div(d2, d1); new_q = sub(q, {x: phi})*d1**2
        return made(new_p if k % 4 < 2 else new_q, dom, 'coefficient of a second-order operator after a Moebius change of variable')
    return instances('opchange', 16, 'Chain-rule coefficients after a change of variable reduce to a Fuchsian form.', [66, 69, 133, 125], maker)


def fam_weyl_character_b2():
    W = [((1, 0), (0, 1)), ((-1, 0), (0, 1)), ((1, 0), (0, -1)), ((-1, 0), (0, -1)),
         ((0, 1), (1, 0)), ((0, -1), (1, 0)), ((0, 1), (-1, 0)), ((0, -1), (-1, 0))]
    def maker(rng, k):
        x, y = V('x y'); dom = Dom()
        weights = [(p, q) for p in range(1, 5) for q in range(0, p+1)]
        lam = weights[k % len(weights)]; rho = (R(3, 2), R(1, 2))
        def alt(v):
            total = E(0)
            for (r1, r2) in W:
                sgn = (r1[0]*r2[1]-r1[1]*r2[0])
                a = 2*(r1[0]*v[0]+r1[1]*v[1]); b = 2*(r2[0]*v[0]+r2[1]*v[1])
                total += sgn*x**int(a)*y**int(b)
            return total
        num = alt((lam[0]+rho[0], lam[1]+rho[1])); den = alt(rho)
        return made(dom.div(num, den), dom, f'B2 Weyl-character bialternant for highest weight {lam} (doubled exponents)')
    return instances('weylb2', 14, 'Bialternant quotient: factor the Weyl denominator out of the numerator.', [83, 150], maker)


def fam_leading_cancellation():
    def maker(rng, k):
        x, a = V('x a'); dom = Dom()
        f = dom.div(x**2+a*x+rng.randint(1, 3), x+rng.randint(1, 3)); g = dom.div(x**3+rng.randint(1, 2)*a*x*x, x*x+rng.randint(1, 3))
        expr = f-g+x if k % 2 else (f-g+x)*dom.div(x+a, x-a)
        return made(expr, dom, 'difference whose leading large-x orders cancel')
    return instances('leading', 18, 'Leading orders cancel only after combining; factor the surviving numerator.', [12, 60, 130], maker)


def fam_hilbert_fractions():
    def maker(rng, k):
        t = S('t'); dom = Dom(); terms = []
        for _ in range(2+k % 3):
            d1, d2 = rng.choice([1, 2, 3]), rng.choice([1, 2, 4])
            terms.append(dom.div(rng.choice([1, -1])*t**rng.randint(0, 3), (1-t**d1)*(1-t**d2)))
        return made(add(terms), dom, 'generating function assembled from fractions over (1 - t^d) factors')
    return instances('hilbert', 22, 'Combine fractions over cyclotomic-type denominators and cancel common factors.', [162, 80, 153, 50], maker)


def fam_character_specialisation():
    def maker(rng, k):
        x, y, t = V('x y t'); dom = Dom()
        a, b = rng.randint(1, 3), rng.randint(1, 3)
        terms = [dom.div(1, (1-x)*(1-y)), dom.div(x**2, (1-dom.inv(x))*(1-y*dom.inv(x))), dom.div(y**2, (1-dom.inv(y))*(1-x*dom.inv(y)))]
        spec = [ws.substitute(term, {x: t**a, y: t**b}) for term in terms]
        return made(add(spec), dom, 'fixed-point character sum specialised to a one-parameter subtorus')
    return instances('charspec', 12, 'Specialised character sum: spurious poles from the specialisation cancel.', [150, 151, 51, 41], maker)


# ------------------------------------------------------- added mixed families

def fam_ibp_solve_master():
    def maker(rng, k):
        d, s, t = V('d s t'); ints = V('i1 i2 i3 i4')[:3+k % 2]; dom = Dom()
        coefficients = [dom.div(lin(rng, [d, s]), (d-rng.randint(3, 6))*(s+rng.randint(1, 3)*t)) if j % 2 else (d-rng.randint(2, 5))*lin(rng, [s, t], const=False)
                        for j in range(len(ints))]
        target = rng.randrange(len(ints))
        solved = -add(c*i for j, (c, i) in enumerate(zip(coefficients, ints)) if j != target)
        solved = dom.div(solved, coefficients[target])
        return made(ws.together(solved) if k % 3 else solved, dom, 'IBP-like relation solved for one integral in terms of the others')
    return instances('ibp', 24, 'Solved relation: collect by integrals and simplify each coefficient after dividing by the pivot.', [139, 74, 75, 19], maker)


def fam_propagator_numerator_reduction():
    def maker(rng, k):
        x, y, m = V('x y m'); dom = Dom(); D3 = x+y+rng.randint(1, 3)*m; terms = []
        for _ in range(2+k % 3):
            numerator = rng.randint(-2, 2)*x+rng.randint(-2, 2)*y+rng.randint(-2, 2)*D3+rng.randint(1, 3)*m
            terms.append(dom.div(numerator, x*y*D3))
        terms.append(dom.div(rng.randint(1, 3), x*D3))
        total = add(terms)
        return made(ws.together(total) if k % 2 else total, dom, 'numerators expressible through the propagators themselves')
    return instances('propnum', 24, 'Reduce numerators against propagators: multivariable partial fractions, then merge.', [139, 141, 57], maker)


def fam_quadratic_pole_residues():
    def maker(rng, k):
        x, a = V('x a'); dom = Dom(); terms = []
        for _ in range(2+k % 2):
            q = x**2+rng.randint(-2, 2)*x+a+rng.randint(1, 3)
            terms.append(dom.div(lin(rng, [x, a]), q))
        terms.append(dom.div(rng.randint(1, 3), (x-a)*(x+rng.randint(1, 2))))
        return made(ws.together(add(terms)), dom, 'residues at quadratic and linear poles combined into one quotient')
    return instances('quadres', 28, 'Separate linear poles from irreducible quadratic ones and simplify each part.', [61, 142, 119], maker)


def fam_cross_ratio_reparametrised():
    def maker(rng, k):
        w, b = V('w b'); dom = Dom()
        z = dom.div(w*w, (w+1)**2) if k % 2 else dom.div(w, w+b)
        channels = [dom.div(rng.randint(1, 3), z), dom.div(rng.randint(1, 3), 1-z), dom.div(lin(rng, [b]), z-rng.choice([2, 3]))][:2+k % 2]
        return made(add(channels)*(z+rng.randint(1, 2)), dom, 'channel sum after a rational reparametrisation of the cross-ratio')
    return instances('crrep', 22, 'After reparametrising the cross-ratio, recombine channels and cancel new spurious factors.', [35, 98, 96], maker)


FAMILIES = {
    'basis_mixed_forms': ('basis_coefficients', fam_basis_mixed_forms),
    'eps_orders_mixed': ('basis_coefficients', fam_eps_orders_mixed),
    'marker_fields': ('basis_coefficients', fam_marker_fields),
    'graded_scaling_split': ('basis_coefficients', fam_graded_scaling_split),
    'nested_content_collect': ('polynomial_structure', fam_nested_content_collect),
    'channel_partial_fractions': ('pole_structures', fam_channel_partial_fractions),
    'pole_bucket_merge': ('pole_structures', fam_pole_bucket_merge),
    'spurious_pole_pairs': ('pole_structures', fam_spurious_pole_pairs),
    'region_sum': ('pole_structures', fam_region_sum),
    'brion_cones': ('residue_sums', fam_brion_cones),
    'hilbert_fractions': ('residue_sums', fam_hilbert_fractions),
    'virasoro_gram_inverse': ('matrix_inverses', fam_virasoro_gram_inverse),
    'gram_inverse_contraction': ('matrix_inverses', fam_gram_inverse_contraction),
    'jacobian_parametrisation': ('matrix_inverses', fam_jacobian_parametrisation),
    'cramer_projection': ('matrix_inverses', fam_cramer_projection),
    'pochhammer_eps': ('series_coefficients', fam_pochhammer_eps),
    'relative_correction': ('series_coefficients', fam_relative_correction),
    'log_derivative': ('series_coefficients', fam_log_derivative),
    'degenerate_limit': ('specialisation', fam_degenerate_limit),
    'rationalising_substitution': ('specialisation', fam_rationalising_substitution),
    'conformal_prefactor': ('kinematic_structure', fam_conformal_prefactor),
    'crossing_orbit': ('kinematic_structure', fam_crossing_orbit),
    'discriminant_collapse': ('kinematic_structure', fam_discriminant_collapse),
    'pole_recursion_block': ('kinematic_structure', fam_pole_recursion_block),
    'weyl_character_b2': ('characters', fam_weyl_character_b2),
    'leading_cancellation': ('kinematic_structure', fam_leading_cancellation),
    'ibp_solve_master': ('basis_coefficients', fam_ibp_solve_master),
    'propagator_numerator_reduction': ('pole_structures', fam_propagator_numerator_reduction),
    'quadratic_pole_residues': ('pole_structures', fam_quadratic_pole_residues),
    'cross_ratio_reparametrised': ('kinematic_structure', fam_cross_ratio_reparametrised),
}
# Constructions tried and rejected because one root operation or one action already reaches the best form:
REJECTED_SINGLE_STEP = ('quadratic_form_substitution', 'molien_residues', 'character_specialisation', 'gauge_transform',
                        'coincident_point', 'frobenius_recursion', 'extremal_double_root', 'hidden_factor_specialisation',
                        'zhukovsky_symmetric', 'operator_coordinate_change')


def candidates(family):
    items = [c for c in FAMILIES[family][1]()]
    if len({c['key'] for c in items}) != len(items): raise ValueError('duplicate keys')
    return items


def candidate(family, key):
    return next(c for c in candidates(family) if c['key'] == key)
