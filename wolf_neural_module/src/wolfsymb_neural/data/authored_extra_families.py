"""Construction families for the authored-extra collection; never a training loader.

Each family is an independently designed exact calculation over Q, chosen by the
assistant for a stated mathematical reason. Inputs are built through Dom, which
records every divisor BEFORE core normalization can erase it. References are
hand-derived closed forms unless a candidate declares another reference method.
A reference is an equivalent or best-known representation, never a claim of a
global LeafCount minimum. No online, private-research or frozen-corpus expression
was copied; declared kinships to existing lineages are recorded per family.
"""
import ast
from fractions import Fraction
import itertools
import math
import re

from .. import kernel

ws = kernel.ws
VERSION = 'authored-extra-families/1'
RESERVED = {'e', 'i', 'pi', 'oo', 'inf', 'nan', 'zoo'}
NAME = re.compile(r'^[a-z][a-z0-9]{0,3}$')
CONSERVATIVE = ('same_mechanism', 'special_case', 'generalization')


# ----------------------------------------------------------------- arithmetic

def E(value):
    if isinstance(value, ws.Expr): return value
    if isinstance(value, bool): raise TypeError('booleans are not numbers')
    if isinstance(value, Fraction): return ws.rational(value.numerator, value.denominator)
    if isinstance(value, int): return ws.number(value)
    raise TypeError(f'unsupported constant {value!r}')


def R(p, q=1):
    return E(Fraction(p, q))


def V(names):
    return [ws.symbol(n) for n in names.split()]


def S(name):
    return ws.symbol(name)


def add(items):
    total = E(0)
    for item in items: total = total + E(item)
    return total


def mul(items):
    total = E(1)
    for item in items: total = total * E(item)
    return total


def is_zero(value):
    value = E(value)
    return value.kind == 'number' and kernel.rational_value(value) == 0


def esym(values, k):
    if k == 0: return E(1)
    return add(mul(c) for c in itertools.combinations(values, k))


def sign(permutation):
    inversions = sum(1 for i in range(len(permutation)) for j in range(i+1, len(permutation))
                     if permutation[i] > permutation[j])
    return -1 if inversions % 2 else 1


def det(matrix):
    """Leibniz expansion, unexpanded products; zero entries are skipped."""
    n = len(matrix); terms = []
    for p in itertools.permutations(range(n)):
        factors = [matrix[i][p[i]] for i in range(n)]
        if any(is_zero(f) for f in factors): continue
        terms.append(sign(p)*mul(factors))
    return add(terms)


def minor(matrix, row, col):
    return [[v for j, v in enumerate(r) if j != col] for i, r in enumerate(matrix) if i != row]


def matmul(a, b):
    return [[add(a[i][k]*b[k][j] for k in range(len(b)) if not is_zero(a[i][k]) and not is_zero(b[k][j]))
             for j in range(len(b[0]))] for i in range(len(a))]


def poch(a, k):
    return mul(E(a)+i for i in range(k))


class Dom:
    """Divisors captured before normalization; numeric divisors must be nonzero."""

    def __init__(self):
        self.guards = {}

    def guard(self, divisor):
        divisor = E(divisor)
        if divisor.kind == 'number':
            if kernel.rational_value(divisor) == 0: raise ValueError('identically zero divisor')
            return
        self.guards.setdefault(kernel.digest(divisor), divisor)

    def div(self, a, b):
        b = E(b); self.guard(b)
        return E(a)/b

    def inv(self, b):
        return self.div(1, b)

    def pw(self, a, k):
        a = E(a)
        if k < 0: self.guard(a)
        return a**k


def parse_written(text):
    """Restricted arithmetic data grammar; divisors recorded before L0 (no eval)."""
    if not isinstance(text, str) or len(text.encode()) > 65536: raise ValueError('written input exceeds 64 KiB')
    tree = ast.parse(text.replace('^', '**'), mode='eval')
    pending = [(tree.body, 0)]; count = 0
    while pending:
        node, depth = pending.pop(); count += 1
        if count > 20000 or depth > 128: raise ValueError('written AST exceeds bounds')
        pending.extend((child, depth+1) for child in ast.iter_child_nodes(node))
    dom = Dom()

    def exponent(node):
        negative = isinstance(node, ast.UnaryOp) and isinstance(node.op, ast.USub)
        if isinstance(node, ast.UnaryOp) and isinstance(node.op, (ast.USub, ast.UAdd)): node = node.operand
        if not isinstance(node, ast.Constant) or type(node.value) is not int or abs(node.value) > 256:
            raise ValueError('only bounded literal integer powers are allowed')
        return -node.value if negative else node.value

    def convert(node):
        if isinstance(node, ast.Constant) and type(node.value) is int and node.value.bit_length() <= 16384:
            return E(node.value)
        if isinstance(node, ast.Name) and NAME.match(node.id) and node.id not in RESERVED:
            return S(node.id)
        if isinstance(node, ast.UnaryOp) and isinstance(node.op, (ast.UAdd, ast.USub)):
            value = convert(node.operand)
            return -value if isinstance(node.op, ast.USub) else value
        if isinstance(node, ast.BinOp):
            left = convert(node.left)
            if isinstance(node.op, ast.Pow): return dom.pw(left, exponent(node.right))
            right = convert(node.right)
            if isinstance(node.op, ast.Add): return left+right
            if isinstance(node.op, ast.Sub): return left-right
            if isinstance(node.op, ast.Mult): return left*right
            if isinstance(node.op, ast.Div): return dom.div(left, right)
        raise ValueError('unsupported written arithmetic syntax')
    return convert(tree.body), dom


# ------------------------------------------------------------------ candidates

def built(inp, idom, ref, rdom, *, written_input=None, written_reference=None,
          reference_method='hand_derived_closed_form', operations=()):
    return {'input': inp, 'input_dom': idom, 'reference': ref, 'reference_dom': rdom,
            'written_input': written_input, 'written_reference': written_reference,
            'reference_method': reference_method, 'operations': list(operations)}


def cand(key, params, phenomenon, build, *, role='closed_form_equivalent', method='procedural_instance'):
    return {'key': key, 'params': params, 'phenomenon': phenomenon, 'build': build,
            'reference_role': role, 'method': method}


def lit(key, written_input, written_reference, phenomenon, *, role='closed_form_equivalent'):
    def build():
        inp, idom = parse_written(written_input); ref, rdom = parse_written(written_reference)
        return built(inp, idom, ref, rdom, written_input=written_input, written_reference=written_reference,
                     reference_method='assistant_written_reference')
    return cand(key, {'written': True}, phenomenon, build, role=role, method='assistant_authored_literal')


def kernel_reference(inp, idom, operations=(), **extra):
    return built(inp, idom, kernel.canonical_rational(inp), Dom(), reference_method='kernel_cancel_normal_form',
                 operations=list(operations), **extra)


# ---------------------------------------------------------------- 1. velocity

def fam_velocity_addition():
    out = [lit('literal-3', '((u1+u2)/(1+u1*u2)+u3)/(1+u3*(u1+u2)/(1+u1*u2))',
               '(u1+u2+u3+u1*u2*u3)/(1+u1*u2+u1*u3+u2*u3)',
               'Three nested collinear velocity additions collapse to odd/even elementary symmetric sums.')]
    for n in range(2, 12):
        for alternating in (False, True):
            if alternating and n < 3: continue
            def build(n=n, alternating=alternating):
                us = [S(f'u{i}') for i in range(1, n+1)]
                vs = [-u if alternating and k % 2 == 1 else u for k, u in enumerate(us)]
                d = Dom(); w = vs[0]
                for v in vs[1:]: w = d.div(w+v, 1+w*v)
                r = Dom()
                ref = r.div(add(esym(vs, k) for k in range(1, n+1, 2)), add(esym(vs, k) for k in range(0, n+1, 2)))
                return built(w, d, ref, r)
            out.append(cand(f'n={n}' + (',alternating' if alternating else ''), {'n': n, 'alternating': alternating},
                            'Each nested addition doubles the tree; the closed form is a ratio of symmetric sums.', build))
    return out


# --------------------------------------------------------- 2. multiple angles

def fam_multiple_angle():
    out = [lit('literal-tan3', '((2*t/(1-t^2))+t)/(1-t*(2*t/(1-t^2)))', '(3*t-t^3)/(1-3*t^2)',
               'Tangent addition of a double angle and a single angle gives the triple-angle quotient.')]
    for hyperbolic in (False, True):
        s = 1 if hyperbolic else -1
        for n in range(2, 14):
            def build(n=n, s=s):
                t = S('t'); d = Dom(); T = t
                for _ in range(n-1): T = d.div(T+t, 1+s*T*t)
                r = Dom()
                num = add(s**((j-1)//2)*math.comb(n, j)*t**j for j in range(1, n+1, 2))
                den = add(s**(j//2)*math.comb(n, j)*t**j for j in range(0, n+1, 2))
                return built(T, d, r.div(num, den), r)
            out.append(cand(f'{"tanh" if hyperbolic else "tan"},n={n}', {'n': n, 'hyperbolic': hyperbolic},
                            'Repeated one-variable addition; a binomial closed form replaces exponential nesting.', build))
        for k in range(1, 5):
            def build(k=k, s=s):
                t = S('t'); d = Dom(); T = t
                for _ in range(k): T = d.div(2*T, 1+s*T*T)
                n = 2**k; r = Dom()
                num = add(s**((j-1)//2)*math.comb(n, j)*t**j for j in range(1, n+1, 2))
                den = add(s**(j//2)*math.comb(n, j)*t**j for j in range(0, n+1, 2))
                return built(T, d, r.div(num, den), r)
            out.append(cand(f'{"tanh" if hyperbolic else "tan"},doubling={k}', {'doublings': k, 'hyperbolic': hyperbolic},
                            'Iterated doubling formula; the endpoint has degree 2^k but no nesting.', build))
    return out


# ------------------------------------------------------- 3. sequential Bayes

def fam_sequential_bayes():
    out = [lit('literal-2', '(p*a1/(p*a1+(1-p)*b1))*a2/((p*a1/(p*a1+(1-p)*b1))*a2+(1-p*a1/(p*a1+(1-p)*b1))*b2)',
               'p*a1*a2/(p*a1*a2+(1-p)*b1*b2)',
               'Two sequential posterior updates equal one batch update; intermediate evidence normalizers cancel.')]
    for n in range(1, 10):
        for ratio in (False, True):
            def build(n=n, ratio=ratio):
                p = S('p'); d = Dom(); q = p
                if ratio:
                    rs = [S(f'r{i}') for i in range(1, n+1)]
                    for r_ in rs: q = d.div(q*r_, q*r_+1-q)
                    R = mul(rs); rd = Dom(); return built(q, d, rd.div(p*R, p*R+1-p), rd)
                a = [S(f'a{i}') for i in range(1, n+1)]; b = [S(f'b{i}') for i in range(1, n+1)]
                for ai, bi in zip(a, b): q = d.div(q*ai, q*ai+(1-q)*bi)
                rd = Dom(); A, B = mul(a), mul(b)
                return built(q, d, rd.div(p*A, p*A+(1-p)*B), rd)
            out.append(cand(f'n={n}' + (',odds' if ratio else ''), {'observations': n, 'likelihood_ratio': ratio},
                            'Sequential normalization nests the prior; a batch update has one normalizer.', build,
                            role='identity_control' if n == 1 else 'closed_form_equivalent'))
    return out


# -------------------------------------------------------- 4. cross ratios

def fam_cross_ratio():
    out = [lit('literal-1', '((a*w+b)/(c*w+d)-(a*y+b)/(c*y+d))*((a*x+b)/(c*x+d)-(a*z+b)/(c*z+d))/'
                            '(((a*w+b)/(c*w+d)-(a*z+b)/(c*z+d))*((a*x+b)/(c*x+d)-(a*y+b)/(c*y+d)))',
               '(w-y)*(x-z)/((w-z)*(x-y))',
               'All four Mobius parameters cancel from a cross-ratio of transformed points.')]
    orders = ((0, 1, 2, 3), (0, 2, 1, 3), (0, 1, 3, 2))
    maps = (V('a b c d'), V('f g h k'), V('m n p q'), V('r s t u'))
    for depth in (1, 2, 3, 4):
        for order in orders:
            def build(depth=depth, order=order):
                pts = V('w x y z'); d = Dom()
                def f(z):
                    for a, b, c, dd in maps[:depth]: z = d.div(a*z+b, c*z+dd)
                    return z
                img = [f(z) for z in pts]
                A, B, C, D = (img[i] for i in order)
                inp = d.div((A-C)*(B-D), (A-D)*(B-C))
                A, B, C, D = (pts[i] for i in order); r = Dom()
                return built(inp, d, r.div((A-C)*(B-D), (A-D)*(B-C)), r)
            out.append(cand(f'depth={depth},order={"".join(map(str, order))}', {'maps': depth, 'order': order},
                            'Composed Mobius images hide an invariant; every map parameter cancels.', build))
    for depth in (2, 3, 4):
        def build(depth=depth):
            pts = V('w x y z'); d = Dom()
            def f(z):
                for k in range(depth): z = d.div((k+2)*z+1, z+(k+3))
                return z
            A, B, C, D = (f(z) for z in pts)
            inp = d.div((A-C)*(B-D), (A-D)*(B-C)); r = Dom(); A, B, C, D = pts
            return built(inp, d, r.div((A-C)*(B-D), (A-D)*(B-C)), r)
        out.append(cand(f'numeric_maps={depth}', {'numeric_maps': depth},
                        'Integer Mobius compositions produce rational coefficient content before cancelling.', build))
    return out


# ---------------------------------------------------- 5. Newton and Halley

def _root_quotient(m, z, a):
    num = add(math.comb(m, j)*z**(m-j)*a**(j//2) for j in range(0, m+1, 2))
    den = add(math.comb(m, j)*z**(m-j)*a**((j-1)//2) for j in range(1, m+1, 2))
    return num, den


def fam_newton_halley():
    out = [lit('literal-newton2', '((z^2+a)/(2*z))^2/(2*(z^2+a)/(2*z))+a/(2*(z^2+a)/(2*z))',
               '(z^4+6*a*z^2+a^2)/(4*z^3+4*a*z)',
               'Two Newton steps for a square root equal the quadruple-angle hyperbolic cotangent quotient.')]
    for scheme, steps in (('newton', range(1, 7)), ('newton_correction', range(1, 7)), ('halley', range(1, 5))):
        for k in steps:
            def build(scheme=scheme, k=k):
                z, a = V('z a'); d = Dom(); w = z
                for _ in range(k):
                    if scheme == 'newton': w = d.div(w*w+a, 2*w)
                    elif scheme == 'newton_correction': w = w-d.div(w*w-a, 2*w)
                    else: w = d.div(w*(w*w+3*a), 3*w*w+a)
                m = (3 if scheme == 'halley' else 2)**k; r = Dom(); num, den = _root_quotient(m, z, a)
                return built(w, d, r.div(num, den), r)
            out.append(cand(f'{scheme},k={k}', {'scheme': scheme, 'iterations': k},
                            'Iterating a rational root-finding map: the tree grows geometrically but the iterate has a binomial closed form.', build))
    return out


# --------------------------------------------------- 6. elliptic doubling

def fam_elliptic_doubling():
    out = [lit('literal-weierstrass', '(3*x^2+a)^2/(4*(x^3+a*x+b))-2*x', '(x^4-2*a*x^2-8*b*x+a^2)/(4*(x^3+a*x+b))',
               'Tangent-slope doubling after replacing y^2 by the curve equation.')]
    x, a, b, A = V('x a b c')
    curves = {
        'weierstrass': (lambda X, d: d.div((3*X*X+a)**2, 4*(X**3+a*X+b))-2*X,
                        lambda X, d: d.div(X**4-2*a*X*X-8*b*X+a*a, 4*(X**3+a*X+b))),
        'weierstrass_b_only': (lambda X, d: d.div((3*X*X)**2, 4*(X**3+b))-2*X,
                               lambda X, d: d.div(X**4-8*b*X, 4*(X**3+b))),
        'montgomery': (lambda X, d: d.div((3*X*X+2*A*X+1)**2, 4*(X**3+A*X*X+X))-A-2*X,
                       lambda X, d: d.div((X*X-1)**2, 4*X*(X*X+A*X+1))),
    }
    for name, (written, closed) in curves.items():
        for k in (1, 2, 3):
            def build(written=written, closed=closed, k=k):
                d = Dom(); r = Dom(); X = x; Y = x
                for _ in range(k): X = written(X, d); Y = closed(Y, r)
                return built(X, d, Y, r, reference_method='hand_derived_closed_form_composed')
            out.append(cand(f'{name},k={k}', {'curve': name, 'doublings': k},
                            'x-only doubling written via the slope; iterated, the input nests five copies per level.', build))
    return out


# -------------------------------------------------- 7. rank-2 cluster maps

def fam_rank2_cluster():
    out = [lit('literal-a2', '(((y+1)/x)+1)/y', '(x+y+1)/(x*y)',
               'A2 cluster mutation: the nested quotient is a Laurent polynomial.', role='laurent_normal_form')]
    for b, c in ((1, 1), (1, 2), (2, 1), (1, 3), (2, 2)):
        for coefficient in (False, True):
            last = {(1, 1): 7, (1, 2): 8, (2, 1): 8, (1, 3): 10, (2, 2): 7}[(b, c)]
            for steps in range(3, last+1):
                if coefficient and steps > last-1: continue
                def build(b=b, c=c, steps=steps, coefficient=coefficient):
                    x, y, q = V('x y q'); d = Dom(); seq = [x, y]
                    for k in range(2, steps):
                        power = b if k % 2 == 0 else c
                        seq.append(d.div(seq[-1]**power+(q if coefficient else 1), seq[-2]))
                    return kernel_reference(seq[-1], d)
                out.append(cand(f'b={b},c={c},step={steps}' + (',coefficient' if coefficient else ''),
                                {'exponents': [b, c], 'step': steps, 'coefficient': coefficient},
                                'Nested exchange relations; the Laurent phenomenon makes every denominator a monomial.',
                                build, role='laurent_normal_form'))
    return out


# --------------------------------------------------------- 8. Somos maps

def fam_somos():
    out = [lit('literal-somos4', '(((d*b+c^2)/a)*c+d^2)/b', '(b*c*d+c^3+a*d^2)/(a*b)',
               'Somos-4 step: an apparent nested quotient with a monomial denominator.', role='laurent_normal_form')]
    for kind, initial, last in (('somos4', 'a b c d', 9), ('somos5', 'a b c d f', 10)):
        for coefficient in (False, True):
            for n in range(len(initial.split())+1, last+1):
                if coefficient and n > last-1: continue
                def build(kind=kind, initial=initial, n=n, coefficient=coefficient):
                    s = V(initial); p, q = V('p q') if coefficient else (1, 1); d = Dom()
                    while len(s) < n:
                        if kind == 'somos4': s.append(d.div(p*s[-1]*s[-3]+q*s[-2]**2, s[-4]))
                        else: s.append(d.div(p*s[-1]*s[-4]+q*s[-2]*s[-3], s[-5]))
                    return kernel_reference(s[-1], d)
                out.append(cand(f'{kind},n={n}' + (',coefficients' if coefficient else ''),
                                {'recurrence': kind, 'term': n, 'coefficients': coefficient},
                                'Quadratic recurrences with hidden exact division (Laurent phenomenon).', build,
                                role='laurent_normal_form'))
    return out


# ---------------------------------------------------- 9. Cauchy determinants

def fam_cauchy_determinant():
    out = [lit('literal-2', '1/((a+p)*(b+q))-1/((a+q)*(b+p))', '(b-a)*(q-p)/((a+p)*(a+q)*(b+p)*(b+q))',
               'A 2x2 Cauchy determinant: two reciprocal products collapse to a Vandermonde-type product.')]
    xs, ys = V('a b c d f'), V('p q r s u')
    # Symbolic n=5 is excluded: its exact equality proof exceeded a 120 s case budget.
    for n in range(2, 5):
        for kind in ('sum', 'difference'):
            def build(n=n, kind=kind):
                d = Dom(); s = 1 if kind == 'sum' else -1
                M = [[d.inv(xs[i]+s*ys[j]) for j in range(n)] for i in range(n)]
                r = Dom()
                num = mul((xs[j]-xs[i])*(s*ys[j]-s*ys[i]) for i in range(n) for j in range(i+1, n))
                return built(det(M), d, r.div(num, mul(xs[i]+s*ys[j] for i in range(n) for j in range(n))), r)
            out.append(cand(f'n={n},{kind}', {'n': n, 'entries': kind}, 'Leibniz expansion of a Cauchy matrix; massive cancellation to a product.', build))
    for n in range(2, 7):
        def build(n=n):
            x = S('x'); d = Dom()
            M = [[d.inv(x+i+j) for j in range(n)] for i in range(n)]
            r = Dom(); num = mul((j-i)**2 for i in range(n) for j in range(i+1, n))
            return built(det(M), d, r.div(num, mul(x+i+j for i in range(n) for j in range(n))), r)
        out.append(cand(f'shifted_hilbert,n={n}', {'n': n, 'entries': 'one_variable_shift'},
                        'A one-variable Hilbert-type determinant: numeric Vandermonde content over a pole product.', build))
    return out


# ------------------------------------------------------ 10. Wronskians

def fam_wronskian():
    out = [lit('literal-2', '1/(x-a)*(-1)/(x-b)^2-1/(x-b)*(-1)/(x-a)^2', '(b-a)*(-1)/((x-a)^2*(x-b)^2)',
               'Wronskian of two simple poles: a single factored quotient.')]
    def wronski_ref(roots, x, r):
        n = len(roots)
        const = mul((-1)**k*math.factorial(k) for k in range(n))
        return r.div(const*mul(roots[j]-roots[i] for i in range(n) for j in range(i+1, n)), mul((x-a)**n for a in roots))
    for n in range(2, 6):
        for numeric in (False, True):
            def build(n=n, numeric=numeric):
                x = S('x'); roots = [E(k) for k in range(n)] if numeric else V('a b c d f')[:n]; d = Dom()
                M = [[(-1)**k*math.factorial(k)*d.pw(x-a, -(k+1)) for a in roots] for k in range(n)]
                r = Dom(); return built(det(M), d, wronski_ref(roots, x, r), r)
            out.append(cand(f'n={n}' + (',numeric_roots' if numeric else ''), {'n': n, 'numeric_roots': numeric},
                            'Derivative matrix of reciprocal functions; the determinant is a Vandermonde product over high pole powers.', build))
    for n in (2, 3, 4):
        def build(n=n):
            x = S('x'); roots = V('a b c d')[:n]; d = Dom(); fs = [d.inv(x-a) for a in roots]; rows = [fs]
            for _ in range(1, n): rows.append([kernel.differentiate(f, x) for f in rows[-1]])
            r = Dom(); return built(det(rows), d, wronski_ref(roots, x, r), r, operations=['differentiate_rows_in_x'])
        out.append(cand(f'kernel_derivatives,n={n}', {'n': n, 'derivatives': 'kernel'},
                        'Rows produced by actual differentiation rather than written formulas.', build))
    return out


# --------------------------------------------------- 11. Dodgson condensation

def _condense(A, d):
    n = len(A); prev = [[E(1)]*(n+1) for _ in range(n+1)]; cur = A
    while len(cur) > 1:
        m = len(cur)
        nxt = [[d.div(cur[i][j]*cur[i+1][j+1]-cur[i][j+1]*cur[i+1][j], prev[i+1][j+1]) for j in range(m-1)] for i in range(m-1)]
        prev, cur = cur, nxt
    return cur[0][0]


def fam_dodgson():
    out = [lit('literal-3', '((a*f-b*d)*(f*k-g*j)-(b*g-c*f)*(d*j-f*h))/f', 'a*f*k-a*g*j-b*d*k+b*g*h+c*d*j-c*f*h',
               'Dodgson condensation of a 3x3 matrix: the central entry divides exactly.')]
    shapes = []
    for n in (3, 4): shapes.append(('generic', n))
    for n in (3, 4, 5): shapes.append(('hankel', n)); shapes.append(('toeplitz', n))
    for n in (3, 4): shapes.append(('symmetric', n))
    shapes.append(('pentadiagonal', 5))
    shapes.append(('symmetric', 5)); shapes.append(('hankel', 6))
    for kind, n in shapes:
        def build(kind=kind, n=n):
            if kind == 'generic': A = [[S(f'm{i}{j}') for j in range(n)] for i in range(n)]
            elif kind == 'hankel': A = [[S(f'h{i+j}') for j in range(n)] for i in range(n)]
            elif kind == 'toeplitz': A = [[S(f'c{i-j}') if i >= j else S(f'r{j-i}') for j in range(n)] for i in range(n)]
            elif kind == 'symmetric': A = [[S(f's{min(i, j)}{max(i, j)}') for j in range(n)] for i in range(n)]
            else: A = [[S(f'b{min(i, j)}{abs(i-j)}') if abs(i-j) <= 2 else E(0) for j in range(n)] for i in range(n)]
            d = Dom(); r = Dom()
            return built(_condense(A, d), d, det(A), r, reference_method='leibniz_expansion')
        out.append(cand(f'{kind},n={n}', {'matrix': kind, 'n': n},
                        'Condensation divides by interior minors; the result is the polynomial determinant.', build,
                        role='polynomial_endpoint'))
    return out


# ------------------------------------------------------ 12. Plucker relations

def _minor_cols(M, cols):
    return det([[M[r][c] for c in cols] for r in range(len(M))])


def fam_plucker():
    out = [lit('literal-gr24', '(a1*b2-a2*b1)*(a3*b4-a4*b3)-(a1*b3-a3*b1)*(a2*b4-a4*b2)+(a1*b4-a4*b1)*(a2*b3-a3*b2)', '0',
               'The Gr(2,4) Plucker relation: three products of minors cancel completely.', role='hidden_zero')]
    cases = [(2, 4, (0,), (1, 2, 3)), (2, 5, (0,), (1, 2, 4)), (2, 5, (4,), (0, 1, 2)), (2, 6, (1,), (0, 3, 4)),
             (3, 6, (0, 1), (2, 3, 4, 5)), (3, 6, (0, 3), (1, 2, 4, 5)), (3, 5, (0, 1), (2, 3, 4, 0)),
             (4, 8, (0, 1, 2), (3, 4, 5, 6, 7)), (4, 7, (0, 1, 2), (3, 4, 5, 6, 0)), (3, 7, (2, 5), (0, 1, 3, 6)),
             (3, 7, (0, 1), (2, 3, 4, 5)), (4, 8, (0, 2, 4), (1, 3, 5, 6, 7)), (4, 6, (0, 1, 2), (3, 4, 5, 0, 1)), (3, 6, (4, 5), (0, 1, 2, 3))]
    for k, n, I, J in cases:
        def build(k=k, n=n, I=I, J=J):
            rows = 'abcd'[:k]; M = [[S(f'{r}{c+1}') for c in range(n)] for r in rows]
            terms = [(-1)**l*_minor_cols(M, list(I)+[J[l]])*_minor_cols(M, [j for m, j in enumerate(J) if m != l])
                     for l in range(len(J))]
            return built(add(terms), Dom(), E(0), Dom())
        out.append(cand(f'k={k},n={n},I={I},J={J}', {'k': k, 'n': n, 'I': I, 'J': J},
                        'A Grassmann-Plucker relation among expanded maximal minors is identically zero.', build, role='hidden_zero'))
    return out


# --------------------------------------------- 13. Pfaffians and determinants

def pfaffian(A, idx=None):
    idx = list(range(len(A))) if idx is None else idx
    if not idx: return E(1)
    first, rest = idx[0], idx[1:]; terms = []
    for pos, j in enumerate(rest):
        if is_zero(A[first][j]): continue
        terms.append((-1)**pos*A[first][j]*pfaffian(A, [k for k in rest if k != j]))
    return add(terms)


def fam_pfaffian_determinant():
    out = [lit('literal-4', '(a12*a34-a13*a24+a14*a23)^2', 'a12^2*a34^2+a13^2*a24^2+a14^2*a23^2-2*a12*a13*a24*a34+2*a12*a14*a23*a34-2*a13*a14*a23*a24',
               'A squared 4x4 Pfaffian is shorter than its expanded determinant.', role='expanded_required_form_larger')]
    for n in (4, 6):
        def build(n=n):
            A = [[S(f'a{i+1}{j+1}') if i < j else (-S(f'a{j+1}{i+1}') if i > j else E(0)) for j in range(n)] for i in range(n)]
            return built(det(A), Dom(), pfaffian(A)**2, Dom())
        out.append(cand(f'generic,n={n}', {'n': n, 'kind': 'generic_skew'},
                        'Determinant of a skew matrix expanded by Leibniz is the square of a much smaller Pfaffian.', build))
    for k in (2, 3, 4):
        def build(k=k):
            B = [[S(f'b{i+1}{j+1}') for j in range(k)] for i in range(k)]
            n = 2*k; A = [[E(0)]*n for _ in range(n)]
            for i in range(k):
                for j in range(k): A[i][k+j] = B[i][j]; A[k+j][i] = -B[i][j]
            return built(pfaffian(A), Dom(), (-1)**(k*(k-1)//2)*det(B), Dom(), reference_method='leibniz_expansion')
        out.append(cand(f'block,k={k}', {'k': k, 'kind': 'block_skew'},
                        'Pfaffian expansion of a block skew matrix equals a signed determinant of the block.', build, role='polynomial_endpoint'))
    for n in (4, 6):
        for numeric in (False, True):
            def build(n=n, numeric=numeric):
                xs = V('x1 x2 x3 x4 x5 x6')[:n]
                A = [[(xs[i]-xs[j])*(xs[i]+xs[j] if not numeric else (i+j+1)) for j in range(n)] for i in range(n)]
                return built(det(A), Dom(), pfaffian(A)**2, Dom())
            out.append(cand(f'structured,n={n}' + (',numeric' if numeric else ''), {'n': n, 'kind': 'structured_skew', 'numeric': numeric},
                            'Structured skew entries make the Leibniz determinant hide a perfect square.', build))
    return out


def fam_schur_pfaffian():
    out = [lit('literal-4', '(a-b)/(a+b)*(c-d)/(c+d)-(a-c)/(a+c)*(b-d)/(b+d)+(a-d)/(a+d)*(b-c)/(b+c)',
               '(a-b)*(a-c)*(a-d)*(b-c)*(b-d)*(c-d)/((a+b)*(a+c)*(a+d)*(b+c)*(b+d)*(c+d))',
               "Schur's Pfaffian identity for four variables: three products of quotients factor completely.")]
    for n in (2, 4, 6, 8):
        for kind in ('symbolic', 'shifted'):
            if kind == 'symbolic' and n == 8: continue  # equality proof exceeded a 120 s case budget
            def build(n=n, kind=kind):
                d = Dom()
                if kind == 'symbolic': xs = V('x1 x2 x3 x4 x5 x6 x7 x8')[:n]
                else: x = S('x'); xs = [x+i for i in range(n)]
                A = [[d.div(xs[i]-xs[j], xs[i]+xs[j]) if i != j else E(0) for j in range(n)] for i in range(n)]
                r = Dom()
                return built(pfaffian(A), d, r.div(mul(xs[i]-xs[j] for i in range(n) for j in range(i+1, n)),
                                                   mul(xs[i]+xs[j] for i in range(n) for j in range(i+1, n))), r)
            out.append(cand(f'{kind},n={n}', {'n': n, 'kind': kind},
                            'A Pfaffian of rational entries factors into a product; matchings cancel pairwise.', build,
                            role='identity_control' if n == 2 else 'closed_form_equivalent'))
    return out


# ------------------------------------------------------ 15. Sherman-Morrison

def fam_sherman_morrison():
    out = [lit('literal-2', '1/a1-(u1/a1)*(v1/a1)/(1+u1*v1/a1+u2*v2/a2)', '(a2+u2*v2)/(a1*a2+u1*v1*a2+u2*v2*a1)',
               'A Sherman-Morrison diagonal entry over a common determinant.')]
    for n in (2, 3, 4, 5, 6, 7, 8):
        for i, j in ((0, 0), (0, 1)):
            for direction in ('update_to_quotient', 'adjugate_to_update'):
                if direction == 'adjugate_to_update' and n > 6: continue
                def build(n=n, i=i, j=j, direction=direction):
                    a = V(' '.join(f'a{k}' for k in range(1, n+1))); u = V(' '.join(f'u{k}' for k in range(1, n+1)))
                    v = V(' '.join(f'v{k}' for k in range(1, n+1)))
                    if direction == 'update_to_quotient':
                        d = Dom(); s = add(d.div(u[k]*v[k], a[k]) for k in range(n))
                        inp = (d.inv(a[i]) if i == j else E(0))-d.div(d.div(u[i], a[i])*d.div(v[j], a[j]), 1+s)
                        D = add([mul(a)]+[u[k]*v[k]*mul(a[l] for l in range(n) if l != k) for k in range(n)])
                        r = Dom()
                        if i == j:
                            num = mul(a[l] for l in range(n) if l != i)+add(u[k]*v[k]*mul(a[l] for l in range(n) if l not in (k, i))
                                                                           for k in range(n) if k != i)
                        else:
                            num = -u[i]*v[j]*mul(a[l] for l in range(n) if l not in (i, j))
                        return built(inp, d, r.div(num, D), r)
                    M = [[(a[p] if p == q else E(0))+u[p]*v[q] for q in range(n)] for p in range(n)]
                    d = Dom(); inp = d.div((-1)**(i+j)*det(minor(M, j, i)), det(M))
                    r = Dom(); s = add(r.div(u[k]*v[k], a[k]) for k in range(n))
                    ref = (r.inv(a[i]) if i == j else E(0))-r.div(r.div(u[i], a[i])*r.div(v[j], a[j]), 1+s)
                    return built(inp, d, ref, r)
                out.append(cand(f'n={n},entry={i}{j},{direction}', {'n': n, 'entry': [i, j], 'direction': direction},
                                'Rank-one inverse update versus cofactor quotient; each direction is shorter for a different goal.',
                                build, role='common_denominator_form' if direction == 'update_to_quotient' else 'closed_form_equivalent'))
    return out


# ------------------------------------------------- 16. Cayley transforms

def _adjugate_inverse(M, d):
    n = len(M); D = det(M)
    return [[d.div((-1)**(i+j)*det(minor(M, j, i)), D) for j in range(n)] for i in range(n)]


def _cross(w):
    a, b, c = w
    return [[E(0), -c, b], [c, E(0), -a], [-b, a, E(0)]]


def fam_cayley_transform():
    out = [lit('literal-2', '((1-a^2)/(1+a^2))^2+(2*a/(1+a^2))^2', '1',
               'A Cayley-transform rotation column has unit norm.', role='hidden_constant')]
    for n, entries in ((2, ((0, 0), (0, 1))), (3, ((0, 0), (0, 1), (1, 2))), (4, ((0, 0), (1, 2)))):
        for what in ('Q', 'QtQ'):
            for i, j in entries:
                def build(n=n, what=what, i=i, j=j):
                    params = V('a b c f g h')
                    if n == 2: A = [[E(0), -params[0]], [params[0], E(0)]]
                    elif n == 3: A = _cross(params[:3])
                    else:
                        A = [[E(0)]*4 for _ in range(4)]; it = iter(params)
                        for p in range(4):
                            for q in range(p+1, 4): s_ = next(it); A[p][q] = s_; A[q][p] = -s_
                    I = [[E(1 if p == q else 0) for q in range(n)] for p in range(n)]
                    d = Dom(); inv = _adjugate_inverse([[I[p][q]+A[p][q] for q in range(n)] for p in range(n)], d)
                    Q = matmul([[I[p][q]-A[p][q] for q in range(n)] for p in range(n)], inv)
                    if what == 'QtQ':
                        return built(add(Q[k][i]*Q[k][j] for k in range(n)), d, E(1 if i == j else 0), Dom())
                    if n == 4: return kernel_reference(Q[i][j], d)
                    r = Dom()
                    if n == 2:
                        a = params[0]; ref = r.div([[1-a*a, 2*a], [-2*a, 1-a*a]][i][j], 1+a*a)
                    else:
                        w = params[:3]; norm = add(x*x for x in w)
                        ref = r.div(((1-norm) if i == j else 0)-2*A[i][j]+2*w[i]*w[j], 1+norm)
                    return built(Q[i][j], d, ref, r)
                out.append(cand(f'n={n},{what},entry={i}{j}', {'n': n, 'quantity': what, 'entry': [i, j]},
                                'Adjugate-based Cayley transform entries hide orthogonality or a compact rotation formula.', build,
                                role='hidden_constant' if what == 'QtQ' else 'closed_form_equivalent'))
    return out


def _rotation(w, d):
    norm = add(x*x for x in w); A = _cross(w)
    return [[d.div(((1-norm) if i == j else 0)-2*A[i][j]+2*w[i]*w[j], 1+norm) for j in range(3)] for i in range(3)]


def _compose(w1, w2, d):
    cross = [w1[1]*w2[2]-w1[2]*w2[1], w1[2]*w2[0]-w1[0]*w2[2], w1[0]*w2[1]-w1[1]*w2[0]]
    den = 1-add(w1[k]*w2[k] for k in range(3))
    return [d.div(w1[k]+w2[k]-cross[k], den) for k in range(3)]


def fam_rotation_composition():
    out = [lit('literal-planar', '((1-a^2)*(1-b^2)-4*a*b)/((1+a^2)*(1+b^2))', '(1-((a+b)/(1-a*b))^2)/(1+((a+b)/(1-a*b))^2)',
               'Composing two planar Cayley rotations adds their tangent half-angle parameters.', role='composed_parameter_form')]
    for count in (2, 3, 4):
        for i, j in ((0, 0), (0, 1), (1, 2), (2, 2)):
            if count >= 3 and (i, j) == (2, 2): continue
            def build(count=count, i=i, j=j):
                ws_ = [V('a b c'), V('f g h'), V('p q r'), V('u v w')][:count]; d = Dom()
                M = _rotation(ws_[0], d)
                for w in ws_[1:]: M = matmul(M, _rotation(w, d))
                r = Dom(); w = ws_[0]
                for nxt in ws_[1:]: w = _compose(w, nxt, r)
                return built(M[i][j], d, _rotation(w, r)[i][j], r, reference_method='hand_derived_composed_gibbs_vector')
            out.append(cand(f'rotations={count},entry={i}{j}', {'rotations': count, 'entry': [i, j]},
                            'A product of rotation matrices equals one rotation with a composed Gibbs vector.', build,
                            role='composed_parameter_form'))
    return out


# ------------------------------------------------------ 18. resolvents

def fam_matrix_resolvent():
    out = [lit('literal-2', '(d-z)/((a-z)*(d-z)-b*c)-(d-w)/((a-w)*(d-w)-b*c)',
               '(z-w)*((d-z)*(d-w)+b*c)/(((a-z)*(d-z)-b*c)*((a-w)*(d-w)-b*c))',
               'A resolvent difference factors through z-w.', role='factored_quotient_form')]
    kinds = (('generic2', 2), ('symmetric3', 3), ('generic3', 3), ('symmetric4', 4))
    for kind, n in kinds:
        for form in ('zero', 'product_to_difference'):
            for i, j in ((0, 0), (0, 1)):
                def build(kind=kind, n=n, form=form, i=i, j=j):
                    z, w = V('z w')
                    if kind == 'generic2': A = [V('a b'), V('c d')]
                    elif kind == 'symmetric3':
                        a, b, c, d_, f, g = V('a b c d f g'); A = [[a, b, c], [b, d_, f], [c, f, g]]
                    elif kind == 'symmetric4': A = [[S(f's{min(p, q)}{max(p, q)}') for q in range(4)] for p in range(4)]
                    else: A = [[S(f'm{p}{q}') for q in range(3)] for p in range(3)]
                    d = Dom()
                    Rz = _adjugate_inverse([[A[p][q]-(z if p == q else 0) for q in range(n)] for p in range(n)], d)
                    Rw = _adjugate_inverse([[A[p][q]-(w if p == q else 0) for q in range(n)] for p in range(n)], d)
                    product = (z-w)*add(Rz[i][k]*Rw[k][j] for k in range(n))
                    if form == 'zero': return built(Rz[i][j]-Rw[i][j]-product, d, E(0), Dom())
                    r = Dom()
                    Rz2 = _adjugate_inverse([[A[p][q]-(z if p == q else 0) for q in range(n)] for p in range(n)], r)
                    Rw2 = _adjugate_inverse([[A[p][q]-(w if p == q else 0) for q in range(n)] for p in range(n)], r)
                    return built(product, d, Rz2[i][j]-Rw2[i][j], r)
                out.append(cand(f'{kind},{form},entry={i}{j}', {'matrix': kind, 'form': form, 'entry': [i, j]},
                                'The matrix resolvent identity R(z)-R(w)=(z-w)R(z)R(w) on adjugate entries.', build,
                                role='hidden_zero' if form == 'zero' else 'closed_form_equivalent'))
    return out


# ------------------------------------------------- 19. Cayley-Hamilton

def fam_matrix_powers():
    out = [lit('literal-2', '(a*a+b*c)*a+(a*b+b*f)*c', '(a+f)^2*a-(a*f-b*c)*a-(a+f)*(a*f-b*c)',
               'The (1,1) entry of a 2x2 cube rewritten through trace and determinant.', role='invariant_form')]
    for n in range(2, 11):
        for i, j in ((0, 0), (0, 1)):
            def build(n=n, i=i, j=j):
                a, b, c, f = V('a b c f'); A = [[a, b], [c, f]]; P = A
                for _ in range(n-1): P = matmul(P, A)
                t, D = a+f, a*f-b*c
                p = lambda m: add((-1)**k*math.comb(m-1-k, k)*t**(m-1-2*k)*D**k for k in range((m-1)//2+1)) if m > 0 else E(0)
                return built(P[i][j], Dom(), p(n)*A[i][j]-(D*p(n-1) if i == j else 0), Dom())
            out.append(cand(f'power={n},entry={i}{j}', {'power': n, 'entry': [i, j]},
                            'Repeated matrix multiplication versus a Chebyshev-type reduction in trace and determinant.', build,
                            role='invariant_form'))
    for kind in ('generic', 'symmetric'):
        for i, j in ((0, 0), (0, 1), (1, 2)):
            def build(kind=kind, i=i, j=j):
                if kind == 'generic': A = [[S(f'm{p}{q}') for q in range(3)] for p in range(3)]
                else:
                    a, b, c, d_, f, g = V('a b c d f g'); A = [[a, b, c], [b, d_, f], [c, f, g]]
                A2 = matmul(A, A); A3 = matmul(A2, A)
                tr = add(A[k][k] for k in range(3))
                c2 = add(A[p][p]*A[q][q]-A[p][q]*A[q][p] for p in range(3) for q in range(p+1, 3))
                inp = A3[i][j]-tr*A2[i][j]+c2*A[i][j]-(det(A) if i == j else 0)
                return built(inp, Dom(), E(0), Dom())
            out.append(cand(f'cayley_hamilton_3x3,{kind},entry={i}{j}', {'matrix': kind, 'entry': [i, j]},
                            'Cayley-Hamilton for a symbolic 3x3 matrix: the characteristic combination vanishes.', build, role='hidden_zero'))
    return out


# ------------------------------------------------------ 20. matrix-tree

GRAPHS = {
    'cycle4': (4, [(0, 1), (1, 2), (2, 3), (3, 0)]),
    'cycle6': (6, [(k, (k+1) % 6) for k in range(6)]),
    'diamond': (4, [(0, 1), (1, 2), (2, 3), (3, 0), (0, 2)]),
    'k4': (4, list(itertools.combinations(range(4), 2))),
    'wheel5': (5, [(0, k) for k in range(1, 5)]+[(1, 2), (2, 3), (3, 4), (4, 1)]),
    'k5': (5, list(itertools.combinations(range(5), 2))),
    'k33': (6, [(i, j) for i in range(3) for j in range(3, 6)]),
    'prism': (6, [(0, 1), (1, 2), (2, 0), (3, 4), (4, 5), (5, 3), (0, 3), (1, 4), (2, 5)]),
    'ladder3': (6, [(0, 1), (1, 2), (3, 4), (4, 5), (0, 3), (1, 4), (2, 5)]),
    'wheel6': (6, [(0, k) for k in range(1, 6)]+[(1, 2), (2, 3), (3, 4), (4, 5), (5, 1)]),
    'k6': (6, list(itertools.combinations(range(6), 2))),
    'k34': (7, [(i, j) for i in range(3) for j in range(3, 7)]),
    'cube': (8, [(a, b) for a in range(8) for b in range(a+1, 8) if bin(a ^ b).count('1') == 1]),
    'wheel7': (7, [(0, k) for k in range(1, 7)]+[(k, k % 6+1) for k in range(1, 7)]),
    'cycle8_chord': (8, [(k, (k+1) % 8) for k in range(8)]+[(0, 4)]),
}


def _spanning_trees(n, edges):
    for subset in itertools.combinations(range(len(edges)), n-1):
        parent = list(range(n))
        def find(v):
            while parent[v] != v: parent[v] = parent[parent[v]]; v = parent[v]
            return v
        ok = True
        for e in subset:
            a, b = (find(v) for v in edges[e])
            if a == b: ok = False; break
            parent[a] = b
        if ok: yield subset


def fam_matrix_tree():
    out = [lit('literal-triangle', '(p+q)*(q+r)-q^2', 'p*q+p*r+q*r',
               'Reduced Laplacian of a weighted triangle: the determinant is its spanning-tree polynomial.', role='polynomial_endpoint')]
    for name, (n, edges) in GRAPHS.items():
        def build(n=n, edges=edges):
            w = [S(f'w{a}{b}') for a, b in edges]
            L = [[E(0)]*n for _ in range(n)]
            for (a, b), we in zip(edges, w):
                L[a][a] += we; L[b][b] += we; L[a][b] -= we; L[b][a] -= we
            reduced = [row[:-1] for row in L[:-1]]
            ref = add(mul(w[e] for e in tree) for tree in _spanning_trees(n, edges))
            return built(det(reduced), Dom(), ref, Dom(), reference_method='spanning_tree_enumeration')
        out.append(cand(f'graph={name}', {'graph': name, 'vertices': n, 'edges': len(edges)},
                        'Weighted matrix-tree theorem: Leibniz expansion of a reduced Laplacian versus a tree sum.', build,
                        role='polynomial_endpoint'))
    return out


# ------------------------------------------------- 21. resultants

def _monic_coefficients(roots):
    return [(-1)**k*esym(roots, k) for k in range(len(roots)+1)]


def _sylvester(f, g):
    m, n = len(f)-1, len(g)-1; size = m+n; rows = []
    for k in range(n): rows.append([E(0)]*k+list(f)+[E(0)]*(size-m-1-k))
    for k in range(m): rows.append([E(0)]*k+list(g)+[E(0)]*(size-n-1-k))
    return rows


def fam_resultant():
    out = [lit('literal-21', '(r1*r2)-(r1+r2)*s1+s1^2', '(r1-s1)*(r2-s1)',
               'Resultant of a quadratic and a linear factor written in coefficients.', role='factored_quotient_form')]
    for m, n in ((1, 1), (1, 2), (2, 2), (1, 3), (2, 3), (3, 3), (2, 4), (3, 4), (1, 5)):
        for numeric in (False, True):
            if numeric and m + n < 4: continue
            def build(m=m, n=n, numeric=numeric):
                r = [E(k) for k in range(m)] if numeric else V('r1 r2 r3 r4')[:m]; s = V('s1 s2 s3 s4')[:n]
                syl = _sylvester(_monic_coefficients(r), _monic_coefficients(s))
                return built(det(syl), Dom(), mul(ri-sj for ri in r for sj in s), Dom())
            out.append(cand(f'degrees={m},{n}' + (',numeric_roots' if numeric else ''), {'degrees': [m, n], 'numeric_roots': numeric},
                            'A Sylvester determinant in symmetric-function coefficients factors over the roots.', build,
                            role='factored_quotient_form'))
    return out


def fam_discriminant():
    out = [lit('literal-quadratic', '(r1+r2)^2-4*r1*r2', '(r1-r2)^2',
               'Quadratic discriminant written in Vieta coefficients is a square of a root difference.', role='factored_quotient_form')]
    def vandermonde_square(r): return mul((r[i]-r[j])**2 for i in range(len(r)) for j in range(i+1, len(r)))
    for kind in ('cubic_formula', 'depressed_cubic', 'cubic_sylvester', 'quartic_sylvester'):
        for numeric in (False, True):
            def build(kind=kind, numeric=numeric):
                if kind == 'depressed_cubic':
                    r1, r2 = (E(1), S('r2')) if numeric else V('r1 r2'); r = [r1, r2, -r1-r2]
                    p, q = esym(r, 2), -esym(r, 3)
                    return built(-4*p**3-27*q**2, Dom(), vandermonde_square(r), Dom())
                deg = 4 if kind.startswith('quartic') else 3
                r = ([E(0), E(1)]+V('r3 r4')[:deg-2]) if numeric else V('r1 r2 r3 r4')[:deg]
                coeffs = _monic_coefficients(r)
                if kind == 'cubic_formula':
                    b, c, d_ = coeffs[1], coeffs[2], coeffs[3]
                    inp = b*b*c*c-4*c**3-4*b**3*d_-27*d_*d_+18*b*c*d_
                else:
                    x = S('x'); f = add(coeffs[k]*x**(deg-k) for k in range(deg+1))
                    fprime = [ (deg-k)*coeffs[k] for k in range(deg)]
                    inp = (-1)**(deg*(deg-1)//2)*det(_sylvester(coeffs, fprime))
                return built(inp, Dom(), vandermonde_square(r), Dom())
            out.append(cand(f'{kind}' + (',numeric_roots' if numeric else ''), {'formula': kind, 'numeric_roots': numeric},
                            'A coefficient discriminant evaluated at symmetric functions equals the squared Vandermonde product.', build,
                            role='factored_quotient_form'))
    return out


# --------------------------------------- 23. reciprocal symmetric functions

def fam_reciprocal_symmetric():
    out = [lit('literal-3', '1/x1+1/x2+1/x3', '(x1*x2+x1*x3+x2*x3)/(x1*x2*x3)',
               'Sum of reciprocals versus one quotient of elementary symmetric functions.', role='common_denominator_form')]
    for n in range(2, 13):
        for kind in ('reciprocals', 'pairs', 'parallel', 'reciprocals_reverse', 'pairs_reverse'):
            if kind.startswith('pairs') and n < 3: continue
            def build(n=n, kind=kind):
                xs = V(' '.join(f'x{k}' for k in range(1, n+1))); d = Dom(); r = Dom()
                if kind == 'reciprocals':
                    return built(add(d.inv(x) for x in xs), d, r.div(esym(xs, n-1), esym(xs, n)), r)
                if kind == 'reciprocals_reverse':
                    return built(d.div(esym(xs, n-1), esym(xs, n)), d, add(r.inv(x) for x in xs), r)
                if kind == 'pairs':
                    return built(add(d.inv(a*b) for a, b in itertools.combinations(xs, 2)), d, r.div(esym(xs, n-2), esym(xs, n)), r)
                if kind == 'pairs_reverse':
                    return built(d.div(esym(xs, n-2), esym(xs, n)), d, add(r.inv(a*b) for a, b in itertools.combinations(xs, 2)), r)
                return built(d.inv(add(d.inv(x) for x in xs)), d, r.div(esym(xs, n), esym(xs, n-1)), r)
            out.append(cand(f'{kind},n={n}', {'n': n, 'kind': kind},
                            'Reciprocal sums and elementary symmetric quotients: the shorter side depends on direction and goal.', build,
                            role='common_denominator_form' if not kind.endswith('reverse') else 'closed_form_equivalent'))
    return out


# ------------------------------------------------- 24. Schur bialternants

def _ssyt(shape, n):
    cells = [(r, c) for r, length in enumerate(shape) for c in range(length)]
    filling = {}
    def rec(k):
        if k == len(cells): yield dict(filling); return
        r, c = cells[k]
        low = 1
        if c > 0: low = max(low, filling[(r, c-1)])
        if r > 0: low = max(low, filling[(r-1, c)]+1)
        for v in range(low, n+1):
            filling[(r, c)] = v; yield from rec(k+1)
        filling.pop((r, c), None)
    yield from rec(0)


def fam_schur_bialternant():
    out = [lit('literal-21', '(x1^3*x2-x1*x2^3)/(x1-x2)', 'x1^2*x2+x1*x2^2',
               'The bialternant for shape (2,1) in two variables: the Vandermonde divides exactly.', role='polynomial_endpoint')]
    for n, shapes in ((2, ((1,), (2,), (3, 1), (4, 2), (5, 1))), (3, ((1, 1), (2, 1), (3, 1), (2, 2, 1), (3, 2, 1))),
                      (4, ((1,), (2, 1), (2, 1, 1), (3, 2, 1), (2, 2, 1, 1))), (5, ((1,), (1, 1), (2, 1)))):
        for shape in shapes:
            def build(n=n, shape=shape):
                xs = V(' '.join(f'x{k}' for k in range(1, n+1))); lam = list(shape)+[0]*(n-len(shape))
                d = Dom()
                num = det([[x**(lam[j]+n-1-j) for j in range(n)] for x in xs])
                den = det([[x**(n-1-j) for j in range(n)] for x in xs])
                ref = add(mul(xs[v-1] for v in t.values()) for t in _ssyt(shape, n))
                return built(d.div(num, den), d, ref, Dom(), reference_method='semistandard_tableaux_enumeration')
            out.append(cand(f'n={n},shape={shape}', {'n': n, 'shape': shape},
                            'A ratio of alternants equals a tableau sum; the Vandermonde divides exactly.', build, role='polynomial_endpoint'))
    return out


# ------------------------------------------------ 25. hypergeometric sums

def fam_chu_vandermonde():
    out = [lit('literal-2', '1-2*b/c+b*(b+1)/(c*(c+1))', '(c-b)*(c-b+1)/(c*(c+1))',
               'Terminating Chu-Vandermonde sum with n=2.')]
    for n in (1, 2, 3, 4, 5, 6, 8, 10, 12, 14, 17, 20, 24, 28):
        def build(n=n):
            b, c = V('b c'); d = Dom()
            inp = add((-1)**k*math.comb(n, k)*d.div(poch(b, k), poch(c, k)) for k in range(n+1))
            r = Dom(); return built(inp, d, r.div(poch(c-b, n), poch(c, n)), r)
        out.append(cand(f'pochhammer,n={n}', {'n': n, 'form': 'pochhammer'},
                        'A terminating 2F1 at unit argument collapses to one Pochhammer ratio.', build))
    for n in range(2, 13):
        def build(n=n):
            x, y = V('x y')
            fall = lambda z, k: mul(z-i for i in range(k))
            inp = add(R(1, math.factorial(k)*math.factorial(n-k))*fall(x, k)*fall(y, n-k) for k in range(n+1))
            return built(inp, Dom(), R(1, math.factorial(n))*fall(x+y, n), Dom())
        out.append(cand(f'binomial_polynomials,n={n}', {'n': n, 'form': 'falling_factorials'},
                        'Vandermonde convolution of binomial polynomials: a sum of products becomes one falling factorial.', build))
    return out


def fam_saalschutz():
    out = [lit('literal-1', '1-a*b/(c*(a+b-c))', '(c-a)*(c-b)/(c*(c-a-b))',
               'Pfaff-Saalschutz with n=1: two terms make one balanced quotient.')]
    for n in range(2, 19):
        def build(n=n):
            a, b, c = V('a b c'); d = Dom()
            inp = add((-1)**k*math.comb(n, k)*d.div(poch(a, k)*poch(b, k), poch(c, k)*poch(1+a+b-c-n, k)) for k in range(n+1))
            r = Dom(); return built(inp, d, r.div(poch(c-a, n)*poch(c-b, n), poch(c, n)*poch(c-a-b, n)), r)
        out.append(cand(f'n={n}', {'n': n}, 'A balanced terminating 3F2 equals a product of four Pochhammer symbols.', build))
    return out


# ---------------------------------------------------------- 27. q-series

def _qint(n, q): return add(q**i for i in range(n))


def _gauss(n, k, q, d):
    if k < 0 or k > n: return E(0)
    return d.div(mul(1-q**(n-i) for i in range(k)), mul(1-q**i for i in range(1, k+1)))


def _gauss_poly(n, k):
    table = {(0, 0): {0: 1}}
    def get(m, j):
        if j < 0 or j > m: return {}
        if (m, j) in table: return table[(m, j)]
        left, right = get(m-1, j-1), get(m-1, j); result = dict(left)
        for e, c in right.items(): result[e+j] = result.get(e+j, 0)+c
        table[(m, j)] = result; return result
    return get(n, k)


def fam_q_binomial():
    out = [lit('literal-3', '1+(1-q^3)/(1-q)*z+q*(1-q^3)/(1-q)*z^2+q^3*z^3', '(1+z)*(1+q*z)*(1+q^2*z)',
               'The finite q-binomial theorem for n=3.')]
    for n in range(2, 19):
        def build(n=n):
            q, z = V('q z'); d = Dom()
            inp = add(q**(k*(k-1)//2)*_gauss(n, k, q, d)*z**k for k in range(n+1))
            return built(inp, d, mul(1+q**i*z for i in range(n)), Dom())
        out.append(cand(f'theorem,n={n}', {'n': n, 'identity': 'q_binomial_theorem'},
                        'A sum of Gaussian-binomial quotients factors into a q-shifted product.', build))
    for n, k in ((4, 2), (6, 3), (8, 4), (10, 5), (12, 6)):
        def build(n=n, k=k):
            q = S('q'); d = Dom()
            ref = add(c*q**e for e, c in sorted(_gauss_poly(n, k).items()))
            return built(_gauss(n, k, q, d), d, ref, Dom(), reference_method='q_pascal_recurrence_coefficients')
        out.append(cand(f'expanded,n={n},k={k}', {'n': n, 'k': k, 'identity': 'gaussian_polynomial'},
                        'A compact product quotient is a polynomial; the required polynomial form is much larger.', build,
                        role='expanded_required_form_larger'))
    for n, k in ((5, 2), (8, 3), (11, 5), (14, 7)):
        def build(n=n, k=k):
            q = S('q'); d = Dom(); inp = _gauss(n-1, k-1, q, d)+q**k*_gauss(n-1, k, q, d)
            r = Dom(); return built(inp, d, _gauss(n, k, q, r), r)
        out.append(cand(f'pascal,n={n},k={k}', {'n': n, 'k': k, 'identity': 'q_pascal'},
                        'Two Gaussian-binomial quotients recombine into one.', build))
    return out


def fam_q_vandermonde():
    out = [lit('literal-1', 'q^2+(1-q^2)/(1-q)', '(1-q^3)/(1-q)',
               'q-Vandermonde with m=2, n=1, r=1.')]
    for m, n, r_ in ((2, 2, 2), (3, 2, 2), (3, 3, 3), (4, 2, 3), (4, 4, 4), (5, 3, 4), (5, 5, 5), (6, 4, 5), (6, 6, 6), (7, 5, 6), (8, 6, 7), (9, 7, 8), (10, 8, 9), (12, 9, 10)):
        def build(m=m, n=n, r_=r_):
            q = S('q'); d = Dom()
            inp = add(_gauss(m, k, q, d)*_gauss(n, r_-k, q, d)*q**((m-k)*(r_-k)) for k in range(max(0, r_-n), min(m, r_)+1))
            r = Dom(); return built(inp, d, _gauss(m+n, r_, q, r), r)
        out.append(cand(f'm={m},n={n},r={r_}', {'m': m, 'n': n, 'r': r_},
                        'q-Chu-Vandermonde: products of Gaussian quotients sum to a single quotient.', build))
    return out


# ------------------------------------------------------- 29. queues

def fam_queues():
    out = [lit('literal-k2', '(0+1*p+2*p^2)*(1-p)/(1-p^3)', 'p/(1-p)-3*p^3/(1-p^3)',
               'Mean occupancy of an M/M/1/2 queue.', role='partial_fraction_form')]
    for K in range(2, 14, 1):
        def build(K=K):
            p = S('p'); d = Dom(); inp = add(k*p**k for k in range(K+1))*d.div(1-p, 1-p**(K+1))
            r = Dom(); return built(inp, d, r.div(p, 1-p)-r.div((K+1)*p**(K+1), 1-p**(K+1)), r)
        out.append(cand(f'mm1k_mean,K={K}', {'capacity': K, 'quantity': 'mean_occupancy'},
                        'Truncated geometric moments: a long weighted sum versus two quotient terms.', build, role='partial_fraction_form'))
    for c in range(1, 12):
        def build(c=c):
            a = S('a'); d = Dom(); B = E(1)
            for k in range(1, c+1): B = d.div(a*B, k+a*B)
            r = Dom(); return built(B, d, r.div(R(1, math.factorial(c))*a**c, add(R(1, math.factorial(k))*a**k for k in range(c+1))), r)
        out.append(cand(f'erlang_b,c={c}', {'servers': c, 'quantity': 'erlang_b'},
                        'The Erlang-B recursion nests c quotients; the closed form is one truncated exponential ratio.', build))
    return out


# ----------------------------------------------------- 30. incidence

def _line(P, Q):
    (x1, y1), (x2, y2) = P, Q
    return (y2-y1, x1-x2, (y2-y1)*x1+(x1-x2)*y1)


def _meet(L, M, d):
    a1, b1, c1 = L; a2, b2, c2 = M; D = a1*b2-a2*b1
    return (d.div(c1*b2-c2*b1, D), d.div(a1*c2-a2*c1, D))


def _collinear(P, Q, R):
    return det([[P[0], P[1], E(1)], [Q[0], Q[1], E(1)], [R[0], R[1], E(1)]])


def _hline(P, Q): return [P[1]*Q[2]-P[2]*Q[1], P[2]*Q[0]-P[0]*Q[2], P[0]*Q[1]-P[1]*Q[0]]


def fam_incidence():
    out = [lit('literal-line', 'a*((m*b+s)-(m*c+s))-b*((m*a+s)-(m*c+s))+c*((m*a+s)-(m*b+s))', '0',
               'Three points on one line y=m*x+s: the collinearity determinant vanishes.', role='hidden_zero')]
    configs = ('pappus_axes', 'pappus_slanted', 'pappus_numeric', 'pappus_homogeneous', 'desargues_affine',
               'desargues_homogeneous', 'pappus_axes_shifted', 'desargues_numeric')
    for config in configs:
        def build(config=config):
            d = Dom(); a, b, c, p, q, r, m, s = V('a b c p q r m s')
            if config.startswith('pappus') and config != 'pappus_homogeneous':
                if config == 'pappus_axes': A, B, C, a_, b_, c_ = (a, 0), (b, 0), (c, 0), (0, p), (0, q), (0, r)
                elif config == 'pappus_axes_shifted': A, B, C, a_, b_, c_ = (a, 1), (b, 1), (c, 1), (1, p), (1, q), (1, r)
                elif config == 'pappus_slanted': A, B, C, a_, b_, c_ = (a, 0), (b, 0), (c, 0), (p, m*p+s), (q, m*q+s), (r, m*r+s)
                else: A, B, C, a_, b_, c_ = (a, 0), (b, 0), (2, 0), (1, p+q), (3, p+3*q), (5, p+5*q)
                A, B, C, a_, b_, c_ = [(E(u), E(v)) for u, v in (A, B, C, a_, b_, c_)]
                X = _meet(_line(A, b_), _line(a_, B), d); Y = _meet(_line(A, c_), _line(a_, C), d); Z = _meet(_line(B, c_), _line(b_, C), d)
                return built(_collinear(X, Y, Z), d, E(0), Dom())
            if config == 'pappus_homogeneous':
                A, B, C = [a, 0, 1], [b, 0, 1], [c, 0, 1]; a_, b_, c_ = [0, p, 1], [0, q, 1], [0, r, 1]
                A, B, C, a_, b_, c_ = [[E(v) for v in P] for P in (A, B, C, a_, b_, c_)]
                X = _hline(_hline(A, b_), _hline(a_, B)); Y = _hline(_hline(A, c_), _hline(a_, C)); Z = _hline(_hline(B, c_), _hline(b_, C))
                return built(det([X, Y, Z]), Dom(), E(0), Dom())
            x1, y1, x2, y2, x3, y3, k1, k2, k3 = V('x1 y1 x2 y2 x3 y3 k1 k2 k3')
            if config == 'desargues_numeric': k1, k2, k3 = E(2), E(3), S('k3')
            T1 = [(x1, y1), (x2, y2), (x3, y3)]; T2 = [(k1*x1, k1*y1), (k2*x2, k2*y2), (k3*x3, k3*y3)]
            if config == 'desargues_homogeneous':
                P1 = [[u, v, E(1)] for u, v in T1]; P2 = [[u, v, E(1)] for u, v in T2]
                pts = [_hline(_hline(P1[i], P1[j]), _hline(P2[i], P2[j])) for i, j in ((0, 1), (1, 2), (0, 2))]
                return built(det(pts), Dom(), E(0), Dom())
            pts = [_meet(_line(T1[i], T1[j]), _line(T2[i], T2[j]), d) for i, j in ((0, 1), (1, 2), (0, 2))]
            return built(_collinear(*pts), d, E(0), Dom())
        out.append(cand(f'config={config}', {'configuration': config},
                        'An incidence theorem: a collinearity determinant of constructed points is identically zero.', build,
                        role='hidden_zero'))
    return out


# --------------------------------------------- 31. Ceva, Menelaus, Routh

def fam_ceva_routh():
    out = [lit('literal-ratio', '(r/(1+r))/(1-r/(1+r))', 'r',
               'A point dividing a segment in ratio r: recovering the ratio from its parameter.')]
    for variant in ('ceva_normalized', 'ceva_symbolic', 'menelaus_normalized', 'menelaus_symbolic', 'routh_normalized',
                    'routh_symbolic', 'van_aubel_normalized', 'ceva_numeric_triangle'):
        def build(variant=variant):
            d = Dom(); u, v, x, y, al, be = V('u v x y g h')
            if variant.endswith('symbolic'):
                A, B, C = (S('x1'), S('y1')), (S('x2'), S('y2')), (S('x3'), S('y3'))
            elif variant == 'ceva_numeric_triangle': A, B, C = (E(0), E(0)), (E(3), E(0)), (E(1), E(2))
            else: A, B, C = (E(0), E(0)), (E(1), E(0)), (u, v)
            if variant.startswith('ceva') or variant.startswith('van_aubel'):
                P = (x, y)
                D = _meet(_line(A, P), _line(B, C), d); Ee = _meet(_line(B, P), _line(C, A), d); F = _meet(_line(C, P), _line(A, B), d)
                if variant.startswith('van_aubel'):
                    def along(P0, Q0, R0): return d.div(Q0[0]-P0[0], R0[0]-Q0[0])
                    inp = along(A, F, B)+along(A, Ee, C)-along(A, P, D)
                    return built(inp, d, E(0), Dom())
                r1 = d.div(D[0]-B[0], C[0]-D[0]); r2 = d.div(Ee[0]-C[0], A[0]-Ee[0]); r3 = d.div(F[0]-A[0], B[0]-F[0])
                return built(r1*r2*r3, d, E(1), Dom())
            if variant.startswith('menelaus'):
                L = (al, be, E(1))
                D = _meet(L, _line(B, C), d); Ee = _meet(L, _line(C, A), d); F = _meet(L, _line(A, B), d)
                r1 = d.div(D[0]-B[0], C[0]-D[0]); r2 = d.div(Ee[0]-C[0], A[0]-Ee[0]); r3 = d.div(F[0]-A[0], B[0]-F[0])
                return built(r1*r2*r3, d, E(-1), Dom())
            r, s, t = V('r s t')
            def divide(P0, Q0, k): return (d.div(P0[0]+k*Q0[0], 1+k), d.div(P0[1]+k*Q0[1], 1+k))
            D, Ee, F = divide(B, C, r), divide(C, A, s), divide(A, B, t)
            X = _meet(_line(A, D), _line(B, Ee), d); Y = _meet(_line(B, Ee), _line(C, F), d); Z = _meet(_line(C, F), _line(A, D), d)
            area = lambda P0, Q0, R0: (Q0[0]-P0[0])*(R0[1]-P0[1])-(R0[0]-P0[0])*(Q0[1]-P0[1])
            rr = Dom()
            ref = rr.div((r*s*t-1)**2, (r*s+r+1)*(s*t+s+1)*(t*r+t+1))
            return built(d.div(area(X, Y, Z), area(A, B, C)), d, ref, rr)
        out.append(cand(f'variant={variant}', {'variant': variant},
                        'Cevian and transversal constructions: coordinates of intersections collapse to a ratio identity.', build,
                        role='hidden_constant' if not variant.startswith('routh') else 'closed_form_equivalent'))
    return out


# ------------------------------------------------ 32. Cayley-Menger

def fam_cayley_menger():
    out = [lit('literal-heron', '2*(p*q+q*r+r*p)-p^2-q^2-r^2', '(2*p*q+2*q*r+2*r*p-p^2-q^2-r^2)',
               "Heron's squared-area polynomial in squared side lengths (identity control).", role='identity_control')]
    def sq(P, Q): return add((P[k]-Q[k])**2 for k in range(len(P)))
    def cm(points):
        n = len(points); M = [[E(0)]+[E(1)]*n]
        for i in range(n): M.append([E(1)]+[sq(points[i], points[j]) if i != j else E(0) for j in range(n)])
        return det(M)
    variants = (('triangle2d', 'full'), ('triangle2d', 'anchored'), ('triangle3d', 'full'), ('triangle3d', 'anchored'),
                ('tetrahedron', 'anchored'), ('tetrahedron', 'full'), ('planar4', 'anchored'), ('planar4', 'full'),
                ('collinear3', 'full'))
    for shape, frame in variants:
        def build(shape=shape, frame=frame):
            names = 'x1 y1 z1 x2 y2 z2 x3 y3 z3 x4 y4 z4'
            if shape in ('triangle2d', 'planar4'):
                k = 3 if shape == 'triangle2d' else 4
                pts = [(S(f'x{i}'), S(f'y{i}')) for i in range(1, k+1)]
            else:
                k = 3 if shape in ('triangle3d', 'collinear3') else 4
                pts = [(S(f'x{i}'), S(f'y{i}'), S(f'z{i}')) for i in range(1, k+1)]
            if shape == 'collinear3':
                t = S('t'); p, q = pts[0], pts[1]; pts[2] = tuple(p[j]+t*(q[j]-p[j]) for j in range(3))
            if frame == 'anchored': pts[0] = tuple(E(0) for _ in pts[0])
            inp = cm(pts)
            if shape == 'triangle2d':
                (a1, b1), (a2, b2), (a3, b3) = pts; S2 = (a2-a1)*(b3-b1)-(a3-a1)*(b2-b1); ref = -4*S2**2
            elif shape in ('triangle3d',):
                u = [pts[1][j]-pts[0][j] for j in range(3)]; v = [pts[2][j]-pts[0][j] for j in range(3)]
                ref = -4*add(c*c for c in _hline(u, v))
            elif shape == 'tetrahedron':
                ref = 8*det([[pts[i][j]-pts[0][j] for j in range(3)] for i in range(1, 4)])**2
            else: ref = E(0)
            return built(inp, Dom(), ref, Dom())
        out.append(cand(f'{shape},{frame}', {'shape': shape, 'frame': frame},
                        'A Cayley-Menger determinant in coordinates collapses to a squared volume or vanishes.', build,
                        role='hidden_zero' if shape in ('planar4', 'collinear3') else 'factored_quotient_form'))
    return out


# --------------------------------------------- 33. triangle centres

def fam_triangle_centers():
    out = [lit('literal-right', '(1/2)^2+(1/2)^2', '1/2', 'Circumradius squared of the unit right isosceles triangle (control).',
               role='identity_control')]
    def centers(A, B, C, d):
        def bis(P, Q): return (2*(Q[0]-P[0]), 2*(Q[1]-P[1]), Q[0]**2-P[0]**2+Q[1]**2-P[1]**2)
        O = _meet(bis(A, B), bis(A, C), d)
        alt = lambda P, Q, R: (R[0]-Q[0], R[1]-Q[1], (R[0]-Q[0])*P[0]+(R[1]-Q[1])*P[1])
        H = _meet(alt(A, B, C), alt(B, A, C), d)
        G = (d.div(A[0]+B[0]+C[0], 3), d.div(A[1]+B[1]+C[1], 3))
        return O, H, G
    for identity in ('circumradius', 'equidistant', 'euler_collinear', 'euler_ratio', 'nine_point'):
        for frame in ('anchored', 'full'):
            def build(identity=identity, frame=frame):
                d = Dom()
                if frame == 'anchored': A, B, C = (E(0), E(0)), (S('u'), E(0)), (S('v'), S('w'))
                else: A, B, C = (S('x1'), S('y1')), (S('x2'), S('y2')), (S('x3'), S('y3'))
                O, H, G = centers(A, B, C, d)
                sq = lambda P, Q: (P[0]-Q[0])**2+(P[1]-Q[1])**2
                if identity == 'circumradius':
                    area2 = (B[0]-A[0])*(C[1]-A[1])-(C[0]-A[0])*(B[1]-A[1]); r = Dom()
                    return built(sq(O, A), d, r.div(sq(A, B)*sq(A, C)*sq(B, C), 4*area2**2), r)
                if identity == 'equidistant': return built(sq(O, A)-sq(O, B), d, E(0), Dom())
                if identity == 'euler_collinear': return built(_collinear(O, H, G), d, E(0), Dom())
                if identity == 'euler_ratio': return built(H[0]-3*G[0]+2*O[0], d, E(0), Dom())
                N = (d.div(O[0]+H[0], 2), d.div(O[1]+H[1], 2)); M = (d.div(A[0]+B[0], 2), d.div(A[1]+B[1], 2))
                return built(4*sq(N, M)-sq(O, A), d, E(0), Dom())
            out.append(cand(f'{identity},{frame}', {'identity': identity, 'frame': frame},
                            'Triangle centres from Cramer solutions: distances and collinearities hide closed forms or zeros.', build,
                            role='closed_form_equivalent' if identity == 'circumradius' else 'hidden_zero'))
    for frame in ('anchored', 'full'):
        for pair in ((0, 1), (2, 3)):
            def build(frame=frame, pair=pair):
                P = [[S(f'{c}{k}') for c in 'xyz'] for k in range(1, 5)]
                if frame == 'anchored': P[0] = [E(0)]*3
                rows = [[2*(P[k][j]-P[0][j]) for j in range(3)] for k in range(1, 4)]
                rhs = [add(P[k][j]**2-P[0][j]**2 for j in range(3)) for k in range(1, 4)]
                d = Dom(); D = det(rows); O = []
                for col in range(3):
                    M = [[rhs[r] if j == col else rows[r][j] for j in range(3)] for r in range(3)]
                    O.append(d.div(det(M), D))
                sq = lambda Q: add((O[j]-Q[j])**2 for j in range(3))
                return built(sq(P[pair[0]])-sq(P[pair[1]]), d, E(0), Dom())
            out.append(cand(f'circumsphere,{frame},pair={pair}', {'identity': 'circumsphere_equidistant', 'frame': frame, 'pair': pair},
                            'A tetrahedron circumcentre from Cramer quotients is equidistant from all vertices.', build, role='hidden_zero'))
    return out


# ------------------------------------------- 34. half-angle addition

def fam_half_angle_addition():
    out = [lit('literal-2', '(1-a^2)/(1+a^2)*(1-b^2)/(1+b^2)-2*a/(1+a^2)*2*b/(1+b^2)', '((1-a^2)*(1-b^2)-4*a*b)/((1+a^2)*(1+b^2))',
               'Cosine of a sum in tangent half-angle coordinates: one common denominator.', role='common_denominator_form')]
    for n in range(2, 9):
        for which in ('cos', 'sin'):
            def build(n=n, which=which):
                ts = V(' '.join(f't{k}' for k in range(1, n+1))); d = Dom()
                c = [d.div(1-t*t, 1+t*t) for t in ts]; s = [d.div(2*t, 1+t*t) for t in ts]
                C, Sn = c[0], s[0]
                for k in range(1, n): C, Sn = C*c[k]-Sn*s[k], Sn*c[k]+C*s[k]
                re, im = 1-ts[0]**2, 2*ts[0]
                for t in ts[1:]: re, im = re*(1-t*t)-im*2*t, re*2*t+im*(1-t*t)
                r = Dom(); den = mul(1+t*t for t in ts)
                return built(C if which == 'cos' else Sn, d, r.div(re if which == 'cos' else im, den), r)
            out.append(cand(f'{which},angles={n}', {'angles': n, 'function': which},
                            'Repeated angle addition multiplies denominators; complex multiplication factors them out once.', build,
                            role='common_denominator_form'))
    for k in range(2, 7):
        def build(k=k):
            t = S('t'); d = Dom(); c, s = d.div(1-t*t, 1+t*t), d.div(2*t, 1+t*t); C, Sn = c, s
            for _ in range(k-1): C, Sn = C*c-Sn*s, Sn*c+C*s
            m = 2*k; r = Dom()
            num = add((-1)**(j//2)*math.comb(m, j)*t**j for j in range(0, m+1, 2))
            return built(C, d, r.div(num, (1+t*t)**k), r)
        out.append(cand(f'multiple_cos,k={k}', {'multiple': k},
                        'Multiple-angle cosine in one half-angle variable: a binomial numerator over one power.', build,
                        role='common_denominator_form'))
    return out


# ------------------------------------------------ 35. stereographic

def _inverse_stereo(params, d):
    n2 = add(p*p for p in params); den = n2+1
    return [d.div(2*p, den) for p in params]+[d.div(n2-1, den)]


def fam_stereographic():
    out = [lit('literal-norm', '(2*u/(u^2+v^2+1))^2+(2*v/(u^2+v^2+1))^2+((u^2+v^2-1)/(u^2+v^2+1))^2', '1',
               'The inverse stereographic image lies on the unit sphere.', role='hidden_constant')]
    for dim in (2, 3, 4, 5):
        for identity in ('norm', 'pole_change', 'chordal', 'dot'):
            def build(dim=dim, identity=identity):
                p = V('u1 u2 u3 u4 u5')[:dim]; q = V('r1 r2 r3 r4 r5')[:dim]; d = Dom(); P = _inverse_stereo(p, d)
                n2 = add(x*x for x in p)
                if identity == 'norm': return built(add(x*x for x in P), d, E(1), Dom())
                if identity == 'pole_change':
                    r = Dom(); return built(d.div(P[0], 1+P[-1]), d, r.div(p[0], n2), r)
                Q = _inverse_stereo(q, d); m2 = add(x*x for x in q); r = Dom()
                chord = r.div(4*add((p[k]-q[k])**2 for k in range(dim)), (1+n2)*(1+m2))
                if identity == 'chordal': return built(add((P[k]-Q[k])**2 for k in range(dim+1)), d, chord, r)
                return built(add(P[k]*Q[k] for k in range(dim+1)), d, 1-chord/2, r)
            out.append(cand(f'sphere_dim={dim},{identity}', {'sphere_dimension': dim, 'identity': identity},
                            'Rational sphere parametrization: denominators (1+|p|^2) cancel or factor out.', build,
                            role='hidden_constant' if identity == 'norm' else 'closed_form_equivalent'))
    for repeat in (2, 3):
        def build(repeat=repeat):
            u, v = V('u v'); d = Dom(); a, b = u, v
            for _ in range(repeat):
                P = _inverse_stereo([a, b], d); a, b = d.div(P[0], 1+P[2]), d.div(P[1], 1+P[2])
            r = Dom()
            if repeat % 2 == 0: return built(a, d, u, r)
            return built(a, d, r.div(u, u*u+v*v), r)
        out.append(cand(f'repeated_pole_change={repeat}', {'repeats': repeat},
                        'Composing pole changes: an inversion applied repeatedly returns the coordinates.', build))
    return out


# ------------------------------------------- 36. composition algebras

def _cd_conj(x):
    return [x[0]]+[-c for c in x[1:]]


def _cd_mul(x, y):
    n = len(x)
    if n == 1: return [x[0]*y[0]]
    h = n//2; a, b, c, d = x[:h], x[h:], y[:h], y[h:]
    first = [p-q for p, q in zip(_cd_mul(a, c), _cd_mul(_cd_conj(d), b))]
    second = [p+q for p, q in zip(_cd_mul(d, a), _cd_mul(b, _cd_conj(c)))]
    return first+second


def fam_composition_algebras():
    out = [lit('literal-2', '(a1*b1-a2*b2)^2+(a1*b2+a2*b1)^2', '(a1^2+a2^2)*(b1^2+b2^2)',
               'Brahmagupta-Fibonacci: a sum of two squares of bilinear forms is a product of norms.')]
    for dim in (2, 4, 8):
        for factors in (2, 3):
            if dim == 8 and factors == 3: continue
            for direction in ('squares_to_product', 'product_to_squares'):
                if direction == 'product_to_squares' and factors == 3: continue
                def build(dim=dim, factors=factors, direction=direction):
                    xs = [V(' '.join(f'{c}{k}' for k in range(1, dim+1))) for c in 'abc'[:factors]]
                    prod = xs[0]
                    for y in xs[1:]: prod = _cd_mul(prod, y)
                    squares = add(c*c for c in prod); norms = mul(add(c*c for c in x) for x in xs)
                    if direction == 'squares_to_product': return built(squares, Dom(), norms, Dom())
                    return built(norms, Dom(), squares, Dom())
                out.append(cand(f'dim={dim},factors={factors},{direction}', {'dimension': dim, 'factors': factors, 'direction': direction},
                                'Norm multiplicativity in a Cayley-Dickson algebra; the product of norms is shorter.', build,
                                role='closed_form_equivalent' if direction == 'squares_to_product' else 'expanded_required_form_larger'))
    if True:
        def build():
            a1, a2, b1, b2, n = V('a1 a2 b1 b2 n')
            return built((a1*b1-n*a2*b2)**2+n*(a1*b2+a2*b1)**2, Dom(), (a1*a1+n*a2*a2)*(b1*b1+n*b2*b2), Dom())
        out.append(cand('weighted_binary_form', {'form': 'a^2+n*b^2'},
                        'Composition of the binary form a^2+n b^2 with a symbolic n.', build))
    return out


def fam_lagrange_binet():
    out = [lit('literal-2', '(a1*b2-a2*b1)^2', '(a1^2+a2^2)*(b1^2+b2^2)-(a1*b1+a2*b2)^2',
               'Lagrange identity in two dimensions (direction toward Gram form).', role='gram_form')]
    for n in range(2, 12):
        for direction in ('minors_to_gram', 'gram_to_minors'):
            def build(n=n, direction=direction):
                a = V(' '.join(f'a{k}' for k in range(1, n+1))); b = V(' '.join(f'b{k}' for k in range(1, n+1)))
                minors = add((a[i]*b[j]-a[j]*b[i])**2 for i in range(n) for j in range(i+1, n))
                gram = add(x*x for x in a)*add(y*y for y in b)-add(x*y for x, y in zip(a, b))**2
                return built(minors, Dom(), gram, Dom()) if direction == 'minors_to_gram' else built(gram, Dom(), minors, Dom())
            out.append(cand(f'lagrange,n={n},{direction}', {'n': n, 'identity': 'lagrange', 'direction': direction},
                            'Sum of squared 2x2 minors versus a Gram determinant.', build,
                            role='gram_form' if direction == 'minors_to_gram' else 'expanded_required_form_larger'))
    for n in range(2, 9):
        def build(n=n):
            a, b, c, d_ = (V(' '.join(f'{s}{k}' for k in range(1, n+1))) for s in 'abcd')
            dot = lambda x, y: add(p*q for p, q in zip(x, y))
            inp = add((a[i]*b[j]-a[j]*b[i])*(c[i]*d_[j]-c[j]*d_[i]) for i in range(n) for j in range(i+1, n))
            return built(inp, Dom(), dot(a, c)*dot(b, d_)-dot(a, d_)*dot(b, c), Dom())
        out.append(cand(f'binet_cauchy,n={n}', {'n': n, 'identity': 'binet_cauchy'},
                        'Binet-Cauchy for 2xn by nx2 products: minors pair up into a 2x2 determinant of dot products.', build,
                        role='gram_form'))
    return out


# ------------------------------------------------ 38. implicit curves

CURVES = {
    'folium': 'x^3+y^3-3*a*x*y',
    'ellipse_param': 'p*x^2+q*y^2-1',
    'lemniscate': '(x^2+y^2)^2-a*(x^2-y^2)',
    'weierstrass': 'y^2-x^3-a*x-b',
    'trifolium_like': 'x^4+y^4-a*x^2*y-b*x*y^2',
    'conic_general': 'a*x^2+b*x*y+c*y^2+x+y-1',
}


def fam_implicit_derivatives():
    out = [lit('literal-circle', '-(1+(-x/y)^2)/y', '-(x^2+y^2)/y^3',
               'Second derivative on the circle x^2+y^2=1, before using the curve equation.', role='common_denominator_form')]
    for name, text in CURVES.items():
        for order in (2, 3):
            def build(text=text, order=order):
                F, _ = parse_written(text); x, y = V('x y'); diff = kernel.differentiate
                Fx, Fy = diff(F, x), diff(F, y); Fxx, Fxy, Fyy = diff(Fx, x), diff(Fx, y), diff(Fy, y)
                d = Dom(); yp = -d.div(Fx, Fy)
                inp = -d.div((Fxx+Fxy*yp)*Fy-Fx*(Fxy+Fyy*yp), Fy**2)
                ops = ['partial_derivatives_of_curve', 'chain_rule_with_substituted_slope']
                if order == 2:
                    r = Dom(); return built(inp, d, -r.div(Fxx*Fy**2-2*Fxy*Fx*Fy+Fyy*Fx**2, Fy**3), r, operations=ops)
                inp = diff(inp, x)+diff(inp, y)*yp
                return kernel_reference(inp, d, operations=ops+['total_derivative_along_curve'])
            out.append(cand(f'{name},order={order}', {'curve': name, 'order': order},
                            'Implicit differentiation with the slope substituted: nested quotients over powers of F_y.', build,
                            role='common_denominator_form'))
    return out


def fam_schwarzian():
    out = [lit('literal-cubic', '6/(3*x^2+p)-3/2*(6*x/(3*x^2+p))^2', '(6*p-36*x^2)/(3*x^2+p)^2',
               'Schwarzian derivative of x^3+p*x written from its definition.', role='common_denominator_form')]
    fs = {'cubic': 'x^3+p*x', 'quartic': 'x^4+p*x^2', 'rational': '(x^2+p)/(x+q)', 'rational_cubic': '(x^3+p)/(x^2+q)'}
    def schwarz(f, x, d):
        f1 = kernel.differentiate(f, x); f2 = kernel.differentiate(f1, x); f3 = kernel.differentiate(f2, x)
        return d.div(f3, f1)-R(3, 2)*d.div(f2, f1)**2
    for name, text in fs.items():
        for form in ('outer_mobius', 'inner_mobius'):
            def build(text=text, form=form):
                x, a, b, c, dd = V('x a b c d'); f, fdom = parse_written(text); d = Dom(); d.guards.update(fdom.guards)
                M = lambda z: d.div(a*z+b, c*z+dd)
                if form == 'outer_mobius':
                    r = Dom(); r.guards.update(fdom.guards)
                    return built(schwarz(M(f), x, d), d, schwarz(f, x, r), r, operations=['differentiate_composed_three_times'])
                composed = kernel.ws.substitute(f, {x: M(x)})
                r = Dom(); r.guards.update(fdom.guards); Sf = schwarz(f, x, r)
                Mp = r.div(a*dd-b*c, (c*x+dd)**2)
                ref = kernel.ws.substitute(Sf, {x: r.div(a*x+b, c*x+dd)})*Mp**2
                return built(schwarz(composed, x, d), d, ref, r, operations=['differentiate_composed_three_times'])
            out.append(cand(f'{name},{form}', {'function': name, 'composition': form},
                            'Schwarzian derivative: Mobius invariance hides behind third derivatives of a composition.', build))
    return out


def fam_poisson():
    out = [lit('literal-1', 'q*1-0*p-q*(1*1-0*0)-p*(1*0-0*1)', '0', 'Leibniz rule for {q, q*p} written out term by term.', role='hidden_zero')]
    triples = {
        'canonical_a': ('q^2*p/(1+p)', '(q+p^2)/q', 'q*p+1/(q-p)'),
        'canonical_b': ('q/(p^2+1)', 'p^3-q*p', '(q^2+p)/(q+1)'),
        'canonical_c': ('(q^3-p)/(p^2+q)', 'q*p^2/(q-1)', '(q+p)^2/(q*p+2)'),
    }
    def pb(f, g, q, p): diff = kernel.differentiate; return diff(f, q)*diff(g, p)-diff(f, p)*diff(g, q)
    for name, texts in triples.items():
        for identity in ('jacobi', 'leibniz'):
            def build(texts=texts, identity=identity):
                q, p = V('q p'); d = Dom(); fs = []
                for t in texts:
                    expr, dom = parse_written(t); d.guards.update(dom.guards); fs.append(expr)
                f, g, h = fs
                if identity == 'jacobi': inp = pb(f, pb(g, h, q, p), q, p)+pb(g, pb(h, f, q, p), q, p)+pb(h, pb(f, g, q, p), q, p)
                else: inp = pb(f, g*h, q, p)-g*pb(f, h, q, p)-h*pb(f, g, q, p)
                return built(inp, d, E(0), Dom(), operations=['canonical_poisson_brackets'])
            out.append(cand(f'{name},{identity}', {'functions': name, 'identity': identity},
                            'Poisson-bracket identities on rational functions: many derivative terms cancel to zero.', build, role='hidden_zero'))
    for identity in ('jacobi', 'leibniz'):
        def build(identity=identity):
            q1, p1, q2, p2 = V('q1 p1 q2 p2'); d = Dom(); fs = []
            for t in ('q1*p2/(1+q2)', '(p1+q2^2)/q1', 'q1*q2+p1*p2/(p1+1)'):
                expr, dom = parse_written(t); d.guards.update(dom.guards); fs.append(expr)
            diff = kernel.differentiate
            br = lambda f, g: add(diff(f, q)*diff(g, p)-diff(f, p)*diff(g, q) for q, p in ((q1, p1), (q2, p2)))
            f, g, h = fs
            inp = br(f, br(g, h))+br(g, br(h, f))+br(h, br(f, g)) if identity == 'jacobi' else br(f, g*h)-g*br(f, h)-h*br(f, g)
            return built(inp, d, E(0), Dom(), operations=['canonical_poisson_brackets_two_degrees'])
        out.append(cand(f'two_dof,{identity}', {'functions': 'two_dof', 'identity': identity},
                        'Canonical brackets with two degrees of freedom: Jacobi and Leibniz identities vanish.', build, role='hidden_zero'))
    so3 = ('x*y/(z+1)', '(x^2-y)/(y+2)', 'x+z^2')
    for identity in ('jacobi', 'casimir', 'leibniz'):
        def build(identity=identity):
            x, y, z = V('x y z'); d = Dom(); fs = []
            for t in so3:
                expr, dom = parse_written(t); d.guards.update(dom.guards); fs.append(expr)
            diff = kernel.differentiate
            def br(f, g):
                gf = [diff(f, v) for v in (x, y, z)]; gg = [diff(g, v) for v in (x, y, z)]
                return x*(gf[1]*gg[2]-gf[2]*gg[1])+y*(gf[2]*gg[0]-gf[0]*gg[2])+z*(gf[0]*gg[1]-gf[1]*gg[0])
            f, g, h = fs
            if identity == 'jacobi': inp = br(f, br(g, h))+br(g, br(h, f))+br(h, br(f, g))
            elif identity == 'casimir': inp = br(x*x+y*y+z*z, f*g)
            else: inp = br(f, g*h)-g*br(f, h)-h*br(f, g)
            return built(inp, d, E(0), Dom(), operations=['lie_poisson_so3_brackets'])
        out.append(cand(f'so3,{identity}', {'functions': 'so3', 'identity': identity},
                        'Lie-Poisson brackets on so(3)*: Jacobi, Casimir and Leibniz identities vanish identically.', build, role='hidden_zero'))
    return out


def fam_logderiv_riccati():
    out = [lit('literal-2', '-1/(x-a)^2-1/(x-b)^2+(1/(x-a)+1/(x-b))^2', '2/((x-a)*(x-b))',
               'Riccati combination y\'+y^2 for the logarithmic derivative of (x-a)(x-b).')]
    patterns = ((1, 1), (1, 1, 1), (2, 1), (2, 1, 1), (3, 1), (1, 1, 1, 1), (2, 2), (3, 2, 1), (1, 1, 1, 1, 1), (2, 2, 1, 1), (3, 3, 2))
    for pattern in patterns:
        for numeric in (False, True):
            if numeric and len(pattern) < 3: continue
            def build(pattern=pattern, numeric=numeric):
                x = S('x'); roots = [E(k) for k in range(len(pattern))] if numeric else V('a b c d f')[:len(pattern)]
                P = kernel.ws.expand(mul((x-r)**m for r, m in zip(roots, pattern)))
                d = Dom(); y = d.div(kernel.differentiate(P, x), P)
                inp = kernel.differentiate(y, x)+y*y
                r = Dom(); return built(inp, d, r.div(kernel.differentiate(P, x, 2), P), r,
                                        operations=['expand_polynomial', 'differentiate_log_derivative'])
            out.append(cand(f'multiplicities={pattern}' + (',numeric' if numeric else ''), {'multiplicities': pattern, 'numeric_roots': numeric},
                            "Riccati form of a logarithmic derivative: (P'/P)'+(P'/P)^2 = P''/P after squared denominators cancel.", build))
    return out


def fam_yablonskii_vorobev():
    out = [lit('literal-2', '(z*z^2-4*(z*0-1))/1', 'z^3+4', 'Yablonskii-Vorob\'ev step from Q1=z to Q2.', role='polynomial_endpoint')]
    z = S('z'); Q = [E(1), z]
    for _ in range(11): Q.append(kernel.canonical_rational((z*Q[-1]**2-4*(Q[-1]*kernel.differentiate(Q[-1], z, 2)-kernel.differentiate(Q[-1], z)**2))/Q[-2]))
    for n in range(1, 11):
        for form in ('product', 'expanded'):
            if form == 'expanded' and n < 2: continue
            def build(n=n, form=form):
                Qn, Qm = Q[n], Q[n-1]; d = Dom(); diff = kernel.differentiate
                head = z*Qn**2 if form == 'product' else kernel.ws.expand(z*Qn**2)
                inp = d.div(head-4*(Qn*diff(Qn, z, 2)-diff(Qn, z)**2), Qm)
                return built(inp, d, Q[n+1], Dom(), reference_method='kernel_polynomial_division_recurrence',
                             operations=['recurrence_polynomials_precomputed'])
            out.append(cand(f'n={n},{form}', {'step': n, 'form': form},
                            'A Toda-type recurrence for rational Painleve II solutions: the division is exact.', build,
                            role='polynomial_endpoint'))
    return out


def fam_jacobi_kinetic():
    out = [lit('literal-2', '(m1*v1+m2*v2)^2/(2*(m1+m2))+m1*m2/(2*(m1+m2))*(v2-v1)^2', '(m1*v1^2+m2*v2^2)/2',
               'Two-body kinetic energy split into centre-of-mass and relative parts.')]
    for n in range(2, 9):
        for dims in (1, 2, 3):
            if dims >= 2 and n > 5: continue
            def build(n=n, dims=dims):
                m = V(' '.join(f'm{k}' for k in range(1, n+1)))
                vel = [V(' '.join(f'{c}{k}' for k in range(1, n+1))) for c in 'vwz'[:dims]]
                d = Dom(); total = E(0); M = [add(m[:k+1]) for k in range(n)]
                for comp in vel:
                    P = add(m[i]*comp[i] for i in range(n)); total += d.div(P**2, 2*M[-1])
                    for k in range(1, n):
                        com = d.div(add(m[i]*comp[i] for i in range(k)), M[k-1])
                        mu = d.div(M[k-1]*m[k], M[k-1]+m[k])
                        total += R(1, 2)*mu*(comp[k]-com)**2
                ref = R(1, 2)*add(m[i]*comp[i]**2 for comp in vel for i in range(n))
                return built(total, d, ref, Dom())
            out.append(cand(f'bodies={n},dims={dims}', {'bodies': n, 'dimensions': dims},
                            'Kinetic energy in Jacobi coordinates: reduced masses and centre-of-mass quotients cancel.', build))
    return out


def fam_thermodynamics():
    out = [lit('literal-inversion', 't*r/(v-b)+v*(-r*t/(v-b)^2+2*a/v^3)', '-r*t*b/(v-b)^2+2*a/v^2',
               'van der Waals inversion-curve combination T*P_T+V*P_V.')]
    eos = {'van_der_waals': 'r*t/(v-b)-a/v^2', 'berthelot': 'r*t/(v-b)-a/(t*v^2)', 'clausius': 'r*t/(v-b)-a/(t*(v+c)^2)'}
    for name, text in eos.items():
        for identity in ('triple_product', 'heat_capacity_difference', 'inversion'):
            def build(text=text, identity=identity, name=name):
                P, dom = parse_written(text); t, v = V('t v'); diff = kernel.differentiate
                Pt, Pv = diff(P, t), diff(P, v); d = Dom(); d.guards.update(dom.guards)
                if identity == 'triple_product':
                    return built(Pt*(-d.div(Pv, Pt))*d.inv(Pv), d, E(-1), Dom(), operations=['partial_derivatives'])
                if identity == 'inversion': return kernel_reference(t*Pt+v*Pv, d, operations=['partial_derivatives'])
                return kernel_reference(-t*d.div(Pt**2, Pv), d, operations=['partial_derivatives'])
            out.append(cand(f'{name},{identity}', {'equation_of_state': name, 'identity': identity},
                            'Thermodynamic derivative identities from an equation of state; quotients of partials cancel.', build,
                            role='hidden_constant' if identity == 'triple_product' else 'common_denominator_form'))
    def build():
        a, b, r, x, y = V('a b r x y'); d = Dom()
        Vc, Tc, Pc = 3*b, d.div(8*a, 27*r*b), d.div(a, 27*b*b)
        P = d.div(r*(y*Tc), x*Vc-b)-d.div(a, (x*Vc)**2)
        rr = Dom(); return built(d.div(P, Pc), d, rr.div(8*y, 3*x-1)-rr.div(3, x*x), rr)
    out.append(cand('van_der_waals,reduced_form', {'equation_of_state': 'van_der_waals', 'identity': 'corresponding_states'},
                    'Substituting critical constants: a, b and R cancel from the reduced van der Waals equation.', build))
    return out


def fam_ising():
    out = [lit('literal-3', 'a*b*c+a/(b*c)+b/(a*c)+c/(a*b)', '((a+1/a)*(b+1/b)*(c+1/c)+(a-1/a)*(b-1/b)*(c-1/c))/2',
               'Periodic three-spin Ising sum (half of it) as a transfer-matrix trace.')]
    for N in range(3, 10):
        for boundary in ('periodic', 'open', 'field'):
            if boundary == 'field' and N > 8: continue
            def build(N=N, boundary=boundary):
                d = Dom()
                if boundary == 'field':
                    w, h = V('w h'); total = E(0)
                    for spins in itertools.product((1, -1), repeat=N):
                        total += mul(d.pw(w, spins[k]*spins[(k+1) % N]) for k in range(N))*mul(d.pw(h, s) for s in spins)
                    r = Dom(); t = w*h+r.div(w, h); D = w*w-r.pw(w, -2)
                    ref = add(R(N, N-k)*math.comb(N-k, k)*(-1)**k*t**(N-2*k)*D**k for k in range(N//2+1))
                    return built(total, d, ref, r)
                bonds = N if boundary == 'periodic' else N-1
                ws_ = V(' '.join(f'w{k}' for k in range(1, bonds+1))); total = E(0)
                for spins in itertools.product((1, -1), repeat=N):
                    total += mul(d.pw(ws_[k], spins[k]*spins[(k+1) % N]) for k in range(bonds))
                r = Dom()
                plus = mul(w+r.inv(w) for w in ws_)
                ref = plus+mul(w-r.inv(w) for w in ws_) if boundary == 'periodic' else 2*plus
                return built(total, d, ref, r)
            out.append(cand(f'N={N},{boundary}', {'spins': N, 'boundary': boundary},
                            'A brute-force configuration sum equals a transfer-matrix trace in product or power-sum form.', build))
    return out


def fam_eikonal():
    out = [lit('literal-2', '1/(a*(a+b))+1/(b*(a+b))', '1/(a*b)', 'Two-particle eikonal identity.')]
    letters = V('a b c d f g h k')
    for n in range(2, 6):
        def build(n=n):
            w = letters[:n]; d = Dom(); terms = []
            for perm in itertools.permutations(range(n)):
                terms.append(mul(d.inv(add(w[perm[j]] for j in range(k+1))) for k in range(n)))
            r = Dom(); return built(add(terms), d, mul(r.inv(x) for x in w), r)
        out.append(cand(f'symmetric,n={n}', {'n': n, 'kind': 'full_symmetrization'},
                        'Eikonal identity: a sum over orderings of nested pole products factorizes.', build))
    for p, q in ((1, 2), (2, 2), (1, 3), (2, 3), (3, 3), (1, 4), (2, 4)):
        def build(p=p, q=q):
            A, B = letters[:p], letters[4:4+q]; d = Dom()
            def word_value(word, dom): return mul(dom.inv(add(word[:k+1])) for k in range(len(word)))
            terms = []
            for positions in itertools.combinations(range(p+q), p):
                ia, ib, word = iter(A), iter(B), []
                for k in range(p+q): word.append(next(ia) if k in positions else next(ib))
                terms.append(word_value(word, d))
            r = Dom(); return built(add(terms), d, word_value(A, r)*word_value(B, r), r)
        out.append(cand(f'shuffle,{p}x{q}', {'kind': 'shuffle', 'sizes': [p, q]},
                        'Shuffle product of iterated Laplace integrals: the shuffle sum factorizes into two words.', build))
    return out


def fam_parke_taylor():
    out = [lit('literal-4', '1/((z1-z2)*(z2-z4)*(z4-z3)*(z3-z1))+1/((z1-z4)*(z4-z2)*(z2-z3)*(z3-z1))+1/((z1-z2)*(z2-z3)*(z3-z4)*(z4-z1))',
               '0', 'U(1) decoupling for four Parke-Taylor factors.', role='hidden_zero')]
    def pt(order, d): return mul(d.inv(order[k]-order[(k+1) % len(order)]) for k in range(len(order)))
    for n in range(4, 11):
        def build(n=n):
            z = V(' '.join(f'z{k}' for k in range(1, n+1))); d = Dom(); terms = []
            base = z[:n-1]
            for i in range(1, n): terms.append(pt(base[:i]+[z[n-1]]+base[i:], d))
            return built(add(terms), d, E(0), Dom())
        out.append(cand(f'u1_decoupling,n={n}', {'n': n, 'relation': 'u1_decoupling'},
                        'Photon decoupling: cyclic insertions of one leg into Parke-Taylor factors sum to zero.', build, role='hidden_zero'))
    for n, alpha in ((5, 1), (5, 2), (6, 1), (6, 2), (6, 3), (7, 2), (7, 3), (8, 3), (8, 4), (7, 4)):
        def build(n=n, alpha=alpha):
            z = V(' '.join(f'z{k}' for k in range(1, n+1))); d = Dom()
            first, last = z[0], z[n-1]; inner = z[1:n-1]; A, B = inner[:alpha], inner[alpha:]
            lhs = pt([first]+A+[last]+B, d); Bt = B[::-1]; terms = []
            for positions in itertools.combinations(range(len(A)+len(Bt)), len(A)):
                ia, ib, word = iter(A), iter(Bt), []
                for k in range(len(A)+len(Bt)): word.append(next(ia) if k in positions else next(ib))
                terms.append(pt([first]+word+[last], d))
            return built(lhs-(-1)**len(B)*add(terms), d, E(0), Dom())
        out.append(cand(f'kleiss_kuijf,n={n},alpha={alpha}', {'n': n, 'relation': 'kleiss_kuijf', 'alpha': alpha},
                        'Kleiss-Kuijf relation among Parke-Taylor factors: a shuffle sum reproduces one ordering.', build, role='hidden_zero'))
    return out


def _dickson(n, x, a):
    return add(R(n, n-k)*math.comb(n-k, k)*(-a)**k*x**(n-2*k) for k in range(n//2+1)) if n else E(2)


def fam_polynomial_composition():
    out = [lit('literal-t2t2', '2*(2*x^2-1)^2-1', '8*x^4-8*x^2+1', 'Composition T2(T2(x)) = T4(x).', role='expanded_required_form_larger')]
    for m, n in ((2, 3), (3, 2), (3, 3), (2, 4), (4, 2), (3, 4), (4, 3), (5, 2), (2, 5), (5, 3), (5, 5), (6, 4), (4, 6), (7, 3)):
        for kind in ('chebyshev', 'dickson'):
            def build(m=m, n=n, kind=kind):
                x, a = V('x a'); y = S('y')
                if kind == 'chebyshev':
                    inner = kernel.ws.expand(_dickson(n, 2*x, 1)/2); outer = kernel.ws.expand(_dickson(m, 2*y, 1)/2)
                    ref = kernel.ws.expand(_dickson(m*n, 2*x, 1)/2)
                    return built(kernel.ws.substitute(outer, {y: inner}), Dom(), ref, Dom(), reference_method='explicit_chebyshev_coefficients')
                inner = kernel.ws.expand(_dickson(n, x, a)); outer = _dickson(m, y, a**n)
                return built(kernel.ws.substitute(outer, {y: inner}), Dom(), kernel.ws.expand(_dickson(m*n, x, a)), Dom(),
                             reference_method='explicit_dickson_coefficients')
            out.append(cand(f'{kind},m={m},n={n}', {'kind': kind, 'outer': m, 'inner': n},
                            'Composition of permutable polynomials: a substituted polynomial versus the expanded composite.', build,
                            role='expanded_required_form_larger'))
    return out


def fam_integer_pole_fractions():
    out = [lit('literal-3', 'x/((x-1)*(x-2)*(x-3))', '1/(2*(x-1))-2/(x-2)+3/(2*(x-3))',
               'Partial fractions with integer poles introduce rational residues.', role='partial_fraction_form')]
    for n in range(2, 13):
        for direction in ('to_partial', 'to_quotient'):
            m = (n-1)//2
            def build(n=n, direction=direction, m=m):
                x = S('x'); d = Dom(); r = Dom()
                compact = lambda dom: dom.div(x**m, mul(x-k for k in range(1, n+1)))
                partial = lambda dom: add(R(k**m, math.prod(k-j for j in range(1, n+1) if j != k))*dom.inv(x-k) for k in range(1, n+1))
                if direction == 'to_partial': return built(compact(d), d, partial(r), r)
                return built(partial(d), d, compact(r), r)
            out.append(cand(f'poles={n},{direction}', {'poles': n, 'numerator_degree': m, 'direction': direction},
                            'Numeric-pole partial fractions: compact quotient versus residues with growing rational content.', build,
                            role='partial_fraction_form' if direction == 'to_partial' else 'closed_form_equivalent'))
    for n in (3, 4, 5, 6):
        def build(n=n):
            x, s = V('x s'); d = Dom(); r = Dom()
            inp = add(R(1, math.prod(k-j for j in range(1, n+1) if j != k))*d.inv(x-k*s) for k in range(1, n+1))
            return built(inp, d, r.div(s**(n-1), mul(x-k*s for k in range(1, n+1))), r)
        out.append(cand(f'scaled_poles={n}', {'poles': n, 'scale': 's'},
                        'Residue sum at poles k*s reassembles into one quotient with a power of s.', build))
    return out


def fam_rational_bezier():
    out = [lit('literal-1', '((1-t)*w0*p0+t*w1*p1)/((1-t)*w0+t*w1)', '((1-t)*w0*p0+t*w1*p1)/((1-t)*w0+t*w1)',
               'Degree-one rational Bezier point (identity control).', role='identity_control')]
    for n in range(2, 10):
        for weights in ('symbolic', 'integer'):
            def build(n=n, weights=weights):
                t = S('t'); p = V(' '.join(f'p{k}' for k in range(n+1)))
                w = V(' '.join(f'w{k}' for k in range(n+1))) if weights == 'symbolic' else [E(k+1) for k in range(n+1)]
                d = Dom(); W = list(w); P = list(p)
                for _ in range(n):
                    new_w = [(1-t)*W[i]+t*W[i+1] for i in range(len(W)-1)]
                    P = [d.div((1-t)*W[i]*P[i]+t*W[i+1]*P[i+1], new_w[i]) for i in range(len(new_w))]
                    W = new_w
                r = Dom(); B = [math.comb(n, i)*t**i*(1-t)**(n-i) for i in range(n+1)]
                return built(P[0], d, r.div(add(B[i]*w[i]*p[i] for i in range(n+1)), add(B[i]*w[i] for i in range(n+1))), r)
            out.append(cand(f'degree={n},weights={weights}', {'degree': n, 'weights': weights},
                            'Projected rational de Casteljau nests quotients; the Bernstein form has one denominator.', build))
    return out


def fam_degree_elevation():
    out = [lit('literal-1', '(1-t)^2*p0+2*t*(1-t)*(p0+p1)/2+t^2*p1', '(1-t)*p0+t*p1',
               'Degree elevation of a line segment to a quadratic Bezier curve.')]
    for n in range(1, 8):
        for times in (1, 2, 3, 4):
            def build(n=n, times=times):
                t = S('t'); p = V(' '.join(f'p{k}' for k in range(n+1))); Q = list(p); deg = n
                for _ in range(times):
                    Q = [Q[0]]+[R(i, deg+1)*Q[i-1]+R(deg+1-i, deg+1)*Q[i] for i in range(1, deg+1)]+[Q[-1]]; deg += 1
                bern = lambda m, P: add(math.comb(m, i)*t**i*(1-t)**(m-i)*P[i] for i in range(m+1))
                return built(bern(deg, Q), Dom(), bern(n, p), Dom())
            out.append(cand(f'degree={n},elevations={times}', {'degree': n, 'elevations': times},
                            'Repeated degree elevation adds Bernstein terms whose sum is the original curve.', build))
    return out


def fam_enzyme_kinetics():
    out = [lit('literal-mm', 'k2*(e0-e0/(1+k1*s/(m1+k2)))', 'k2*e0*k1*s/(k1*s+m1+k2)',
               'Briggs-Haldane steady state: free enzyme by conservation, complex by difference.')]
    def build_factory(mech):
        def build():
            s, i, p, e0, k1, m1, k2, ki, kj, km, kp, vf, vr = V('s i p e0 k1 m1 k2 ki kj km kp vf vr'); d = Dom(); r = Dom()
            if mech == 'competitive':
                free = d.div(e0, 1+d.div(s, km)+d.div(i, ki)); inp = k2*free*d.div(s, km)
                return built(inp, d, r.div(k2*e0*s, km*(1+r.div(i, ki))+s), r)
            if mech == 'uncompetitive':
                free = d.div(e0, 1+d.div(s, km)*(1+d.div(i, ki))); inp = k2*free*d.div(s, km)
                return built(inp, d, r.div(k2*e0*s, km+s*(1+r.div(i, ki))), r)
            if mech == 'mixed':
                free = d.div(e0, 1+d.div(i, ki)+d.div(s, km)*(1+d.div(i, kj))); inp = k2*free*d.div(s, km)
                return built(inp, d, r.div(k2*e0*s, km*(1+r.div(i, ki))+s*(1+r.div(i, kj))), r)
            if mech == 'reversible':
                free = d.div(e0, 1+d.div(s, km)+d.div(p, kp)); inp = free*(vf*d.div(s, km)-vr*d.div(p, kp))
                return built(inp, d, r.div(e0*(vf*kp*s-vr*km*p), km*kp+kp*s+km*p), r)
            if mech == 'substrate_inhibition':
                free = d.div(e0, 1+d.div(s, km)+d.div(s*s, km*ki)); inp = k2*free*d.div(s, km)
                return built(inp, d, r.div(k2*e0*s, km+s+r.div(s*s, ki)), r)
            if mech == 'two_step':
                c1 = d.div(k1*s*e0, k1*s+m1+k2*(1+d.div(k1*s, kp))); inp = k2*c1
                return built(inp, d, r.div(k2*k1*s*e0*kp, kp*(k1*s+m1+k2)+k2*k1*s), r)
            if mech == 'lineweaver_burk':
                inp = d.inv(d.div(km, k2*e0)*d.inv(s)+d.inv(k2*e0))
                return built(inp, d, r.div(k2*e0*s, km+s), r)
            free = d.div(e0, 1+d.div(s, km))
            return built(d.div(k2*free*d.div(s, km)*(1+d.div(i, ki)), 1+d.div(i, ki)), d, r.div(k2*e0*s, km+s), r)
        return build
    for mech in ('competitive', 'uncompetitive', 'mixed', 'reversible', 'substrate_inhibition', 'two_step', 'lineweaver_burk', 'cancelled_modifier'):
        out.append(cand(f'mechanism={mech}', {'mechanism': mech},
                        'Steady-state enzyme rate laws: saturation fractions nest quotients that reduce to a rate law.', build_factory(mech)))
    return out


def fam_selection():
    out = [lit('literal-haploidlike', 'p*(a*p+b*(1-p))/(a*p^2+2*b*p*(1-p)+c*(1-p)^2)', 'p*(a*p+b-b*p)/(a*p^2+2*b*p-2*b*p^2+c-2*c*p+c*p^2)',
               'One generation of diploid viability selection with the mean fitness expanded.', role='expanded_required_form_larger')]
    for k in (1, 2, 3, 4):
        for fitness in ('symbolic', 'additive', 'numeric'):
            def build(k=k, fitness=fitness):
                p = S('p'); d = Dom()
                if fitness == 'symbolic': a, b, c = V('a b c')
                elif fitness == 'additive': s_ = S('s'); a, b, c = 1+2*s_, 1+s_, E(1)
                else: a, b, c = E(3), E(2), E(1)
                x = p
                for _ in range(k): x = d.div(x*(a*x+b*(1-x)), a*x*x+2*b*x*(1-x)+c*(1-x)**2)
                return kernel_reference(x, d)
            out.append(cand(f'generations={k},{fitness}', {'generations': k, 'fitness': fitness},
                            'Iterated selection map: the single-quotient form can be larger than the nested recursion.', build,
                            role='single_quotient_normal_form'))
    return out


def fam_bilinear():
    out = [lit('literal-first', '1/(k*(z-1)/(z+1)+a)', '(z+1)/(k*(z-1)+a*(z+1))',
               'Bilinear transform of a first-order low-pass section.')]
    systems = {
        'biquad_lowpass': ((1,), V('b a')+[E(1)]),
        'biquad_bandpass': ((0, 1), V('b a')+[E(1)]),
        'notch': ((S('b'), E(0), E(1)), V('b a')+[E(1)]),
        'third_order': ((1,), V('c b a')+[E(1)]),
        'butterworth4': ((1,), [E(1), Fraction(2613, 1000), Fraction(3414, 1000), Fraction(2613, 1000), E(1)]),
        'lead_lag': ((S('a'), E(1)), [S('b'), E(1)]),
        'fourth_order_symbolic': ((1,), V('f c b a')+[E(1)]),
        'fifth_order_symbolic': ((S('g'), S('h')), V('m f c b a')+[E(1)]),
    }
    for name, (num, den) in systems.items():
        def build(num=num, den=den):
            z, k = V('z k'); d = Dom(); s = d.div(k*(z-1), z+1)
            N = add(E(c)*s**i for i, c in enumerate(num)); D = add(E(c)*s**i for i, c in enumerate(den))
            n = max(len(num), len(den))-1; r = Dom()
            Nh = add(E(c)*(k*(z-1))**i*(z+1)**(n-i) for i, c in enumerate(num))
            Dh = add(E(c)*(k*(z-1))**i*(z+1)**(n-i) for i, c in enumerate(den))
            return built(d.div(N, D), d, r.div(Nh, Dh), r)
        out.append(cand(f'system={name}', {'system': name},
                        'Bilinear substitution s=k(z-1)/(z+1) nests a quotient in every power of s.', build))
    for name in ('feedback_unity', 'feedback_sensor', 'cascade_two'):
        def build(name=name):
            z, k, a, b, g = V('z k a b g'); d = Dom(); s = d.div(k*(z-1), z+1)
            G = d.div(g, s*(s+a))
            if name == 'feedback_unity': H = d.div(G, 1+G)
            elif name == 'feedback_sensor': H = d.div(G, 1+G*d.div(b, s+b))
            else: H = d.div(1, s+a)*d.div(1, s+b)
            return kernel_reference(H, d)
        out.append(cand(f'system={name}', {'system': name},
                        'Closed-loop and cascaded transfer functions after bilinear substitution.', build,
                        role='single_quotient_normal_form'))
    return out


def fam_yang_baxter():
    out = [lit('literal-unitarity', '(u+1)*(-u+1)', '1-u^2', 'Unitarity of the rational R-matrix on a symmetric state.', role='closed_form_equivalent')]
    def R(u, normalized, d):
        base = [[E(0)]*4 for _ in range(4)]
        for i in range(4): base[i][i] += u
        for a in range(2):
            for b in range(2): base[2*a+b][2*b+a] += 1
        return [[d.div(x, u+1) for x in row] for row in base] if normalized else base
    def embed(Rm, pair):
        M = [[E(0)]*8 for _ in range(8)]
        for row in range(8):
            bits = [(row >> (2-k)) & 1 for k in range(3)]
            for col in range(8):
                cb = [(col >> (2-k)) & 1 for k in range(3)]
                other = [k for k in range(3) if k not in pair][0]
                if bits[other] != cb[other]: continue
                M[row][col] = Rm[2*bits[pair[0]]+bits[pair[1]]][2*cb[pair[0]]+cb[pair[1]]]
        return M
    for normalized in (False, True):
        for entry in ((0, 0), (1, 1), (1, 2), (3, 5), (2, 4)):
            def build(normalized=normalized, entry=entry):
                u, v = V('u v'); d = Dom()
                R12, R13, R23 = embed(R(u-v, normalized, d), (0, 1)), embed(R(u, normalized, d), (0, 2)), embed(R(v, normalized, d), (1, 2))
                L = matmul(matmul(R12, R13), R23); Rr = matmul(matmul(R23, R13), R12)
                i, j = entry
                return built(L[i][j]-Rr[i][j], d, E(0), Dom())
            out.append(cand(f'ybe,{"normalized" if normalized else "polynomial"},entry={entry}', {'normalized': normalized, 'entry': entry},
                            'Yang-Baxter equation for the rational R-matrix u+P: triple products agree entrywise.', build, role='hidden_zero'))
    return out


FAMILIES = {
    'velocity_addition': ('linear_fractional_iteration', fam_velocity_addition, [('continued_fraction_coordinates', 'test', 'shared_theme')]),
    'multiple_angle_tangent': ('linear_fractional_iteration', fam_multiple_angle, [('continued_fraction_coordinates', 'test', 'shared_theme')]),
    'sequential_bayes': ('linear_fractional_iteration', fam_sequential_bayes, []),
    'cross_ratio_invariance': ('linear_fractional_iteration', fam_cross_ratio, [('nested_rational', 'train', 'shared_theme')]),
    'newton_halley_iteration': ('rational_map_iteration', fam_newton_halley, [('nested_rational', 'train', 'shared_theme')]),
    'elliptic_doubling': ('rational_map_iteration', fam_elliptic_doubling, [('nested_rational', 'train', 'shared_theme')]),
    'rank2_cluster_mutation': ('laurent_phenomenon', fam_rank2_cluster, []),
    'somos_recurrence': ('laurent_phenomenon', fam_somos, []),
    'cauchy_determinant': ('reciprocal_determinants', fam_cauchy_determinant, [('vandermonde_determinant', 'validation', 'generalization')]),
    'wronskian_reciprocals': ('reciprocal_determinants', fam_wronskian, [('vandermonde_determinant', 'validation', 'special_case'),
                                                                         ('rational_differentiation', 'train', 'shared_theme')]),
    'dodgson_condensation': ('determinant_algorithms', fam_dodgson, [('determinant_identities', 'validation', 'shared_theme')]),
    'plucker_relations': ('determinant_algorithms', fam_plucker, [('determinant_identities', 'validation', 'shared_theme')]),
    'pfaffian_determinant': ('determinant_algorithms', fam_pfaffian_determinant, [('determinant_identities', 'validation', 'shared_theme')]),
    'schur_pfaffian': ('determinant_algorithms', fam_schur_pfaffian, [('determinant_identities', 'validation', 'shared_theme')]),
    'sherman_morrison': ('matrix_rational_identities', fam_sherman_morrison, [('rank_one_determinant', 'validation', 'same_mechanism')]),
    'cayley_transform': ('matrix_rational_identities', fam_cayley_transform, []),
    'rotation_composition': ('matrix_rational_identities', fam_rotation_composition, []),
    'matrix_resolvent': ('matrix_rational_identities', fam_matrix_resolvent, [('resolvent_identity', 'train', 'generalization')]),
    'matrix_powers': ('matrix_rational_identities', fam_matrix_powers, []),
    'matrix_tree': ('graph_polynomials', fam_matrix_tree, [('determinant_identities', 'validation', 'shared_theme')]),
    'resultant_product': ('elimination_theory', fam_resultant, [('vandermonde_determinant', 'validation', 'shared_theme')]),
    'discriminant_roots': ('elimination_theory', fam_discriminant, [('vandermonde_determinant', 'validation', 'special_case')]),
    'reciprocal_symmetric': ('symmetric_functions', fam_reciprocal_symmetric, [('reciprocal_relation', 'train', 'generalization'),
                                                                               ('authored:d03', 'authored_v4', 'shared_theme')]),
    'schur_bialternant': ('symmetric_functions', fam_schur_bialternant, [('vandermonde_determinant', 'validation', 'special_case')]),
    'chu_vandermonde': ('hypergeometric_summation', fam_chu_vandermonde, []),
    'pfaff_saalschutz': ('hypergeometric_summation', fam_saalschutz, []),
    'q_binomial': ('q_series', fam_q_binomial, []),
    'q_vandermonde': ('q_series', fam_q_vandermonde, []),
    'queue_occupancy': ('birth_death_queues', fam_queues, [('authored:c03', 'authored_v4', 'shared_theme')]),
    'incidence_theorems': ('incidence_geometry', fam_incidence, [('determinant_zero', 'train', 'shared_theme')]),
    'ceva_menelaus_routh': ('incidence_geometry', fam_ceva_routh, []),
    'cayley_menger': ('distance_geometry', fam_cayley_menger, []),
    'triangle_centers': ('distance_geometry', fam_triangle_centers, []),
    'half_angle_addition': ('rational_parametrizations', fam_half_angle_addition, [('continued_fraction_coordinates', 'test', 'shared_theme')]),
    'stereographic': ('rational_parametrizations', fam_stereographic, []),
    'composition_algebras': ('quadratic_form_identities', fam_composition_algebras, []),
    'lagrange_binet_cauchy': ('quadratic_form_identities', fam_lagrange_binet, []),
    'implicit_derivatives': ('differential_invariants', fam_implicit_derivatives, [('rational_differentiation', 'train', 'shared_theme')]),
    'schwarzian_invariance': ('differential_invariants', fam_schwarzian, [('rational_differentiation', 'train', 'shared_theme')]),
    'poisson_brackets': ('differential_invariants', fam_poisson, [('rational_differentiation', 'train', 'shared_theme')]),
    'logderiv_riccati': ('differential_invariants', fam_logderiv_riccati, [('rational_differentiation', 'train', 'shared_theme')]),
    'yablonskii_vorobev': ('painleve_polynomials', fam_yablonskii_vorobev, []),
    'jacobi_kinetic_energy': ('mechanics', fam_jacobi_kinetic, []),
    'thermodynamic_identities': ('thermodynamics', fam_thermodynamics, [('rational_differentiation', 'train', 'shared_theme')]),
    'ising_transfer_matrix': ('statistical_mechanics', fam_ising, []),
    'eikonal_shuffle': ('scattering_amplitudes', fam_eikonal, [('propagator_channels', 'train', 'shared_theme')]),
    'parke_taylor_relations': ('scattering_amplitudes', fam_parke_taylor, []),
    'polynomial_composition': ('polynomial_composition', fam_polynomial_composition, [('polynomial_representations', 'validation', 'shared_theme')]),
    'integer_pole_fractions': ('partial_fractions_numeric', fam_integer_pole_fractions, [('propagator_channels', 'train', 'same_mechanism'),
                                                                                         ('authored:p01', 'authored_v4', 'same_mechanism')]),
    'rational_bezier': ('computer_aided_geometry', fam_rational_bezier, []),
    'degree_elevation': ('computer_aided_geometry', fam_degree_elevation, []),
    'enzyme_kinetics': ('chemical_kinetics', fam_enzyme_kinetics, [('nested_rational', 'train', 'shared_theme')]),
    'selection_recursion': ('rational_map_iteration', fam_selection, []),
    'bilinear_transform': ('signal_processing', fam_bilinear, [('nested_rational', 'train', 'shared_theme')]),
    'yang_baxter': ('integrable_r_matrices', fam_yang_baxter, []),
}


def related(family):
    return [{'lineage': l, 'partition': p, 'relation': r, 'conservative_link': r in CONSERVATIVE}
            for l, p, r in FAMILIES[family][2]]


def candidates(family):
    if family not in FAMILIES: raise ValueError(f'unknown family {family!r}')
    items = FAMILIES[family][1]()
    keys = [c['key'] for c in items]
    if len(keys) != len(set(keys)): raise ValueError(f'duplicate candidate keys in {family}')
    return items


def candidate(family, key):
    for item in candidates(family):
        if item['key'] == key: return item
    raise ValueError(f'unknown candidate {family}/{key}')
