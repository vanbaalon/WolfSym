"""Additional original computations, conservatively TRAIN-only.

These are new recipe mechanisms, not new independent ancestry components.
Captured quantities from one computation and coefficient/size variants stay
with their historical relatives. No reference simplification is constructed.
"""
from math import comb

from .. import kernel
from ..contracts import Budget
from ..serialization import digest_json
from .authored_extra_families import Dom, E, V, add
from .owned_curriculum import legacy_roles

VERSION = 'owned-extensions/1'
# (historical relative, expected TRAIN component). These declarations are checked
# against the pinned historical partition before any descriptors are generated.
RECIPES = {
    'fraction_free_elimination': ('linear_elimination', 'legacy/cayley_bezout_quotient'),
    'rational_finite_difference': ('bernstein_operator', 'legacy/bernstein_operator'),
    'newton_residual': ('newton_iteration', 'legacy/erlang_recursion'),
    'implicit_sensitivity': (None, 'owned-curriculum/1/sensitivity_recursion'),
}


def descriptors(partition, *, count=192):
    if type(count) is not int or not 1 <= count <= 50000:
        raise ValueError('extension candidate count bound')
    roles = legacy_roles(partition)
    for name, (relative, component) in RECIPES.items():
        if relative is not None and roles.get(relative) != ('train', component.removeprefix('legacy/')):
            raise ValueError(f'{name}: historical TRAIN ancestry differs')
    variants = [(name, stage) for name in sorted(RECIPES) for stage in range(3)]
    for i in range(count):
        name, stage = variants[i % len(variants)]
        yield {'schema': VERSION, 'recipe': name, 'family': f'{name}/{stage}',
               'stage': stage, 'index': i // len(variants), 'split': 'train',
               'component': RECIPES[name][1]}


def build(d):
    if (d.get('schema') != VERSION or d.get('recipe') not in RECIPES
            or d.get('split') != 'train' or d.get('component') != RECIPES[d['recipe']][1]
            or type(d.get('stage')) is not int or not 0 <= d['stage'] < 3
            or type(d.get('index')) is not int or not 0 <= d['index'] < 50000
            or d.get('family') != f"{d['recipe']}/{d['stage']}"):
        raise ValueError('unregistered extension descriptor or ancestry')
    x, y = V('x y'); dom = Dom(); k = d['index']; s = d['stage']
    n = 2 + k % 4; a = 2 + k // 4 % 17
    if d['recipe'] == 'fraction_free_elimination':
        # Fraction-free elimination on a polynomial matrix, retaining the raw
        # determinant, back-substitution numerator and pivot-ratio computations.
        A = [[x**(1+(i+j+k)%2)+(i+1)*y+(j+1)*a+int(i==j)*(x**n+y+1)
              for j in range(3)] for i in range(3)]
        B = [[A[0][0]*A[i][j]-A[i][0]*A[0][j] for j in (1, 2)] for i in (1, 2)]
        determinant = dom.div(B[0][0]*B[1][1]-B[0][1]*B[1][0], A[0][0])
        rhs = [x**(i+1)+y+a for i in range(3)]
        r = [A[0][0]*rhs[i]-A[i][0]*rhs[0] for i in (1, 2)]
        solution = dom.div(r[0]*B[1][1]-B[0][1]*r[1], B[0][0]*B[1][1]-B[0][1]*B[1][0])
        values = [determinant, solution, dom.div(determinant, B[0][0])]
    elif d['recipe'] == 'rational_finite_difference':
        # A finite-difference stencil of a rational response. Shifted quadratic
        # factors yield natural denominator proliferation, without identity pads.
        h = dom.div(y+1, y+a)
        f = lambda t: dom.div(t**2+(a+1)*t+y, (t+a)*(t*t+y+a+1))
        terms = [(-1)**(n-i)*comb(n, i)*f(x+i*h) for i in range(n+1)]
        stencil = add(terms)
        values = [stencil, dom.div(stencil, h**n), kernel.differentiate(stencil, x)]
    elif d['recipe'] == 'newton_residual':
        # One Newton correction and its unnormalized residual/sensitivity.
        f = x**(n+1)+(y+a)*x*x+(a+1)*x+y
        derivative = kernel.differentiate(f, x)
        step = x-dom.div(f, derivative)
        residual = step**(n+1)+(y+a)*step*step+(a+1)*step+y
        values = [residual, kernel.differentiate(step, x), dom.div(residual, f)]
    else:
        # Sensitivities of F(u,x,y)=constant, evaluated at a rational u.
        # F=u^(n+1)+(x+y)u^2+(y+a)u+x^2/2+xy+ax. The mixed Hessian
        # terms remain exposed; this is distinct from differentiating an explicit
        # scalar recurrence, but shares its conservative ancestry.
        u = dom.div(x**n+y, x+a)
        Fu = (n+1)*u**n+2*(x+y)*u+(y+a)
        Fuu = n*(n+1)*u**(n-1)+2*(x+y)
        Fx = u*u+x+y+a; Fy = u*u+u+x
        ux = -dom.div(Fx, Fu); uy = -dom.div(Fy, Fu)
        uxx = -dom.div(1+4*u*ux+Fuu*ux*ux, Fu)
        uxy = -dom.div(1+2*u*uy+(2*u+1)*ux+Fuu*ux*uy, Fu)
        values = [uxx, uxy, dom.div(uxx*uy-uxy*ux, ux*ux+uy*uy)]
    return values[s], dom


def row(descriptor):
    expr, dom = build(descriptor)
    guards = {c['digest']: c for c in kernel.conditions(expr, Budget())}
    for key, g in dom.guards.items():
        guards[key] = {'kind': 'nonzero', 'digest': key,
                       'expression': kernel.text(g), 'expression_cbor': kernel.encode(g)}
    return {'id': digest_json([VERSION, descriptor]), 'expression_cbor': kernel.encode(expr),
            'conditions': tuple(guards[k] for k in sorted(guards)),
            'component': descriptor['component'], 'split': 'train',
            'provenance': {'source': 'original_constructor', 'constructor_version': VERSION,
                           'descriptor': descriptor, 'external_expression_used': False}}


def regenerate(provenance):
    return row(provenance['descriptor'])
