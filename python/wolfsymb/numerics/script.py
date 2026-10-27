"""Bounded script and Mathematica adapters. No numerical options are silently dropped."""
from .. import api
from ..errors import UnsupportedDomainError
from . import find_root, interpolation, numeric_function, approx


def _integer(v):
    n=int(str(v))
    return n


def _options(opts):
    names={'WorkingPrecision':'digits','MaxIterations':'max_iterations','AccuracyGoal':'residual_atol',
           'PrecisionGoal':'residual_rtol'}
    out={}
    for opt in opts:
        if not isinstance(opt,tuple) or len(opt)!=2 or str(opt[0]) not in names:
            raise UnsupportedDomainError('unsupported numeric option; use WorkingPrecision, AccuracyGoal, PrecisionGoal or MaxIterations')
        name=str(opt[0]);v=_integer(opt[1])
        if name in ('AccuracyGoal','PrecisionGoal'):
            if v<0:raise ValueError('accuracy and precision goals must be nonnegative')
            out[names[name]]=api.rational(1,10**v)
            out['atol' if name=='AccuracyGoal' else 'rtol']=out[names[name]]
        else:out[names[name]]=v
    return out


def _problem(expr,specs):
    from ..calculus import Equation
    specs=specs if isinstance(specs[0],list) else [specs]
    if any(len(s)!=2 or not isinstance(s[0],api.Expr) or s[0].kind!='symbol' for s in specs):
        raise UnsupportedDomainError('findRoot supports {x,x0} or {{x,x0},{y,y0}}; use bracketRoot for a real bracket')
    def zero(e):return e.lhs-e.rhs if isinstance(e,Equation) else e
    expr=[zero(e) for e in expr] if isinstance(expr,list) else zero(expr)
    return expr,[s[0] for s in specs],[s[1] for s in specs]


def script_find_root(expr,specs,*opts,report=False):
    from ..script import Rule
    expr,variables,initial=_problem(expr,specs)
    result=find_root(expr,variables,initial,**_options(opts))
    if report:return result
    if not result.converged:
        raise UnsupportedDomainError('FindRoot did not converge: '+result.reason,data={'residual':result.residual_norm,'iterations':result.iterations})
    roots=[result.root] if len(variables)==1 else result.root.values
    return [Rule((x,v)) for x,v in zip(variables,roots)]


def script_interpolation(data,*opts):
    order=3
    if len(opts)>1:raise UnsupportedDomainError('duplicate or unsupported Interpolation option')
    for opt in opts:
        if not isinstance(opt,tuple) or len(opt)!=2 or str(opt[0])!='InterpolationOrder':
            raise UnsupportedDomainError('Interpolation supports InterpolationOrder->1 or 3 and supplied-slope Hermite rows')
        order=_integer(opt[1])
    if not data:raise ValueError('empty interpolation data')
    if all(isinstance(row,list) and len(row)==3 for row in data):
        if opts and order!=3:raise UnsupportedDomainError('Hermite rows require InterpolationOrder->3')
        return interpolation([r[0] for r in data],[r[1] for r in data],derivatives=[r[2] for r in data])
    if order not in (1,3):raise UnsupportedDomainError('sample interpolation supports orders 1 and 3')
    return interpolation(data,method='linear' if order==1 else 'local-cubic')


def script_bracket_root(expr,spec,*opts):
    from ..calculus import Equation
    if len(spec)!=3:raise ValueError('bracketRoot(expr,{x,lo,hi})')
    return find_root(expr.lhs-expr.rhs if isinstance(expr,Equation) else expr,spec[0],bracket=spec[1:],**_options(opts))

SCRIPT_FUNCTIONS={
 'findRoot':script_find_root,'findRootReport':lambda e,s,*o:script_find_root(e,s,*o,report=True),
 'bracketRoot':script_bracket_root,'interpolation':script_interpolation,
 'numericFunction':lambda e,xs:numeric_function(e,xs if isinstance(xs,list) else [xs]),
 'numericEvaluate':lambda f,x,d=15:f(*x,digits=_integer(d)) if isinstance(x,list) else f(x,digits=_integer(d)),
 'interpolationIntegral':lambda f,a,b,d=15:f.integrate(a,b,digits=_integer(d)),
 'interpolationDerivative':lambda f,x,d=15:f.derivative(x,digits=_integer(d)),
 'approx':lambda x,d=None:approx(x,digits=None if d is None else _integer(d)),
 'machineNumber':lambda x:approx(complex(api.evaluate(x,backend='arb',digits=17)) if api.im(x)!=0 else float(api.evaluate(x,backend='arb',digits=17))),
}


def numeric_substitute(expr,rules):
    """Evaluate a fully numeric replacement without approximate data in the exact DAG."""
    from .values import NumericValue
    from ..script import Rule
    exact={};points={}
    for rule in rules:
        if not isinstance(rule,Rule) or not isinstance(rule[0],api.Expr) or rule[0].kind!='symbol':
            raise UnsupportedDomainError('approximate replacement requires symbol-to-number rules')
        lhs,rhs=rule
        if lhs in exact or lhs in points:continue
        if isinstance(rhs,NumericValue):points[lhs]=rhs
        else:
            rhs=api._as_expr(rhs)
            if api.free_symbols(rhs):raise UnsupportedDomainError('approximate replacement requires numeric right-hand sides')
            exact[lhs]=rhs
    expr=api.substitute(api._as_expr(expr),exact)
    if api.free_symbols(expr)-set(points):
        raise UnsupportedDomainError('partial approximate substitution is unsupported; bind all remaining symbols')
    return numeric_function(expr,list(points))(*points.values(),digits=min(v.digits for v in points.values()))
