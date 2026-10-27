"""Strict NIntegrate adapter; numerical work starts only after symbolic binding."""
from .. import api
from ..errors import UnsupportedDomainError,NumericalPrecisionError
from .quadrature import nintegrate


def script_nintegrate(function,*items):
    ranges=[];options={}
    names={'WorkingPrecision':'digits','AccuracyGoal':'atol','PrecisionGoal':'rtol','MaxRecursion':'max_subdivisions','Method':'method','PrincipalValue':'principal_value'}
    for item in items:
        if isinstance(item,list):ranges.append(item);continue
        if not isinstance(item,tuple) or len(item)!=2 or str(item[0]) not in names:raise UnsupportedDomainError('unsupported NIntegrate option')
        name=str(item[0]);key=names[name];v=item[1]
        if key in options:raise ValueError('duplicate NIntegrate option')
        if name in ('AccuracyGoal','PrecisionGoal'):
            if str(v)=='oo':v=0
            else:
                n=int(str(v))
                if not 0<=n<=200:raise UnsupportedDomainError('accuracy/precision goals must be 0..200 or Infinity')
                v=api.rational(1,10**n)
        elif name=='WorkingPrecision':v=int(str(v))
        elif name=='MaxRecursion':
            n=int(str(v))
            if not 0<=n<=20:raise UnsupportedDomainError('MaxRecursion must be 0..20 (mapped to a global interval budget)')
            v=2**n
        elif name=='Method':
            v={'GaussKronrodRule':'gauss-kronrod','DoubleExponential':'tanh-sinh','GaussLegendreRule':'gauss-legendre','GlobalAdaptive':'auto','GenzMalik':'cubature'}.get(v,v)
        elif name=='PrincipalValue':
            if not isinstance(v,bool):raise ValueError('PrincipalValue must be True or False')
        options[key]=v
    r=nintegrate(function,*ranges,**options)
    if not r.converged:raise NumericalPrecisionError('NIntegrate: '+r.reason)
    return r.value


SCRIPT_FUNCTIONS={'nintegrate':script_nintegrate}


def held_nintegrate(it,args,env,attrs):
    from ..script import Scope
    from .functions import NumericFunction,_point_expr
    variables=[]
    for arg in args[1:]:
        if arg.get('head')=='list':
            first=arg['args'][0]
            if first.get('atom')!='sym':raise ValueError('iterator must bind a symbol')
            variables.append(api.symbol(first['value']))
        else:break
    local=Scope(env,{str(v):v for v in variables})
    items=[it.eval(a,local) for a in args[1:]]
    try:
        body=it.eval(args[0],local)
        def unresolved(e):
            if isinstance(e,(list,tuple)):return any(unresolved(x) for x in e)
            if not isinstance(e,api.Expr):return False
            return e.kind=='call' and not e.head.is_builtin or any(unresolved(x) for x in e.args)
        callback=unresolved(body)
    except (ValueError,TypeError,UnsupportedDomainError):callback=True
    if callback:
        def evaluate(*xs,ctx):
            scope=Scope(local,{str(v):_point_expr(x,v.context) for v,x in zip(variables,xs)})
            return it.eval(args[0],scope)
        body=NumericFunction(evaluate,dimension=len(variables),precision='arbitrary')
    return script_nintegrate(body,*items)


def numeric_q(value):
    from .values import NumericValue
    if isinstance(value,bool):return False
    if isinstance(value,(NumericValue,api.Ball,int,float,complex)):return True
    if not isinstance(value,api.Expr) or api.free_symbols(value):return False
    try:
        api.evaluate(value,backend='arb',digits=15)
        return True
    except (UnsupportedDomainError,NumericalPrecisionError,ValueError,TypeError):return False

SCRIPT_FUNCTIONS['numericQ']=numeric_q
