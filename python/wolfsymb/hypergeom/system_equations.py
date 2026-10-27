"""Selected DSolve interface: exact homogeneous first-order rational systems."""
from .. import api
from ..calculus import Equation, _as_zero_form
from ..errors import UnsupportedDomainError
from .rational_system import RationalLinearSystem, _t, _inverse, _dot
from ..matrices import matrix_det


def _nodes(e):
    yield e
    for arg in e.args:yield from _nodes(arg)


def dsolve_linear(equations,functions,variable,*,conditions=(),parameters=None,basepoint=None,paths=None):
    """Return a RationalLinearSystem or, with n linear conditions, a solution object.

    Unknowns are distinct y(x). Equations must be homogeneous and linear in y,y'.
    An invertible rational mass matrix is allowed. Conditions combine values of
    y at one exact ordinary point per condition. No nonlinear, forcing or DAE claim.
    Unlike Mathematica DSolve, the result is not a list of replacement rules.
    """
    fs=list(functions) if isinstance(functions,(list,tuple)) else [functions]
    fs=[api.function(str(f),1)(variable) if isinstance(f,api.Expr) and f.kind=='symbol' else f for f in fs]
    if not fs or any(not isinstance(f,api.Expr) or f.kind!='call' or f.head.is_builtin or list(f.args)!=[variable] or any(f.head.orders) for f in fs):
        raise UnsupportedDomainError('unknowns must be distinct functions of the independent variable')
    names=[f.name for f in fs]
    if len(set(names))!=len(fs):raise ValueError('duplicate unknown function')
    equations=equations if isinstance(equations,list) else [equations]
    forms=[];conds=list(conditions)
    for eq in equations:
        form=_as_zero_form(eq)
        calls=[n for n in _nodes(form) if n.kind=='call' and n.name in names]
        if calls and all(n.args[0]!=variable for n in calls):conds.append(eq)
        else:forms.append(form)
    if len(forms)!=len(fs):raise ValueError('one differential equation per unknown required')
    occupied=set().union(*(api.free_symbols(e) for e in forms));jets={}
    for i,f in enumerate(fs):
        for k in (0,1):
            temp=api.symbol(f'linearState{i}Order{k}')
            while temp in occupied:temp=api.symbol(str(temp)+'x')
            occupied.add(temp);jets[f.name,k]=temp
    lowered=[]
    for e in forms:
        for node in list(_nodes(e)):
            if node.kind=='call' and node.name in names:
                k=sum(node.head.orders)
                if list(node.args)!=[variable] or k not in (0,1):raise UnsupportedDomainError('first-order equations with one independent variable required')
                e=api.replace(e,node,jets[node.name,k])
        lowered.append(api.expand(e))
    states=list(jets.values());zero={v:0 for v in states};mass=[];rhs=[]
    for e in lowered:
        coeff={v:_t(api.diff(e,v)) for v in states}
        if any(set(api.free_symbols(v))&set(states) for v in coeff.values()) or _t(api.substitute(e,zero))!=0:
            raise UnsupportedDomainError('only homogeneous linear differential systems are supported')
        mass.append([coeff[jets[f.name,1]] for f in fs]);rhs.append([-coeff[jets[f.name,0]] for f in fs])
    if parameters:
        mass=[[api.substitute(v,parameters) for v in row] for row in mass]
    if _t(matrix_det(mass,report=True)["value"])==0:
        raise UnsupportedDomainError("singular mass matrix; differential-algebraic reduction is unsupported")
    try:inverse=_inverse(mass)
    except (ValueError,ZeroDivisionError):raise UnsupportedDomainError('singular mass matrix; differential-algebraic reduction is unsupported') from None
    system=RationalLinearSystem(_dot(inverse,rhs),variable,parameters=parameters)
    system.functions=tuple(fs)
    system.mass_matrix_conditions=tuple(api.ne(api.fraction(v)[1],0) for row in inverse for v in row if api.fraction(v)[1]!=1)
    if not conds:return system
    data=[]
    for eq in conds:
        e=api.substitute(_as_zero_form(eq),parameters or {});calls=[n for n in _nodes(e) if n.kind=='call' and n.name in names]
        if not calls or any(any(n.head.orders) or len(n.args)!=1 for n in calls):raise UnsupportedDomainError('conditions require linear combinations of function values')
        point=calls[0].args[0]
        if any(n.args[0]!=point for n in calls):raise UnsupportedDomainError('each condition must refer to one ordinary point')
        for node in calls:e=api.replace(e,node,jets[node.name,0])
        weights=[_t(api.diff(e,jets[f.name,0])) for f in fs]
        if any(set(api.free_symbols(v))&set(states) for v in weights):raise UnsupportedDomainError('nonlinear boundary condition')
        data.append((point,weights,-_t(api.substitute(e,zero))))
    if basepoint is None:basepoint=data[0][0]
    return system.boundary_solution(data,basepoint=basepoint,paths=paths)


SCRIPT_FUNCTIONS={
    'dsolveLinear':dsolve_linear,
    'linearSystemValue':lambda sol,point,digits=30:sol.evaluate(point,digits=int(str(digits))),
    'linearSystemSeries':lambda system,point=0,terms=8:[list(row) for row in system.local_basis(point).series_exact(int(str(terms)))],
}
