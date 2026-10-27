"""Lower explicit ODE initial-value equations; reject DAEs and hidden conditions."""
from .. import api
from ..calculus import Equation, _as_zero_form
from ..errors import UnsupportedDomainError, NumericalPrecisionError
from .ode import ODESystem, ODEEvent, solve_ivp


def _nodes(e):
    yield e
    for a in e.args:yield from _nodes(a)


def ndsolve(equations, functions, interval, *, initial_conditions=(), parameters=None, **options):
    """Numerical IVP for applied functions, with interval (time,start,end).

    Initial conditions may be mixed into equations or supplied separately. Highest
    derivatives must form an explicit, uncoupled linear system; no DAE reduction.
    Conditions at the upper endpoint select reverse integration.
    """
    if len(interval)!=3:raise ValueError('ndsolve interval is (time,start,end)')
    t,lo,hi=interval
    if not isinstance(t,api.Expr) or t.kind!='symbol':raise ValueError('independent variable must be a symbol')
    fs=list(functions) if isinstance(functions,(list,tuple)) else [functions]
    if not fs or any(not isinstance(f,api.Expr) or f.kind!='call' or f.head.is_builtin or list(f.args)!=[t] or any(f.head.orders) for f in fs):
        raise UnsupportedDomainError('unknowns must be distinct applied functions y(t) of the independent variable')
    names=[f.name for f in fs]
    if len(set(names))!=len(names):raise ValueError('duplicate unknown function')
    equations=list(equations) if isinstance(equations,list) else [equations]
    conditions=list(initial_conditions);forms=[]
    for eq in equations:
        if isinstance(eq,Equation):lhs,rhs=eq.lhs,eq.rhs
        elif isinstance(eq,tuple) and len(eq)==2:lhs,rhs=eq
        else:lhs,rhs=eq,0
        lhs=api._as_expr(lhs)
        if lhs.kind=='call' and lhs.name in names and len(lhs.args)==1 and lhs.args[0]!=t:conditions.append((lhs,rhs))
        else:forms.append(_as_zero_form(eq))
    if len(forms)!=len(fs):raise ValueError('one differential equation per unknown function is required')
    orders={name:0 for name in names}
    for e in forms:
        for node in _nodes(e):
            if node.kind=='call' and node.name in names:
                if list(node.args)!=[t]:raise UnsupportedDomainError('delays and mixed independent variables are unsupported')
                orders[node.name]=max(orders[node.name],sum(node.head.orders))
    if any(o<1 or o>8 for o in orders.values()):raise UnsupportedDomainError('each unknown must have differential order 1..8; DAEs are unsupported')
    occupied=set().union(*(api.free_symbols(e) for e in forms));states=[];jets={};indices={};highest=[]
    for f in fs:
        for k in range(orders[f.name]+1):
            i=len(jets);name=f'odeState{i}'
            while api.symbol(name) in occupied:name+='x'
            s=api.symbol(name);occupied.add(s);jets[(f.name,k)]=s
            if k<orders[f.name]:
                if k==0:indices[f.name]=len(states)
                states.append(s)
            else:highest.append(s)
    def lower(e):
        for node in list(_nodes(e)):
            if node.kind=='call' and node.name in names:
                key=(node.name,sum(node.head.orders))
                if list(node.args)!=[t] or key not in jets:raise UnsupportedDomainError('unsupported derivative in ODE expression')
                e=api.replace(e,node,jets[key])
        return e
    forms=[lower(e) for e in forms];derivs={}
    for e in forms:
        present=[s for s in highest if s in api.free_symbols(e)]
        if len(present)!=1:raise UnsupportedDomainError('isolate one highest derivative per equation; coupled mass matrices/DAEs are unsupported')
        h=present[0]
        if h in derivs:raise ValueError('duplicate highest-derivative equation')
        coeff=api.diff(e,h)
        if h in api.free_symbols(coeff):raise UnsupportedDomainError('highest derivative must enter linearly')
        derivs[h]=-api.substitute(e,{h:0})/coeff
    rhs=[]
    for f in fs:
        order=orders[f.name]
        rhs.extend([jets[(f.name,k+1)] if k+1<order else derivs[jets[(f.name,order)]] for k in range(order)])
    initial={};point=None
    for cond in conditions:
        lhs,value=(cond.lhs,cond.rhs) if isinstance(cond,Equation) else cond
        lhs=api._as_expr(lhs)
        if lhs.kind!='call' or lhs.name not in names or len(lhs.args)!=1:raise UnsupportedDomainError('conditions must be y(t0) or derivatives at t0')
        k=sum(lhs.head.orders);key=(lhs.name,k)
        if k>=orders[lhs.name]:raise ValueError('initial derivative order is too high')
        if key in initial:raise ValueError('duplicate initial condition')
        if point is None:point=lhs.args[0]
        if lhs.args[0]!=point:raise ValueError('all initial conditions must share one point')
        initial[key]=value
    expected=[(f.name,k) for f in fs for k in range(orders[f.name])]
    if set(initial)!=set(expected):raise ValueError('missing initial conditions')
    if point==api._as_expr(lo):span=(lo,hi)
    elif point==api._as_expr(hi):span=(hi,lo)
    else:raise UnsupportedDomainError('initial point must be an interval endpoint')
    if 'events' in options:
        options['events']=[ODEEvent(lower(e.function) if isinstance(e.function,api.Expr) else e.function,e.terminal,e.direction,e.name) for e in options['events']]
    system=ODESystem(rhs,states,t,parameters=parameters)
    solution=solve_ivp(system,span,[initial[k] for k in expected],**options)
    solution.function_indices=indices;solution.functions=tuple(fs)
    return solution
