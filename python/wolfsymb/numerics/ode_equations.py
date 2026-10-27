"""Lower bounded nonsingular ODE systems; no general DAE index reduction."""
from .. import api
from ..calculus import Equation, _as_zero_form
from ..errors import UnsupportedDomainError, NumericalPrecisionError
from .ode import ODESystem, ODEEvent, ODESolution, ODEComponent, solve_ivp, _precision, _MassMatrixError
from .values import context, scalar


def _nodes(e):
    yield e
    for a in e.args:yield from _nodes(a)


def _parameter_event(expression,time,states,parameters):
    from .functions import NumericFunction
    params=dict(parameters)
    function=NumericFunction(expression,(time,*states,*params))
    def event(t,y,ctx=None):
        c=context(15) if ctx is None else ctx
        return function._values([t,*y,*[scalar(v,c) for v in params.values()]],c,c.dps)[0]
    return event


class _JoinedSolution(ODESolution):
    """Two independent integrations, with their original metadata intact."""
    def __init__(self,left,right,interval):
        super().__init__(left.system,interval,left.initial,left.working_digits,left.rtol,left.atol,left.backend)
        self.branches={'left':left,'right':right}
        self.initial_time=left.integration_interval[0]
        self._join=left._start;self._start=left._end;self._end=right._end
        self.backend=left.backend if left.backend==right.backend else left.backend+' / '+right.backend
        for name in ('steps','evaluations','jacobian_evaluations','linear_factorizations'):
            setattr(self,name,getattr(left,name)+getattr(right,name))
        self.events=sorted(left.events+right.events,key=lambda e:scalar(e.time,self._c))
        self.event_detection=[{**{k:a[k]+b[k] for k in ('polynomial_steps','sign_steps','identically_zero_steps')},
            'fallback_reasons':list(dict.fromkeys(a['fallback_reasons']+b['fallback_reasons']))}
            for a,b in zip(left.event_detection,right.event_detection)]
        if left.implicit_diagnostics is not None or right.implicit_diagnostics is not None:
            self.implicit_diagnostics={'left':left.implicit_diagnostics,'right':right.implicit_diagnostics}
        self.complete=left.complete and right.complete
        self.reason=left.reason if left.reason==right.reason else 'left:'+left.reason+';right:'+right.reason
        self.segments=list(reversed(left.segments))+right.segments
    def _values(self,t,order=0):
        api.check_abort()
        if self._c.im(t) or not self._c.isfinite(t):
            raise UnsupportedDomainError('point outside the actual ODE solution domain')
        return self.branches['left' if t<self._join else 'right']._values(t,order)
    def restart(self,end,*,branch=None,state=None,**options):
        if branch not in ('left','right'):raise ValueError('an interior-start restart requires branch="left" or "right"')
        return self.branches[branch].restart(end,state=state,**options)


class _MassSystem(ODESystem):
    """A small highest-derivative system, solved at each RHS evaluation.

    Symbolic solves only supply Taylor coefficients; all RHS/defect evaluations
    retain the original matrix and check its scaled conditioning and residual.
    """
    def __init__(self,matrix,force,layout,states,time,parameters):
        from .functions import NumericFunction
        from ..matrices import linear_solve
        self.mass_size=n=len(matrix);self.layout=layout
        # Use the existing parameter/provenance adapter without inventing exact
        # decimal parameters. Its output dimension is independent of our states.
        params=dict(parameters or {})
        extra=tuple(params)
        self._mass_function=NumericFunction([*sum(matrix,[]),*force],(time,*states,*extra))
        from .values import input_precision
        limit=min((input_precision(v) for v in params.values() if input_precision(v) is not None),default=None)
        def evaluate(t,y,ctx,digits=None):
            raw=self._mass_function._values([t,*y,*[scalar(params[k],ctx) for k in extra]],ctx,min(ctx.dps,limit or ctx.dps))
            a=[raw[i*n:(i+1)*n] for i in range(n)];b=raw[n*n:]
            z=_checked_solve(a,b,ctx,min(digits or ctx.dps,limit or ctx.dps))
            return [y[i] if kind=='state' else z[i] for kind,i in layout]
        self._mass_evaluate=evaluate
        symbolic=None
        if limit is None and (n<=4 or all(not api.free_symbols(v) for row in matrix for v in row)):
            try:
                occupied=set().union(*(api.free_symbols(e) for e in [*sum(matrix,[]),*force]))
                loads=[]
                for i in range(n):
                    name='odeLoad'+str(i)
                    while api.symbol(name) in occupied:name+='x'
                    symbol=api.symbol(name);occupied.add(symbol);loads.append(symbol)
                report=linear_solve(matrix,loads,report=True)
                if report['rank']!=n:raise UnsupportedDomainError('singular mass matrix; DAEs are unsupported')
                z=[api.substitute(e,dict(zip(loads,force))) for e in report['value']]
                symbolic=[states[i] if kind=='state' else z[i] for kind,i in layout]
            except UnsupportedDomainError:
                # Transcendental coefficient fields use the checked numerical
                # solve and mpmath's existing arbitrary-precision Taylor fallback.
                pass
        if symbolic is not None:
            super().__init__(symbolic,states,time,parameters=params)
        else:
            super().__init__(lambda t,y,ctx:evaluate(t,y,ctx),dimension=len(states),precision='arbitrary')
            self.states=tuple(states);self.time=time
            self.function.precision_limit=limit
            if limit is not None:
                self.function._callback=lambda t,*y:evaluate(t,y,context(limit))
        self.mass_matrix=tuple(tuple(row) for row in matrix)
    def values(self,t,y,c,digits):
        api.check_abort()
        if self.function.precision_limit is not None and digits>self.function.precision_limit:
            raise UnsupportedDomainError('RHS precision is below requested ODE precision')
        return self._mass_evaluate(t,y,c,digits)
    def polynomial_lift(self,*args,**kwargs):
        # A cancellation in the symbolic solve must not jump over a singular
        # original mass matrix in one exponential step.
        return None


def _checked_solve(matrix,b,c,digits):
    """Row-equilibrated partial-pivot LU, inverse-norm condition and residual checks."""
    n=len(b);scales=[max(map(abs,row)) for row in matrix]
    if any(not c.isfinite(v) or v==0 for v in scales):
        raise _MassMatrixError('singular or nonfinite ODE mass matrix')
    a=[[v/s for v in row] for row,s in zip(matrix,scales)];original=[row[:] for row in a]
    rhs=[v/s for v,s in zip(b,scales)];permutation=list(range(n))
    for k in range(n):
        p=max(range(k,n),key=lambda i:abs(a[i][k]))
        if a[p][k]==0:raise _MassMatrixError('singular ODE mass matrix; DAEs are unsupported')
        a[k],a[p]=a[p],a[k];permutation[k],permutation[p]=permutation[p],permutation[k]
        for i in range(k+1,n):
            a[i][k]/=a[k][k]
            for j in range(k+1,n):a[i][j]-=a[i][k]*a[k][j]
    def solve(v):
        x=[v[i] for i in permutation]
        for i in range(n):x[i]-=sum(a[i][j]*x[j] for j in range(i))
        for i in range(n-1,-1,-1):x[i]=(x[i]-sum(a[i][j]*x[j] for j in range(i+1,n)))/a[i][i]
        return x
    inverse_columns=[solve([int(i==j) for i in range(n)]) for j in range(n)]
    norm=max(sum(map(abs,row)) for row in original)
    cond=norm*max(sum(abs(col[i]) for col in inverse_columns) for i in range(n))
    threshold=c.mpf(10)**(-max(6,digits-3))
    if not c.isfinite(cond) or cond*threshold>=1:
        raise _MassMatrixError('ill-conditioned ODE mass matrix at current precision')
    x=solve(rhs)
    residual=max(abs(sum(v*z for v,z in zip(row,x))-r) for row,r in zip(original,rhs))
    scale=norm*max(map(abs,x))+max(map(abs,rhs))
    if any(not c.isfinite(v) for v in x) or residual>threshold*scale:
        raise _MassMatrixError('ODE mass-matrix solve failed its residual check')
    return x


def ndsolve(equations, functions, interval, *, initial_conditions=(), parameters=None, **options):
    """Lower an IVP with endpoint/interior data and nonsingular linear derivatives.

    Requested functions may include derivative aliases. Explicit algebraic
    definitions are output observables, not DAE unknowns. Raw values retain the
    first-order state layout; ``solution.outputs`` follows the requested order.
    Interior starts use independent per-branch work budgets and event directions.
    """
    if len(interval)!=3:raise ValueError('ndsolve interval is (time,start,end)')
    t,lo,hi=interval
    if not isinstance(t,api.Expr) or t.kind!='symbol':raise ValueError('independent variable must be a symbol')
    requested=list(functions) if isinstance(functions,(list,tuple)) else [functions]
    if not requested or any(not isinstance(f,api.Expr) or f.kind!='call' or f.head.is_builtin or list(f.args)!=[t] for f in requested):
        raise UnsupportedDomainError('outputs must be applied functions or their derivatives at the independent variable')
    if len(set(requested))!=len(requested):raise ValueError('duplicate requested output')
    bases={f.name:api.function(f.name,1)(t) for f in requested};names=set(bases)
    equations=list(equations) if isinstance(equations,list) else [equations]
    conditions=list(initial_conditions);forms=[];pairs=[]
    for eq in equations:
        if isinstance(eq,Equation):lhs,rhs=eq.lhs,eq.rhs
        elif isinstance(eq,tuple) and len(eq)==2:lhs,rhs=eq
        else:lhs,rhs=eq,0
        lhs=api._as_expr(lhs)
        if lhs.kind=='call' and lhs.name in names and len(lhs.args)==1 and lhs.args[0]!=t:conditions.append((lhs,rhs))
        else:forms.append(_as_zero_form(eq));pairs.append((lhs,api._as_expr(rhs)))
    orders={name:0 for name in names}
    for e in forms:
        for node in _nodes(e):
            if node.kind=='call' and node.name in names:
                if list(node.args)!=[t]:raise UnsupportedDomainError('delays and mixed independent variables are unsupported')
                orders[node.name]=max(orders[node.name],sum(node.head.orders))
    algebraic={name for name,o in orders.items() if o==0};definitions={};kept=[]
    for e,(lhs,rhs) in zip(forms,pairs):
        if lhs in [bases[n] for n in algebraic]:
            if lhs.name in definitions:raise ValueError('duplicate algebraic observable definition')
            definitions[lhs.name]=rhs
        else:kept.append(e)
    if set(definitions)!=algebraic:raise UnsupportedDomainError('algebraic outputs need explicit definitions; general DAEs are unsupported')
    resolved={}
    while definitions:
        progress=False
        for name,e in list(definitions.items()):
            for node in list(_nodes(e)):
                if node.kind=='call' and node.name in resolved:
                    if list(node.args)!=[t] or any(node.head.orders):raise UnsupportedDomainError('algebraic output derivatives in equations are unsupported')
                    e=api.replace(e,node,resolved[node.name])
            if any(n.kind=='call' and n.name in definitions for n in _nodes(e)):continue
            resolved[name]=e;del definitions[name];progress=True
        if not progress:raise UnsupportedDomainError('cyclic algebraic definitions; DAEs are unsupported')
    def expand(e):
        for node in list(_nodes(e)):
            if node.kind=='call' and node.name in resolved:e=api.replace(e,node,resolved[node.name])
        return e
    forms=[expand(e) for e in kept];fs=[f for name,f in bases.items() if name not in algebraic]
    if not fs or any(orders[f.name]>8 for f in fs):raise UnsupportedDomainError('each differential unknown must have order 1..8')
    if len(forms)!=len(fs):raise ValueError('one differential equation per unknown function is required')
    occupied={t,*dict(parameters or {})}
    occupied.update(set().union(*(api.free_symbols(e) for e in [*forms,*resolved.values()])))
    states=[];jets={};indices={};highest=[];jet_indices={};layout=[]
    for f in fs:
        jet_indices[f.name]=[]
        for k in range(orders[f.name]+1):
            name=f'odeState{len(jets)}'
            while api.symbol(name) in occupied:name+='x'
            s=api.symbol(name);occupied.add(s);jets[(f.name,k)]=s
            if k<orders[f.name]:
                if k==0:indices[f.name]=len(states)
                jet_indices[f.name].append(len(states));states.append(s)
            else:highest.append(s)
    def lower(e):
        e=expand(e)
        for node in list(_nodes(e)):
            if node.kind=='call' and node.name in names:
                key=(node.name,sum(node.head.orders))
                if list(node.args)!=[t] or key not in jets:raise UnsupportedDomainError('unsupported derivative in ODE expression')
                e=api.replace(e,node,jets[key])
        return e
    forms=[lower(e) for e in forms];mass=[];force=[]
    for e in forms:
        row=[api.diff(e,h) for h in highest]
        if any(set(highest)&api.free_symbols(v) for v in row):raise UnsupportedDomainError('highest derivatives must enter jointly linearly')
        mass.append(row);force.append(-api.substitute(e,{h:0 for h in highest}))
    # Keep the proven unit/permutation case on the old fast symbolic route.
    unit=[]
    for row in mass:
        nonzero=[i for i,v in enumerate(row) if v!=0]
        unit.append(nonzero[0] if len(nonzero)==1 and row[nonzero[0]] in (1,-1) else None)
    direct=None
    if None not in unit and len(set(unit))==len(fs):direct={highest[j]:force[i]/mass[i][j] for i,j in enumerate(unit)}
    for j,f in enumerate(fs):
        for k in range(orders[f.name]):
            layout.append(('state',jet_indices[f.name][k+1]) if k+1<orders[f.name] else ('mass',j))
    if direct is not None:
        rhs=[states[i] if kind=='state' else direct[highest[i]] for kind,i in layout]
        system=ODESystem(rhs,states,t,parameters=parameters)
    else:
        if len(fs)>16:raise UnsupportedDomainError('coupled mass-matrix lowering is bounded to 16 functions')
        system=_MassSystem(mass,force,layout,states,t,parameters)
    initial={};point=None
    for cond in conditions:
        lhs,value=(cond.lhs,cond.rhs) if isinstance(cond,Equation) else cond
        lhs=api._as_expr(lhs)
        if lhs.kind!='call' or lhs.name not in indices or len(lhs.args)!=1:raise UnsupportedDomainError('conditions must be differential unknowns or derivatives at t0')
        k=sum(lhs.head.orders);key=(lhs.name,k)
        if k>=orders[lhs.name]:raise ValueError('initial derivative order is too high')
        if key in initial:raise ValueError('duplicate initial condition')
        if point is None:point=lhs.args[0]
        if lhs.args[0]!=point:raise ValueError('all initial conditions must share one point')
        initial[key]=value
    expected=[(f.name,k) for f in fs for k in range(orders[f.name])]
    if set(initial)!=set(expected):raise ValueError('missing initial conditions')
    digits=options.get('digits',15);c=context(digits if digits<=15 else digits+20)
    _precision([lo,hi,point],digits);a,b,p=[scalar(v,c) for v in (lo,hi,point)]
    if any(c.im(v) or not c.isfinite(v) for v in (a,b,p)) or not a<b:raise ValueError('ndsolve interval requires finite real lo < hi')
    if not a<=p<=b:raise ValueError('initial point is outside the requested interval')
    if 'events' in options:
        events=[]
        for e in options['events']:
            if not isinstance(e,ODEEvent):raise TypeError('events must be ODEEvent objects')
            value=lower(e.function) if isinstance(e.function,api.Expr) else e.function
            if isinstance(value,api.Expr) and set(highest)&api.free_symbols(value):
                raise UnsupportedDomainError('events may use stored lower derivatives only')
            if isinstance(value,api.Expr) and parameters:value=_parameter_event(value,t,states,parameters)
            events.append(ODEEvent(value,e.terminal,e.direction,e.name,e.detection))
        options['events']=events
    # Validate selections before doing any integration work.
    for f in requested:
        available=1 if f.name in algebraic else orders[f.name]
        if sum(f.head.orders)>available:
            raise UnsupportedDomainError('requested derivative exceeds the available ODE state/dense derivative order')
    observed={name:lower(e) for name,e in resolved.items()}
    from .functions import NumericFunction
    for value in observed.values():
        if set(highest)&api.free_symbols(value):raise UnsupportedDomainError('algebraic observables may use stored lower derivatives only')
        NumericFunction(value,(t,*states,*dict(parameters or {})))
    y=[initial[k] for k in expected]
    if p in (a,b):solution=solve_ivp(system,(lo,hi) if p==a else (hi,lo),y,**options)
    else:
        cuts=list(options.pop('breakpoints',()))
        _precision(cuts,digits);points=[scalar(x,c) for x in cuts]
        if any(c.im(x) or not a<x<b for x in points) or len(set(points))!=len(points):raise ValueError('breakpoints must be distinct interior real points')
        left=solve_ivp(system,(point,lo),y,breakpoints=[x for x,v in zip(cuts,points) if v<p],**options)
        right=solve_ivp(system,(point,hi),y,breakpoints=[x for x,v in zip(cuts,points) if v>p],**options)
        solution=_JoinedSolution(left,right,(lo,hi))
    solution.function_indices=indices;solution.functions=tuple(fs);solution.initial_time=point
    components={f.name:ODEComponent(solution,indices[f.name],jet_indices=jet_indices[f.name]) for f in fs}
    for name,value in observed.items():
        components[name]=ODEComponent(solution,-1,expression=value,parameters=parameters)
    solution.function_components=components
    solution.outputs=tuple(components[f.name].select(sum(f.head.orders)) for f in requested)
    solution.requested_functions=tuple(requested)
    return solution
