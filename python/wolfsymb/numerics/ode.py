"""Initial-value ODEs: explicit precision contracts, reusable dense output and events.

Machine backends are SciPy DOP853/Radau/BDF. Multiprecision supports adaptive
Taylor series, explicit real Radau IIA, and *exactly closed* polynomial lifts,
never truncated Carleman systems. Error tolerances are local controls, not certified global error bounds.
"""
from dataclasses import dataclass
from bisect import bisect_right
import math
from .. import api
from ..errors import UnsupportedDomainError, NumericalPrecisionError
from .values import context, scalar, input_precision, from_point, NumericArray
from .functions import NumericFunction


@dataclass(frozen=True)
class ODEEvent:
    function: object
    terminal: bool = False
    direction: int = 0
    name: str = 'event'
    detection: str = 'auto'

    def __post_init__(self):
        if self.direction not in (-1,0,1):raise ValueError('event direction must be -1, 0 or 1')
        if self.detection not in ('auto','sign','polynomial'):raise ValueError('event detection must be auto, sign or polynomial')


@dataclass(frozen=True)
class EventOccurrence:
    index: int
    name: str
    time: object
    state: NumericArray
    terminal: bool
    detection: str = 'sign'
    multiplicity: object = None
    polynomial_interval: object = None


class ODESystem:
    """Prepared y'=f(t,y). Expressions use states/time; callbacks use f(t,y[,ctx=])."""
    def __init__(self, rhs, states=None, time=None, *, parameters=None, dimension=None,
                 precision='machine', jacobian=None):
        self.states=tuple(states or ());self.time=time;self.parameters=dict(parameters or {})
        self.rhs=None;self._source_rhs=None;self._lift_cache=None;self._lift_tried=False;self._machine_callback=None
        if isinstance(rhs,(list,tuple)):
            if not self.states or time is None:raise ValueError('symbolic ODEs require states and time')
            if time in self.states or len(set(self.states))!=len(self.states):raise ValueError('state/time symbols must be distinct')
            if any(x.kind!='symbol' for x in (*self.states,time)):raise ValueError('state/time variables must be symbols')
            if len(rhs)!=len(self.states):raise ValueError('one RHS per state is required')
            self._source_rhs=tuple(api._as_expr(e) for e in rhs)
            # Approximate parameters retain provenance instead of becoming exact decimals.
            if any(input_precision(v) is not None for v in self.parameters.values()):
                extra=tuple(self.parameters);base=NumericFunction(rhs,(time,*self.states,*extra))
                limit=min((input_precision(v) for v in self.parameters.values() if input_precision(v) is not None),default=None)
                def f(t,*ys,ctx):return base._values([t,*ys,*[scalar(self.parameters[k],ctx) for k in extra]],ctx,min(ctx.dps,limit or ctx.dps))
                self.function=NumericFunction(f if limit is None else lambda t,*ys:f(t,*ys,ctx=context(limit)),dimension=len(self.states)+1,shape=(len(rhs),),precision='arbitrary' if limit is None else limit)
            else:
                self.rhs=tuple(api.substitute(api._as_expr(e),self.parameters) for e in rhs)
                self.function=NumericFunction(self.rhs,(time,*self.states))
            self.dimension=len(self.states)
        else:
            if parameters:raise ValueError('bind callback parameters explicitly')
            if not isinstance(dimension,int) or dimension<1:raise ValueError('callback ODEs require a positive dimension')
            self.dimension=dimension
            if precision=='machine':self._machine_callback=rhs
            f=(lambda t,*ys,ctx:rhs(t,list(ys),ctx=ctx)) if precision=='arbitrary' else (lambda t,*ys:rhs(t,list(ys)))
            # Callback Jacobians are state-only. NumericFunction also has a time column.
            j=None
            if jacobian is not None:
                if precision=='arbitrary':j=lambda t,*ys,ctx:[[ctx.zero,*row] for row in jacobian(t,list(ys),ctx=ctx)]
                else:j=lambda t,*ys:[[0,*row] for row in jacobian(t,list(ys))]
            self.function=NumericFunction(f,dimension=dimension+1,shape=(dimension,),precision=precision,jacobian=j)
        self.jacobian_sparsity=None
        if self.rhs is not None:
            self.jacobian_sparsity=tuple(tuple(s in api.free_symbols(e) for s in self.states) for e in self.rhs)

    def values(self,t,y,c,digits):
        api.check_abort()
        if digits<=15 and self._machine_callback is not None:
            import numpy as np
            raw=self._machine_callback(float(t),y);array=np.asarray(raw)
            if array.shape!=(self.dimension,):raise ValueError('ODE callback returned the wrong shape')
            available=input_precision(array)
            if available is not None and available<digits:raise UnsupportedDomainError('ODE callback precision is insufficient')
            if array.dtype.kind in 'ifcu':
                if not np.isfinite(array).all():raise UnsupportedDomainError('ODE callback returned nonfinite values')
                return array.tolist()
            vals=list(raw);self.function._check_return(vals,digits)
            return [scalar(v,c) for v in vals]
        return self.function._values([t,*y],c,digits)

    def polynomial_lift(self, max_size=48, max_degree=8):
        """Finite monomial closure under the Lie derivative, or None. No truncation."""
        if self._lift_tried:return self._lift_cache
        self._lift_tried=True
        if self.rhs is None or any(self.time in api.free_symbols(e) for e in self.rhs):return None
        n=self.dimension;basis=[tuple(int(i==j) for i in range(n)) for j in range(n)];rows=[]
        try:
            polynomials=[api.coefficients(e,list(self.states)) for e in self.rhs]
            if any(any(k<0 for k in powers) or api.free_symbols(coef) for poly in polynomials for powers,coef in poly.items()):return None
            cursor=0
            while cursor<len(basis):
                api.check_abort();powers=basis[cursor];row={}
                for i,power in enumerate(powers):
                    if not power:continue
                    for term,coef in polynomials[i].items():
                        key=tuple(a+b-(j==i) for j,(a,b) in enumerate(zip(powers,term)))
                        row[key]=row.get(key,0)+power*coef
                row={k:v for k,v in row.items() if v!=0}
                for key in row:
                    if sum(key)>max_degree:return None
                    if key not in basis:basis.append(key)
                    if len(basis)>max_size:return None
                rows.append(row);cursor+=1
            matrix=[[row.get(key,0) for key in basis] for row in rows]
            self._lift_cache=(tuple(basis),matrix)
        except UnsupportedDomainError:return None
        return self._lift_cache


def _precision(data,digits):
    for x in data:
        p=input_precision(x)
        if p is not None and p<digits:raise UnsupportedDomainError(f'ODE input provides {p} digits, requested {digits}')


class _Polynomial:
    def __init__(self,t0,coefficients,c):
        self.t0=t0;self.coefficients=coefficients;self.c=c
        self._native={};self._queries=[0,0];self._native_failed=set()
    def __call__(self,t,order=0):
        x=t-self.t0;c=self.c
        # Retain the original coefficient table for defects and event isolation.
        # Amortize native preparation only for repeatedly queried MP polynomials.
        eligible=(order in (0,1) and order not in self._native_failed and 15<c.dps<=1195
                  and hasattr(api._core,'NFloatInterpolant')
                  and max((len(row)-1 for row in self.coefficients),default=0)
                      <=getattr(api._core,'DENSE_POLYNOMIAL_MAX_DEGREE',0))
        if eligible:
            self._queries[order]+=1
            if self._queries[order]>=8:
                try:
                    if order not in self._native:
                        rows=[list(row) if order==0 else [i*row[i] for i in range(1,len(row))] for row in self.coefficients]
                        degree=max((len(row)-1 for row in rows),default=0)
                        degree=max(0,degree)
                        complex_=any(c.im(v) for row in rows for v in row)
                        binary=hasattr(api._core.NFloatInterpolant,'from_mpf')
                        pack=(lambda v:v) if binary else (lambda v:c.nstr(v,c.dps+5))
                        packed=[]
                        for row in rows:
                            row=row+[c.zero]*(degree+1-len(row))
                            packed.extend(pack(c.re(v)) for v in row)
                            if complex_:packed.extend(pack(c.im(v)) for v in row)
                        if packed:
                            # Evaluate displacement from t0; the public solution checks
                            # its actual domain, including backward integration.
                            constructor=api._core.NFloatInterpolant.from_mpf if binary else api._core.NFloatInterpolant
                            knots=[c.zero,c.one] if binary else ['0','1']
                            native=constructor(knots,packed,len(rows)*(2 if complex_ else 1),degree,c.dps+5,True)
                            self._native[order]=(native,complex_)
                    if order in self._native:
                        native,complex_=self._native[order]
                        raw=native.evaluate_mpf([x]) if hasattr(native,'evaluate_mpf') else native.evaluate([c.nstr(x,c.dps+5)])
                        return [c.mpc(raw[i],raw[i+1]) for i in range(0,len(raw),2)] if complex_ else [c.mpf(v) for v in raw]
                except (ValueError,OverflowError):
                    # nfloat has bounded precision/exponents; retain mpmath
                    # semantics if a represented point exceeds those limits.
                    self._native.pop(order,None);self._native_failed.add(order)
        out=[]
        for row in self.coefficients:
            coeff=list(row)
            for _ in range(order):coeff=[i*coeff[i] for i in range(1,len(coeff))]
            out.append(c.polyval(list(reversed(coeff)),x) if coeff else c.mpf(0))
        return out


class _Exponential:
    def __init__(self,t0,y,basis,matrix,c,n):
        self.t0=t0;self.c=c;self.n=n;self.matrix=matrix
        if c.dps<=15:
            import numpy as np
            self.y=np.asarray([math.prod(v**p for v,p in zip(y,key)) for key in basis])
            self.matrix=np.asarray(matrix,dtype=complex if any(c.im(v) for row in matrix for v in row) else float)
        else:
            self.y=c.matrix([c.fprod(v**p for v,p in zip(y,key)) for key in basis])
            if hasattr(api._core,'matrix_exp_arb'):
                from .functions import _point_expr
                self._expr_context=api.number(0).context
                self._exact_matrix=[[_point_expr(matrix[i,j],self._expr_context) for j in range(matrix.cols)] for i in range(matrix.rows)]
    def __call__(self,t,order=0):
        api.check_abort()
        if self.c.dps<=15:
            from scipy.linalg import expm
            out=expm(float(t-self.t0)*self.matrix)@self.y
            for _ in range(order):out=self.matrix@out
            return [complex(v) if getattr(v,'imag',0) else float(v.real) for v in out[:self.n]]
        if hasattr(self,'_exact_matrix'):
            from .functions import _point_expr
            step=_point_expr(t-self.t0,self._expr_context)
            raw=api._core.matrix_exp_arb([[step*x for x in row] for row in self._exact_matrix],self.c.dps)
            exp=self.c.matrix([[self.c.mpc(x[0],x[1]) if self.c.mpf(x[1]) else self.c.mpf(x[0]) for x in row] for row in raw])
            out=exp*self.y
        else:out=self.c.expm((t-self.t0)*self.matrix)*self.y
        for _ in range(order):out=self.matrix*out
        api.check_abort();return list(out)[:self.n]


class _ScipyDense:
    def __init__(self,dense,n,split):self.dense=dense;self.n=n;self.split=split
    def __call__(self,t,order=0):
        import numpy as np
        d=self.dense
        if not order:v=d(float(t))
        elif order==1:
            x=(float(t)-d.t_old)/(d.t-d.t_old);h=d.t-d.t_old
            if hasattr(d,'F'):  # DOP853 nested interpolation polynomial
                v=np.zeros_like(d.y_old);dv=np.zeros_like(v)
                for i,f in enumerate(reversed(d.F)):
                    v=v+f
                    if i%2==0:dv=dv*x+v;v=v*x
                    else:dv=dv*(1-x)-v;v=v*(1-x)
                v=dv/h
            elif hasattr(d,'Q'):  # Radau's Q includes h; RK's does not
                v=d.Q@np.asarray([(i+1)*x**i for i in range(d.Q.shape[1])])
                if type(d).__name__=='RadauDenseOutput':v=v/h
            elif hasattr(d,'D'):  # BDF Newton interpolation basis
                p=1.;dp=0.;v=np.zeros_like(d.D[0])
                for j in range(d.order):
                    q=(float(t)-d.t_shift[j])/d.denom[j]
                    dp=dp*q+p/d.denom[j];p=p*q;v=v+d.D[j+1]*dp
            else:raise UnsupportedDomainError('dense derivative unavailable for this backend')
        else:raise ValueError('machine dense output supports derivative orders 0 and 1')
        return [complex(x) for x in v[:self.n]+1j*v[self.n:]] if self.split else [float(x) for x in v]


class ODESolution:
    """Completed or partial reusable solution; dense values never extrapolate."""
    def __init__(self,system,interval,initial,digits,rtol,atol,method):
        self.system=system;self.requested_interval=tuple(interval);self.initial=tuple(initial)
        self.working_digits=digits;self.rtol=rtol;self.atol=atol;self.backend=method
        self.steps=0;self.evaluations=0;self.jacobian_evaluations=0;self.linear_factorizations=0
        self.event_detection=[];self.events=[];self.segments=[];self.complete=False;self.reason='not_started';self.certified=False
        self.implicit_diagnostics=None
        self.accuracy_digits=None;self._c=context(digits if digits<=15 else digits+20)
        self._start=scalar(interval[0],self._c);self._end=self._start;self._direction=1 if scalar(interval[1],self._c)>self._start else -1
        self._ends=[]

    @property
    def domain(self):return tuple(from_point(v,self.working_digits,self._c) for v in sorted((self._start,self._end)))
    @property
    def integration_interval(self):return tuple(from_point(v,self.working_digits,self._c) for v in (self._start,self._end))
    def _values(self,t,order=0):
        api.check_abort()
        if self._c.im(t) or not self._c.isfinite(t):
            raise UnsupportedDomainError('point outside the actual ODE solution domain')
        if not min(self._start,self._end)<=t<=max(self._start,self._end):
            # Public endpoints round to working digits. Accept precisely those
            # representatives, without permitting general extrapolation.
            for bound in (self._start,self._end):
                if t==scalar(from_point(bound,self.working_digits,self._c),self._c):
                    t=bound;break
            else:raise UnsupportedDomainError('point outside the actual ODE solution domain')
        if not self.segments:
            if order:return self.system.values(self._start,[scalar(y,self._c) for y in self.initial],self._c,self.working_digits)
            return [scalar(y,self._c) for y in self.initial]
        i=min(bisect_right(self._ends,self._direction*t),len(self.segments)-1)
        return self.segments[i][2](t,order)
    def __call__(self,t,*,digits=None):return self.derivative(t,order=0,digits=digits)
    def derivative(self,t,order=1,*,digits=None):
        digits=self.working_digits if digits is None else digits
        if not isinstance(order,int) or order not in (0,1):raise ValueError('ODE dense derivatives support order 0 or 1')
        if not isinstance(digits,int) or not 2<=digits<=self.working_digits:raise UnsupportedDomainError('cannot promote ODE solution precision')
        _precision([t],digits);values=self._values(scalar(t,self._c),order)
        return NumericArray((self.system.dimension,),tuple(from_point(v,digits,self._c,source='ODE dense output; global error unproved') for v in values))
    def component(self,index):
        if not isinstance(index,int) or not 0<=index<self.system.dimension:raise IndexError(index)
        return ODEComponent(self,index)
    def as_numeric_function(self):
        limit=self.working_digits
        if limit<=15:return NumericFunction(lambda t:self._values(t),shape=(self.system.dimension,),precision=limit,domain=(self.domain,))
        return NumericFunction(lambda t:self._values(t),shape=(self.system.dimension,),precision=limit,domain=(self.domain,))
    def restart(self,end,*,state=None,**options):
        start=from_point(self._end,self.working_digits,self._c)
        values=tuple(from_point(v,self.working_digits,self._c) for v in self._values(self._end)) if state is None else state
        return solve_ivp(self.system,(start,end),values,digits=self.working_digits,**options)
    def __repr__(self):return f'ODESolution({self.backend}, {self.reason}, steps={self.steps}, digits={self.working_digits})'


class ODEComponent:
    def __init__(self,solution,index,*,jet_indices=None,expression=None,parameters=None,order=0):
        self.solution=solution;self.index=index;self.order=order
        self.error_info={"source_error":None,"interpolation_error":None,"global_ode_error":"unproved"}
        self.jet_indices=tuple(jet_indices or (index,));self.expression=expression
        self.parameters=dict(parameters or {});self._observable=None
        if expression is not None:
            self._observable=NumericFunction(expression,(solution.system.time,*solution.system.states,*self.parameters))
    def __repr__(self):return f'ODEComponent(index={self.index}, order={self.order}, solution={self.solution!r})'
    def select(self,order):
        if not isinstance(order,int) or order<0 or order>(1 if self.expression is not None else len(self.jet_indices)):
            raise UnsupportedDomainError('requested derivative exceeds the available ODE state/dense derivative order')
        return ODEComponent(self.solution,self.index,jet_indices=self.jet_indices,expression=self.expression,parameters=self.parameters,order=order)
    def _value(self,t,order=0):
        s=self.solution;order+=self.order;t=scalar(t,s._c)
        if self.expression is None:
            if order<len(self.jet_indices):return s._values(t)[self.jet_indices[order]]
            if order==len(self.jet_indices):return s._values(t,1)[self.jet_indices[-1]]
            raise UnsupportedDomainError('higher dense derivatives are unavailable')
        if order not in (0,1):raise UnsupportedDomainError('observable derivatives support order 0 or 1')
        params=[scalar(v,s._c) for v in self.parameters.values()]
        x=[t,*s._values(t),*params]
        if not order:return self._observable._values(x,s._c,s.working_digits)[0]
        jac=self._observable._jacobian(x,s._c,s.working_digits).values[0]
        return jac[0]+sum(a*b for a,b in zip(jac[1:1+s.system.dimension],s._values(t,1)))
    def __call__(self,t,*,digits=None):return self._evaluate(t,0,digits)
    def derivative(self,t,*,digits=None):return self._evaluate(t,1,digits)
    def _evaluate(self,t,order,digits):
        s=self.solution;digits=s.working_digits if digits is None else digits
        if not isinstance(digits,int) or not 2<=digits<=s.working_digits:raise UnsupportedDomainError('cannot promote ODE solution precision')
        _precision([t,*self.parameters.values()],digits)
        return from_point(self._value(t,order),digits,s._c,source='ODE output; global error unproved')
    def as_numeric_function(self):
        s=self.solution
        out=NumericFunction(lambda t:self._value(t),precision=s.working_digits,
                            jacobian=lambda t:[[self._value(t,1)]],domain=(s.domain,))
        out.error_info=dict(self.error_info)
        return out


class _MassMatrixError(NumericalPrecisionError):pass


class _WorkLimit(Exception):pass


def solve_ivp(system, interval, initial, *, digits=15, method='auto', rtol=None, atol=None,
              max_steps=100000, max_evaluations=1000000, max_step=None, events=(), breakpoints=(), radau_stages=None):
    """Integrate an ODESystem. Failed work budgets return a bounded partial solution.

    Events are continuous real scalars; direction follows integration order. Roots
    use bounded polynomial isolation for supported symbolic events (state-dependent
    events require Taylor dense output), otherwise endpoint signs. Callback/sign
    detection can miss tangencies and multiple crossings. Breakpoints restart. No
    polynomial root certificate certifies the underlying numerical trajectory.
    """
    if not isinstance(system,ODESystem):raise TypeError('prepare an ODESystem first')
    if not isinstance(digits,int) or isinstance(digits,bool) or not 2<=digits<=200:raise ValueError('digits must be 2..200')
    if len(interval)!=2 or len(initial)!=system.dimension:raise ValueError('two endpoints and one initial value per state required')
    for limit in (max_steps,max_evaluations):
        if not isinstance(limit,int) or isinstance(limit,bool) or limit<1:raise ValueError('positive integer work budgets required')
    if method not in ('auto','DOP853','Radau','BDF','Taylor','Exponential'):raise ValueError('unknown ODE method')
    if digits>15 and method in ('DOP853','BDF'):raise UnsupportedDomainError('SciPy ODE methods are machine precision only')
    if digits<=15 and method=='Taylor':raise UnsupportedDomainError('Taylor requires digits>15')
    mp_radau=method=='Radau' and digits>15
    if radau_stages is not None and not mp_radau:raise ValueError('radau_stages applies only to MP Radau')
    from .ode_radau import Radau,RadauFailure,stage_count
    stages=stage_count(digits,radau_stages) if mp_radau else None
    _precision([*interval,*initial,*breakpoints],digits)
    c=context(digits+max(25,stages+12) if mp_radau else digits if digits<=15 else digits+20);a,b=[scalar(v,c) for v in interval];y=[scalar(v,c) for v in initial]
    if a==b or any(c.im(v) or not c.isfinite(v) for v in (a,b)):raise ValueError('distinct finite real endpoints required')
    if any(not c.isfinite(v) for v in y):raise ValueError('finite initial state required')
    direction=1 if b>a else -1
    cuts=[scalar(x,c) for x in breakpoints]
    if any(c.im(v) or not min(a,b)<v<max(a,b) for v in cuts) or len(set(cuts))!=len(cuts):raise ValueError('breakpoints must be distinct interior real points')
    cuts=sorted(cuts,reverse=direction<0)+[b]
    rt=c.mpf(10)**(-max(3,digits-3)) if rtol is None else scalar(rtol,c)
    at=rt if atol is None else scalar(atol,c)
    if any(c.im(v) or not c.isfinite(v) or v<=0 for v in (rt,at)):raise ValueError('finite positive tolerances required')
    if digits<=15 and rt<100*2.220446049250313e-16:raise UnsupportedDomainError('rtol is below supported machine control accuracy')
    cap=abs(b-a) if max_step is None else scalar(max_step,c)
    if c.im(cap) or not c.isfinite(cap) or cap<=0:raise ValueError('max_step must be finite and positive')
    lift=system.polynomial_lift() if method in ('auto','Exponential') else None
    if method=='Exponential' and lift is None:raise UnsupportedDomainError('no finite polynomial closure within 48 monomials and degree 8; truncation is forbidden')
    selected=('Exponential' if lift else 'Taylor' if digits>15 else 'DOP853') if method=='auto' else method
    if (selected=='Taylor' or mp_radau) and system.function.precision_limit is not None:
        raise UnsupportedDomainError('MP Taylor/Radau require exact symbolic input or an arbitrary-precision callback honoring ctx')
    result=ODESolution(system,interval,initial,digits,rt,at,selected)
    if mp_radau:
        if any(c.im(v) for v in y):raise UnsupportedDomainError('MP Radau currently supports real states only')
        if min(rt,at)<=1000*c.eps:raise UnsupportedDomainError('Radau tolerances are below guarded arithmetic precision')
        result._c=c;result.backend='Radau MP'
    if system.function.precision_limit is not None and system.function.precision_limit<digits:raise UnsupportedDomainError('RHS precision is below requested ODE precision')
    native_rhs=None;native_jacobian=None;native_stats=None
    if mp_radau and system.rhs is not None:
        from .ode_native import Evaluator,statistics,state_jacobian
        native_stats=statistics();native_rhs=Evaluator(system.function,c,native_stats,'rhs',automatic=True)
        if native_rhs.program is None:native_rhs=None
        native_jacobian=state_jacobian(system,c,native_stats)
    def rhs(t,state,ctx=c):
        if result.evaluations>=max_evaluations:raise _WorkLimit('evaluation_limit')
        result.evaluations+=1
        if native_rhs is not None and ctx is c:
            value=native_rhs([t,*state])
            if value is not None:return value
        return system.values(t,state,ctx,digits)
    initial_rhs=rhs(a,y)  # Singular initial points are invalid problems, not successful partial solutions.
    if mp_radau and any(c.im(v) for v in initial_rhs):raise UnsupportedDomainError('MP Radau currently supports real right-hand sides only')
    evs=tuple(events)
    if any(not isinstance(e,ODEEvent) for e in evs):raise TypeError('events must be ODEEvent objects')
    event_functions=[NumericFunction(e.function,(system.time,*system.states)) if isinstance(e.function,api.Expr) else e.function for e in evs]
    def ev(index,t,state):
        e=evs[index];api.check_abort()
        if isinstance(e.function,api.Expr):v=event_functions[index]._values([t,*state],c,digits)[0]
        else:v=e.function(t,state,ctx=c) if digits>15 else e.function(float(t),state)
        if isinstance(v,bool):raise UnsupportedDomainError('events require a continuous real zero function, not a Boolean predicate')
        if digits>15:system.function._check_return([v],digits)
        v=scalar(v,c)
        if c.im(v) or not c.isfinite(v):raise UnsupportedDomainError('event functions must be finite real scalars')
        return c.re(v)
    from .ode_events import PolynomialEvent,PolynomialEventUnavailable
    event_polynomials=[None if e.detection=='sign' else PolynomialEvent(e.function,system,c,digits,(a,b)) for e in evs]
    result.event_detection=[dict(polynomial_steps=0,sign_steps=0,identically_zero_steps=0,fallback_reasons=[]) for e in evs]
    for e,p in zip(evs,event_polynomials):
        if e.detection=='polynomial' and (p.reason or p.state_dependent and selected!='Taylor'):
            raise UnsupportedDomainError(p.reason or 'state polynomial requires Taylor dense output')
    previous=[ev(i,a,y) for i in range(len(evs))];last_events={}
    def record(i,t,state,detection='sign',multiplicity=None,polynomial_interval=None):
        if last_events.get(i)==t:return
        last_events[i]=t;e=evs[i]
        result.events.append(EventOccurrence(i,e.name,from_point(t,digits,c),NumericArray((system.dimension,),tuple(from_point(v,digits,c) for v in state)),e.terminal,detection,multiplicity,polynomial_interval))
    for i,g in enumerate(previous):
        if g==0:
            record(i,a,y,'initial')
            if evs[i].terminal:result.complete=True;result.reason='terminal_event';return result
    def accept(left,right,dense):
        nonlocal previous,y
        next_y=dense(right);current=[ev(i,right,next_y) for i in range(len(evs))];roots=[]
        for i,(g0,g1) in enumerate(zip(previous,current)):
            polynomial=event_polynomials[i];info=result.event_detection[i]
            if polynomial is not None:
                try:
                    found,zero=polynomial.roots(left,right,dense)
                    info['polynomial_steps']+=1;info['identically_zero_steps']+=int(zero)
                    for root,crossing,multiplicity,bounds in found:
                        if direction*(root-left)<=0 or direction*(right-root)<0:continue
                        if evs[i].direction and evs[i].direction!=crossing:continue
                        roots.append((root,i,'polynomial-dense' if polynomial.state_dependent else 'polynomial-time',multiplicity,bounds))
                    continue
                except PolynomialEventUnavailable as exc:
                    if evs[i].detection=='polynomial':raise UnsupportedDomainError(str(exc)) from None
                    if str(exc) not in info['fallback_reasons']:info['fallback_reasons'].append(str(exc))
            info['sign_steps']+=1
            cross=(g0<0<=g1 or g0>0>=g1)
            if not cross or (evs[i].direction>0 and not g1>g0) or (evs[i].direction<0 and not g1<g0):continue
            lo,hi=left,right;gl=g0;gh=g1
            for _ in range(int(digits*3.5)+20):
                mid=lo-gl*(hi-lo)/(gh-gl) if gh!=gl else (lo+hi)/2
                if not min(lo,hi)+abs(hi-lo)/20<=mid<=max(lo,hi)-abs(hi-lo)/20:mid=(lo+hi)/2
                gm=ev(i,mid,dense(mid))
                if gm==0 or abs(hi-lo)<=c.mpf(10)**(-digits+2)*max(1,abs(mid)):lo=hi=mid;break
                if (gl<0 and gm>0) or (gl>0 and gm<0):hi=mid;gh=gm
                else:lo=mid;gl=gm
            roots.append(((lo+hi)/2,i,'sign',None,None))
        roots.sort(key=lambda x:direction*x[0]);terminal=None
        for t,i,det,mult,bounds in roots:
            record(i,t,dense(t),det,mult,bounds)
            if evs[i].terminal:terminal=t;break
        end=right if terminal is None else terminal
        result.segments.append((left,end,dense));result._ends.append(direction*end);result._end=end;result.steps+=1
        y=dense(end);previous=current
        return terminal is not None
    t=a;program=None;implicit=None
    diagonal_jacobian=None
    if mp_radau and system.rhs is not None and system.jacobian_sparsity is not None:
        if all(not present or i==j for i,row in enumerate(system.jacobian_sparsity) for j,present in enumerate(row)):
            diagonal_jacobian=NumericFunction([api.diff(e,v) for e,v in zip(system.rhs,system.states)],(system.time,*system.states))
    if selected=='Taylor' and system.rhs is not None:
        from .ode_taylor import TaylorProgram
        try:program=TaylorProgram(system,c)
        except UnsupportedDomainError:pass
        if program is not None:result.backend='Taylor DAG'
    try:
        for stop in cuts:
            segment_start=t
            def mp_sided(x,ctx):
                delta=ctx.eps*max(1,abs(x))*8
                if x==segment_start and segment_start!=a:return x+direction*delta
                if x==stop and stop!=b:return x-direction*delta
                return x
            if mp_radau:
                def implicit_rhs(x,v):return rhs(mp_sided(x,c),v)
                def implicit_jac(x,v):
                    x=mp_sided(x,c)
                    if native_jacobian is not None:
                        evaluator,positions=native_jacobian;values=evaluator([x,*v])
                        if values is not None:
                            if diagonal_jacobian is not None:
                                row=[c.zero]*system.dimension
                                for (i,j),value in zip(positions,values):row[i]=value
                                return True,row,'symbolic diagonal'
                            J=[[c.zero]*system.dimension for _ in range(system.dimension)]
                            for (i,j),value in zip(positions,values):J[i][j]=value
                            diagonal=all(value==0 or i==j for (i,j),value in zip(positions,values))
                            return diagonal,([row[i] for i,row in enumerate(J)] if diagonal else J),'symbolic'
                    if diagonal_jacobian is not None:
                        return True,diagonal_jacobian._values([x,*v],c,digits),'symbolic diagonal'
                    estimate=system.function._jacobian([x,*v],c,digits,evaluate=lambda z:rhs(x,z[1:]))
                    J=[list(row[1:]) for row in estimate.values]
                    diagonal=all(value==0 or i==j for i,row in enumerate(J) for j,value in enumerate(row))
                    return diagonal,([row[i] for i,row in enumerate(J)] if diagonal else J),estimate.method
                if implicit is None:implicit=Radau(c,stages,implicit_rhs,implicit_jac,result,rt,at)
                else:
                    implicit.rhs=implicit_rhs;implicit.jacobian=implicit_jac;implicit.clear_factors()
                if native_stats is not None:implicit.info['native_expressions']=native_stats
                sample=implicit_rhs(t,y)
                ratios=[max(abs(v),at/rt)/abs(f) for v,f in zip(y,sample) if f]
                h=direction*min(cap,abs(stop-t)/8,min(ratios)/100 if ratios else abs(stop-t)/8)
                while direction*(stop-t)>0:
                    api.check_abort()
                    if result.steps>=max_steps:raise _WorkLimit('step_limit')
                    size=system.dimension*(stages+1)
                    if implicit.info['retained_coefficients']+2*size>implicit.max_coefficients:
                        raise _WorkLimit('dense_output_limit')
                    h=direction*min(abs(h),cap,abs(stop-t))
                    taken,next_h,first,second=implicit.advance(t,y,h)
                    midpoint=t+taken/2;right=t+taken
                    for left,end,dense in ((t,midpoint,first),(midpoint,right,second)):
                        if result.steps>=max_steps:raise _WorkLimit('step_limit')
                        implicit.info['retained_coefficients']+=size
                        if accept(left,end,dense):result.complete=True;result.reason='terminal_event';return result
                    t=right;h=next_h
            elif selected in ('DOP853','Radau','BDF'):
                import numpy as np
                from scipy.integrate import DOP853,Radau,BDF
                sample=rhs(t,y);split=any(c.im(v) for v in (*y,*sample))
                n=system.dimension
                def pack(v):return np.r_[np.real(v),np.imag(v)] if split else np.asarray(v,dtype=float)
                def unpack(v):return [complex(x) for x in v[:n]+1j*v[n:]] if split else [float(x) for x in v]
                def sided(x):
                    if x==float(t) and t!=a:return np.nextafter(x,float(stop))
                    if x==float(stop) and stop!=b:return np.nextafter(x,float(t))
                    return x
                def fun(x,v):return pack(rhs(sided(x),unpack(v)))
                kw={}
                if selected in ('Radau','BDF'):
                    if not split and (system.rhs is not None or system.function._jac_callback is not None):
                        def jac(x,v):
                            api.check_abort();j=system.function._jacobian([sided(x),*unpack(v)],c,digits,sparse=True).values
                            return j[:,1:] if hasattr(j,'tocsc') else np.asarray(j,dtype=float)[:,1:]
                        kw['jac']=jac
                    elif system.jacobian_sparsity is not None:
                        mask=np.asarray(system.jacobian_sparsity,dtype=bool)
                        kw['jac_sparsity']=np.block([[mask,mask],[mask,mask]]) if split else mask
                solver={'DOP853':DOP853,'Radau':Radau,'BDF':BDF}[selected](fun,float(t),pack(y),float(stop),rtol=float(rt),atol=float(at),max_step=float(cap),**kw)
                while solver.status=='running':
                    api.check_abort()
                    if result.steps>=max_steps:raise _WorkLimit('step_limit')
                    left=solver.t;message=solver.step()
                    if solver.status=='failed':result.reason=message or 'integration_failed';return result
                    dense=_ScipyDense(solver.dense_output(),n,split)
                    if accept(left,solver.t,dense):result.complete=True;result.reason='terminal_event';return result
                result.jacobian_evaluations+=solver.njev;result.linear_factorizations+=solver.nlu
            else:
                matrix=([[scalar(v,c) for v in row] for row in lift[1]] if digits<=15 else c.matrix([[scalar(v,c) for v in row] for row in lift[1]])) if lift else None
                while direction*(stop-t)>0:
                    api.check_abort()
                    if result.steps>=max_steps:raise _WorkLimit('step_limit')
                    if selected=='Exponential':
                        dense=_Exponential(t,y,lift[0],matrix,c,system.dimension);right=stop if cap>=abs(stop-t) else t+direction*cap
                    else:
                        from mpmath.calculus.odes import ode_taylor
                        # mpmath differentiates by tiny Euler steps at elevated arithmetic
                        # precision. The callback must honor that context, not cache floats.
                        degree=max(20,int(digits*1.3));tol_prec=int(c.ceil(-c.log(min(rt,at),2)))+15
                        if program is not None:
                            # Try a modest order first: slowly varying RG systems
                            # often cover the whole interval without 65 coefficients.
                            trials=sorted(set((min(20,degree),degree)))
                            for trial_degree,coeff in zip(trials,program.coefficient_orders(t,y,trials)):
                                edge=c.one
                                for row in coeff:
                                    scale=at+rt*abs(row[0])
                                    for k in (trial_degree-1,trial_degree):
                                        if row[k]:edge=min(edge,c.root(scale/abs(row[k]),k)/2)
                                if edge>=min(cap,abs(stop-t)):break
                        else:
                            coeff,edge=ode_taylor(c,lambda u,v:[direction*x for x in rhs(mp_sided(t+direction*u,c),v,c)],c.zero,y,tol_prec,degree)
                            coeff=[[v*direction**i for i,v in enumerate(row)] for row in coeff]
                        h=min(edge,cap,abs(stop-t));dense=_Polynomial(t,coeff,c)
                        # Independent defects at three interior/end points guard a
                        # vanishing last coefficient or an underestimated radius.
                        while True:
                            if h<=0 or t+direction*h==t:raise NumericalPrecisionError('Taylor step underflow')
                            defect=c.zero
                            for fraction in (c.mpf(1)/3,c.mpf(2)/3,c.one):
                                x=t+direction*h*fraction;z=dense(x);dz=dense(x,1);fz=rhs(mp_sided(x,c),z)
                                defect=max(defect,max((h*abs(a-b)/(at+rt*max(abs(y0),abs(y1))) for a,b,y0,y1 in zip(dz,fz,y,z)),default=c.zero))
                            if defect<=1:break
                            h/=2
                        right=stop if h>=abs(stop-t) else t+direction*h
                    if accept(t,right,dense):result.complete=True;result.reason='terminal_event';return result
                    t=right
            t=stop
        result.complete=True;result.reason='end_of_interval'
    except (_WorkLimit,RadauFailure) as exc:result.reason=str(exc)
    except _MassMatrixError as exc:result.reason="mass_matrix_failure: "+str(exc)
    return result
