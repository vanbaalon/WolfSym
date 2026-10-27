"""Smooth forward variational equations; original adapter, no source port.

S' = f_y S + f_p. See CVODES forward sensitivity and heyoka variational
ODE documentation, credited in docs_external/development/physics-d3-sensitivities.md.
"""
import math
from .. import api
from ..errors import UnsupportedDomainError
from .ode import ODESystem,ODESolution,solve_ivp,_precision
from .functions import NumericFunction
from .values import NumericArray,context,scalar,from_point


def matrix(values,n,m,c,digits):
    rows=[list(row) for row in values]
    if len(rows)!=n or any(len(row)!=m for row in rows):raise ValueError(f'expected a {n} by {m} derivative matrix')
    if digits<=15 and all(type(v) in (int,float) for row in rows for v in row):
        converted=[[float(v) for v in row] for row in rows]
        if not all(math.isfinite(v) for row in converted for v in row):raise UnsupportedDomainError('sensitivities require finite real derivative matrices')
        return converted
    NumericFunction._check_return(None,[v for row in rows for v in row],digits)
    rows=[[scalar(v,c) for v in row] for row in rows]
    if any(c.im(v) or not c.isfinite(v) for row in rows for v in row):
        raise UnsupportedDomainError('sensitivities require finite real derivative matrices')
    return rows


class SensitivitySolution(ODESolution):
    """Primal dense solution plus first parameter/initial-state derivatives.

    sensitivity_columns gives parameter labels, followed by initial state indices.
    sensitivities(t) is an (n,m) NumericArray; derivative orders zero and one are
    supported. No global accuracy, event-time or reset derivative is certified.
    """
    def __init__(self,system,initial,augmented,columns):
        self.__dict__.update(augmented.__dict__)
        self.system=system;self.initial=tuple(initial);self.augmented=augmented
        self.sensitivity_columns=tuple(columns);self.sensitivity_method='forward variational equations'
    def _values(self,t,order=0):return self.augmented._values(t,order)[:self.system.dimension]
    def sensitivities(self,t,*,order=0,digits=None):
        a=self.augmented.derivative(t,order=order,digits=digits)
        return NumericArray((self.system.dimension,len(self.sensitivity_columns)),a.values[self.system.dimension:])
    def restart(self,*args,**kwargs):
        raise UnsupportedDomainError('restart sensitivities explicitly with new initial derivative seeds; automatic restart would change their meaning')


def solve_sensitivities(system,interval,initial,*,parameters=(),initial_state=False,
                        initial_jacobian=None,parameter_jacobian=None,**options):
    """Integrate smooth real state and first forward sensitivities together.

    parameters selects symbolic keys bound in system.parameters, or labels for
    supplied parameter_jacobian(t,y,ctx=). initial_jacobian is dy0/dparameters;
    omitted seeds are zero. initial_state=True appends the identity state seed.
    Events and breakpoints are rejected; tolerances control all augmented states.
    Callback systems require a supplied state Jacobian. At most 64 columns and
    1024 augmented states are supported, subject to the chosen backend's limits.
    """
    if not isinstance(system,ODESystem):raise TypeError('prepare an ODESystem first')
    if not isinstance(initial_state,bool):raise ValueError('initial_state must be Boolean')
    if options.get('events') or options.get('breakpoints'):
        raise UnsupportedDomainError('sensitivity integration requires smooth intervals without events or breakpoints')
    params=tuple(parameters);p=len(params);n=system.dimension;m=p+(n if initial_state else 0)
    if len(set(params))!=p:raise ValueError('duplicate sensitivity parameter')
    if not m:raise ValueError('select parameters or initial_state=True')
    if m>64 or n*(m+1)>1024:raise UnsupportedDomainError('sensitivity system exceeds 64 columns or 1024 augmented states')
    digits=options.get('digits',15);c=context(digits if digits<=15 else digits+20)
    if system.function.precision_limit is not None and digits>system.function.precision_limit:
        raise UnsupportedDomainError('RHS precision is below requested sensitivity precision')
    _precision(initial,digits)
    if len(initial)!=n or any(c.im(scalar(v,c)) for v in initial):raise UnsupportedDomainError('sensitivities require real initial states of the system dimension')
    seed=[[0]*p for _ in range(n)] if initial_jacobian is None else [list(row) for row in initial_jacobian]
    _precision([v for row in seed for v in row],digits)
    matrix(seed,n,p,c,digits)
    seed=[row+([int(i==j) for j in range(n)] if initial_state else []) for i,row in enumerate(seed)]
    source=getattr(system,'_source_rhs',None)
    if digits>15 and system.function.precision_limit is not None:
        raise UnsupportedDomainError('MP sensitivities require exact symbolic parameters or an arbitrary-precision callback')
    if source is not None:
        from .functions import _walk_many
        nodes=_walk_many(source)
        if any(v.kind=='number' and c.im(scalar(v,c)) for v in nodes):raise UnsupportedDomainError('complex symbolic sensitivity RHS is outside this contract')
        if any(v.kind=='call' and v.name in ('abs','re','im','conjugate','arg','piecewise','floor','ceil','sign','min','max') for v in nodes):
            raise UnsupportedDomainError('nonsmooth or nonanalytic symbolic sensitivity RHS is outside this contract')
    if parameter_jacobian is None and (source is None or any(v not in system.parameters for v in params)):
        if p:raise UnsupportedDomainError('symbolic sensitivity parameters must be bound system parameters; callbacks need parameter_jacobian')
    # Exact symbolic augmentation preserves the Taylor DAG and implicit Jacobians.
    if source is not None and system.rhs is not None and parameter_jacobian is None:
        if any(v in (*system.states,system.time) for v in params):raise ValueError('parameters must be distinct from state and time')
        occupied=set().union(*(api.free_symbols(e) for e in source));ss=[]
        for i in range(n*m):
            name=f'wsSensitivity{i}'
            while api.symbol(name) in occupied:name+='x'
            v=api.symbol(name);occupied.add(v);ss.append(v)
        J=[[api.diff(e,v) for v in system.states] for e in system.rhs]
        P=[[api.substitute(api.diff(e,v),system.parameters) for v in params] for e in source]
        rhs=list(system.rhs)+[sum(J[i][k]*ss[k*m+j] for k in range(n))+(P[i][j] if j<p else 0) for i in range(n) for j in range(m)]
        aug=ODESystem(rhs,[*system.states,*ss],system.time)
    else:
        if digits<=15:import numpy as np
        if source is not None:
            keys=tuple(system.parameters)
            prepared=NumericFunction([api.diff(e,v) for e in source for v in system.states],(system.time,*system.states,*keys))
            forcing=NumericFunction([api.diff(e,v) for e in source for v in params],(system.time,*system.states,*keys)) if p and parameter_jacobian is None else None
        else:
            prepared=forcing=None
            if system.function._jac_callback is None:raise UnsupportedDomainError('callback sensitivities require a supplied state Jacobian')
        def rhs(t,z,ctx):
            y=z[:n];f=system.values(t,y,ctx,digits)
            if any(ctx.im(v) for v in f):raise UnsupportedDomainError('sensitivities require real right-hand sides')
            if prepared is not None:
                args=[t,*y,*[scalar(system.parameters[k],ctx) for k in keys]]
                flat=prepared._values(args,ctx,digits);J=[flat[i*n:(i+1)*n] for i in range(n)]
            else:
                # Validate raw callback entries before scalar flattening can erase
                # NumPy scalar precision provenance (e.g. float32 -> Python float).
                callback=system.function._jac_callback
                raw=callback(t,*y,ctx=ctx) if system.function.precision_limit is None else callback(t,*y)
                J=[list(row)[1:] for row in raw]
            if p:
                if forcing is not None:
                    flat=forcing._values(args,ctx,digits);P=[flat[i*p:(i+1)*p] for i in range(n)]
                else:P=matrix(parameter_jacobian(t,y,ctx=ctx),n,p,ctx,digits)
            else:P=[[] for _ in range(n)]
            J=matrix(J,n,n,ctx,digits)
            if digits<=15:
                tangent=np.asarray(z[n:],dtype=float).reshape(n,m)
                derivative=np.asarray(J,dtype=float)@tangent
                if p:derivative[:,:p]+=np.asarray(P,dtype=float)
                return list(f)+derivative.ravel().tolist()
            nonzero=[[(k,v) for k,v in enumerate(row) if v] for row in J]
            return list(f)+[sum(v*z[n+k*m+j] for k,v in nonzero[i])+(P[i][j] if j<p else 0) for i in range(n) for j in range(m)]
        aug=ODESystem((lambda t,z:rhs(t,z,c)) if digits<=15 else rhs,dimension=n*(m+1),precision='machine' if digits<=15 else 'arbitrary')
    # Realness must also hold on the symbolic path, including future evaluations.
    original_values=aug.values
    def real_values(t,y,c,d):
        values=original_values(t,y,c,d)
        if any(c.im(v) for v in values):raise UnsupportedDomainError('sensitivities require real right-hand sides')
        return values
    if aug.rhs is not None:aug.values=real_values
    result=solve_ivp(aug,interval,[*initial,*[v for row in seed for v in row]],**options)
    return SensitivitySolution(system,initial,result,[*params,*[('initial',i) for i in range(n) if initial_state]])
