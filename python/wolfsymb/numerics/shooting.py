"""Single/multiple shooting built from the existing local root and ODE contracts."""
from dataclasses import dataclass
from .. import api
from ..errors import UnsupportedDomainError, NumericalPrecisionError
from .ode import solve_ivp
from .functions import NumericFunction
from .roots import find_root
from .values import context,scalar,from_point,NumericArray


@dataclass(frozen=True)
class ShootingResult:
    parameters: NumericArray
    segments: tuple
    root_result: object
    converged: bool
    reason: str
    boundary_residual: str
    continuity_residual: str
    flow_amplification: str
    working_digits: int
    certified: bool = False
    flow_integrations: int = 0
    jacobian_method: str = "finite differences"

    def __call__(self,t,*,digits=None):
        for solution in self.segments:
            c=solution._c;x=scalar(t,c)
            if min(solution._start,solution._end)<=x<=max(solution._start,solution._end):return solution(t,digits=digits)
        raise UnsupportedDomainError('point outside shooting solution domain')


def shooting_solve(factory, initial_state, boundary, interval, parameter_guess, *,
                   digits=15, nodes=None, state_guesses=None, max_iterations=30,
                   residual_tolerance=None, max_amplification=1000000, ode_options=None,
                   sensitivity_rhs=None, initial_jacobian=None, boundary_jacobian=None):
    """Solve boundary/normalization equations for parameters and internal shooting states.

    factory(parameters,ctx=) returns ODESystem; initial_state(parameters,ctx=)
    returns the initial state; boundary(y_start,y_end,parameters,ctx=) returns one
    residual per parameter. Include normalization as a boundary residual, using an
    accumulated norm state when appropriate. Multiple shooting requires explicit
    internal nodes and state guesses, avoiding an unstable full-interval guess.
    """
    from .sensitivity import solve_sensitivities,matrix
    use_sens=any(v is not None for v in (sensitivity_rhs,initial_jacobian,boundary_jacobian))
    if use_sens and not all(callable(v) for v in (sensitivity_rhs,initial_jacobian,boundary_jacobian)):
        raise ValueError('sensitivity shooting requires sensitivity_rhs, initial_jacobian and boundary_jacobian callbacks')
    c=context(digits if digits<=15 else digits+20);api.check_abort()
    guesses=list(parameter_guess);np=len(guesses)
    if not guesses:raise ValueError('at least one shooting parameter required')
    if len(interval)!=2:raise ValueError('two interval endpoints required')
    a,b=[scalar(v,c) for v in interval];direction=1 if b>a else -1
    mesh=[a,*[scalar(v,c) for v in (nodes or ())],b]
    if any(direction*(y-x)<=0 for x,y in zip(mesh,mesh[1:])):raise ValueError('shooting nodes must be strictly ordered inside interval')
    seed=[scalar(v,c) for v in guesses];n=factory(seed,ctx=c).dimension
    if nodes:
        if state_guesses is None or len(state_guesses)!=len(nodes) or any(len(v)!=n for v in state_guesses):raise ValueError('one full state guess per internal node required')
    elif state_guesses:raise ValueError('state guesses require internal nodes')
    atol=c.mpf(10)**(-max(3,digits-5)) if residual_tolerance is None else scalar(residual_tolerance,c)
    if not c.isfinite(atol) or atol<=0:raise ValueError('positive boundary residual tolerance required')
    options=dict(ode_options or {});options.setdefault('rtol',c.mpf(10)**(-digits+2));options.setdefault('atol',c.mpf(10)**(-digits+2))
    def point(x,ctx):return from_point(x,digits,ctx)
    flows=0
    def integrate(system,left,right,y,ctx):
        nonlocal flows
        flows+=1
        sol=solve_ivp(system,(point(left,ctx),point(right,ctx)),[point(v,ctx) for v in y],digits=digits,**options)
        if not sol.complete or sol.reason!='end_of_interval':raise NumericalPrecisionError('shooting flow incomplete: '+sol.reason)
        return sol
    cached=[None,None]
    def evaluate(unknown,ctx,keep=False,jac=False):
        api.check_abort()
        key=(ctx.prec,tuple(unknown))
        if use_sens and cached[0]==key:
            solutions,bc,continuity,J=cached[1]
            return J if jac else (solutions,bc,continuity) if keep else bc+continuity
        params=list(unknown[:np]);system=factory(params,ctx=ctx);start=list(initial_state(params,ctx=ctx))
        if system.dimension!=n or len(start)!=n:raise ValueError('shooting dimension changed')
        internal=[list(unknown[np+j*n:np+(j+1)*n]) for j in range(len(mesh)-2)]
        starts=[start,*internal];solutions=[];continuity=[]
        if use_sens:
            seed=matrix(initial_jacobian(params,ctx=ctx),n,np,ctx,digits)
        for j,y in enumerate(starts):
            if use_sens:
                nonlocal flows
                flows+=1
                sol=solve_sensitivities(system,(point(mesh[j],ctx),point(mesh[j+1],ctx)),[point(v,ctx) for v in y],
                    parameters=tuple(range(np)),initial_state=True,
                    initial_jacobian=[[point(v,ctx) for v in row] for row in seed] if j==0 else [[0]*np for _ in range(n)],
                    parameter_jacobian=lambda t,y,ctx:sensitivity_rhs(t,y,params,ctx=ctx),digits=digits,**options)
                if not sol.complete or sol.reason!='end_of_interval':raise NumericalPrecisionError('shooting sensitivity flow incomplete: '+sol.reason)
            else:sol=integrate(system,mesh[j],mesh[j+1],y,ctx)
            solutions.append(sol)
            end=sol._values(sol._end)
            if j<len(internal):continuity.extend(u-v for u,v in zip(end,internal[j]))
        bc=list(boundary(start,end,params,ctx=ctx))
        if len(bc)!=np:raise ValueError('one boundary/normalization residual per parameter required')
        if use_sens:
            pieces=boundary_jacobian(start,end,params,ctx=ctx)
            if len(pieces)!=3:raise ValueError('boundary_jacobian returns (dB/dstart,dB/dend,dB/dparameters)')
            Ba,Bb,Bp=[matrix(v,np,k,ctx,digits) for v,k in zip(pieces,(n,n,np))]
            tangent=[]
            for sol in solutions:
                raw=sol.augmented._values(sol._end)[n:]
                tangent.append([raw[i*(np+n):(i+1)*(np+n)] for i in range(n)])
            J=[[ctx.zero]*dim for _ in range(dim)]
            for i in range(np):
                for k in range(np):J[i][k]=Bp[i][k]+sum(Ba[i][l]*seed[l][k]+Bb[i][l]*tangent[-1][l][k] for l in range(n))
                if internal:
                    for k in range(n):J[i][np+(len(internal)-1)*n+k]=sum(Bb[i][l]*tangent[-1][l][np+k] for l in range(n))
            for j in range(len(internal)):
                for i in range(n):
                    row=np+j*n+i
                    for k in range(np):J[row][k]=tangent[j][i][k]
                    if j:
                        for k in range(n):J[row][np+(j-1)*n+k]=tangent[j][i][np+k]
                    J[row][np+j*n+i]-=1
            cached[:]=[key,(solutions,bc,continuity,J)]
            if jac:return J
        return (solutions,bc,continuity) if keep else bc+continuity
    unknown=guesses+[v for row in (state_guesses or ()) for v in row];dim=len(unknown)
    function=NumericFunction(lambda *xs,ctx:evaluate(xs,ctx),dimension=dim,shape=(dim,),precision='arbitrary',
                             jacobian=(lambda *xs,ctx:evaluate(xs,ctx,jac=True)) if use_sens else None)
    root=find_root(function,initial=unknown,digits=digits,residual_atol=atol,residual_rtol=0,
                   atol=atol,rtol=atol,max_iterations=max_iterations,max_evaluations=max(2000,dim*100*max_iterations))
    values=[scalar(v,c) for v in (root.root.values if isinstance(root.root,NumericArray) else [root.root])]
    solutions,bc,continuity=evaluate(values,c,True)
    bn=max(map(abs,bc),default=c.zero);cn=max(map(abs,continuity),default=c.zero)
    # Measured finite-perturbation amplification, not a rigorous condition bound.
    amplification=c.zero;system=factory(values[:np],ctx=c)
    for sol in solutions:
        if use_sens:
            flat=sol.augmented._values(sol._end)[n:]
            amplification=max(amplification,max(abs(flat[i*(np+n)+np+k]) for i in range(n) for k in range(n)))
            continue
        start=[scalar(v,c) for v in sol.initial];end=sol._values(sol._end)
        for k in range(n):
            h=c.mpf(10)**(-max(3,digits//3))*max(1,abs(start[k]));perturbed=list(start);perturbed[k]+=h
            trial=integrate(system,sol._start,sol._end,perturbed,c)
            delta=[abs(u-v)/h for u,v in zip(trial._values(trial._end),end)]
            amplification=max(amplification,max(delta,default=c.zero))
    ok=root.converged and bn<=atol and cn<=atol and amplification<=max_amplification
    reason='converged' if ok else ('ill_conditioned_flow: add shooting nodes' if amplification>max_amplification else 'boundary_or_root_failure: '+root.reason)
    result=ShootingResult(NumericArray((np,),tuple(point(v,c) for v in values[:np])),tuple(solutions),root,ok,reason,
                          c.nstr(bn,digits),c.nstr(cn,digits),c.nstr(amplification,10),digits,flow_integrations=flows,
                          jacobian_method="forward sensitivities" if use_sens else "finite differences")

    return result
