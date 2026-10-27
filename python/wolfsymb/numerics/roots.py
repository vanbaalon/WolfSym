"""Local nonlinear roots with independent residual/step tests; no completeness or enclosure claim."""
from dataclasses import dataclass
import time
from ..errors import UnsupportedDomainError, TimeBudgetExceeded
from .. import api
from .options import NumericOptions
from .values import context,scalar,from_point,NumericArray,NumericValue
from .functions import numeric_function,NumericFunction


@dataclass(frozen=True)
class RootResult:
    root: object
    converged: bool
    reason: str
    residual_norm: str
    step_norm: str
    iterations: int
    evaluations: int
    condition_estimate: str | None
    derivative_method: str
    working_digits: int
    bracket: tuple | None = None
    certified: bool = False
    accuracy_digits: int | None = None
    linear_solver: str | None = None
    linear_refinements: int = 0


class _EvaluationLimit(Exception):pass


def find_root(function, variables=None, initial=None, *, bracket=None, options=None, digits=15,
              atol=None, rtol=None, residual_atol=None, residual_rtol=0,
              max_iterations=100, max_evaluations=2000, complex_mode='auto', method='auto', linear_solver='auto', observer=None):
    """Solve locally. Scalar brackets are real; systems use damped Newton with NumPy/mpmath solves.

    Initial guesses locate a root, so machine guesses are allowed at higher working precision.
    Function parameters and interpolation data retain their own precision contracts.
    A small step without an acceptable residual is stagnation, never success.
    observer(event) requires explicit unbracketed method='newton'; it selects the
    portable iteration loop rather than the opaque native scalar implementation.
    Events are immutable diagnostics; ordinary return types remain unchanged.
    """
    from .observers import validate_observer, emit
    validate_observer(observer)
    if observer is not None and (method != 'newton' or bracket is not None):
        raise UnsupportedDomainError('root observers require explicit unbracketed method="newton" (portable loop)')
    opts=options or NumericOptions(digits,atol,rtol,residual_atol,residual_rtol,max_iterations,max_evaluations)
    requested_method=method
    if linear_solver not in ('auto','dense','mixed','sparse'):raise ValueError('linear_solver must be auto, dense, mixed or sparse')
    if method not in ('auto','newton','halley','itp','bisect','brent','toms748'):raise ValueError('unknown local root method')
    if bracket is None and method not in ('auto','newton','halley'):raise ValueError('this method requires a bracket')
    if bracket is not None and method=='halley':raise UnsupportedDomainError('Halley currently requires an unbracketed real scalar expression')
    if method in ('brent','toms748') and opts.digits>15:raise UnsupportedDomainError('SciPy bracket methods support machine precision only')
    if complex_mode not in ('auto','holomorphic','split'):raise ValueError('complex_mode must be auto, holomorphic or split')
    fn=numeric_function(function,variables)
    if observer is None and bracket is None and requested_method in ('auto','newton','halley') and complex_mode!='split' and fn.domain is None:
        from .native import real_program
        from .interpolation import _native_argument
        program=real_program(fn,opts.digits)
        if program is not None and initial is not None:
            guess=initial
            if isinstance(guess,(list,tuple)):
                if len(guess)!=1:raise ValueError('provide one initial value per variable')
                guess=guess[0]
            native_ctx=context(opts.digits+20,shared=True)
            try:point=_native_argument(guess,native_ctx)
            except UnsupportedDomainError:
                if requested_method=='halley':raise
            else:
                default='1e-'+str(max(1,opts.digits-3))
                args=[point]+[default if v is None else _native_argument(v,native_ctx) for v in (opts.atol,opts.rtol,opts.residual_atol,opts.residual_rtol)]
                api.check_abort()
                local_method='halley' if requested_method=='halley' else 'newton'
                root,step,residual,reason,iteration,count=program.local(args,opts.max_iterations,opts.max_evaluations,local_method)
                api.check_abort()
                return RootResult(NumericValue(root,digits=opts.digits,source='local root estimate; accuracy unproved'),
                                  reason=='residual_and_step',reason,residual,step,iteration,count,None,
                                  'native Taylor '+local_method,opts.digits)
    if requested_method=='halley':
        raise UnsupportedDomainError('Halley requires a supported native real scalar expression, an initial point, and no explicit domain or complex split')
    if bracket is not None and complex_mode!='split' and fn.domain is None and (requested_method in ('itp','bisect') or requested_method=='auto'):
        from .native import real_program
        from .interpolation import _native_argument
        program=real_program(fn,opts.digits)
        if program is not None:
            if len(bracket)!=2:raise ValueError('bracket requires two endpoints')
            guess=initial
            if isinstance(guess,(list,tuple)):
                if len(guess)!=1:raise ValueError('provide one initial value per variable')
                guess=guess[0]
            native_ctx=context(opts.digits+20,shared=True)
            default='1e-'+str(max(1,opts.digits-3))
            args=[_native_argument(v,native_ctx) for v in bracket]
            args.extend(default if v is None else _native_argument(v,native_ctx) for v in (opts.atol,opts.rtol,opts.residual_atol,opts.residual_rtol))
            args.append('' if guess is None else _native_argument(guess,native_ctx))
            api.check_abort()
            algorithm='bisect' if requested_method=='bisect' else 'itp'
            root,lo,hi,step,residual,threshold,reason,iteration,count=program.bracket(args,opts.max_iterations,opts.max_evaluations,algorithm)
            api.check_abort()
            return RootResult(NumericValue(root,digits=opts.digits,source='local root estimate; accuracy unproved'),
                              reason in ('endpoint_root','residual_and_bracket'),reason,residual,step,iteration,count,None,
                              'native nfloat '+algorithm,opts.digits,(lo,hi))
    ctx=context(opts.digits if opts.digits<=15 else opts.digits+20,shared=fn._expressions is not None)
    at,rt,ft,fr=opts.tolerances(ctx)
    remaining=api._core.deadline_remaining()
    deadline=None if remaining==-1 else time.monotonic()+remaining
    count=0
    xs=[scalar(v,ctx) for v in (initial if isinstance(initial,(list,tuple)) else [initial])] if initial is not None else []
    if bracket is not None:
        if fn.dimension!=1 or fn.shape:raise ValueError('a bracket requires a real scalar function')
        if len(bracket)!=2:raise ValueError('bracket requires two endpoints')
        lo,hi=[scalar(v,ctx) for v in bracket]
        if ctx.im(lo) or ctx.im(hi) or not lo<hi:raise ValueError('bracket endpoints must be increasing real values')
        if not xs:xs=[(lo+hi)/2]
        if len(xs)!=1 or ctx.im(xs[0]) or not lo<=xs[0]<=hi:raise ValueError('initial point is outside the bracket')
    if len(xs)!=fn.dimension:raise ValueError('provide one initial value per variable')
    fn._check(xs,opts.digits,ctx)
    output_count=1 if not fn.shape else fn.shape[0]
    if output_count!=fn.dimension:raise ValueError('local systems must be square')
    original_fn=fn;original_dimension=fn.dimension
    split=complex_mode=='split' or (complex_mode=='auto' and any(ctx.im(x) for x in xs) and not fn.holomorphic)
    if complex_mode=='holomorphic' and not fn.holomorphic:
        raise UnsupportedDomainError('holomorphic mode requires an explicitly holomorphic function')
    if split:
        n=len(xs);base=fn
        def unpack(v):return [ctx.mpc(v[k],v[n+k]) for k in range(n)]
        def callback(*v,ctx):
            out=base._values(unpack(v),ctx,opts.digits)
            return [ctx.re(x) for x in out]+[ctx.im(x) for x in out]
        fn=NumericFunction(callback,dimension=2*n,shape=(2*n,),precision='arbitrary')
        xs=[ctx.re(x) for x in xs]+[ctx.im(x) for x in xs]
    else:
        unpack=lambda v:v
    residual=ctx.inf;step=ctx.inf;condition=None;method=fn.derivative_method;iteration=0;reason='iteration_limit';converged=False
    selected_solver=None;linear_refinements=0
    def check_limits():
        api.check_abort()
        if deadline is not None and time.monotonic()>=deadline:
            raise TimeBudgetExceeded("numerical root solve exceeded its time limit")

    def evaluate(v):
        nonlocal count
        if count>=opts.max_evaluations:raise _EvaluationLimit
        count+=1
        check_limits()
        out=fn._values(v,ctx,opts.digits)
        check_limits()
        if bracket is not None and ctx.im(out[0]):raise UnsupportedDomainError('bracket function returned a complex value')
        return out
    norm=lambda v:max(map(abs,v),default=ctx.mpf(0))
    def matrix_solve(j,b):
        nonlocal selected_solver,linear_refinements
        if hasattr(j,'tocsc') or len(b)>=3:
            from .linear import solve_step
            result,condition,selected_solver,refinements=solve_step(j,b,ctx,opts.digits,linear_solver)
            linear_refinements+=refinements
            return result,condition
        if len(b)==1:
            if j[0][0]==0:raise ZeroDivisionError("singular scalar derivative")
            return [b[0]/j[0][0]],1
        if len(b)==2:
            # Partial-pivoted 2x2 elimination; avoid matrix allocation and a second
            # factorization solely for the condition estimate on tiny systems.
            a,c=j[0];d,e=j[1];f,g=b
            norm_a=max(abs(a)+abs(c),abs(d)+abs(e))
            inverse_numerator=max(abs(e)+abs(c),abs(d)+abs(a))
            if abs(d)>abs(a):a,c,d,e,f,g=d,e,a,c,g,f
            if a==0:raise ZeroDivisionError('singular Jacobian')
            ratio=d/a;u=e-ratio*c
            if u==0:raise ZeroDivisionError('singular Jacobian')
            y=(g-ratio*f)/u;x=(f-c*y)/a
            return [x,y],norm_a*inverse_numerator/abs(a*u)
    def jacobian(v):
        # Count finite-difference calls in the same evaluation budget.
        if fn.derivative_method=='central difference (estimated error)' or split:
            n=len(v);out_count=fn.shape[0] if fn.shape else 1
            j=[[ctx.mpf(0)]*n for _ in range(out_count)];err=ctx.mpf(0)
            for k in range(n):
                h=ctx.eps**(ctx.mpf(1)/3)*max(1,abs(v[k]));est=[]
                for h1 in (h,h/2):
                    plus=list(v);minus=list(v);plus[k]+=h1;minus[k]-=h1
                    a=evaluate(plus);b=evaluate(minus);est.append([(u-w)/(2*h1) for u,w in zip(a,b)])
                for i in range(out_count):j[i][k]=est[1][i];err=max(err,abs(est[0][i]-est[1][i]))
            return j,'central difference',err
        result=fn._jacobian(v,ctx,opts.digits,evaluate=evaluate,sparse=linear_solver=='sparse' or linear_solver=='auto' and len(v)>=32)
        return result.values,result.method,result.error_estimate
    try:
        if bracket is not None and requested_method in ('itp','bisect'):
            from .native import itp_bracket
            algorithm='bisect' if requested_method=='bisect' else 'itp'
            fn._check([lo],opts.digits,ctx);fn._check([hi],opts.digits,ctx)
            root,lo,hi,step,residual,threshold,reason,iteration=itp_bracket(evaluate,ctx,lo,hi,at,rt,ft,fr,opts.max_iterations,algorithm)
            xs=[root];method='portable '+algorithm
            converged=reason in ('endpoint_root','residual_and_bracket')
        elif bracket is not None:
            flo=evaluate([lo])[0];fhi=evaluate([hi])[0]
            threshold=ft+fr*max(abs(flo),abs(fhi))
            if flo*fhi>0:raise ValueError('bracket endpoints must have opposite signs')
            if flo==0 or fhi==0:
                xs=[lo if flo==0 else hi];residual=ctx.mpf(0);step=ctx.mpf(0);converged=True;reason='endpoint_root'
            elif opts.digits<=15 and requested_method!='newton':
                try:from scipy.optimize import brentq,toms748
                except ImportError as exc:raise UnsupportedDomainError('machine bracket solving requires scipy') from exc
                solver=toms748 if requested_method=='toms748' else brentq
                value,info=solver(lambda v:float(evaluate([v])[0]),float(lo),float(hi),xtol=max(float(at),5e-324),
                                 rtol=max(float(rt),4*2.220446049250313e-16),maxiter=opts.max_iterations,full_output=True,disp=False)
                xs=[value];iteration=info.iterations;residual=abs(evaluate(xs)[0]);step=at+rt*abs(value)
                converged=bool(info.converged and residual<=threshold)
                reason='residual_and_bracket' if converged else ('residual_not_met' if info.converged else 'iteration_limit')
                method='SciPy TOMS 748' if requested_method=='toms748' else 'SciPy Brent'
            else:
                # Safeguarded Newton, with bisection when a derivative is unavailable or leaves the bracket.
                for iteration in range(1,opts.max_iterations+1):
                    f=evaluate(xs)[0];residual=abs(f)
                    if f*flo>0:lo,flo=xs[0],f
                    else:hi,fhi=xs[0],f
                    if residual<=threshold and (step<=at+rt*abs(xs[0]) or hi-lo<=at+rt*abs(xs[0]) or f==0):
                        converged=True;reason='residual_and_bracket';break
                    candidate=(lo+hi)/2
                    if original_fn.derivative_method!='central difference (estimated error)':
                        j,method,_=jacobian(xs)
                        if j[0][0]!=0:
                            newton=xs[0]-f/j[0][0]
                            if not ctx.im(newton) and lo<newton<hi:candidate=newton
                    step=abs(candidate-xs[0]);xs=[candidate]
                residual=abs(evaluate(xs)[0])
        else:
            f=evaluate(xs);initial_residual=norm(f);threshold=ft+fr*initial_residual
            if observer is not None:
                emit(observer,ctx,opts.digits,'root','initial',0,count,point=unpack(xs),estimate=(initial_residual,))
            for iteration in range(1,opts.max_iterations+1):
                residual=norm(f)
                j,method,jerror=jacobian(xs)
                try:delta,condition=matrix_solve(j,[-v for v in f])
                except (ZeroDivisionError,ValueError) as exc:
                    reason='singular_jacobian';break
                except Exception as exc:
                    # NumPy LinAlgError has no common superclass with mpmath's singular error.
                    if type(exc).__name__!='LinAlgError':raise
                    reason='singular_jacobian';break
                if not ctx.isfinite(condition) or condition>1/ctx.sqrt(ctx.eps):
                    reason='ill_conditioned_jacobian';break
                if jerror is not None and jerror>=max(abs(v) for row in j for v in row):
                    reason='unreliable_numerical_jacobian';break
                step=norm(delta)
                if residual<=threshold and step<=at+rt*norm(xs):
                    converged=True;reason='residual_and_step';break
                lam=ctx.mpf(1);accepted=False
                for _ in range(32):
                    trial=[x+lam*d for x,d in zip(xs,delta)]
                    try:new=evaluate(trial)
                    except (UnsupportedDomainError,ValueError,OverflowError,ZeroDivisionError):
                        lam/=2;continue
                    if norm(new)<residual:
                        xs,f=trial,new;step*=lam;accepted=True;break
                    lam/=2
                if not accepted:
                    reason='stagnation';break
                if observer is not None:
                    emit(observer,ctx,opts.digits,'root','accepted',iteration,count,point=unpack(xs),estimate=(norm(f),))
            residual=norm(evaluate(xs))
    except (ZeroDivisionError, OverflowError):
        if bracket is None:raise
        reason='nonfinite_bracket';converged=False
    except _EvaluationLimit:
        reason='evaluation_limit';converged=False
    vals=unpack(xs)
    converted=tuple(from_point(v,opts.digits,ctx,source='local root estimate; accuracy unproved') for v in vals)
    if converged:
        # Validate the point we actually return, after decimal serialization. Guard
        # digits can otherwise hide failure to meet a tolerance below output precision.
        rounded=[scalar(v,ctx) for v in converted]
        rounding_step=norm([a-b for a,b in zip(rounded,vals)])
        point=([ctx.re(v) for v in rounded]+[ctx.im(v) for v in rounded]) if split else rounded
        try:
            residual=norm(evaluate(point))
            if residual>threshold or rounding_step>at+rt*norm(rounded):
                reason='output_precision_limit';converged=False
            step=max(step,rounding_step)
        except _EvaluationLimit:
            reason='evaluation_limit';converged=False
        except (UnsupportedDomainError,ZeroDivisionError,OverflowError):
            reason='output_precision_limit';converged=False;residual=ctx.inf
    root=converted[0] if original_dimension==1 else NumericArray((original_dimension,),converted)
    if observer is not None:
        emit(observer,ctx,opts.digits,'root','finished',iteration,count,
             point=[scalar(v,ctx) for v in converted],estimate=(residual,),reason=reason)
    return RootResult(root,converged,reason,ctx.nstr(residual,opts.digits),ctx.nstr(step,opts.digits),iteration,count,
                      None if condition is None else ctx.nstr(condition,8),method,opts.digits,
                      tuple(ctx.nstr(x,opts.digits) for x in (lo,hi)) if bracket is not None else None,
                      linear_solver=selected_solver,linear_refinements=linear_refinements)
