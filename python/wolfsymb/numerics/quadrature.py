"""Numerical observables with separate quadrature and source-error evidence.

Exact scalar one-dimensional expressions reuse integrate_numeric. Point callbacks,
iterated integration and cubature are estimates, never certified by point sampling.
"""
from dataclasses import dataclass, field
from fractions import Fraction
from math import isfinite as math_isfinite
from .. import api
from ..errors import UnsupportedDomainError, NumericalPrecisionError
from .values import context, scalar, input_precision, from_point, NumericArray
from .functions import NumericFunction


@dataclass(frozen=True)
class Contour:
    variable: object
    path: object
    parameter: object
    start: object
    end: object


@dataclass
class QuadratureResult:
    value: object
    converged: bool
    reason: str
    working_digits: int
    method: str
    quadrature_error: str | None = None
    inner_error: str | None = '0'
    source_error: str | None = None
    interpolation_error: str | None = None
    truncation_error: str | None = '0'
    total_error: str | None = None
    accuracy_met: bool = False
    certified: bool = False
    evaluations: int | None = 0
    subintervals: int | None = 0
    failed_regions: list = field(default_factory=list)
    evidence: list = field(default_factory=list)


class _Limit(Exception):pass


def _bound(v,c):
    if str(v) in ('oo','inf','Infinity'):return c.inf
    if str(v) in ('-oo','-inf','-Infinity'):return -c.inf
    return scalar(v,c)


def _check_precision(items,digits):
    for v in items:
        if str(v) in ('oo','-oo','inf','-inf'):continue
        p=input_precision(v)
        if p is not None and p<digits:raise UnsupportedDomainError('quadrature cannot promote input precision')


def _rational_poles(f,x,a,b,c):
    """Known rational poles only. Unknown nonrational singularities stay explicit risk."""
    from ..integration import _real_roots
    n,d=api.fraction(api.together(f))
    if x not in api.free_symbols(d):return [],n,d
    try:api.coefficients(n,[x]);api.coefficients(d,[x])
    except UnsupportedDomainError:return None,n,d
    if not c.isfinite(a) or not c.isfinite(b):return None,n,d
    roots=_real_roots(d,x,api.number(Fraction(str(min(a,b)))),api.number(Fraction(str(max(a,b)))))
    return roots,n,d


def nintegrate(function, *ranges, digits=15, method='auto', atol=None, rtol=None,
               max_evaluations=100000, max_subdivisions=1000, max_degree=8,
               principal_value=False, poles=(), oscillation=None, inner_atol=None,
               source_error=None, interpolation_error=None, truncation_error=0, observer=None):
    """Integrate over 1..3 iterators, outermost first; return error evidence.

    A range is (symbol,start,breakpoint,...,end); inner endpoints may depend on
    preceding symbols. Contour supplies an explicit symbolic path and Jacobian.
    oscillation=('sin'|'cos', frequency) integrates an amplitude times that weight.
    Error overrides are absolute contributions to the final integral, not densities.
    observer(event) requires explicit machine gauss-kronrod over one finite real
    iterator. It reports completed user segments, not internal adaptive panels;
    prefix error estimates exclude source error and are not certificates.
    """
    from .observers import validate_observer, emit
    validate_observer(observer)
    if observer is not None and (method != 'gauss-kronrod' or digits > 15 or len(ranges) != 1
                                 or principal_value or oscillation is not None or isinstance(ranges[0],Contour)):
        raise UnsupportedDomainError('quadrature observers require explicit machine gauss-kronrod on one finite real iterator')
    api.check_abort()
    if not isinstance(digits,int) or isinstance(digits,bool) or not 2<=digits<=200:raise ValueError('digits must be 2..200')
    for n in (max_evaluations,max_subdivisions,max_degree):
        if not isinstance(n,int) or isinstance(n,bool) or n<1:raise ValueError('positive integer work limits required')
    methods={'auto','arb','gauss-kronrod','tanh-sinh','gauss-legendre','cubature','oscillatory'}
    if method not in methods:raise UnsupportedDomainError('unsupported quadrature method: '+str(method))
    if method in ('gauss-kronrod','cubature') and digits>15:raise UnsupportedDomainError('selected backend is machine precision only')
    if method=='oscillatory' and oscillation is None:raise ValueError('oscillatory method requires an explicit sine/cosine weight')
    if not 1<=len(ranges)<=3:raise UnsupportedDomainError('one to three iterators required')
    c=context(digits if digits<=15 else digits+15)
    rt=c.mpf(10)**(-max(3,digits-5)) if rtol is None else scalar(rtol,c)
    at=rt if atol is None else scalar(atol,c)
    if any(c.im(v) or not c.isfinite(v) or v<0 for v in (at,rt)) or at+rt==0:raise ValueError('nonnegative tolerances, at least one positive, required')
    ia=(at if at else rt)/10 if inner_atol is None else scalar(inner_atol,c)
    if c.im(ia) or ia<=0 or not c.isfinite(ia):raise ValueError('positive inner absolute budget required')
    if digits<=15 and at<1e-14 and rt<1e-14:raise UnsupportedDomainError('requested machine tolerance is below the supported floor')
    contour=isinstance(ranges[0],Contour)
    if contour:
        if len(ranges)!=1 or not isinstance(function,api.Expr):raise UnsupportedDomainError('Contour requires one symbolic integrand')
        q=ranges[0]
        if q.variable.kind!='symbol' or q.parameter.kind!='symbol' or q.variable==q.parameter:raise ValueError('distinct contour variable and parameter symbols required')
        if api.free_symbols(q.path)-{q.parameter}:raise ValueError('unbound contour parameters')
        function=api.substitute(function,{q.variable:q.path})*api.diff(q.path,q.parameter)
        ranges=((q.parameter,q.start,q.end),)
    specs=[];variables=[]
    for spec in ranges:
        if not isinstance(spec,(tuple,list)) or len(spec)<3:raise ValueError('iterator is (symbol,start,...,end)')
        x,*points=spec
        if not isinstance(x,api.Expr) or x.kind!='symbol' or x in variables:raise ValueError('distinct iterator symbols required')
        for point in points:
            if isinstance(point,api.Expr) and api.free_symbols(point)-set(variables):raise ValueError('inner bounds can depend only on preceding variables')
            _check_precision([point],digits)
        specs.append(points);variables.append(x)
    original=function;automatic_points=[];known_source=0;known_interp=0
    if hasattr(function,'as_numeric_function') and not isinstance(function,NumericFunction):
        from .interpolation import InterpolatingFunction
        from .ode import ODESolution,ODEComponent
        if isinstance(function,InterpolatingFunction):
            known_source=function.error_info['source_error'];known_interp=function.error_info['interpolation_error'];automatic_points=list(function.knots[1:-1])
            # Interpolant metadata are uniform pointwise estimates. Convert in 1D.
            if len(specs)!=1:raise UnsupportedDomainError('interpolants require a one-dimensional range')
            length=abs(_bound(specs[0][-1],c)-_bound(specs[0][0],c))
            known_source=None if known_source is None else length*scalar(known_source,c)
            known_interp=None if known_interp is None else length*scalar(known_interp,c)
        elif isinstance(function,(ODESolution,ODEComponent)):
            sol=function if isinstance(function,ODESolution) else function.solution
            automatic_points=[from_point(z[1],sol.working_digits,sol._c) for z in sol.segments[:-1]]
            known_source=known_interp=None
        else:known_source=known_interp=None
        function=function.as_numeric_function()
    if isinstance(function,NumericFunction):f=function;known_source=None if original is function and f._expressions is None else known_source
    elif isinstance(function,(int,Fraction)) and not isinstance(function,bool):f=NumericFunction(api._as_expr(function),variables)
    elif isinstance(function,(api.Expr,list,tuple)):f=NumericFunction(function,variables)
    else:raise TypeError('wrap callbacks in NumericFunction with an explicit precision/shape contract')
    if f.dimension!=len(specs):raise ValueError('function dimension must match iterator count')
    if f._expressions is not None and tuple(variables)!=f.variables:
        f=NumericFunction([api.substitute(e,dict(zip(f.variables,variables))) for e in f._expressions] if f.shape else api.substitute(f._expressions[0],dict(zip(f.variables,variables))),variables,domain=f.domain)
    if f.precision_limit is not None and f.precision_limit<digits:raise UnsupportedDomainError('integrand source precision is below requested digits')
    result=QuadratureResult(None,False,'not_started',digits,method)
    def err(v):
        if v is None:return None
        z=scalar(v,c) if not hasattr(v,'_mpf_') else v
        if c.im(z) or not c.isfinite(z) or z<0:raise ValueError('error contributions must be finite nonnegative real values')
        return c.nstr(z,digits)
    result.source_error=err(known_source if source_error is None else source_error)
    result.interpolation_error=err(known_interp if interpolation_error is None else interpolation_error)
    result.truncation_error=err(truncation_error)
    def finish(vals,qe,ie=0,certified=False):
        # Include serialization rounding, even when a sampled rule reports zero.
        qe+=max(map(abs,vals),default=0)*c.mpf(10)**(1-digits)
        result.quadrature_error=err(qe);result.inner_error=err(ie)
        evidence=[result.quadrature_error,result.inner_error,result.source_error,result.interpolation_error,result.truncation_error]
        total=None if any(v is None for v in evidence) else sum(c.mpf(v) for v in evidence)
        result.total_error=err(total);goal=at+rt*max(map(abs,vals),default=0)
        result.converged=qe+ie<=goal
        result.reason='converged' if result.converged else 'quadrature_error_budget'
        result.accuracy_met=result.converged and total is not None and total<=goal
        result.certified=certified and result.converged and total is not None and all(c.mpf(v)==0 for v in evidence[1:])
        converted=tuple(from_point(v,digits,c,error=result.total_error,certified=result.certified,source='quadrature; separate error evidence') for v in vals)
        result.value=NumericArray(f.shape,converted) if f.shape else converted[0]
        if observer is not None:
            emit(observer,c,digits,'quadrature','finished',len(outer)-1,result.evaluations,
                 estimate=[scalar(v,c) for v in converted],error=scalar(result.quadrature_error,c),
                 interval=(outer[0],outer[-1]),reason=result.reason)
        return result
    def bounds(level,xs):
        points=[]
        for p in specs[level]:
            if isinstance(p,api.Expr) and api.free_symbols(p):
                points.append(NumericFunction(p,variables[:level])._values(xs,c,digits)[0])
            else:points.append(_bound(p,c))
        if any(c.isnan(v) for v in points):raise ValueError('NaN bounds')
        if len(points)>2 and not any(c.im(v) for v in points):
            sign=1 if points[-1]>points[0] else -1
            if any(sign*(b-a)<=0 for a,b in zip(points,points[1:])):raise ValueError('breakpoints must be strictly ordered')
        if level==0 and automatic_points:
            a,b=points[0],points[-1]
            points=sorted(set(points+[scalar(p,c) for p in automatic_points if min(a,b)<scalar(p,c)<max(a,b)]),reverse=b<a)
        return points
    outer=bounds(0,[])
    if observer is not None:
        if any(c.im(v) or not c.isfinite(v) for v in outer):
            raise UnsupportedDomainError('observed quadrature requires finite real endpoints')
        emit(observer,c,digits,'quadrature','initial',0,0,interval=(outer[0],outer[0]))
    expr=f._expressions[0] if f._expressions is not None and not f.shape and len(specs)==1 else None
    rational=None
    if expr is not None and not any(c.im(v) for v in outer):rational,_,_=_rational_poles(expr,variables[0],outer[0],outer[-1],c)
    if principal_value:
        if f.domain is not None:raise UnsupportedDomainError('PV subtraction requires an unrestricted symbolic function')
        if (max_evaluations,max_subdivisions,max_degree)!=(100000,1000,8):raise UnsupportedDomainError('PV Arb subtraction does not expose work-limit controls')
        if expr is None or len(outer)!=2 or rational is None or not all(c.isfinite(v) for v in outer):raise UnsupportedDomainError('PV supports rational expressions with simple interior poles on finite real intervals')
        found,num,den=_rational_poles(expr,variables[0],outer[0],outer[-1],c)
        if not found:raise UnsupportedDomainError('PV requires a simple interior rational pole')
        if poles and set(map(api._as_expr,poles))!=set(found):raise UnsupportedDomainError('declared PV poles must match all interior rational poles')
        x=variables[0];regular=expr;correction=api.number(0)
        for p in found:
            slope=api.substitute(api.diff(den,x),{x:p})
            if slope==0:raise UnsupportedDomainError('higher-order poles have no supported Cauchy PV')
            residue=api.substitute(num,{x:p})/slope
            regular=api.together(regular-residue/(x-p))
            a,b=map(api._as_expr,(specs[0][0],specs[0][-1]))
            correction+=residue*api.log(api.modulus((b-p)/(a-p)))
        if method not in ('auto','arb') or oscillation is not None:raise UnsupportedDomainError('PV subtraction requires auto/arb without oscillation')
        inner=nintegrate(regular,ranges[0],digits=digits,method='arb',atol=at,rtol=rt)
        if not inner.converged:return inner
        value=scalar(inner.value,c)+scalar(correction,c)
        qe=c.mpf(inner.quadrature_error)+max(1,abs(value))*c.mpf(10)**(1-digits)
        result.method='principal-value subtraction';result.evaluations=None;result.subintervals=inner.subintervals
        result.evidence.append('Simple rational poles subtracted; analytic residue*log distance correction. Symmetric exclusion at each pole, not an ordinary improper integral.')
        return finish([value],qe)
    if poles:raise ValueError('poles require principal_value=True')
    if rational:raise UnsupportedDomainError('ordinary improper integral has interior poles; principal value must be requested explicitly')
    # Exact polynomial moments avoid a costly nest of numerical point solves.
    # Every bound and substitution stays symbolic until one enclosing evaluation.
    if method=='auto' and len(specs)>1 and f._expressions is not None and f.domain is None and all(len(p)==2 for p in specs):
        try:
            expressions=list(f._expressions)
            for x,points in reversed(list(zip(variables,specs))):
                a,b=map(api._as_expr,points);lowered=[]
                for e in expressions:
                    terms=api.coefficients(e,[x])
                    if any(k[0]<0 for k in terms):raise UnsupportedDomainError('nonpolynomial moment')
                    lowered.append(sum(co*(b**(k[0]+1)-a**(k[0]+1))/(k[0]+1) for k,co in terms.items()))
                expressions=lowered;api.check_abort()
            balls=[api.evaluate(e,backend='arb',digits=digits+10) for e in expressions]
        except (UnsupportedDomainError,ValueError,TypeError):pass
        else:
            vals=[scalar(b,c) for b in balls];qe=max(scalar(b.radius_exact,c) for b in balls)
            qe+=max(1,*map(abs,vals))*c.mpf(10)**(1-digits)
            result.method='exact polynomial moments';result.evaluations=0;result.subintervals=0
            result.evidence.append('All iterated polynomial moments and bounds reduced exactly before one Arb evaluation.')
            return finish(vals,qe,certified=all(b.certified for b in balls))
    # The established expression backend owns enclosure-preserving transforms.
    native_budget=(max_evaluations,max_subdivisions,max_degree)==(100000,1000,8)
    if method=='arb' and not native_budget:raise UnsupportedDomainError('native Arb quadrature does not expose work-limit controls')
    use_arb=method=='arb' or method=='auto' and expr is not None and f.domain is None and oscillation is None and native_budget
    if use_arb:
        if f.domain is not None:raise UnsupportedDomainError('explicit Arb quadrature cannot enforce a NumericFunction point-domain contract; use auto')
        if expr is None or oscillation is not None:raise UnsupportedDomainError('Arb route requires a scalar 1D expression without weighted oscillation')
        from ..integration import integrate_numeric
        result.method='arb';result.evaluations=None;result.subintervals=len(outer)-1
        real=Fraction(0);imag=Fraction(0);radius=Fraction(0);certified=True
        for a,b in zip(specs[0],specs[0][1:]):
            api.check_abort()
            try:ball=integrate_numeric(expr,variables[0],a,b,digits=digits+5)
            except NumericalPrecisionError as exc:
                result.reason=str(exc);result.failed_regions.append((str(a),str(b)));return result
            if ball.radius_exact is None:
                result.reason='unbounded_enclosure';result.failed_regions.append((str(a),str(b)));return result
            # Sum exported centers and radii exactly: large cancelling segments
            # must not acquire an unreported floating-point summation error.
            real+=Fraction(ball.real);imag+=Fraction(ball.imag);radius+=ball.radius_exact
            certified=certified and ball.certified
        vals=scalar(real,c)+c.j*scalar(imag,c);error=scalar(radius,c)
        error+=max(1,abs(vals))*c.mpf(10)**(1-digits)
        result.evidence.append('Backend evaluation/subdivision counts and work limits are unavailable for native integrate_numeric; cancellation is cooperative between segments.')
        return finish([vals],error,certified=certified)
    result.method=('gauss-kronrod' if digits<=15 else 'tanh-sinh') if method=='auto' else method
    cache={};region=[]
    def evaluate(xs):
        api.check_abort()
        key=(c.prec,tuple(xs))
        if key in cache:return cache[key]
        if result.evaluations>=max_evaluations:raise _Limit('evaluation_limit')
        result.evaluations+=1
        out=f._values(xs,c,digits)
        if len(cache)>=4096:cache.clear()
        cache[key]=out
        return out
    def integrate1(fun,points,tolerance):
        api.check_abort();region[:]=[str(v) for v in points]
        if result.subintervals+len(points)-1>max_subdivisions:raise _Limit('subinterval_limit')
        result.subintervals+=len(points)-1
        if digits<=15 and result.method not in ('tanh-sinh','gauss-legendre'):
            import numpy as np
            from scipy.integrate import quad
            value=None;error=0
            for segment,(a,b) in enumerate(zip(points,points[1:]),1):
                if a==b:continue
                complex_path=bool(c.im(a) or c.im(b));local={}
                if complex_path:
                    if not c.isfinite(a) or not c.isfinite(b):raise UnsupportedDomainError('infinite complex rays require explicit parameterization')
                    raw=lambda t:[v*(b-a) for v in fun(a+(b-a)*t)];lo,hi=0.,1.
                else:raw=fun;lo,hi=float(a),float(b)
                def fn(t):
                    if t not in local:
                        if len(local)>4096:local.clear()
                        local[t]=raw(t)
                    return local[t]
                sample=fn((lo+hi)/2 if math_isfinite(lo) and math_isfinite(hi) else lo+1 if math_isfinite(lo) else hi-1 if math_isfinite(hi) else 0.)
                vals=[];piece_error=0;panels=0
                for k in range(len(sample)):
                    parts=[];component_error=0
                    for component in (c.re,c.im):
                        out=quad(lambda t:float(component(fn(t)[k])),lo,hi,epsabs=float(tolerance)/(2*(len(points)-1)),epsrel=float(rt),limit=max_subdivisions,full_output=1)
                        if len(out)>3:raise _Limit('backend_nonconvergence: '+out[3])
                        parts.append(out[0]);component_error+=out[1];panels=max(panels,out[2]['last'])
                    vals.append(complex(*parts));piece_error=max(piece_error,component_error)
                result.subintervals+=max(0,panels-1)
                if result.subintervals>max_subdivisions:raise _Limit('subinterval_limit')
                value=vals if value is None else [a+b for a,b in zip(value,vals)];error+=piece_error
                if observer is not None:
                    emit(observer,c,digits,'quadrature','segment',segment,result.evaluations,
                         estimate=value,error=error,interval=(points[0],b))
            if value is None:value=[0*v for v in fun(points[0])]
            return [complex(v) if v.imag else float(v.real) for v in value],c.mpf(error)
        # mpmath's scalar rules share a local vector-value cache through evaluate.
        if digits<=15:raise UnsupportedDomainError('tanh-sinh/gauss-legendre require digits>15')
        sample=fun((points[0]+points[-1])/2 if all(c.isfinite(p) for p in (points[0],points[-1])) else c.one)
        vals=[];errors=[]
        for k in range(len(sample)):
            val,e=c.quad(lambda t:fun(t)[k],points,method='gauss-legendre' if result.method=='gauss-legendre' else 'tanh-sinh',maxdegree=max_degree,error=True)
            vals.append(val);errors.append(e)
        return vals,max(errors,default=c.zero)
    try:
        if oscillation is not None:
            if len(specs)!=1 or len(outer)!=2 or any(c.im(v) for v in outer):raise UnsupportedDomainError('weighted oscillation requires one real interval without breakpoints')
            if method not in ('auto','oscillatory'):raise UnsupportedDomainError('oscillation requires auto or oscillatory method')
            kind,omega=oscillation
            if kind not in ('sin','cos'):raise ValueError('oscillation weight must be sin or cos')
            _check_precision([omega],digits);omega=scalar(omega,c)
            if c.im(omega) or not c.isfinite(omega) or omega==0:raise ValueError('finite nonzero real frequency required')
            a,b=outer;sign=1 if b>a else -1;a,b=min(a,b),max(a,b)
            result.method='oscillatory'
            if a==b:return finish([0]*(f.shape[0] if f.shape else 1),0)
            if digits<=15:
                from scipy.integrate import quad
                vals=[];errors=[]
                for k in range(f.shape[0] if f.shape else 1):
                    parts=[]
                    for component in (c.re,c.im):
                        out=quad(lambda t:float(component(evaluate([t])[k])),float(a),float(b),weight=kind,wvar=float(omega),epsabs=float(at)/2,epsrel=float(rt),limit=max_subdivisions,limlst=max(3,max_subdivisions),full_output=1)
                        if len(out)>3:raise _Limit('oscillatory_nonconvergence: '+out[3])
                        parts.append(out[0]);errors.append(out[1]);result.subintervals+=out[2].get('last',out[2].get('lst',0))
                        if result.subintervals>max_subdivisions:raise _Limit('subinterval_limit')
                    vals.append(sign*(parts[0]+1j*parts[1]))
                return finish(vals,sum(errors))
            weight=c.sin if kind=='sin' else c.cos
            if c.isfinite(a) and c.isfinite(b):
                step=c.pi/abs(omega);count=int(c.ceil((b-a)/step))
                if count>max_subdivisions:raise _Limit('subinterval_limit')
                points=[a+(b-a)*k/count for k in range(count+1)]
                vals,e=integrate1(lambda t:[v*weight(omega*t) for v in evaluate([t])],points,at)
            else:
                if max_subdivisions!=1000 or max_degree!=8:raise UnsupportedDomainError('multiprecision infinite oscillation exposes evaluation limits, not subdivision/degree controls')
                vals=[];e=c.zero
                for k in range(f.shape[0] if f.shape else 1):
                    fn=lambda t:evaluate([t])[k]*weight(omega*t)
                    val=c.quadosc(fn,[a,b],omega=abs(omega))
                    with c.workdps(c.dps+10):ref=c.quadosc(fn,[a,b],omega=abs(omega))
                    vals.append(ref);e=max(e,abs(ref-val))
                e+=max(1,*map(abs,vals))*c.mpf(10)**(1-digits)
                result.subintervals=None
                result.evidence.append('Oscillatory infinite tail uses extrapolation and precision refinement; no rigorous tail bound.')
            return finish([sign*v for v in vals],e)
        if method=='cubature':
            if len(specs) not in (2,3) or any(len(s)!=2 or any(isinstance(p,api.Expr) and api.free_symbols(p) for p in s) for s in specs):raise UnsupportedDomainError('cubature supports constant rectangular 2D/3D bounds')
            import numpy as np
            from scipy.integrate import cubature
            bs=[bounds(i,[]) for i in range(len(specs))]
            region[:]=[tuple(map(str,s)) for s in bs]
            if any(c.im(p) for s in bs for p in s):raise UnsupportedDomainError('cubature requires real bounds')
            sign=math_product(1 if b>=a else -1 for a,b in bs)
            nout=f.shape[0] if f.shape else 1
            vectorized=_numpy_batch(f)
            def batch(xs):
                api.check_abort()
                if vectorized is not None and f.domain is None:
                    if result.evaluations+len(xs)>max_evaluations:raise _Limit('evaluation_limit')
                    result.evaluations+=len(xs);vals=vectorized(xs)
                    if not np.isfinite(vals).all():raise UnsupportedDomainError('cubature integrand returned nonfinite values')
                else:vals=np.asarray([evaluate(list(row)) for row in xs],dtype=complex)
                return np.concatenate((vals.real,vals.imag),axis=1)
            out=cubature(batch,[float(min(s)) for s in bs],[float(max(s)) for s in bs],rule='genz-malik',atol=float(at),rtol=float(rt),max_subdivisions=max_subdivisions)
            result.subintervals=out.subdivisions
            if out.status!='converged':raise _Limit('cubature_'+out.status)
            return finish([sign*complex(a,b) for a,b in zip(out.estimate[:nout],out.estimate[nout:])],max(out.error[:nout]+out.error[nout:]))
        nested_cache={}
        def nested(level,xs):
            key=(c.prec,level,tuple(xs))
            if key in nested_cache:return nested_cache[key]
            points=bounds(level,xs)
            if level==len(specs)-1:
                vals,e=integrate1(lambda t:evaluate(xs+[t]),points,at if level==0 else ia)
                if len(nested_cache)>4096:nested_cache.clear()
                nested_cache[key]=(vals,e,0)
                return vals,e,0
            def inner(t):
                vals,qe,ie=nested(level+1,xs+[t]);return [*vals,qe+ie]
            vals,e=integrate1(inner,points,at if level==0 else ia)
            nested_cache[key]=(vals[:-1],e,abs(vals[-1]))
            return nested_cache[key]
        vals,qe,ie=nested(0,[])
        if len(specs)>1:result.evidence.append('Inner estimated errors are integrated as an extra outer channel; none is a certified enclosure.')
        return finish(vals,qe,ie)
    except _Limit as exc:
        result.reason=str(exc);result.failed_regions.append(tuple(region));return result


def math_product(xs):
    out=1
    for x in xs:out*=x
    return out


def _numpy_batch(function):
    """Vectorize a bounded elementary symbolic DAG; otherwise use scalar adapters."""
    if function._expressions is None:return None
    import numpy as np
    from .functions import _walk
    nodes=list(dict.fromkeys(n for e in function._expressions for n in _walk(e)))
    positions={n:i for i,n in enumerate(nodes)};program=[]
    names={'exp':np.exp,'log':np.emath.log,'sin':np.sin,'cos':np.cos,'tan':np.tan,'sinh':np.sinh,'cosh':np.cosh,'sqrt':np.emath.sqrt,'abs':np.abs,'conjugate':np.conj,'re':np.real,'im':np.imag}
    c=context(15)
    for n in nodes:
        if n in function.variables:program.append(('input',function.variables.index(n)));continue
        if not api.free_symbols(n):program.append(('constant',complex(scalar(n,c))));continue
        args=[positions[x] for x in n.args]
        if n.kind in ('add','mul','pow'):program.append((n.kind,args));continue
        if n.kind=='call' and n.name in names and len(args)==1 and not n.head.orders:program.append(('call',(names[n.name],args[0])));continue
        return None
    outputs=[positions[e] for e in function._expressions]
    def evaluate(points):
        vals=[]
        for op,args in program:
            if op=='input':v=points[:,args]
            elif op=='constant':v=args
            elif op=='add':v=sum(vals[k] for k in args)
            elif op=='mul':v=math_product(vals[k] for k in args)
            elif op=='pow':v=np.emath.power(vals[args[0]],vals[args[1]])
            else:v=args[0](vals[args[1]])
            vals.append(v)
        return np.column_stack([np.broadcast_to(vals[i],(len(points),)) for i in outputs])
    return evaluate
