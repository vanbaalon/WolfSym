"""Real least squares: SVD linear fits and bounded machine nonlinear fits.

Uses existing SciPy LAPACK GELSD / trust-region reflective solvers; MP linear
fits use mpmath SVD. No normal equations or inferred statistical confidence bands.
"""
from dataclasses import dataclass, field
import math
from .. import api
from ..errors import UnsupportedDomainError
from .functions import NumericFunction
from .values import NumericArray, context, scalar, input_precision, from_point


def _variables(variables):
    out=(variables,) if isinstance(variables,api.Expr) else tuple(variables)
    if not out or len(set(out))!=len(out) or any(v.kind!='symbol' for v in out):raise ValueError('distinct parameter symbols required')
    return out


def _real(value,c,digits,*,locating=False):
    if digits==15 and type(value) is float:
        if not math.isfinite(value):raise ValueError('fitting requires finite real data')
        return value
    p=input_precision(value)
    if not locating and p is not None and p<digits:raise UnsupportedDomainError('fit cannot promote source-data precision')
    z=scalar(value,c)
    if c.im(z) or not c.isfinite(z):raise ValueError('fitting requires finite real data')
    return c.re(z)


@dataclass(frozen=True)
class LeastSquaresResult:
    point: tuple
    variables: tuple
    residuals: NumericArray
    residual_norm: object
    rank: int
    singular_values: tuple
    condition_number: str
    converged: bool
    reason: str
    evaluations: int
    derivative_method: str
    method: str
    working_digits: int
    optimality: object
    certified: bool = False
    global_certified: bool = False
    @property
    def rules(self):return dict(zip(self.variables,self.point))


def least_squares(residuals,variables,initial,*,bounds=None,digits=15,max_evaluations=1000,tol=1e-10):
    """Local real residual minimization, machine precision and box bounds only."""
    if digits!=15 or isinstance(digits,bool):raise UnsupportedDomainError('nonlinear least_squares currently requires digits=15')
    if not isinstance(max_evaluations,int) or isinstance(max_evaluations,bool) or max_evaluations<1:raise ValueError('positive evaluation budget required')
    vs=_variables(variables);n=len(vs);c=context(15)
    if hasattr(residuals,'as_numeric_function'):residuals=residuals.as_numeric_function()
    if not isinstance(residuals,NumericFunction):
        if callable(residuals):raise ValueError('wrap vector callbacks in NumericFunction with explicit dimension and shape')
        residuals=NumericFunction(residuals,vs)
    f=residuals
    if f.dimension!=n or len(f.shape)>1:raise ValueError('residual dimensions must match the parameters')
    x0=list(initial) if isinstance(initial,(tuple,list)) else [initial]
    if len(x0)!=n:raise ValueError('one initial value per parameter')
    x0=[_real(v,c,digits,locating=True) for v in x0]
    bnds=list(bounds) if bounds is not None else [(None,None)]*n
    if len(bnds)!=n or any(len(p)!=2 for p in bnds):raise ValueError('one bound pair per parameter')
    bnds=[tuple(_real(v,c,digits) if v is not None else None for v in pair) for pair in bnds]
    if f.domain is not None:
        bnds=[(max([v for v in (lo,_real(a,c,digits) if a is not None else None) if v is not None],default=None),
               min([v for v in (hi,_real(b,c,digits) if b is not None else None) if v is not None],default=None))
              for (lo,hi),(a,b) in zip(bnds,f.domain)]
    if any(lo is not None and hi is not None and lo>=hi for lo,hi in bnds):raise ValueError('bounds must have positive width')
    import numpy as np
    from scipy.optimize import least_squares as scipy_least_squares
    lower=[-np.inf if a is None else a for a,b in bnds];upper=[np.inf if b is None else b for a,b in bnds]
    tol=float(tol)
    if not np.isfinite(tol) or not 1e-14<=tol<1:raise ValueError('machine least-squares tol must be in [1e-14,1)')
    calls=0
    def fun(x):
        nonlocal calls
        api.check_abort();calls+=1
        return np.asarray([_real(v,c,digits) for v in f._values(list(x),c,digits)],dtype=float)
    supplied=f.derivative_method in ('symbolic','supplied')
    def jac(x):
        api.check_abort();raw=f._jacobian(list(x),c,digits).values
        if hasattr(raw,'toarray'):raw=raw.toarray()
        out=np.asarray(raw)
        if np.iscomplexobj(out) and np.any(out.imag):raise UnsupportedDomainError('real fit Jacobian required')
        return np.asarray(out.real,dtype=float)
    result=scipy_least_squares(fun,x0,jac=jac if supplied else '3-point',bounds=(lower,upper),
        method='trf',ftol=tol,xtol=tol,gtol=tol,max_nfev=max_evaluations)
    # Re-evaluate the returned point; diagnostics refer to the actual residual.
    point=tuple(from_point(x,digits,c) for x in result.x)
    r=fun([scalar(x,c) for x in point]);j=np.asarray(result.jac);s=np.linalg.svd(j,compute_uv=False)
    cutoff=np.finfo(float).eps*max(j.shape)*(s[0] if len(s) else 0)
    rank=int(sum(s>cutoff));condition=str(float(s[0]/s[-1])) if rank==n and len(s)>=n else 'inf'
    gradient=j.T@r;projected=gradient.copy()
    for i,(x,(lo,hi)) in enumerate(zip(result.x,bnds)):
        if lo is not None and x-lo<=tol*max(1,abs(x)) and gradient[i]>0:projected[i]=0
        if hi is not None and hi-x<=tol*max(1,abs(x)) and gradient[i]<0:projected[i]=0
    optimality=float(np.max(np.abs(projected)));good=bool(result.success and optimality<=max(tol*10,tol*np.linalg.norm(r)))
    return LeastSquaresResult(point,vs,
        NumericArray((len(r),),tuple(from_point(v,digits,c) for v in r)),from_point(float(np.linalg.norm(r)),digits,c),rank,
        tuple(from_point(v,digits,c) for v in s),condition,good,str(result.message),calls,
        f.derivative_method if supplied else 'bounded 3-point finite difference (estimated)','scipy-trf',digits,from_point(optimality,digits,c))


@dataclass(frozen=True)
class FitResult:
    point: tuple
    parameters: tuple
    residuals: NumericArray
    residual_norm: object
    weighted_residual_norm: object
    rank: int
    condition_number: str
    singular_values: tuple
    converged: bool
    reason: str
    method: str
    derivative_method: str
    working_digits: int
    error_info: dict
    _function: object = field(repr=False,compare=False)
    confidence_intervals: object = None
    certified: bool = False
    @property
    def rules(self):return dict(zip(self.parameters,self.point))
    @property
    def identifiable(self):return self.rank==len(self.parameters)
    def predict(self,x,*,digits=None):
        digits=self.working_digits if digits is None else digits
        if not isinstance(digits,int) or not 2<=digits<=self.working_digits:raise UnsupportedDomainError('cannot promote fit precision')
        c=context(digits if digits<=15 else digits+20)
        x=_real(x,c,digits);points=[scalar(v,c) for v in self.point]
        return from_point(self._function._values([x,*points],c,digits)[0],digits,c,source='fitted model; source/model error unproved')
    __call__=predict


def _design_values(design,xs,c,digits):
    """Prepare once; batch bounded real arithmetic without changing the DAG order."""
    from .functions import _walk_many,_lower_instructions,_compile_program
    if len(xs)<32:return [design._values([x],c,digits) for x in xs]
    expressions=design._expressions
    nodes=_walk_many(expressions,max_nodes=2048,max_edges=8192)
    instructions=None if nodes is None else _lower_instructions(nodes,design.variables,c)
    if instructions is None:return [design._values([x],c,digits) for x in xs]
    positions={e:i for i,e in enumerate(nodes)}
    program=_compile_program(instructions,c,tuple(positions[e] for e in expressions))
    vector=digits==15
    for kind,args in instructions:
        if kind=='constant':vector=vector and type(args) in (int,float) and math.isfinite(args)
        elif kind=='pow':
            op,value=instructions[args[1]]
            vector=vector and op=='constant' and type(value) in (int,float) and abs(value)<=32 and value==int(value)
        elif kind not in ('input','add','mul'):vector=False
    if vector:
        import numpy as np
        # Bound live intermediate arrays to roughly 8 MiB plus the design/output.
        batch=max(1,min(len(xs),1048576//max(1,len(nodes))))
        values=np.empty((len(xs),len(expressions)))
        for start in range(0,len(xs),batch):
            api.check_abort();stop=min(start+batch,len(xs))
            try:
                with np.errstate(divide='raise',invalid='raise',over='raise',under='ignore'):
                    columns=program([np.asarray(xs[start:stop],dtype=float)])
                    for k,column in enumerate(columns):values[start:stop,k]=column
            except (FloatingPointError,OverflowError,ZeroDivisionError):
                return [design._values([x],c,digits) for x in xs]
        if np.all(np.isfinite(values)):return values
        # Exceptional arithmetic must retain the original scalar diagnostics.
        return [design._values([x],c,digits) for x in xs]
    values=[]
    for x in xs:
        api.check_abort();row=[scalar(v,c) for v in program([x])]
        if any(not c.isfinite(v) for v in row):raise UnsupportedDomainError('numeric function returned a nonfinite value')
        values.append(row)
    return values


def _linear_residuals(fn,xs,ys,evaluated,solution,c,digits):
    if digits==15 and hasattr(evaluated,'shape'):
        # fsum remains per row: preserve cancellation handling in public residuals.
        return [math.fsum(v*p for v,p in zip(row[:-1],solution))+row[-1]-y for row,y in zip(evaluated.tolist(),ys)]
    return [c.fsum(v*p for v,p in zip(row[:-1],solution))+row[-1]-y for row,y in zip(evaluated,ys)]


def find_fit(data,model,parameters,variable,*,initial=None,bounds=None,digits=15,weights=None,
             max_evaluations=1000,tol=1e-10,source_error=None):
    """Fit y=model(x,parameters). Linear parameters use SVD; nonlinear fits are local."""
    if not isinstance(digits,int) or isinstance(digits,bool) or not 15<=digits<=200:raise ValueError('digits must be 15..200')
    if source_error is not None and _real(source_error,context(digits),digits,locating=True)<0:raise ValueError('source_error must be nonnegative')
    params=_variables(parameters)
    if not isinstance(variable,api.Expr) or variable.kind!='symbol' or variable in params:raise ValueError('one independent symbol distinct from parameters required')
    model=api._as_expr(model);fn=NumericFunction(model,(variable,*params));rows=list(data)
    if not rows or any(len(row)!=2 for row in rows):raise ValueError('fit data must be nonempty (x,y) rows')
    if len(rows)*len(params)>250000:raise UnsupportedDomainError('fit design exceeds the 250000-entry preparation budget')
    c=context(digits if digits<=15 else digits+20);xs=[_real(row[0],c,digits) for row in rows];ys=[_real(row[1],c,digits) for row in rows]
    unweighted=weights is None
    weights=[1]*len(rows) if unweighted else list(weights)
    if len(weights)!=len(rows):raise ValueError('one positive weight per sample required')
    ws=weights if unweighted else [_real(v,c,digits) for v in weights]
    if any(v<=0 for v in ws):raise ValueError('weights must be positive')
    coeff=[api.diff(model,p) for p in params];offset=api.substitute(model,{p:0 for p in params})
    linear=not any(set(params)&api.free_symbols(e) for e in coeff)
    if linear and api.expand(model-offset-sum(a*p for a,p in zip(coeff,params)))!=0:linear=False
    if linear and bounds is None:
        design=NumericFunction([*coeff,offset],(variable,))
        evaluated=_design_values(design,xs,c,digits)
        if digits==15 and hasattr(evaluated,'shape'):
            import numpy as np
            a=evaluated[:,:-1];b=np.asarray(ys)-evaluated[:,-1]
            if not unweighted:
                roots=np.sqrt(ws);a=a*roots[:,None];b=b*roots
        else:
            roots=[1]*len(rows) if unweighted else [c.sqrt(weight) for weight in ws]
            a=[[v*weight for v in row[:-1]] for row,weight in zip(evaluated,roots)]
            b=[(y-row[-1])*weight for row,y,weight in zip(evaluated,ys,roots)]
            if any(c.im(v) for row in a for v in row) or any(c.im(v) for v in b):raise UnsupportedDomainError('real linear fitting required')
        if digits==15:
            import numpy as np
            from scipy.linalg import lstsq
            solution,_,rank,singular=lstsq(np.asarray(a,dtype=float),np.asarray(b,dtype=float),lapack_driver='gelsd')
            solution=list(solution);singular=list(singular);rank=int(rank);method='scipy-gelsd'
        else:
            api.check_abort();u,sv,v=c.svd(c.matrix(a),full_matrices=False);singular=list(sv)
            cutoff=c.mpf(10)**(-digits)*max(len(rows),len(params))*(singular[0] if singular else 0)
            rank=sum(s>cutoff for s in singular)
            projected=u.T*c.matrix(b);solution=list(v.T*c.matrix([projected[i]/s if s>cutoff else 0 for i,s in enumerate(singular)]))
            method='mpmath-svd';api.check_abort()
        condition=c.nstr(singular[0]/singular[-1],digits) if rank==len(params) and len(singular)>=len(params) else 'inf'
        converged=True;reason='linear_least_squares' if rank==len(params) else 'rank_deficient_minimum_norm'
        derivative='exact linear design'
    else:
        if digits!=15:raise UnsupportedDomainError('nonlinear/bounded find_fit is machine precision only')
        if initial is None:raise ValueError('nonlinear/bounded fitting requires initial parameter values')
        # Share parameter-dependent work across residuals through one vector graph.
        residuals=[(api.substitute(model,{variable:row[0]})-api._as_expr(row[1]))*api.sqrt(api._as_expr(weight)) for row,weight in zip(rows,weights)] if all(input_precision(v) is None for row in rows for v in row) and all(input_precision(v) is None for v in weights) else None
        if residuals is None:
            derivative_fn=NumericFunction(coeff,(variable,*params))
            def callback(*ps):return [(fn._values([x,*ps],c,15)[0]-y)*c.sqrt(weight) for x,y,weight in zip(xs,ys,ws)]
            def jacobian(*ps):return [[v*c.sqrt(weight) for v in derivative_fn._values([x,*ps],c,15)] for x,weight in zip(xs,ws)]
            residuals=NumericFunction(callback,dimension=len(params),shape=(len(xs),),jacobian=jacobian)
        result=least_squares(residuals,params,initial,bounds=bounds,max_evaluations=max_evaluations,tol=tol)
        solution=[scalar(v,c) for v in result.point];rank=result.rank;singular=[scalar(v,c) for v in result.singular_values]
        condition=result.condition_number;converged=result.converged;reason=result.reason;method=result.method;derivative=result.derivative_method
    values=tuple(from_point(v,digits,c) for v in solution)
    solution=[scalar(v,c) for v in values]
    # The already evaluated linear design is exact for this model class. Reuse
    # it for residuals at the rounded public point, without a second DAG pass.
    residual=(_linear_residuals(fn,xs,ys,evaluated,solution,c,digits)
              if linear and bounds is None else [fn._values([x,*solution],c,digits)[0]-y for x,y in zip(xs,ys)])
    norm=lambda values:c.sqrt(c.fsum(abs(v)**2 for v in values))
    residual_norm=from_point(norm(residual),digits,c)
    return FitResult(values,params,NumericArray((len(rows),),tuple(from_point(v,digits,c) for v in residual)),
        residual_norm,residual_norm if unweighted else from_point(norm([v*c.sqrt(weight) for v,weight in zip(residual,ws)]),digits,c),
        rank,condition,tuple(from_point(v,digits,c) for v in singular),converged,reason,method,derivative,digits,
        {'source_error':source_error,'model_error':None,'statistical_model':None,'certified':False},fn)
