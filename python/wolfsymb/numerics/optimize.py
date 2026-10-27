"""Local potential optimization with separate feasibility, KKT and curvature checks.

Machine calculations use SciPy SLSQP; the bounded high-precision path uses
projected damped Newton. Multistart reports candidates, never global certificates.
"""
from dataclasses import dataclass, replace
import random
from functools import lru_cache
from .. import api
from ..errors import UnsupportedDomainError
from .functions import NumericFunction, _walk_many
from .cache import caches, context_key, assumption_key, _MISSING
from .values import context, scalar, from_point, input_precision


@dataclass(frozen=True)
class StabilityResult:
    classification: str
    stationarity: str
    constraint_violation: str
    scaled_violation: str
    tangent_eigenvalues: tuple
    multipliers: tuple
    active_constraints: tuple
    constraint_rank: int
    working_digits: int
    certified: bool = False
    derivative_method: str = "symbolic"
    curvature_method: str = "symbolic"
    derivative_error: object = None
    curvature_error: object = None


@dataclass(frozen=True)
class MinimumResult:
    value: object
    point: tuple
    variables: tuple
    converged: bool
    reason: str
    iterations: int
    evaluations: int
    stability: StabilityResult
    method: str
    working_digits: int
    global_certified: bool = False
    source_error_info: object = None

    @property
    def rules(self): return dict(zip(self.variables, self.point))


@dataclass(frozen=True)
class MultistartResult:
    best: MinimumResult | None
    candidates: tuple
    seed: int
    starts: int
    bounds: tuple
    status: str = 'local_candidates'
    global_certified: bool = False


def _relations(constraints):
    if isinstance(constraints, api.Expr): constraints = [constraints]
    out = []
    for c in constraints:
        if c.kind != 'call': raise UnsupportedDomainError('constraints must be eq, le or ge predicates')
        if c.name == 'and': out.extend(_relations(c.args))
        elif c.name == 'true': continue
        elif c.name in ('eq', 'le'):
            a,b = c.args; out.append(('eq' if c.name=='eq' else 'ineq', b-a))
        else: raise UnsupportedDomainError('local optimization supports closed smooth constraints; strict/disjunctive constraints need explicit reformulation')
    return out


@dataclass(frozen=True)
class _HessianLayout:
    n: int
    positions: tuple | range
    expressions: tuple
    bandwidth: int | None


@lru_cache(maxsize=128)
def _derivatives(expr, variables):
    gradient=tuple(api.gradient(expr,variables))
    columns={v:j for j,v in enumerate(variables)}; all_variables=set(variables)
    positions=None; values=[]
    zero=api.number(0,expr.context); n=len(variables)
    # An absent variable has an identically zero derivative. Never infer a
    # structural zero from a numerical sample or drop a small coefficient.
    for i,g in enumerate(gradient):
        api.check_abort()
        symbols=api.free_symbols(g)
        js=range(n) if symbols==all_variables else sorted(columns[v] for v in symbols if v in columns)
        # One native reverse pass shares work across a coupled row. Keep scalar
        # differentiation for tiny rows and heads unsupported by reverse mode.
        if len(js)>=3:
            try:row=api.gradient(g,[variables[j] for j in js])
            except UnsupportedDomainError:row=[api.diff(g,variables[j]) for j in js]
        else:row=[api.diff(g,variables[j]) for j in js]
        # Complete rows need no n*n index dictionary. Materialize positions only
        # on encountering a missing entry, including all preceding full rows.
        if len(js)==n and all(e!=zero for e in row):
            if positions is not None:positions.extend(range(i*n,(i+1)*n))
            values.extend(row)
        else:
            if positions is None:positions=list(range(i*n))
            for j,e in zip(js,row):
                if e!=zero:positions.append(i*n+j);values.append(e)
    if positions is None:
        positions=range(n*n);bandwidth=max(0,n-1)
    else:
        positions=tuple(positions)
        bandwidth=max((abs(k//n-k%n) for k in positions),default=0)
    if bandwidth>max(1,n//4):bandwidth=None
    else:
        entries=dict(zip(positions,values))
        if any(entries.get((k%n)*n+k//n,zero)!=e for k,e in entries.items()):bandwidth=None
    # Retain one Python Expr wrapper per distinct entry, as well as sharing the
    # native DAG. A dense constant matrix otherwise retains n*n duplicate wrappers.
    unique={}
    expressions=tuple(unique.setdefault(e,e) for e in values)
    hessian=_HessianLayout(n,positions,expressions,bandwidth)
    return gradient,hessian,all(not api.free_symbols(e) for e in unique)


class _Prepared:
    """Evaluate repeated derivatives once; constants never enter the DAG evaluator."""
    def __init__(self,expressions,variables,ctx):
        expressions=tuple(expressions) if isinstance(expressions,(list,tuple)) else (expressions,)
        unique=tuple(dict.fromkeys(expressions));positions={e:i for i,e in enumerate(unique)}
        self.layout=tuple(positions[e] for e in expressions)
        self.constants={i:scalar(e,ctx) for i,e in enumerate(unique) if not api.free_symbols(e)}
        if any(ctx.im(v) or not ctx.isfinite(v) for v in self.constants.values()):raise UnsupportedDomainError('optimization requires finite real values')
        self.dynamic=tuple(i for i in range(len(unique)) if i not in self.constants)
        self.fn=NumericFunction([unique[i] for i in self.dynamic],variables) if self.dynamic else None
        self.storage_bytes=self.fn._inspection_bytes if self.fn is not None else 0
        self.size=len(unique)
        self.cached=tuple(self.constants[i] for i in self.layout) if not self.dynamic else None

    def values(self,x,ctx,digits):
        if self.cached is not None:return self.cached
        values=[None]*self.size
        for i,v in self.constants.items():values[i]=v
        for i,v in zip(self.dynamic,self.fn._values(x,ctx,digits)):
            if ctx.im(v):raise UnsupportedDomainError('optimization requires real values and derivatives')
            values[i]=ctx.re(v)
        return tuple(values[i] for i in self.layout)


class _PreparedHessian:
    """Compact exact layout, with dense expansion only when the solver needs it."""
    def __init__(self,layout,variables,ctx):
        self.layout=layout
        self.prepared=_Prepared(layout.expressions,variables,ctx)
        self.machine=ctx.dps<=15
        self.cached=None
        self.storage_bytes=self.prepared.storage_bytes
        self.full=isinstance(layout.positions,range) and layout.bandwidth is None
        if self.machine:
            import numpy as np
            if not self.full:
                self.rows=np.asarray([k//layout.n for k in layout.positions],dtype=np.intp)
                self.cols=np.asarray([k%layout.n for k in layout.positions],dtype=np.intp)
                self.lower=self.rows>=self.cols
                self.storage_bytes+=self.rows.nbytes+self.cols.nbytes+self.lower.nbytes
            if self.prepared.cached is not None:
                self.cached=self._array(self.prepared.cached,layout.bandwidth is not None)
                self.cached.flags.writeable=False
                self.storage_bytes+=self.cached.nbytes
                # The dense array already stores every value in layout order;
                # release the repeated-index tuple and expanded constant tuple.
                if self.full:self.prepared=None

    def values(self,x,ctx,digits):
        return self.cached.reshape(-1) if self.prepared is None else self.prepared.values(x,ctx,digits)

    def _array(self,values,banded):
        import numpy as np
        h=self.layout; v=np.asarray(values,dtype=float)
        if self.full:return v.reshape((h.n,h.n))
        if banded:
            out=np.zeros((h.bandwidth+1,h.n))
            out[(self.rows-self.cols)[self.lower],self.cols[self.lower]]=v[self.lower]
        else:
            out=np.zeros((h.n,h.n));out[self.rows,self.cols]=v
        return out

    def matrix(self,values,scale,ctx,*,banded=False):
        h=self.layout; n=h.n
        if not self.machine:
            out=[[ctx.mpf(0)]*n for _ in range(n)]
            for k,v in zip(h.positions,values):
                i,j=divmod(k,n);out[i][j]=v*scale[i]*scale[j]
            return out
        import numpy as np
        banded=banded and h.bandwidth is not None
        base=self.cached if self.cached is not None and banded==(h.bandwidth is not None) else self._array(values,banded)
        scales=np.asarray(scale)
        if not banded:return base*scales[:,None]*scales[None,:]
        out=base.copy()
        for d in range(h.bandwidth+1):out[d,:n-d]*=scales[d:]*scales[:n-d]
        return out

    def eigenvalues(self,values,scale,ctx):
        import numpy as np
        from scipy.linalg import eig_banded,eigvalsh_tridiagonal
        b=self.layout.bandwidth
        a=self.matrix(values,scale,ctx,banded=True)
        if b is None:return np.linalg.eigvalsh(a)
        if b==0:return np.sort(a[0])
        if b==1:return eigvalsh_tridiagonal(a[0],a[1,:-1])
        return eig_banded(a,lower=True,eigvals_only=True)


class _AffineGradient:
    """Machine evaluation of an exactly affine gradient with a dense Hessian."""
    def __init__(self,offsets,hessian,ctx):
        import numpy as np
        values=_Prepared(offsets,(),ctx).cached
        self.offsets=np.asarray(values,dtype=float)
        self.offsets.flags.writeable=False
        self.matrix=hessian.cached
        self.storage_bytes=self.offsets.nbytes

    def values(self,x,ctx,digits):
        import numpy as np
        values=self.matrix@np.asarray(x,dtype=float)+self.offsets
        if not np.all(np.isfinite(values)):
            raise UnsupportedDomainError('numeric function returned a nonfinite value')
        return values


def _affine_offsets(expressions,variables):
    """Prove affine syntax and evaluate its constant part exactly, without expansion.

    Only sums and products with at most one variable-dependent factor qualify.
    A dependent call/power, or an unbound symbol, takes the ordinary evaluator.
    """
    variables=set(variables);offsets={};dependent={}
    zero=api.number(0,expressions[0].context)
    for node in _walk_many(expressions):
        api.check_abort()
        if node.kind=='symbol':
            if node not in variables:return None
            offsets[node]=zero;dependent[node]=True;continue
        args=node.args;deps=[dependent[a] for a in args]
        dep=any(deps);dependent[node]=dep
        if not dep:offsets[node]=node
        elif node.kind=='add':offsets[node]=sum((offsets[a] for a in args if offsets[a] is not zero),zero)
        elif node.kind=='mul' and sum(deps)==1:
            value=api.number(1,node.context)
            for a in args:
                value*=offsets[a]
                if value==zero:break
            offsets[node]=value
        else:return None
        # Normalize exact zero once per node, not once for every incoming edge.
        if offsets[node]==zero:offsets[node]=zero
    return tuple(offsets[e] for e in expressions)


def _prepared_derivatives(expression,variables,ctx):
    """Reuse immutable derivative layouts/constants, never iteration state or answers.

    Key the whole derivative bundle by its source expression, so a warm lookup
    does not hash a dense n*n Hessian tuple on every solve.
    """
    api.check_abort()
    contexts=tuple(dict.fromkeys(e.context for e in (expression,)+variables))
    key=(expression,variables,contexts,context_key(ctx),assumption_key())
    cache=caches()[1];bundle=cache.get(key)
    if bundle is _MISSING:
        g,h,quadratic=_derivatives(expression,variables)
        hp=_PreparedHessian(h,variables,ctx)
        offsets=(_affine_offsets(g,variables) if quadratic and ctx.dps<=15 and
                 h.n>=20 and 2*len(h.expressions)>=h.n*h.n and h.bandwidth is None else None)
        gp=None
        if offsets is not None:
            try:gp=_AffineGradient(offsets,hp,ctx)
            except (UnsupportedDomainError,OverflowError):pass
        # Exact expansion of the bias may overflow machine range even when the
        # original factored gradient is finite at a particular point.
        if gp is None:gp=_Prepared(g,variables,ctx)
        fp=_Prepared(expression,variables,ctx)
        bundle=(g,h,quadratic,fp,gp,hp)
        inspected=fp.fn._inspection if fp.fn is not None else None
        nodes=_walk_many(set((expression,)+g+h.expressions),
                         initial=inspected[1:] if inspected is not None else None)
        # Full constant dense layouts retain only their Expr tuple: NumPy owns
        # numeric values, and distinct Expr wrappers are counted in nodes below.
        per_entry=(8 if hp.prepared is None else 24) if isinstance(h.positions,range) else 60
        weight=1024+24*(1+len(g))+per_entry*len(h.expressions)+96*len(nodes)+16*len(variables)+hp.storage_bytes+gp.storage_bytes+fp.storage_bytes
        api.check_abort()
        cache.put(key,bundle,weight)
    return bundle


class _Problem:
    def __init__(self, objective, variables, initial, bounds, constraints, digits, variable_scale, constraint_scale):
        if not isinstance(digits,int) or isinstance(digits,bool) or not 15 <= digits <= 200: raise ValueError('digits must be 15..200')
        self.digits = digits; self.ctx = context(digits if digits<=15 else digits+10,shared=True)
        c = self.ctx
        self.variables = (variables,) if isinstance(variables,api.Expr) else tuple(variables)
        self.n = len(self.variables)
        if not self.n or len(set(self.variables))!=self.n or any(v.kind!='symbol' for v in self.variables): raise ValueError('distinct symbolic variables required')
        numeric=isinstance(objective,NumericFunction) or callable(objective) or hasattr(objective,'as_numeric_function')
        source_info=getattr(objective,'error_info',None)
        if numeric:
            from .observable_optimize import adapt
            objective=adapt(objective,self.n)
            source_info=source_info if source_info is not None else getattr(objective,"error_info",None)
        elif not isinstance(objective,api.Expr):objective=api._as_expr(objective)
        self.source_error_info=source_info
        # Symbolic DAG parameters are exact; approximate public boundary data keep their precision.
        def real(v, locating=False):
            precision = input_precision(v)
            if not locating and precision is not None and precision < digits: raise UnsupportedDomainError('insufficient precision in bounds or scaling; use exact values')
            z = scalar(v,c)
            if c.im(z) or not c.isfinite(z): raise ValueError('finite real data required')
            return c.re(z)
        initial = [initial] if self.n==1 and not isinstance(initial,(list,tuple)) else initial
        if initial is None or len(initial)!=self.n: raise ValueError('one initial value per variable required')
        self.x0 = tuple(real(x,True) for x in initial)
        bounds = bounds if bounds is not None else [(None,None)]*self.n
        if len(bounds)!=self.n or any(len(b)!=2 for b in bounds): raise ValueError('one bound pair per variable required')
        self.bounds = tuple(tuple(real(x) if x is not None else None for x in b) for b in bounds)
        if numeric and objective.domain is not None:
            domain=[tuple(real(v) if v is not None else None for v in pair) for pair in objective.domain]
            self.bounds=tuple((max(v for v in (lo,a) if v is not None) if lo is not None or a is not None else None,
                               min(v for v in (hi,b) if v is not None) if hi is not None or b is not None else None)
                              for (lo,hi),(a,b) in zip(self.bounds,domain))
        if any(lo is not None and hi is not None and lo>=hi for lo,hi in self.bounds): raise ValueError('bounds must have positive width; use an equality constraint for fixed variables')
        if any(lo is not None and x<lo or hi is not None and x>hi for x,(lo,hi) in zip(self.x0,self.bounds)): raise ValueError('initial point outside bounds')
        if variable_scale is None:
            self.scale = tuple(hi-lo if lo is not None and hi is not None else max(c.mpf(1),abs(x)) for x,(lo,hi) in zip(self.x0,self.bounds))
        else:
            if len(variable_scale)!=self.n: raise ValueError('one variable scale per variable')
            self.scale = tuple(real(s) for s in variable_scale)
        if any(s<=0 for s in self.scale): raise ValueError('scales must be positive')
        self.relations = _relations(constraints)
        if digits>15 and self.relations: raise UnsupportedDomainError('multiprecision local optimization currently supports unconstrained or box-constrained objectives')
        self.observable=None
        if numeric:
            from .observable_optimize import ObservableDerivatives,PreparedObservable,ObservableHessian
            if objective.precision_limit is not None and objective.precision_limit<digits:raise UnsupportedDomainError('objective source precision is below requested precision')
            self.observable=ObservableDerivatives(objective,self.bounds,digits)
            self.gexpr=self.hexpr=None;self.quadratic=False
            self.f=PreparedObservable(self.observable,'value');self.g=PreparedObservable(self.observable,'gradient');self.h=ObservableHessian(self.observable,self.n)
        else:self.gexpr,self.hexpr,self.quadratic,self.f,self.g,self.h = _prepared_derivatives(objective,self.variables,c)
        derivatives=[_prepared_derivatives(e,self.variables,c) for _,e in self.relations]
        self.cf=[d[3] for d in derivatives]
        self.cg=[d[4] for d in derivatives]
        self.ch=[d[5] for d in derivatives]
        self.evaluations = 0
        self.cscale = tuple(real(s) for s in constraint_scale) if constraint_scale is not None else tuple(max(c.mpf(1),abs(self.eval(f,self.x0)[0]), *(abs(g*s) for g,s in zip(self.eval(j,self.x0),self.scale))) for f,j in zip(self.cf,self.cg))
        if len(self.cscale)!=len(self.relations) or any(s<=0 for s in self.cscale): raise ValueError('one positive scale per constraint')

    def eval(self, f, x):
        api.check_abort()
        self.evaluations += 1
        return f.values(x,self.ctx,self.digits)

    def physical(self,y): return tuple(a*b for a,b in zip(y,self.scale))


def _stability(p,x,tol,curvature_tol):
    """Second-order sufficient test under LICQ and strict complementarity.

    Weakly active inequalities are left unresolved: nulling every active normal
    would discard feasible critical-cone directions and can mislabel a saddle.
    """
    c=p.ctx; n=p.n; g=[v*s for v,s in zip(p.eval(p.g,x),p.scale)]
    hv=p.eval(p.h,x)
    rows=[]; kinds=[]; ids=[]; hs=[]; violations=[]; scaled=[]
    for k,((kind,_),f,j,h,s) in enumerate(zip(p.relations,p.cf,p.cg,p.ch,p.cscale)):
        value=p.eval(f,x)[0]; violation=abs(value) if kind=='eq' else max(0,-value)
        violations.append(violation); scaled.append(violation/s)
        if kind=='eq' or abs(value/s)<=tol:
            rows.append([a*b/s for a,b in zip(p.eval(j,x),p.scale)]); kinds.append(kind); ids.append('constraint:'+str(k))
            hh=h.matrix(p.eval(h,x),p.scale,c); hs.append(hh/s)
    for i,(xx,(lo,hi),s) in enumerate(zip(x,p.bounds,p.scale)):
        for side,lim,sgn in [('lower',lo,1),('upper',hi,-1)]:
            if lim is None: continue
            delta=(xx-lim)*sgn; violations.append(max(0,-delta)); scaled.append(max(0,-delta)/s)
            if abs(delta/s)<=tol:
                rows.append([c.mpf(sgn if i==j else 0) for j in range(n)]); kinds.append('ineq'); ids.append(f'{side}:{i}'); hs.append(None)
    violation=max(violations,default=0); scaled_violation=max(scaled,default=0)
    if p.digits<=15:
        import numpy as np
        from scipy.linalg import null_space
        from scipy.optimize import lsq_linear
        G=np.asarray(g); A=np.asarray(rows).reshape((-1,n))
        if rows:
            HH=p.h.matrix(hv,p.scale,c)
            multipliers=lsq_linear(A.T,G,bounds=([-np.inf if k=='eq' else 0 for k in kinds],[np.inf]*len(rows)),tol=1e-13).x
            rank=int(np.linalg.matrix_rank(A,tol=float(tol)))
            Z=null_space(A,rcond=float(tol)/max(1,float(np.linalg.norm(A,2))))
            residual=float(np.max(np.abs(G-A.T@multipliers)))
            for m,h in zip(multipliers,hs):
                if h is not None:HH-=m*h
            eigenvalues=list(np.linalg.eigvalsh(Z.T@HH@Z)) if Z.shape[1] else []
        else:
            multipliers=[]; rank=0; residual=float(np.max(np.abs(G)))
            eigenvalues=list(p.h.eigenvalues(hv,p.scale,c))
    else:
        # Only box constraints reach this path: active normals are signed unit vectors.
        H=p.h.matrix(hv,p.scale,c)
        active={int(k.split(':')[1]) for k in ids}; free=[i for i in range(n) if i not in active]
        multipliers=[max(c.mpf(0),sum(a*b for a,b in zip(row,g))) for row in rows]
        residual=max(abs(g[i]-sum(row[i]*m for row,m in zip(rows,multipliers))) for i in range(n))
        rank=len(rows)
        eigenvalues=list(c.eigsy(c.matrix([[H[i][j] for j in free] for i in free]),eigvals_only=True)) if free else []
    threshold=curvature_tol*max([c.mpf(1),*(abs(e) for e in eigenvalues)])
    if p.observable is not None:threshold=max(threshold,p.observable.hessian_error*p.n*max(p.scale)**2*4)
    weak=any(kind=='ineq' and m<=tol for kind,m in zip(kinds,multipliers))
    if scaled_violation>tol: label='infeasible'
    elif residual>tol: label='nonstationary'
    elif rank<len(rows): label='unresolved_constraint_rank'
    elif weak: label='unresolved_critical_cone'
    elif any(abs(e)<=threshold for e in eigenvalues): label='unresolved_zero_modes'
    elif eigenvalues and min(eigenvalues)<-threshold:
        label='saddle' if max(eigenvalues)>threshold else 'negative_tangent_curvature'
    else: label='strict_local_minimum'
    derivative_method='symbolic';curvature_method='symbolic';error=None
    if p.observable is not None:
        derivative_method=p.observable.derivative_method;curvature_method=p.observable.curvature_method
        error=c.nstr(p.observable.gradient_error,p.digits)
        if p.observable.gradient_error*max(p.scale)>tol:label='unresolved_derivatives'
        elif label=='strict_local_minimum':label='estimated_local_minimum'
    return StabilityResult(label,c.nstr(residual,p.digits),c.nstr(violation,p.digits),c.nstr(scaled_violation,p.digits),tuple(c.nstr(e,p.digits) for e in eigenvalues),tuple(c.nstr(m,p.digits) for m in multipliers),tuple(ids),rank,p.digits,derivative_method=derivative_method,curvature_method=curvature_method,derivative_error=error,curvature_error=(c.nstr(p.observable.hessian_error,p.digits) if p.observable is not None else None))


def _tolerances(p,tol,curvature_tol):
    c=p.ctx
    tol=c.mpf(tol) if tol is not None else c.mpf(10)**(-8 if p.digits<=15 else -(p.digits//2))
    curvature_tol=c.mpf(curvature_tol) if curvature_tol is not None else c.mpf(10)**(-(p.digits//2))
    if not c.isfinite(tol) or not c.isfinite(curvature_tol) or tol<=0 or curvature_tol<=0: raise ValueError('tolerances must be finite and positive')
    return tol,curvature_tol


def classify_extremum(objective, variables, point, *, constraints=(), bounds=None, digits=15,
                      variable_scale=None, constraint_scale=None, tol=None, curvature_tol=None):
    """Check feasibility, KKT stationarity and the Lagrangian Hessian on the tangent space.

    Numerical evidence only. Weak inequalities, rank deficiency and near-zero
    curvature remain unresolved and require precision/critical-cone analysis.
    """
    p=_Problem(objective,variables,point,bounds,constraints,digits,variable_scale,constraint_scale)
    return _stability(p,p.x0,*_tolerances(p,tol,curvature_tol))


def _quadratic_candidate(p):
    """One linear solve for an exactly quadratic, positive-definite objective.

    Affine equalities are included. Bounds are checked before taking this path;
    all other constraints and nonconvex quadratics retain the iterative backend.
    """
    if not p.quadratic or any(k!='eq' for k,_ in p.relations):return None
    if any(_derivatives(expr,p.variables)[1].expressions for _,expr in p.relations):return None
    n=p.n;c=p.ctx
    hv=p.eval(p.h,p.x0);g=p.eval(p.g,p.x0)
    gy=[a*b for a,b in zip(g,p.scale)]
    if p.digits<=15:
        import numpy as np
        from scipy.linalg import cho_factor,cho_solve,cholesky_banded,cho_solve_banded
        hh=p.h.matrix(hv,p.scale,c,banded=True)
        try:
            b=p.h.layout.bandwidth
            if b==0:
                if np.any(hh[0]<=0) or not np.all(np.isfinite(hh[0])):return None
                def solve(rhs):return rhs/hh[0] if rhs.ndim==1 else rhs/hh[0,:,None]
            elif b is not None:
                factor=cholesky_banded(hh,lower=True)
                def solve(rhs):return cho_solve_banded((factor,True),rhs)
            else:
                factor=cho_factor(hh,lower=True)
                def solve(rhs):return cho_solve(factor,rhs)
            step=solve(-np.asarray(gy))
            if p.relations:
                J=np.asarray([[a*b/s for a,b in zip(p.eval(j,p.x0),p.scale)] for j,s in zip(p.cg,p.cscale)])
                cv=np.asarray([p.eval(f,p.x0)[0]/s for f,s in zip(p.cf,p.cscale)])
                invj=solve(J.T)
                multiplier=np.linalg.solve(J@invj,-cv-J@step)
                step+=invj@multiplier
        except np.linalg.LinAlgError:return None
    else:
        try:
            hh=c.matrix(p.h.matrix(hv,p.scale,c));factor=c.cholesky(hh)
            step=list(c.cholesky_solve(hh,c.matrix([-v for v in gy])))
        except (ValueError,ZeroDivisionError):return None
    point=tuple(v+d*s for v,d,s in zip(p.x0,step,p.scale))
    if any(lo is not None and v<lo or hi is not None and v>hi for v,(lo,hi) in zip(point,p.bounds)):return None
    return point


def find_minimum(objective, variables, initial, *, constraints=(), bounds=None, digits=15,
                 variable_scale=None, constraint_scale=None, tol=None, curvature_tol=None,
                 max_iterations=200, observer=None):
    """Find a local stationary candidate with independent feasibility and stability diagnostics.

    SLSQP at machine precision; box-projected damped Newton at 16..200 digits.
    Budgets count iterations (line searches have a separate fixed bound of 60).
    No global minimum or validated enclosure is claimed.
    observer(event) receives immutable initial/major-iteration/refinement/final
    diagnostics. Notifications do not reevaluate the objective or imply descent.
    """
    from .observers import validate_observer, emit
    validate_observer(observer)
    if isinstance(max_iterations,bool) or not isinstance(max_iterations,int) or max_iterations<1: raise ValueError('max_iterations must be a positive integer')
    p=_Problem(objective,variables,initial,bounds,constraints,digits,variable_scale,constraint_scale)
    c=p.ctx; tol,curvature_tol=_tolerances(p,tol,curvature_tol)
    y=[a/b for a,b in zip(p.x0,p.scale)]
    bnds=[(lo/s if lo is not None else None,hi/s if hi is not None else None) for (lo,hi),s in zip(p.bounds,p.scale)]
    def notify(phase,index,point,estimate=(),reason=''):
        emit(observer,c,digits,'minimum',phase,index,p.evaluations,point=point,estimate=estimate,reason=reason)
    if observer is not None:notify('initial',0,p.x0)
    direct=_quadratic_candidate(p)
    if direct is not None:
        x=direct;iterations=1;reason='positive-definite quadratic solve';method='quadratic-cholesky'
    elif digits<=15:
        import numpy as np
        from scipy.optimize import minimize
        def fun(y): return float(p.eval(p.f,p.physical(y))[0])
        def jac(y): return np.array([a*b for a,b in zip(p.eval(p.g,p.physical(y)),p.scale)])
        cons=[dict(type='eq' if kind=='eq' else 'ineq',fun=lambda y,f=f,s=s: float(p.eval(f,p.physical(y))[0]/s),jac=lambda y,j=j,s=s: np.array([a*b/s for a,b in zip(p.eval(j,p.physical(y)),p.scale)])) for (kind,_),f,j,s in zip(p.relations,p.cf,p.cg,p.cscale)]
        major_iterations=0
        def callback(ys):
            nonlocal major_iterations
            major_iterations+=1
            notify('major_iteration',major_iterations,p.physical(ys))
        result=minimize(fun,y,jac=jac,bounds=bnds,constraints=cons,method='SLSQP',callback=callback if observer is not None else None,options={'maxiter':max_iterations,'ftol':float(tol)**2,'disp':False})
        x=p.physical(result.x); iterations=int(result.nit); reason=str(result.message); method='scipy-slsqp'
        # SLSQP can stop on a small objective change before the gradient meets
        # our independent criterion. Polish only interior, unconstrained points,
        # within the original iteration budget, with a descent Newton step.
        if not p.relations:
            yy=np.asarray(result.x)
            for _ in range(min(3,max_iterations-iterations)):
                gg=jac(yy)
                if np.max(np.abs(gg))<=tol:break
                hv=p.eval(p.h,p.physical(yy)); HH=p.h.matrix(hv,p.scale,c)
                try:step=np.linalg.solve(HH,-gg)
                except np.linalg.LinAlgError:break
                if gg@step>=0:break
                trial=yy+step
                if any(lo is not None and v<=lo or hi is not None and v>=hi for v,(lo,hi) in zip(trial,bnds)):break
                if fun(trial)>fun(yy):break
                yy=trial;iterations+=1;reason+='; interior Newton refinement'
                if observer is not None:notify('accepted_refinement',iterations,p.physical(yy))
            x=p.physical(yy)
    else:
        reason='iteration_limit'; method='projected-damped-newton'; iterations=0
        def project(z):
            return [min(hi,max(lo,v)) if lo is not None and hi is not None else max(lo,v) if lo is not None else min(hi,v) if hi is not None else v for v,(lo,hi) in zip(z,bnds)]
        for iterations in range(1,max_iterations+1):
            x=p.physical(y); f=p.eval(p.f,x)[0]; g=[a*b for a,b in zip(p.eval(p.g,x),p.scale)]
            free=[i for i,(v,(lo,hi)) in enumerate(zip(y,bnds)) if not (lo is not None and v<=lo and g[i]>0 or hi is not None and v>=hi and g[i]<0)]
            if max((abs(g[i]) for i in free),default=0)<=tol: reason='projected_stationarity'; break
            hv=p.eval(p.h,x); hh=p.h.matrix(hv,p.scale,c); H=c.matrix([[hh[i][j] for j in free] for i in free])
            try: direction=list(c.lu_solve(H,c.matrix([-g[i] for i in free])))
            except ZeroDivisionError: direction=[-g[i] for i in free]
            if sum(g[i]*d for i,d in zip(free,direction))>=0: direction=[-g[i] for i in free]
            step=[c.mpf(0)]*p.n
            for i,d in zip(free,direction): step[i]=d
            for k in range(60):
                trial=project([v+d*c.mpf(2)**(-k) for v,d in zip(y,step)])
                slope=sum(gg*(b-a) for gg,a,b in zip(g,y,trial))
                if trial!=y and slope<0 and p.eval(p.f,p.physical(trial))[0] <= f+c.mpf('0.0001')*slope:
                    y=trial
                    if observer is not None:notify('accepted',iterations,p.physical(y))
                    break
            else: reason='line_search_stagnation'; break
        x=p.physical(y)
    stability=_stability(p,x,tol,curvature_tol)
    good=stability.classification in ('estimated_local_minimum','strict_local_minimum','unresolved_zero_modes','unresolved_critical_cone','unresolved_constraint_rank')
    if not good: reason+='; independent validation: '+stability.classification
    raw_value=p.eval(p.f,x)[0]
    value=from_point(raw_value,digits,c)
    if observer is not None:notify('finished',iterations,x,(raw_value,),reason)
    return MinimumResult(value,tuple(from_point(v,digits,c) for v in x),p.variables,good,reason,iterations,p.evaluations,stability,method,digits,source_error_info=p.source_error_info)


def multistart_minimum(objective, variables, *, bounds, starts, seed, **options):
    """Reproducible bounded local candidate search. Requires finite bounds, seed and budget."""
    if options.get('observer') is not None:
        raise UnsupportedDomainError('observe each local minimum separately; multistart observers are not supported')
    if isinstance(starts,bool) or not isinstance(starts,int) or not 1<=starts<=10000: raise ValueError('starts must be 1..10000')
    if isinstance(seed,bool) or not isinstance(seed,int): raise ValueError('seed must be an integer')
    if not bounds or any(len(b)!=2 or None in b for b in bounds): raise ValueError('finite bounds required')
    from fractions import Fraction
    rng=random.Random(seed); candidates=[]
    # Exact dyadic random fractions allow the same starts at every precision.
    for _ in range(starts):
        initial=[api._as_expr(lo)+(api._as_expr(hi)-api._as_expr(lo))*api.number(Fraction(rng.getrandbits(53),2**53)) for lo,hi in bounds]
        candidates.append(find_minimum(objective,variables,initial,bounds=bounds,**options))
    valid=[r for r in candidates if r.converged]
    best=min(valid,key=lambda r: scalar(r.value,context(max(30,r.working_digits)))) if valid else None
    return MultistartResult(best,tuple(candidates),seed,starts,tuple(tuple(b) for b in bounds))


@dataclass(frozen=True)
class MaximumResult(MinimumResult):
    """Maximum candidate; signed curvature/multipliers refer to the original objective."""


def find_maximum(objective,variables,initial,**options):
    """Maximize by a sign transform, returning original-objective curvature."""
    if options.get('observer') is not None:
        raise UnsupportedDomainError('maximum observers require original-objective events and are not yet supported')
    if isinstance(objective,api.Expr):negative=-objective
    elif callable(objective) or isinstance(objective,NumericFunction) or hasattr(objective,'as_numeric_function'):
        from .observable_optimize import adapt
        n=1 if isinstance(variables,api.Expr) else len(variables);f=adapt(objective,n)
        def fun(*xs,ctx):return -f._values(list(xs),ctx,min(ctx.dps,f.precision_limit or ctx.dps))[0]
        def jac(*xs,ctx):return [[-v for v in f._jacobian(list(xs),ctx,min(ctx.dps,f.precision_limit or ctx.dps)).values[0]]]
        supplied=f.derivative_method in ('symbolic','supplied')
        if f.precision_limit is None:negative=NumericFunction(fun,dimension=n,precision='arbitrary',jacobian=jac if supplied else None,domain=f.domain)
        else:
            c=context(f.precision_limit)
            negative=NumericFunction(lambda *xs:fun(*xs,ctx=c),dimension=n,precision=f.precision_limit,
                jacobian=(lambda *xs:jac(*xs,ctx=c)) if supplied else None,domain=f.domain)
        negative.error_info=getattr(objective,'error_info',getattr(f,'error_info',None))
    else:negative=-api._as_expr(objective)
    r=find_minimum(negative,variables,initial,**options);c=context(r.working_digits)
    labels={'strict_local_minimum':'strict_local_maximum','estimated_local_minimum':'estimated_local_maximum','negative_tangent_curvature':'positive_tangent_curvature'}
    stability=replace(r.stability,classification=labels.get(r.stability.classification,r.stability.classification),
        tangent_eigenvalues=tuple(c.nstr(-c.mpf(v),r.working_digits) for v in reversed(r.stability.tangent_eigenvalues)),
        multipliers=tuple(c.nstr(-c.mpf(v),r.working_digits) for v in r.stability.multipliers))
    data=dict(r.__dict__);data.update(value=from_point(-scalar(r.value,c),r.working_digits,c),stability=stability,method='maximum/'+r.method)
    return MaximumResult(**data)
