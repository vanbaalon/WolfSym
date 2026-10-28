"""Bounded real multiprecision Radau IIA with step-doubling dense control.

Original implementation of collocation, simplified Newton and step doubling.
Butcher (2008); mpmath provides MP Gauss-Jacobi quadrature and pivoted LU.
See docs_external/development/physics-r3b-adaptive.md for limits and credits.
"""
from collections import OrderedDict
import sys
from .cache import caches, _MISSING
from .. import api
from ..errors import UnsupportedDomainError


class RadauFailure(Exception):
    """A bounded numerical failure, returned as a partial ODESolution."""


class _NewtonFailure(Exception):
    pass


def stage_count(digits, requested=None):
    if requested is not None:
        if isinstance(requested,bool) or not isinstance(requested,int) or not 3<=requested<=41:
            raise ValueError('radau_stages must be an integer from 3 to 41')
        return requested
    return min(41,max(5,2*((digits+3)//4)+1))


def _portable_coefficients(c,s,nodes):
    """Original Lagrange construction, retained as fallback and reference."""
    basis=[]
    for j,xj in enumerate(nodes):
        api.check_abort()
        p=[c.one]
        for k,xk in enumerate(nodes):
            if j==k:continue
            q=[c.zero]*(len(p)+1)
            for i,v in enumerate(p):
                q[i]-=xk*v/(xj-xk);q[i+1]+=v/(xj-xk)
            p=q
        basis.append([c.zero]+[v/(i+1) for i,v in enumerate(p)])
    A=[[c.polyval(list(reversed(p)),x) for p in basis] for x in nodes]
    # Detect coefficient-generation failure before any time step is accepted.
    eps=c.power(10,-c.dps+s)
    if max(abs(sum(row)-x) for row,x in zip(A,nodes))>eps:
        raise RadauFailure('radau_coefficient_precision')
    return nodes,A,basis


def coefficients(c,s,info=None):
    """Precision-keyed, bounded reuse of context-free Radau coefficient tuples."""
    api.check_abort()
    native=getattr(api._core,'radau_tableau',None)
    eligible=(3<=s<=41 and 54<=c.prec<=4000 and getattr(c,'_prec_rounding',(None,None))[1]=='n')
    cache=caches()[1]
    key=('radau-tableau-v1',c.prec,s,native)
    entry=cache.get(key) if eligible else _MISSING
    if entry is not _MISSING:
        (nodes,A,basis),backend=entry
        restored=([c.make_mpf(v) for v in nodes],[[c.make_mpf(v) for v in row] for row in A],
                  [[c.make_mpf(v) for v in row] for row in basis])
        api.check_abort()
        if info is not None:info.update(tableau_backend=backend,tableau_cache_hit=True)
        return restored
    nodes,_=c.gauss_quadrature(s-1,'jacobi',1,0)
    nodes=[(x+1)/2 for x in nodes]+[c.one]
    api.check_abort();A=None;backend='portable Lagrange'
    if native is not None and eligible:
        try:
            rawA,rawbasis=native(nodes,c.prec)
            A=[[c.make_mpf(v) for v in row] for row in rawA]
            basis=[[c.make_mpf(v) for v in row] for row in rawbasis]
            backend='native guarded nodal polynomial'
        except (ValueError,OverflowError):A=None
    if A is None:nodes,A,basis=_portable_coefficients(c,s,nodes)
    api.check_abort()
    if eligible:
        def pack(v):return tuple(map(int,v._mpf_))
        payload=(tuple(map(pack,nodes)),tuple(tuple(map(pack,row)) for row in A),tuple(tuple(map(pack,row)) for row in basis))
        def weight(v):return sys.getsizeof(v)+(sum(map(weight,v)) if isinstance(v,tuple) else 0)
        entry=(payload,backend);cache.put(key,entry,256+weight(entry))
    if info is not None:info.update(tableau_backend=backend,tableau_cache_hit=False)
    return nodes,A,basis


class Dense:
    """One immutable polynomial on a scaled step; no Taylor-event protocol."""
    def __init__(self,t,h,y,K,basis,c,plan=None,info=None):
        self.t0=t;self.h=h;self.c=c;self._native=None;self._native_bits=c.prec
        self._portable_coefficients=None;self._info=info
        if plan is not None:
            try:
                self._native=plan.dense(y,h,K)
                if info is not None:info['native_dense_preparations']+=1
                return
            except (ValueError,OverflowError):
                if info is not None:info['native_stage_fallbacks']+=1
        self._portable_coefficients=tuple(tuple([y[i]]+[h*c.fsum(K[j][i]*p[k] for j,p in enumerate(basis)) for k in range(1,len(basis)+1)]) for i in range(len(y)))
    @property
    def _coefficients(self):
        # Explicit audit/fallback export only; native dense objects own their data.
        if self._portable_coefficients is None:
            self._portable_coefficients=tuple(tuple(self.c.make_mpf(v) for v in row) for row in self._native.coefficients())
        return self._portable_coefficients

    def __call__(self,t,order=0):
        if order not in (0,1):raise ValueError('Radau dense output supports derivative orders 0 and 1')
        c=self.c;q=(c.mpf(t)-self.t0)/self.h
        if self._native is not None and c.prec==self._native_bits:
            try:return [c.mpf(v) for v in self._native.evaluate(q,order)]
            except (ValueError,OverflowError):
                # Export the original represented coefficients before releasing it.
                self._coefficients
                self._native=None
                if self._info is not None:self._info['native_stage_fallbacks']+=1
        if order==0:return [c.polyval(list(reversed(row)),q) for row in self._coefficients]
        if order==1:return [c.polyval(list(reversed([k*v for k,v in enumerate(row)][1:])),q)/self.h for row in self._coefficients]
        raise ValueError('Radau dense output supports derivative orders 0 and 1')


class Radau:
    """Private step engine. Factor caches are bounded and keyed by exact matrices.

    Frozen Jacobians implement simplified Newton; slow convergence switches to
    stage-dependent Newton, then the caller reduces the step on failure. Every
    accepted stage set passes both residual and correction checks. No estimate
    here certifies a global error or root of the original ODE.
    """
    max_block=256
    max_coefficients=1_000_000
    max_iterations=12
    max_rejections=32

    def __init__(self,c,s,rhs,jacobian,result,rtol,atol):
        self.c=c;self.s=s;self.rhs=rhs;self.jacobian=jacobian;self.result=result
        self.rtol=rtol;self.atol=atol;self.factors=OrderedDict()
        self.frozen=None;self.jac_age=0
        tableau_info={}
        self.nodes,self.A,self.basis=coefficients(c,s,tableau_info)
        self.info=dict(stages=s,classical_order=2*s-1,dense_degree=s,arithmetic_digits=c.dps,
                       attempted_steps=0,rejected_steps=0,newton_iterations=0,newton_failures=0,
                       jacobian_refreshes=0,full_newton_iterations=0,linear_solves=0,factor_reuses=0,retained_coefficients=0,
                       max_accepted_error_ratio='0',max_linear_residual='0',max_stage_residual_ratio='0',
                       jacobian_methods=[],linear_structure=[],error_control='unscaled full/half-step differences at six dense samples',
                       native_factorizations=0,native_linear_solves=0,native_fallbacks=0,
                       native_block_factorizations=0,max_native_blocks=0,max_native_block_size=0,
                       max_native_condition='0',max_native_inverse_residual='0',
                       native_stage_evaluations=0,native_stage_updates=0,native_dense_preparations=0,native_stage_fallbacks=0,certified=False)
        self.info.update(tableau_info)
        result.implicit_diagnostics=self.info
        self._native_plan=None;self._native_bits=c.prec
        native=getattr(api._core,'ArfRadauPlan',None)
        if native is not None and 54<=c.prec<=4000:
            try:self._native_plan=native(self.A,self.basis,c.prec)
            except (ValueError,OverflowError):self.info['native_stage_fallbacks']+=1

    def clear_factors(self):
        self.factors.clear();self.frozen=None;self.jac_age=0

    def f(self,t,y):
        api.check_abort()
        try:v=self.rhs(t,y)
        except (ZeroDivisionError,OverflowError) as e:raise _NewtonFailure('RHS domain during Newton') from e
        if any(self.c.im(x) or not self.c.isfinite(x) for x in v):
            raise UnsupportedDomainError('MP Radau supports finite real right-hand sides only')
        return v

    def jac(self,t,y):
        api.check_abort();self.result.jacobian_evaluations+=1
        diagonal,J,method=self.jacobian(t,y)
        vals=J if diagonal else [v for row in J for v in row]
        if any(self.c.im(v) or not self.c.isfinite(v) for v in vals):
            raise UnsupportedDomainError('MP Radau requires a finite real Jacobian')
        if method not in self.info['jacobian_methods']:self.info['jacobian_methods'].append(method)
        structure='diagonal' if diagonal else 'dense block'
        if structure not in self.info['linear_structure']:self.info['linear_structure'].append(structure)
        if not diagonal and len(y)*self.s>self.max_block:
            raise UnsupportedDomainError('MP Radau dense stage system exceeds 256 rows; reduce radau_stages or use a smaller system')
        return diagonal,J

    def _matrix(self,h,diagonal,J,stage_dependent=False):
        """Portable assembly, used by fallback and independent validation only."""
        c,s,A=self.c,self.s,self.A
        if diagonal:
            return c.matrix([[(1 if i==j else 0)-h*A[i][j]*(J[j] if stage_dependent else J) for j in range(s)] for i in range(s)])
        n=len(J[0]) if stage_dependent else len(J)
        return c.matrix([[(1 if i==j and k==l else 0)-h*A[i][j]*(J[j][k][l] if stage_dependent else J[k][l]) for j in range(s) for l in range(n)] for i in range(s) for k in range(n)])

    def factor(self,h,diagonal,J,stage_dependent=False):
        c=self.c
        def freeze(x):
            return tuple(freeze(v) for v in x) if isinstance(x,(list,tuple)) else x
        frozen=freeze(J);key=(c.prec,self.s,h,diagonal,stage_dependent,frozen)
        if key in self.factors:
            factor=self.factors.pop(key);self.factors[key]=factor;return factor
        # Capture immutable source values, not a mutable Jacobian or dense matrix.
        matrix_args=(h,diagonal,frozen,stage_dependent)
        size=self.s*(1 if diagonal else len(J[0]) if stage_dependent else len(J))
        self.result.linear_factorizations+=1
        LU=None;piv=None;M=None;norm=None
        native=getattr(api._core,'NFloatLUFactor',None)
        if native is not None and 16<=size<=256 and 54<=c.prec<=4000:
            try:
                LU=native.radau(self.A,J,h,diagonal,stage_dependent,c.prec)
                condition,inverse_residual=map(c.mpf,LU.diagnostics())
                if not all(c.isfinite(v) and v>=0 for v in (condition,inverse_residual)):
                    raise ValueError('nonfinite native diagnostics')
                self.info['native_factorizations']+=1
                sizes=LU.block_sizes() if hasattr(LU,'block_sizes') else [size]
                if len(sizes)>1:
                    self.info['native_block_factorizations']+=1
                    self.info['max_native_blocks']=max(self.info['max_native_blocks'],len(sizes))
                    self.info['max_native_block_size']=max(self.info['max_native_block_size'],max(sizes))
                self.info['max_native_condition']=str(max(c.mpf(self.info['max_native_condition']),condition))
                self.info['max_native_inverse_residual']=str(max(c.mpf(self.info['max_native_inverse_residual']),inverse_residual))
            except (ValueError,OverflowError):
                LU=None;self.info['native_fallbacks']+=1
        if LU is None:
            M=self._matrix(*matrix_args);norm=max(c.fsum(abs(M[i,j]) for j in range(M.cols)) for i in range(M.rows))
            try:LU,piv=c.LU_decomp(M.copy(),use_cache=False)
            except ZeroDivisionError as e:raise _NewtonFailure('singular iteration matrix') from e
        factor=[M,LU,piv,False,norm,matrix_args]
        self.factors[key]=factor
        while len(self.factors)>4:self.factors.popitem(last=False)
        return factor

    def linear(self,factor,r):
        c=self.c;M,LU,piv,used,norm=factor[:5]
        self.info['linear_solves']+=1;self.info['factor_reuses']+=used;factor[3]=True
        if piv is None:
            try:
                raw,residual=LU.solve_checked(list(r))
                if len(raw)!=len(r):raise ValueError('native correction shape')
                x=c.matrix([c.mpf(v) for v in raw]);residual=c.mpf(residual)
                if any(not c.isfinite(v) for v in x) or not c.isfinite(residual) or residual<0 or residual>1000*len(r)*c.eps:
                    raise ValueError('native correction residual failed')
                self.info['native_linear_solves']+=1
                self.info['max_linear_residual']=str(max(c.mpf(self.info['max_linear_residual']),residual))
                return x
            except (ValueError,OverflowError):
                self.info['native_fallbacks']+=1;self.result.linear_factorizations+=1
                M=self._matrix(*factor[5]);norm=max(c.fsum(abs(M[i,j]) for j in range(M.cols)) for i in range(M.rows))
                try:LU,piv=c.LU_decomp(M.copy(),use_cache=False)
                except ZeroDivisionError as e:raise _NewtonFailure('singular iteration matrix') from e
                factor[0]=M;factor[1]=LU;factor[2]=piv;factor[4]=norm
        try:x=c.U_solve(LU,c.L_solve(LU,r,piv))
        except ZeroDivisionError as e:raise _NewtonFailure('singular triangular solve') from e
        residual=c.norm(M*x-r,'inf')/(1+c.norm(r,'inf')+norm*c.norm(x,'inf'))
        self.info['max_linear_residual']=str(max(c.mpf(self.info['max_linear_residual']),residual))
        if not c.isfinite(residual) or residual>1000*len(r)*c.eps:
            raise _NewtonFailure('linear residual failed')
        return x

    def _scales(self,y,Z):
        return [[self.atol+self.rtol*max(abs(y[k]),abs(z)) for k,z in enumerate(row)] for row in Z]

    def _residual(self,y,h,K,Z):
        c,s,A=self.c,self.s,self.A
        R=[[y[k]+h*c.fsum(A[i][j]*K[j][k] for j in range(s))-Z[i][k] for k in range(len(y))] for i in range(s)]
        scales=self._scales(y,Z)
        return R,scales,max(abs(v)/scale for row,srow in zip(R,scales) for v,scale in zip(row,srow))

    def step(self,t,y,h,jac=None):
        c,s,A=self.c,self.s,self.A;n=len(y)
        diagonal,J=self.jac(t,y) if jac is None else jac
        Z=[list(y) for _ in range(s)];native=None
        plan=self._native_plan if c.prec==self._native_bits else None
        if plan is not None:
            try:native=plan.start(y,h,self.rtol,self.atol)
            except (ValueError,OverflowError):self.info['native_stage_fallbacks']+=1
        previous=None;full=False;stage_dependent=False
        for iteration in range(self.max_iterations):
            api.check_abort()
            if iteration==4:
                diagonal,J=self.jac(t+self.nodes[s//2]*h,Z[s//2])
                self.info['jacobian_refreshes']+=1
            K=[self.f(t+self.nodes[i]*h,Z[i]) for i in range(s)]
            scales=None
            if native is not None:
                try:
                    raw,ratio=native.residual(K)
                    R=[[c.mpf(v) for v in row] for row in raw];residual=c.mpf(ratio)
                    self.info['native_stage_evaluations']+=1
                except (ValueError,OverflowError):
                    native=None;self.info['native_stage_fallbacks']+=1
            if native is None:R,scales,residual=self._residual(y,h,K,Z)
            self.info['newton_iterations']+=1
            # Switch only when observed simplified-Newton contraction cannot
            # reach the acceptance threshold within the remaining budget.
            if iteration>=6 and previous is not None and residual>c.mpf(1)/100:
                rate=residual/previous if previous else c.inf
                if rate>=1 or residual*rate**(self.max_iterations-iteration-1)>c.mpf(1)/100:
                    full=True
            if full and residual>c.mpf(1)/100:
                stage_jac=[self.jac(t+self.nodes[j]*h,Z[j]) for j in range(s)]
                diagonal=all(d for d,_ in stage_jac)
                if not diagonal and n*s>self.max_block:
                    raise UnsupportedDomainError('MP Radau dense stage system exceeds 256 rows')
                J=[j if diagonal or not d else [[j[k] if k==l else c.zero for l in range(n)] for k in range(n)] for d,j in stage_jac]
                stage_dependent=True
                self.info['jacobian_refreshes']+=s
                self.info['full_newton_iterations']+=1
            previous=residual
            if diagonal:
                columns=[self.linear(self.factor(h,True,[j[k] for j in J] if stage_dependent else J[k],stage_dependent),c.matrix([R[i][k] for i in range(s)])) for k in range(n)]
                D=[[columns[k][i] for k in range(n)] for i in range(s)]
            else:
                delta=self.linear(self.factor(h,False,J,stage_dependent),c.matrix([v for row in R for v in row]))
                D=[[delta[i*n+k] for k in range(n)] for i in range(s)]
            updated=None
            if native is not None:
                try:
                    raw,ratio=native.correct(D)
                    updated=[[c.mpf(v) for v in row] for row in raw];correction=c.mpf(ratio)
                    self.info['native_stage_updates']+=1
                except (ValueError,OverflowError):
                    native=None;self.info['native_stage_fallbacks']+=1
            if native is None:
                if scales is None:scales=self._scales(y,Z)
                correction=max(abs(D[i][k])/scales[i][k] for i in range(s) for k in range(n))
            if residual<=c.mpf(1)/100 and correction<=c.mpf(1)/100:
                self.info['max_stage_residual_ratio']=str(max(c.mpf(self.info['max_stage_residual_ratio']),residual))
                dense=Dense(t,h,y,K,self.basis,c,plan,self.info)
                return dense(t+h),dense
            if updated is not None:Z=updated
            else:
                for i in range(s):
                    for k in range(n):Z[i][k]+=D[i][k]
        raise _NewtonFailure('Newton iteration limit')

    def trial(self,t,y,h):
        self.info['attempted_steps']+=1
        if self.frozen is None or self.jac_age>=8:
            self.frozen=self.jac(t,y);self.jac_age=0
        jac=self.frozen;self.jac_age+=1
        _,coarse=self.step(t,y,h,jac)
        mid,first=self.step(t,y,h/2,jac)
        end,second=self.step(t+h/2,mid,h/2,jac)
        c=self.c;error=c.zero
        for numerator in (1,2,3,4,5,6):
            x=t+h*numerator/6
            a=coarse(x);b=(first if numerator<=3 else second)(x)
            error=max(error,max(abs(u-v)/(self.atol+self.rtol*max(abs(z),abs(v))) for u,v,z in zip(a,b,y)))
        return error,first,second

    def advance(self,t,y,h):
        c=self.c
        for _ in range(self.max_rejections):
            if t+h==t or t+h/2==t:raise RadauFailure('radau_step_underflow')
            try:
                error,first,second=self.trial(t,y,h)
            except _NewtonFailure:
                self.info['newton_failures']+=1;self.info['rejected_steps']+=1
                self.frozen=None
                h/=4;continue
            if not c.isfinite(error):raise RadauFailure('radau_nonfinite_error_estimate')
            # Conservative differences: no Richardson divisor or cancellation
            # extrapolation; accept the two finer pieces, never the coarse step.
            factor=c.mpf(4) if not error else min(c.mpf(4),max(c.mpf(1)/5,c.mpf(4)/5*error**(-c.one/(self.s+1))))
            if error<=1:
                self.info['max_accepted_error_ratio']=str(max(c.mpf(self.info['max_accepted_error_ratio']),error))
                return h,h*factor,first,second
            self.info['rejected_steps']+=1;h*=c.mpf(1)/2 if factor>=c.mpf(1)/2 else c.mpf(1)/4
        raise RadauFailure('radau_rejection_limit')
