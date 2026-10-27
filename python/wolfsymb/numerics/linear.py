"""Newton linear steps: factor reuse, verified refinement, and sparse Jacobians.

Low-precision factors are accelerators only. Residuals use the original matrix
and working precision; failure to refine falls back to a full-precision solve.
"""
import math
import warnings
from ..errors import UnsupportedDomainError
from .. import api


def solve_step(j,b,ctx,digits,mode='auto'):
    try:
        import numpy as np
        import scipy.linalg as la
        import scipy.sparse as sp
        import scipy.sparse.linalg as spla
    except ImportError as exc:
        if mode in ('auto','dense') and not hasattr(j,'tocsc'):
            if digits>15:
                a=ctx.matrix(j)
                return list(ctx.lu_solve(a,ctx.matrix(b))),ctx.cond(a),'multiprecision LU',0
            try:
                import numpy as np
                a=np.asarray(j,dtype=complex if any(ctx.im(v) for row in j for v in row) or any(ctx.im(v) for v in b) else float)
                return np.linalg.solve(a,np.asarray(b,dtype=a.dtype)).tolist(),float(np.linalg.cond(a)),'NumPy LU',0
            except ImportError:pass
        raise UnsupportedDomainError('accelerated system solves require numpy and scipy') from exc
    sparse=sp.issparse(j)
    if digits>15:
        if sparse or mode=='sparse':raise UnsupportedDomainError('sparse Jacobians currently support machine precision only')
        if mode in ('auto','mixed') and len(b)>=3:
            result=_multiprecision_refine(j,b,ctx,np,la)
            if result is not None:return result
        a=ctx.matrix(j)
        return list(ctx.lu_solve(a,ctx.matrix(b))),ctx.cond(a),'multiprecision LU fallback' if mode!='dense' else 'multiprecision LU',0
    if sparse and mode=='dense':j=j.toarray();sparse=False
    if mode=='sparse' and not sparse:j=sp.csc_matrix(j);sparse=True
    if sparse:
        a=j.astype(complex if np.iscomplexobj(j.data) else float).tocsc()
    elif isinstance(j,np.ndarray):
        a=np.asarray(j,dtype=complex if np.iscomplexobj(j) or any(ctx.im(v) for v in b) else float)
    else:
        a=np.asarray(j,dtype=complex if any(ctx.im(v) for row in j for v in row) or any(ctx.im(v) for v in b) else float)
    dtype=np.complex128 if np.iscomplexobj(a.data if sparse else a) or np.iscomplexobj(b) else np.float64
    a=a.astype(dtype);rhs=np.asarray(b,dtype=dtype)
    if not np.all(np.isfinite(a.data if sparse else a)) or not np.all(np.isfinite(rhs)):
        raise UnsupportedDomainError('nonfinite Jacobian or linear right-hand side')
    if sparse and mode!='mixed' and len(b)>=3:
        # Common 1-D implicit PDE stencil: exploit the band only after checking
        # every nonzero is on it. Strict row dominance supplies a condition bound.
        diagonal=a.diagonal();lower=a.diagonal(-1);upper=a.diagonal(1)
        if sum(np.count_nonzero(v) for v in (diagonal,lower,upper))==np.count_nonzero(a.data):
            off=np.zeros(len(b));off[1:]+=np.abs(lower);off[:-1]+=np.abs(upper)
            margin=float(np.min(np.abs(diagonal)-off))
            if margin>0:
                condition=float(np.max(np.abs(diagonal)+off))/margin
                if condition<1e7:
                    bands=np.zeros((3,len(b)),dtype=dtype);bands[0,1:]=upper;bands[1]=diagonal;bands[2,:-1]=lower
                    result=la.solve_banded((1,1),bands,rhs,check_finite=False)
                    return result.tolist(),condition,'sparse tridiagonal LU (dominance bound)',0
    anorm=float(spla.norm(a,1) if sparse else la.norm(a,1))
    anorm_inf=float(spla.norm(a,np.inf) if sparse else la.norm(a,np.inf))
    def factor(single):
        low=a.astype(np.complex64 if dtype==np.complex128 else np.float32) if single else a
        with warnings.catch_warnings():
            warnings.simplefilter('error',la.LinAlgWarning)
            if sparse:
                try:lu=spla.splu(low)
                except RuntimeError as exc:raise np.linalg.LinAlgError(str(exc)) from exc
                inverse=spla.LinearOperator(a.shape,matvec=lambda v:lu.solve(v.astype(low.dtype)),
                                           rmatvec=lambda v:lu.solve(v.astype(low.dtype),trans='H'),dtype=low.dtype)
                condition=anorm*float(spla.onenormest(inverse))
                solve=lambda v:lu.solve(v.astype(low.dtype)).astype(dtype)
            else:
                lu,piv=la.lu_factor(low,check_finite=False)
                rcond,info=la.get_lapack_funcs('gecon',(lu,))(lu,anorm)
                condition=math.inf if info or not rcond else 1/float(rcond)
                solve=lambda v:la.lu_solve((lu,piv),v.astype(low.dtype),check_finite=False).astype(dtype)
        return solve,condition
    refinements=0
    if mode=='mixed':
        try:
            solve,condition=factor(True)
            if not np.isfinite(condition) or condition*np.finfo(np.float32).eps>=0.05:raise ArithmeticError('single factor is too ill-conditioned')
            result=solve(rhs);last=np.inf
            for refinements in range(9):
                api.check_abort();res=rhs-a@result
                rn=float(la.norm(res,np.inf));scale=anorm_inf*float(la.norm(result,np.inf))+float(la.norm(rhs,np.inf))
                if rn<=8*np.finfo(float).eps*scale:
                    return result.tolist(),condition,'sparse single LU + double refinement' if sparse else 'single LU + double refinement',refinements
                if rn>=last/2 or refinements==8:break
                last=rn;result+=solve(res)
        except (ArithmeticError,np.linalg.LinAlgError,la.LinAlgWarning,ValueError,OverflowError):pass
    try:solve,condition=factor(False);result=solve(rhs)
    except la.LinAlgWarning as exc:raise np.linalg.LinAlgError(str(exc)) from exc
    label='sparse LU' if sparse else 'double LU'
    if mode=='mixed':label+=' fallback'
    return result.tolist(),condition,label,refinements


def _multiprecision_refine(j,b,ctx,np,la):
    """Double LU, original-precision residuals/corrections, normwise backward gate."""
    dtype=complex if any((hasattr(v,'_mpc_') or isinstance(v,complex)) and ctx.im(v) for row in j for v in row) or any(ctx.im(v) for v in b) else float
    try:
        native=None
        if dtype is float and ctx.prec<=4096 and hasattr(api._core,'NFloatResidualMatrix') and all(hasattr(v,'_mpf_') for row in j for v in row):
            native=api._core.NFloatResidualMatrix([list(row) for row in j],list(b),ctx.prec)
        a=np.asarray(native.machine_matrix() if native is not None else [[complex(v) if dtype is complex else float(v) for v in row] for row in j],dtype=dtype)
        if not np.all(np.isfinite(a)):return None
        with warnings.catch_warnings():
            warnings.simplefilter('error',la.LinAlgWarning)
            lu,piv=la.lu_factor(a,check_finite=False)
            rcond,info=la.get_lapack_funcs('gecon',(lu,))(lu,float(la.norm(a,1)))
            if info or rcond<1e-12:return None
            condition=1/float(rcond)
            def correction(res):
                # Normalization prevents a tiny high-precision residual underflowing
                # when passed to the machine factorization.
                scale=max(map(abs,res),default=ctx.mpf(0))
                if scale==0:return [ctx.mpf(0)]*len(res)
                low=np.asarray([complex(v/scale) if dtype is complex else float(v/scale) for v in res],dtype=dtype)
                delta=la.lu_solve((lu,piv),low,check_finite=False)
                if not np.all(np.isfinite(delta)):raise ArithmeticError('nonfinite correction')
                return [ctx.convert(v.item())*scale for v in delta]
            result=correction(b);last=ctx.inf
            if native is not None:anorm,bnorm=map(ctx.mpf,native.norms())
            else:anorm=max(ctx.fsum(abs(v) for v in row) for row in j);bnorm=max(map(abs,b))
            for iterations in range(min(64,math.ceil(ctx.dps/12)+3)):
                api.check_abort()
                res=list(map(ctx.mpf,native.residual(result))) if native is not None else [v-ctx.fdot(row,result) for row,v in zip(j,b)]
                rn=max(map(abs,res));scale=anorm*max(map(abs,result))+bnorm
                if rn<=16*ctx.eps*scale:return result,condition,'double LU + multiprecision refinement',iterations
                if rn>=last/2:return None
                last=rn;delta=correction(res);result=[x+d for x,d in zip(result,delta)]
    except (ArithmeticError,np.linalg.LinAlgError,la.LinAlgWarning,ValueError,OverflowError):return None
    return None
