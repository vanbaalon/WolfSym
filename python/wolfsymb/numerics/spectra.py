"""Numerical spectra with homogeneous pencils, residuals and explicit backend limits.

Machine eigenvectors are read-only NumPy columns; multiprecision vectors are a
NumericArray in the same (dimension, number_of_pairs) shape. Neither point vectors
nor small residuals imply certified eigenvectors or forward eigenvalue accuracy.
"""
from dataclasses import dataclass
from fractions import Fraction
import math
from decimal import Decimal
from .. import api
from ..errors import UnsupportedDomainError, NumericalPrecisionError
from .values import NumericArray, NumericValue, context, scalar, input_precision, from_point, flatten


@dataclass(frozen=True)
class HomogeneousEigenvalue:
    """alpha/beta; kind is finite, infinite, or indeterminate (both zero)."""
    alpha: NumericValue
    beta: NumericValue

    @property
    def kind(self):
        if not Decimal(self.beta.real) and not Decimal(self.beta.imag):
            return 'indeterminate' if not Decimal(self.alpha.real) and not Decimal(self.alpha.imag) else 'infinite'
        return 'finite'

    @property
    def value(self):
        if self.kind != 'finite':return None
        if Decimal(self.beta.real)==1 and not Decimal(self.beta.imag):return self.alpha
        c=context(max(self.alpha.digits,self.beta.digits)+20,shared=True)
        return from_point(self.alpha.to_mpmath(c)/self.beta.to_mpmath(c),self.alpha.digits,c)


@dataclass(frozen=True)
class SpectrumResult:
    """See eigensystem. Vectors are columns; enclosures certify eigenvalues only."""
    values: tuple
    vectors: object
    homogeneous: tuple
    residuals: tuple
    converged: tuple
    complete: bool
    reason: str
    backend: str
    digits: int
    requested: int
    max_iterations: int
    clusters: tuple
    condition_estimates: tuple | None = None
    eigenvalue_enclosures: tuple | None = None
    certified: bool = False
    iterations: int | None = None  # ARPACK/SciPy do not expose this count


@dataclass(frozen=True)
class NumericalRankResult:
    """See numerical_rank. Rank depends on the recorded singular-value threshold."""
    rank: int
    tolerance: NumericValue
    singular_values: tuple
    digits: int
    backend: str
    certified: bool = False


def _digits(d):
    if isinstance(d,bool) or not isinstance(d,int) or not 2<=d<=1200:
        raise ValueError('digits must be an integer in 2..1200')


def _deps():
    try:
        import numpy as np
        import scipy.linalg as la
        import scipy.sparse as sp
        return np,la,sp
    except ImportError as exc:
        raise UnsupportedDomainError('machine numerical linear algebra requires NumPy and SciPy') from exc


def _rows(a, digits, *, square=True):
    from ..matrices import PackedMatrix, SparseArray
    if isinstance(a, (PackedMatrix,SparseArray)):a=a.normal()
    if isinstance(a,NumericArray):shape,flat=a.shape,list(a.values)
    else:
        dtype=getattr(a,'dtype',None)
        if dtype is not None and dtype.kind in 'fc':
            available=input_precision(a)
            if available is not None and digits>available:
                raise UnsupportedDomainError(f'matrix input provides only {available} digits')
        shape,flat=flatten(a)
    if len(shape)!=2 or min(shape)==0 or (square and shape[0]!=shape[1]):
        raise UnsupportedDomainError('expected a nonempty '+('square' if square else 'rectangular')+' matrix')
    exact=True
    for x in flat:
        p=input_precision(x)
        if p is not None:
            exact=False
            if digits>p:raise UnsupportedDomainError(f'matrix input provides only {p} digits')
    return [flat[i:i+shape[1]] for i in range(0,len(flat),shape[1])],exact


def _machine(a,digits,*,sparse=False,square=True):
    np,la,sp=_deps()
    from ..matrices import SparseArray
    if isinstance(a,SparseArray) and sparse:
        if len(a.shape)!=2:raise UnsupportedDomainError('expected rank-two sparse matrix')
        c=context(15);keys=list(a.entries)
        data=[complex(scalar(a.entries[k],c)) for k in keys]
        if all(x.imag==0 for x in data):data=[x.real for x in data]
        a=sp.csc_matrix((data,([k[0] for k in keys],[k[1] for k in keys])),shape=a.shape)
    if sp.issparse(a):
        if not sparse:raise UnsupportedDomainError('request k for sparse spectra; dense conversion must be explicit')
        if len(a.shape)!=2 or min(a.shape)==0 or (square and a.shape[0]!=a.shape[1]):raise UnsupportedDomainError('expected nonempty square sparse matrix')
        p=input_precision(a)
        if p is not None and digits>p:raise UnsupportedDomainError('sparse matrix source precision is insufficient')
        out=a.astype(complex if a.dtype.kind=='c' else float,copy=True).tocsc();out.sum_duplicates();out.eliminate_zeros()
        if not np.isfinite(out.data).all():raise UnsupportedDomainError('matrix entries must be finite')
        return out
    if isinstance(a,np.ndarray) and a.dtype.kind in 'ifcu':
        if a.ndim!=2 or min(a.shape)==0 or (square and a.shape[0]!=a.shape[1]):raise UnsupportedDomainError('expected nonempty matrix with matching dimensions')
        p=input_precision(a)
        if p is not None and digits>p:raise UnsupportedDomainError('matrix source precision is insufficient')
        out=np.asarray(a,dtype=complex if a.dtype.kind=='c' else float)
    else:
        rows,_=_rows(a,digits,square=square);c=context(15)
        out=np.asarray([[complex(scalar(x,c)) for x in row] for row in rows])
        if not np.any(out.imag):out=out.real
    if not np.isfinite(out).all():raise UnsupportedDomainError('matrix entries must be finite')
    return out


def _hermitian(a,np,sp):
    if sp.issparse(a):
        diff=a-a.conjugate().T
        return diff.nnz==0 or not np.any(diff.data)
    return np.array_equal(a,a.conjugate().T)


def _ball(t):
    re,im,rd,id,rad,cert,exact=t
    # The printed decimal midpoint differs from Arb's binary midpoint. Include
    # a full decimal ulp per nonzero coordinate before exposing an enclosure.
    original=api.Ball(re,im,rad,rd,id,cert,exact).radius_exact
    rounding=sum((Fraction(10)**Decimal(x).as_tuple().exponent for x in (re,im) if Decimal(x)),Fraction(0))
    radius=original+rounding
    exponent=-radius.denominator.bit_length()
    units=radius/Fraction(2)**exponent
    mantissa=-(-units.numerator//units.denominator)
    upper=Fraction(mantissa)*Fraction(2)**exponent
    try:machine_radius=float(upper)
    except OverflowError:machine_radius=math.inf
    if math.isfinite(machine_radius) and machine_radius and Fraction(machine_radius)<upper:machine_radius=math.nextafter(machine_radius,math.inf)
    return api.Ball(re,im,machine_radius,rd,id,cert,f'{mantissa} {exponent}')


def _expr_rows(rows):
    return [[api.rational(x.numerator,x.denominator) if isinstance(x,Fraction) else api._as_expr(x) for x in row] for row in rows]


def _array_mp(a,digits,c):
    return NumericArray((a.rows,a.cols),tuple(from_point(a[i,j],digits,c) for i in range(a.rows) for j in range(a.cols)))


def _clusters(values,c,digits):
    # Report numerical clusters, not an assertion of exact multiplicity.
    groups=[];active=[];tol=c.mpf(10)**(-max(1,digits-3))
    order=sorted((i for i,v in enumerate(values) if v is not None),key=lambda i:(c.re(values[i]),c.im(values[i])))
    span=tol*max([1]+[abs(values[i]) for i in order])
    for i in order:
        v=values[i];active=[g for g in active if c.re(v)-c.re(values[g[0]])<=span]
        for group in active:
            u=values[group[0]]
            if abs(v-u)<=tol*max(1,abs(v),abs(u)):
                group.append(i);break
        else:
            group=[i];groups.append(group);active.append(group)
    return tuple(tuple(g) for g in groups if len(g)>1)


def eigensystem(matrix, b=None, *, digits=15, hermitian=None, k=None, which='LM',
                sigma=None, tolerance=None, max_iterations=1000, certified=False):
    """Compute numerical eigenpairs. See the reference page for precision and sparse limits.

    General pencils retain alpha/beta, including infinite and indeterminate pairs.
    Sparse selection is machine-only, standard (b=None), with 0<k<n-1.
    Certified requests require exact dense input with a simple spectrum and Arb.
    """
    _digits(digits);api.check_abort()
    if hermitian not in (None,True,False):raise ValueError('hermitian must be None, True or False')
    if not isinstance(max_iterations,int) or isinstance(max_iterations,bool) or max_iterations<1:raise ValueError('max_iterations must be positive')
    if k is None and (sigma is not None or which!='LM'):raise UnsupportedDomainError('which and sigma require a partial spectrum k')
    if k is not None and (digits>15 or certified or b is not None):raise UnsupportedDomainError('sparse partial spectra support machine standard eigenproblems only')
    if b is not None and (digits>15 or certified):raise UnsupportedDomainError('high-precision/certified generalized pencils are unsupported; B inverse A is not substituted')
    if digits>15 or certified:
        return _high_spectrum(matrix,digits,hermitian,tolerance,max_iterations,certified)
    np,la,sp=_deps();a=_machine(matrix,digits,sparse=k is not None)
    n=a.shape[0];bb=None if b is None else _machine(b,digits)
    if bb is not None and bb.shape!=a.shape:raise UnsupportedDomainError('A and B must have identical shapes')
    h=_hermitian(a,np,sp) and (bb is None or _hermitian(bb,np,sp))
    if hermitian is True and not h:raise UnsupportedDomainError('Hermitian dispatch requires an exactly Hermitian input array')
    h=h and hermitian is not False
    tol=10.**(-digits+2) if tolerance is None else float(tolerance)
    if not math.isfinite(tol) or tol<=0:raise ValueError('tolerance must be finite and positive')
    complete=True;conditions=None;reason='converged'
    if k is not None:
        from scipy.sparse.linalg import eigsh,eigs,ArpackNoConvergence,LinearOperator
        if not isinstance(k,int) or isinstance(k,bool) or not 0<k<n-1:raise ValueError('partial spectra require 0 < k < n-1')
        allowed={'LM','SM','LA','SA','BE'} if h and not np.iscomplexobj(a) else {'LM','SM','LR','SR','LI','SI'}
        if which not in allowed:raise UnsupportedDomainError('unsupported which for this matrix symmetry/type')
        if sigma is not None and (not np.isfinite(sigma) or (h and np.imag(sigma)!=0)):raise ValueError('invalid spectral shift')
        # A seeded start avoids global RNG state and makes convergence reproducible.
        start=np.random.default_rng(1729).standard_normal(n)
        if np.iscomplexobj(a):start=start+1j*np.random.default_rng(1730).standard_normal(n)
        kwargs=dict(k=k,which=which,sigma=sigma,tol=tol,maxiter=max_iterations,v0=start)
        solve=eigsh if h and not np.iscomplexobj(a) else eigs
        try:w,v=solve(a,**kwargs)
        except ArpackNoConvergence as exc:
            w,v=exc.eigenvalues,exc.eigenvectors
            if v is None:v=np.empty((n,0),dtype=complex)
            complete=False;reason='partial convergence: ARPACK iteration budget exhausted'
        alpha=np.asarray(w,dtype=complex);beta=np.ones(len(w),dtype=complex);backend='SciPy ARPACK'
    elif h:
        # Auto tries the Hermitian-definite pencil only after Cholesky succeeds.
        definite=True
        if bb is not None:
            try:la.cholesky(bb,check_finite=False)
            except la.LinAlgError:definite=False
        if not definite and hermitian is True:raise UnsupportedDomainError('Hermitian generalized problem requires positive-definite B')
        if definite:
            w,v=la.eigh(a,bb,driver="evd" if bb is None else "gvd",check_finite=False);alpha=w.astype(complex);beta=np.ones(n,dtype=complex)
            backend='SciPy LAPACK Hermitian';conditions=tuple(1. for _ in range(n)) if bb is None else None
        else:h=False
    if k is None and not h:
        w,left,v=la.eig(a,bb,left=True,right=True,homogeneous_eigvals=True,check_finite=False)
        alpha,beta=w;backend='SciPy LAPACK generalized' if bb is not None else 'SciPy LAPACK general'
        if bb is None:
            overlap=np.abs(np.sum(left.conjugate()*v,axis=0))
            conditions=tuple(float(y/x) if x else math.inf for x,y in zip(overlap,np.linalg.norm(left,axis=0)*np.linalg.norm(v,axis=0)))
    api.check_abort()
    # Euclidean unit vectors and a deterministic phase, including definite pencils.
    norms=np.sqrt(np.sum(np.abs(v)**2,axis=0))
    v/=norms[None,:]
    pivots=v[np.argmax(np.abs(v),axis=0),np.arange(v.shape[1])]
    v*=np.conjugate(pivots/np.abs(pivots))[None,:]
    # Round the returned homogeneous coordinates before checking their residuals.
    c=context(15)
    pairs=tuple(HomogeneousEigenvalue(from_point(complex(x),digits,c),from_point(complex(y),digits,c)) for x,y in zip(alpha,beta))
    aa=np.asarray([complex(p.alpha) for p in pairs]);be=np.asarray([complex(p.beta) for p in pairs])
    # Common scaling avoids overflow in A*v and the residual denominator.
    ma=float(np.max(np.abs(a.data))) if sp.issparse(a) and a.nnz else (0. if sp.issparse(a) else float(np.max(np.abs(a))))
    mb=1. if bb is None else float(np.max(np.abs(bb)))
    scale=max(ma,mb,1e-300);sa=a/scale;sb=None if bb is None else bb/scale
    an=float(np.sqrt(np.sum(np.abs(sa.data)**2))) if sp.issparse(sa) else la.norm(sa,'fro')
    bn=1/scale if bb is None else la.norm(sb,'fro')
    av=sa@v;bv=v/scale if bb is None else sb@v
    t=np.maximum(np.abs(aa),np.abs(be));safe=np.where(t==0,1,t)
    x,y=aa/safe,be/safe
    den=np.abs(y)*an+np.abs(x)*bn
    numerator=np.sqrt(np.sum(np.abs(av*y[None,:]-bv*x[None,:])**2,axis=0))
    residuals=np.divide(numerator,den,out=np.zeros_like(numerator),where=den!=0)
    residuals[t==0]=np.inf
    ok=tuple(r<=max(tol,50*np.finfo(float).eps) and p.kind!='indeterminate' for r,p in zip(residuals,pairs))
    if not all(ok):reason='one or more homogeneous residual checks failed or pencil is singular';complete=False
    v=np.array(v,copy=True);v.flags.writeable=False
    vals=tuple(p.value for p in pairs);cv=[None if x is None else complex(x) for x in vals]
    return SpectrumResult(vals,v,pairs,tuple(float(r) for r in residuals),ok,complete,reason,backend,digits,k or n,max_iterations,
                          _clusters(cv,c,digits),conditions)


def _high_spectrum(matrix,digits,hermitian,tolerance,max_iterations,certified):
    rows,exact=_rows(matrix,digits);n=len(rows);c=context(digits+30)
    a=c.matrix([[scalar(x,c) for x in row] for row in rows])
    if any(not c.isfinite(x) for x in a):raise UnsupportedDomainError('matrix entries must be finite')
    h=all(a[i,j]==c.conj(a[j,i]) for i in range(n) for j in range(n))
    if hermitian is True and not h:raise UnsupportedDomainError('input is not Hermitian at working precision')
    h=h and hermitian is not False
    if certified and not exact:raise UnsupportedDomainError('certified spectra require exact entries; approximate data are point inputs')
    enclosures=None
    if exact:
        try:
            ev,vr=api._core.matrix_spectrum_arb(_expr_rows(rows),digits,max_iterations,certified or not h)
            enclosures=tuple(_ball(t) for t in ev) if certified or not h else None
            def midpoint(t):return c.mpc(t[0],t[1]) if Decimal(t[1]) else c.mpf(t[0])
            w=[midpoint(t) for t in ev]
            v=c.matrix([[midpoint(t) for t in row] for row in vr]);backend='FLINT Arb simple spectrum' if enclosures is not None else 'FLINT Arb Hermitian QR (point estimates)'
        except NumericalPrecisionError:
            if certified:raise
            if h:w,v=c.eighe(a);w=list(w)
            else:w,v=c.eig(a,left=False,right=True)
            backend='mpmath QR fallback'
    elif h:
        w,v=c.eighe(a);w=list(w);backend='mpmath Hermitian'
    else:w,v=c.eig(a,left=False,right=True);backend='mpmath general QR'
    api.check_abort()
    if h:
        w=[c.re(x) for x in w]
        # General QR eigenvectors need not be orthogonal inside a repeated
        # Hermitian eigenspace. Reorthogonalize each numerical cluster twice.
        for group in (() if enclosures is not None else _clusters(w,c,digits)):
            basis=[]
            for j in group:
                col=v[:,j]
                for _ in range(2):
                    for q in basis:col-=q*(q.H*col)[0]
                norm=c.norm(col)
                if norm<c.mpf(10)**(-digits//2):
                    w,v=c.eighe(a);w=list(w);backend='mpmath Hermitian clustered fallback'
                    break
                col/=norm;basis.append(col)
                for i in range(n):v[i,j]=col[i]
                w[j]=c.re((col.H*a*col)[0])
            else:continue
            break
    for j in range(n):
        norm=c.sqrt(c.fsum(abs(v[i,j])**2 for i in range(n)))
        if not norm:raise NumericalPrecisionError('zero eigenvector from backend')
        pivot=max(range(n),key=lambda i:abs(v[i,j]));phase=c.conj(v[pivot,j])/abs(v[pivot,j])
        for i in range(n):v[i,j]=v[i,j]/norm*phase
    vectors=_array_mp(v,digits,c)
    v=c.matrix(n,n)
    for i,x in enumerate(vectors.values):v[i//n,i%n]=x.to_mpmath(c)
    values=tuple(from_point(x,digits,c) for x in w);w=[x.to_mpmath(c) for x in values]
    an=c.mnorm(a,'F');res=[]
    tol=c.mpf(10)**(-digits+2) if tolerance is None else scalar(tolerance,c)
    if not c.isfinite(tol) or c.im(tol) or tol<=0:raise ValueError('tolerance must be finite and positive')
    for j in range(n):
        col=v[:,j];den=(an+abs(w[j]))*c.norm(col)
        res.append(c.norm(a*col-w[j]*col)/den if den else c.mpf(0))
    ok=tuple(r<=tol for r in res);pairs=tuple(HomogeneousEigenvalue(x,from_point(1,digits,c)) for x in values)
    return SpectrumResult(values,vectors,pairs,tuple(str(r) for r in res),ok,all(ok),
                          'converged' if all(ok) else 'returned-point residual check failed',backend,digits,n,max_iterations,
                          _clusters(w,c,digits),tuple(1. for _ in w) if h else None,enclosures,enclosures is not None)


def eigenvalues(matrix, b=None, *, digits=None, **options):
    """Exact ordinary values unless digits/options or approximate input requests numerics.

    Generalized numerical values are HomogeneousEigenvalue objects, preserving infinities.
    """
    if digits is None and b is None and not options:
        _,exact=_rows(matrix,2)
        if exact:
            from ..script import _eigenvalues
            return _eigenvalues(matrix)
    result=eigensystem(matrix,b,digits=15 if digits is None else digits,**options)
    if not result.complete:raise NumericalPrecisionError(result.reason)
    return result.values if b is None else result.homogeneous


def eigenvectors(matrix, b=None, *, digits=None, **options):
    """Right eigenvectors as columns: exact (matrices.exact_eigensystem, Mathematica's normalization and order) for
    exact ordinary input without digits/options, numerical otherwise (digits default 15); see eigensystem."""
    if digits is None and b is None and not options:
        _,exact=_rows(matrix,2)
        if exact:
            from ..matrices import exact_eigenvectors
            vecs=exact_eigenvectors(matrix)
            return [list(col) for col in zip(*vecs)]
    if digits is None:digits=15
    result=eigensystem(matrix,b,digits=digits,**options)
    if not result.complete:raise NumericalPrecisionError(result.reason)
    return result.vectors


def matrix_exp(matrix, *, digits=None, certified=False):
    """Exact request retains symbolic behavior; digits selects numerical scaling/squaring.

    Certified numerical results are rows of Arb Balls for exact input. Otherwise
    machine output is a NumPy array and multiprecision output is NumericArray.
    """
    api.check_abort()
    if digits is None:
        _,exact=_rows(matrix,2)
        if exact and not certified:
            from ..script import _matrix_exp
            return _matrix_exp(matrix)
        digits=15
    _digits(digits)
    if digits<=15 and not certified:
        np,la,sp=_deps();a=_machine(matrix,digits);out=la.expm(a);api.check_abort()
        if not np.isfinite(out).all():raise NumericalPrecisionError('matrix exponential overflows machine output')
        return out
    rows,exact=_rows(matrix,digits);c=context(digits+30)
    if certified and not exact:raise UnsupportedDomainError('certified matrix exponential requires exact input')
    if exact:
        raw=api._core.matrix_exp_arb(_expr_rows(rows),digits)
        if certified:return tuple(tuple(_ball(t) for t in row) for row in raw)
        return NumericArray((len(rows),len(rows)),tuple(NumericValue(t[0],t[1],digits) for row in raw for t in row))
    out=c.expm(c.matrix([[scalar(x,c) for x in row] for row in rows]));api.check_abort()
    return _array_mp(out,digits,c)


def numerical_matrix_exp(matrix, *, digits=15, certified=False):
    """Numerical scaling/squaring exponential; the core matrix_exp API stays exact."""
    _digits(digits)
    return matrix_exp(matrix,digits=digits,certified=certified)


def numerical_rank(matrix, *, digits=15, tolerance=None, report=False):
    """SVD rank at a scale-dependent threshold, distinct from exact matrix_rank."""
    _digits(digits);api.check_abort()
    if digits<=15:
        np,la,sp=_deps();a=_machine(matrix,digits,square=False);s=la.svdvals(a,check_finite=False)
        c=context(15);backend='SciPy LAPACK SVD';shape=a.shape
        tol=max(shape)*10.**(-digits)*float(s[0]) if tolerance is None else float(tolerance)
    else:
        rows,_=_rows(matrix,digits,square=False);c=context(digits+30);a=c.matrix([[scalar(x,c) for x in row] for row in rows])
        if any(not c.isfinite(x) for x in a):raise UnsupportedDomainError('matrix entries must be finite')
        s=list(c.svd(a,compute_uv=False));shape=(a.rows,a.cols);backend='mpmath SVD'
        tol=max(shape)*c.mpf(10)**(-digits)*s[0] if tolerance is None else scalar(tolerance,c)
    if not c.isfinite(tol) or c.im(tol) or tol<0:raise ValueError('rank tolerance must be finite and nonnegative')
    api.check_abort();rank=sum(x>tol for x in s)
    return NumericalRankResult(int(rank),from_point(tol,digits,c),tuple(from_point(x,digits,c) for x in s),digits,backend) if report else int(rank)
