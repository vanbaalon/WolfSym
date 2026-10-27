"""Rational matrix systems via verified cyclic-vector reduction to the existing holonomic engine.

Y'=A(x)Y, over Q(x) after explicit rational parameter specialization. Scalar
jets equal C(x)Y. Native certified scalar transport is conjugated by C; apparent
singularities introduced by C are retained, never confused with physical poles.
"""
from dataclasses import dataclass
from fractions import Fraction
from math import factorial
from .. import api
from ..errors import UnsupportedDomainError,NoCertifiedMethod,NumericalPrecisionError
from ..matrices import matrix_inverse,matrix_det,matrix_dot
from .continuation import (LinearODE,LocalBasis,CBall,BallMatrix,ContinuationPath,QQi,
                           _need_qqi,_connect,_resolve_endpoints,connection_matrix,transition_matrix,path_word)


def _e(x):return api._as_expr(x)
def _t(x):return api.cancel(api.together(_e(x)))
def _matrix(m):return tuple(tuple(_t(v) for v in row) for row in m)
def _eye(n):return [[_e(int(i==j)) for j in range(n)] for i in range(n)]
def _dot(a,b):return _matrix(matrix_dot(a,b,compact=False))
def _inverse(a):return _matrix(matrix_inverse(a,report=True)["value"])
def _at(m,x,p):return _matrix([[api.substitute(v,{x:_need_qqi(p).expr()}) for v in row] for row in m])
def _balls(m):return BallMatrix(len(m),len(m[0]),[CBall.exact(v) for row in m for v in row])
def _digits(digits):
    if isinstance(digits,bool) or not isinstance(digits,int) or not 1<=digits<=1000:
        raise ValueError('digits must be 1..1000')


def _good(m,digits):
    eps=Fraction(1,10**digits)
    return all(e.radius_exact<=eps*max(Fraction(1),abs(e.re),abs(e.im)) for e in m.entries)


def _poly(e,x):
    try:
        cs=api.coefficients(api.expand(e),x)
        if any(not isinstance(k,int) or k<0 for k in cs):raise ValueError()
        for c in cs.values():
            value=c.to_python()
            if isinstance(value,bool) or not isinstance(value,(int,Fraction)):raise ValueError()
            Fraction(value)
        return cs
    except (TypeError,ValueError):raise UnsupportedDomainError('system entries must be rational functions over Q in the independent variable') from None


def _roots(p,x):
    from ..algebraic import roots
    if len(_poly(p,x))==1 and x not in api.free_symbols(p):return ()
    return tuple(r for r,_ in roots(p,x,radicals=False))


@dataclass(frozen=True)
class SystemTransport:
    matrix: BallMatrix
    path: ContinuationPath
    word: tuple | None
    physical_singularities: tuple
    scalar_singularities: tuple
    requested_digits: int
    working_digits: int
    condition_estimate: str
    certified: bool = True
    normalization: str = 'original system coordinates'
    gauge_singularities: tuple = ()


def _condition(m):
    # This is a diagnostic, not an enclosure. LAPACK suffices away from severe
    # conditioning; retain multiprecision for large/ill-conditioned midpoints.
    try:
        import numpy as np
        a=np.array([[complex(float(e.re),float(e.im)) for e in row] for row in m.to_lists()])
        if np.isfinite(a).all():
            value=float(np.real(np.linalg.cond(a,1)))
            if np.isfinite(value) and value<1e12:return format(value,'.12g')
    except (ImportError,ValueError,OverflowError,ArithmeticError):pass
    import mpmath as mp
    c=mp.mp.clone();c.dps=30
    a=c.matrix([[c.mpc(c.mpf(e.re.numerator)/e.re.denominator,c.mpf(e.im.numerator)/e.im.denominator) for e in row] for row in m.to_lists()])
    try:return c.nstr(c.mnorm(a,1)*c.mnorm(a**-1,1),12)
    except ZeroDivisionError:return 'inf'


class RationalLinearSystem:
    """Homogeneous rational Y'=A(x)Y with certified scalar-engine transport.

    Bounded cyclic-vector search: coordinate rows, then polynomial rows. A user
    cyclic_row can override it. Failure is explicit, not a rank/completeness claim.
    Numerical paths avoid all scalarization poles; apparent poles may require a
    different cyclic row. Parameters must be assigned exact rational constants.
    """
    def __init__(self,matrix,variable,*,parameters=None,cyclic_row=None,max_dimension=8):
        if not isinstance(variable,api.Expr) or variable.kind!='symbol':raise ValueError('independent variable must be a symbol')
        if not matrix or any(len(row)!=len(matrix) for row in matrix):raise ValueError('nonempty square matrix required')
        if not 1<=len(matrix)<=max_dimension<=32:raise UnsupportedDomainError('system exceeds the declared dimension bound (maximum 32)')
        self.variable=variable;self.dimension=len(matrix);self.parameters=dict(parameters or {})
        if variable in self.parameters:raise ValueError('independent variable cannot be specialized')
        for v in self.parameters.values():
            if isinstance(v,(float,complex,bool)):raise UnsupportedDomainError('parameters must be exact rational values')
            try:
                value=_e(v).to_python()
                if isinstance(value,bool) or not isinstance(value,(int,Fraction)):raise ValueError()
                Fraction(value)
            except (TypeError,ValueError):raise UnsupportedDomainError('parameters must be exact rational values') from None
        if any(isinstance(v,(float,complex,bool)) for row in matrix for v in row):
            raise UnsupportedDomainError('matrix entries must be exact rational functions')
        original=_matrix(matrix)
        self.required_conditions=tuple(api.ne(api.fraction(v)[1],0) for row in original for v in row if api.fraction(v)[1]!=1)
        for row in original:
            for v in row:
                if api.substitute(api.fraction(v)[1],self.parameters)==0:
                    raise UnsupportedDomainError('parameter assignment makes a rational denominator identically zero')
        self.matrix=_matrix([[api.substitute(v,self.parameters) for v in row] for row in original])
        physical=[]
        for row in self.matrix:
            for v in row:
                n,d=api.fraction(v);_poly(n,variable);_poly(d,variable)
                physical.extend(_roots(d,variable))
        self.physical_singularities=tuple(dict.fromkeys(physical))
        self.constant=all(variable not in api.free_symbols(v) for row in self.matrix for v in row)
        n=self.dimension;x=variable
        if cyclic_row is not None:
            if len(cyclic_row)!=n:raise ValueError('cyclic row must match dimension')
            candidates=[list(cyclic_row)]
        else:
            candidates=_eye(n)+[[((x+s)**i)/factorial(i) for i in range(n)] for s in range(n+1)]
        for seed in candidates:
            api.check_abort()
            row=[_t(v) for v in seed]
            for v in row:
                num,den=api.fraction(v);_poly(num,x);_poly(den,x)
            C=[]
            for _ in range(n+1):
                C.append(row)
                row=[_t(api.diff(row[j],x)+sum((row[k]*self.matrix[k][j] for k in range(n)),_e(0))) for j in range(n)]
            det=_t(matrix_det(C[:n],report=True)["value"])
            if det==0:continue
            inv=_inverse(C[:n]);q=_dot([C[n]],inv)[0]
            self.cyclic_row=tuple(seed);self.gauge=_matrix(C[:n]);self.inverse_gauge=inv;self.gauge_determinant=det
            break
        else:raise NoCertifiedMethod('bounded cyclic-vector search found no invertible gauge; supply cyclic_row or use a smaller block decomposition')
        raw=[-a for a in q]+[_e(1)];den=_e(1)
        for v in raw:den=_t(den*api.fraction(v)[1]/api.gcd_poly(den,api.fraction(v)[1]))
        polys=[_t(v*den) for v in raw];common=polys[-1]
        for p in polys[:-1]:common=api.gcd_poly(common,p)
        polys=[_t(p/common) for p in polys]
        self.scalar=LinearODE(polys,variable=x,name='cyclic scalarization')
        companion=_eye(n)
        companion=[[_e(int(j==i+1)) for j in range(n)] for i in range(n-1)]+[list(q)]
        left=_dot(self.gauge,self.matrix);right=_dot(companion,self.gauge)
        self.gauge_residual=_matrix([[api.diff(self.gauge[i][j],x)+left[i][j]-right[i][j] for j in range(n)] for i in range(n)])
        if any(v!=0 for row in self.gauge_residual for v in row):raise ArithmeticError('cyclic gauge identity failed exact verification')
        self.scalar_singularities=_roots(polys[-1],x)
        gauge_points=list(_roots(api.fraction(det)[0],x))
        for row in self.gauge+self.inverse_gauge:
            for v in row:gauge_points.extend(_roots(api.fraction(v)[1],x))
        self.gauge_singularities=tuple(dict.fromkeys(gauge_points))
        self.apparent_singularities=tuple(s for s in dict.fromkeys(self.scalar_singularities+self.gauge_singularities) if s not in self.physical_singularities)

    @classmethod
    def from_scalar(cls,coefficients,variable,**options):
        """Companion system for sum(p[k](x)*D^k y)=0, low derivative first."""
        if isinstance(coefficients,LinearODE):
            if coefficients.variable is not None and coefficients.variable!=variable:raise ValueError('scalar variable mismatch')
            coefficients=[sum((_e(c)*variable**i for i,c in enumerate(row)),_e(0)) for row in coefficients.p]
        p=[_t(c) for c in coefficients]
        if len(p)<2 or p[-1]==0:raise ValueError('nonzero highest coefficient and order >=1 required')
        n=len(p)-1
        return cls([[_e(int(j==i+1)) for j in range(n)] for i in range(n-1)]+[[-a/p[-1] for a in p[:-1]]],variable,cyclic_row=[1]+[0]*(n-1),**options)

    def local_basis(self,point=0,*,candidates=None):
        """Canonical scalar Frobenius basis mapped back by the verified rational gauge.

        At ordinary scalar points the normalization is the canonical Taylor basis,
        not necessarily identity in original system coordinates. Local coefficients
        may be exact over Q; certified evaluations use the native majorant bounds.
        """
        p=_need_qqi(point).expr()
        # A derivative companion can have higher matrix poles even when the
        # scalar equation is Fuchsian. Use the verified scalar gauge criterion.
        if not self.scalar.is_regular_singular(p):
            raise NoCertifiedMethod('irregular singular points and Stokes reduction are unsupported')
        if candidates is None:
            leading=sum((c*p**i for i,c in enumerate(self.scalar.p[-1])),_e(0))
            if leading!=0:candidates=list(range(self.dimension))
        return SystemLocalBasis(self,self.scalar.local_basis(p,candidates=candidates))

    def _path(self,path):
        path=path if isinstance(path,ContinuationPath) else ContinuationPath(path)
        # Validate original poles even when a scalar gauge cancels them.
        singular=() if self.constant else tuple(dict.fromkeys(self.physical_singularities+self.scalar_singularities+self.gauge_singularities))
        from ..algebraic import to_algnum
        for pole in singular:
            for a,b in zip(path.points,path.points[1:]):
                if a==b:continue
                ratio=to_algnum(_t((pole-a.expr())/(b.expr()-a.expr())))
                if ratio.is_real() and ratio.sign()>=0 and to_algnum(1).sub(ratio).sign()>=0:
                    raise UnsupportedDomainError('continuation path intersects a physical or scalarization singularity')
            if to_algnum(_t(pole-path.start.expr())).is_zero():raise UnsupportedDomainError('path starts at a singularity')
        word=path_word(path.points,singular) if all(_gaussian(s) for s in singular) else None
        return path,word

    def transport(self,path,*,digits=30):
        """Certified transport in original coordinates, with accuracy escalation after gauge conversion."""
        _digits(digits)
        path,word=self._path(path)
        if self.constant:
            # Exact constant systems are entire and path independent. Reuse the
            # existing Arb scaling/squaring backend, including decimal-rounding bounds.
            from ..numerics.spectra import _ball
            delta=path.end.expr()-path.start.expr()
            argument=[[v*delta for v in row] for row in self.matrix]
            for extra in (10,30,70,150):
                work=digits+extra
                try:rows=api._core.matrix_exp_arb(argument,work)
                except NumericalPrecisionError:continue
                converted={};entries=[]
                for row in rows:
                    for raw in row:
                        key=tuple(raw)
                        if key not in converted:
                            e=_ball(raw);r=e.radius_exact
                            converted[key]=(Fraction(e.real),Fraction(e.imag),r,r)
                        entries.append(CBall(*converted[key]))
                value=BallMatrix(self.dimension,self.dimension,entries)
                if _good(value,digits):return SystemTransport(value,path,word,self.physical_singularities,self.scalar_singularities,digits,work,_condition(value),normalization='original system coordinates; constant Arb matrix exponential',gauge_singularities=self.gauge_singularities)
            raise NumericalPrecisionError('constant-system matrix exponential exhausted precision escalation')
        c0=_balls(_at(self.gauge,self.variable,path.start));p1=_balls(_at(self.inverse_gauge,self.variable,path.end))
        for extra in (10,30,70,150):
            work=digits+extra
            try:scalar=transition_matrix(self.scalar,path,digits=work)
            except NumericalPrecisionError:continue
            value=p1@scalar@c0
            if _good(value,digits):return SystemTransport(value,path,word,self.physical_singularities,self.scalar_singularities,digits,work,_condition(value),gauge_singularities=self.gauge_singularities)
        raise NumericalPrecisionError('system gauge conversion did not attain the requested enclosure radius')

    def connection(self,source,target,path,*,digits=30):
        _digits(digits)
        if source.system is not self or target.system is not self:raise ValueError('bases must belong to this system')
        path=path if isinstance(path,ContinuationPath) else ContinuationPath(path)
        resolved,word=self._path(_resolve_endpoints(path,source.scalar_basis,target.scalar_basis))
        for extra in (10,30,70,150):
            try:value=connection_matrix(self.scalar,path,src=source.scalar_basis,dst=target.scalar_basis,digits=digits+extra)
            except NumericalPrecisionError:continue
            if _good(value,digits):
                return SystemTransport(value,path,word,self.physical_singularities,self.scalar_singularities,digits,digits+extra,_condition(value),normalization='target canonical local basis <- source canonical local basis',gauge_singularities=self.gauge_singularities)
        raise NumericalPrecisionError('connection accuracy insufficient after precision escalation')

    def monodromy(self,loop,*,basis=None,digits=30):
        _digits(digits)
        loop=loop if isinstance(loop,ContinuationPath) else ContinuationPath(loop)
        if not loop.is_closed:raise ValueError('monodromy requires a closed path')
        if basis is None:return self.transport(loop,digits=digits)
        if basis.system is not self:raise ValueError('basis belongs to another system')
        e=basis.scalar_basis.eval_point(loop.start)
        _,word=self._path(([e] if e!=loop.start else [])+list(loop.points)+([e] if e!=loop.start else []))
        from .continuation import monodromy_matrix
        for extra in (10,30,70,150):
            try:value=monodromy_matrix(self.scalar,loop,basis.scalar_basis,digits+extra)
            except NumericalPrecisionError:continue
            if _good(value,digits):
                return SystemTransport(value,loop,word,self.physical_singularities,self.scalar_singularities,digits,digits+extra,_condition(value),normalization='canonical local basis; columns continue as Phi -> Phi M',gauge_singularities=self.gauge_singularities)
        raise NumericalPrecisionError('monodromy accuracy insufficient after precision escalation')

    def solve(self,initial,point=0):
        if len(initial)!=self.dimension:raise ValueError('one exact initial value per system component')
        self._path([point])
        data=tuple(_need_qqi(v,'initial value').expr() for v in initial)
        return LinearSystemSolution(self,_need_qqi(point),data)

    def boundary_solution(self,conditions,*,basepoint,paths=None):
        """Exactly n linear scalar conditions (point, row weights, value).

        Paths run from basepoint to each condition point; omitted paths are straight.
        The coefficient matrix is solved with ball arithmetic afresh at each precision.
        """
        n=self.dimension
        if len(conditions)!=n or any(len(row)!=3 or len(row[1])!=n for row in conditions):raise ValueError('need n conditions (point, n weights, value)')
        cs=tuple((_need_qqi(p),tuple(_need_qqi(a).expr() for a in row),_need_qqi(v).expr()) for p,row,v in conditions)
        return LinearSystemSolution(self,_need_qqi(basepoint),None,cs,dict(paths or {}))


def _gaussian(s):
    try:_need_qqi(s);return True
    except UnsupportedDomainError:return False


@dataclass
class SystemLocalBasis:
    system: RationalLinearSystem
    scalar_basis: LocalBasis

    @property
    def normalization(self):return self.scalar_basis.describe()+'; Y=C(x)^(-1)*(f,...,f^(n-1))'

    def coefficients_exact(self,nterms=8):return self.scalar_basis.coefficients_exact(nterms)

    def series_exact(self,nterms=8):
        """Matrix of truncated expressions. Order is scalar Frobenius order before the rational gauge."""
        fs=self.scalar_basis.series_exact(nterms);x=self.system.variable;n=self.system.dimension
        jets=[[api.diff(f,x,k) for f in fs] for k in range(n)]
        return _dot(self.system.inverse_gauge,jets)

    def evaluate(self,point,*,digits=30):
        """Full certified local basis, not substitution into the truncated expressions."""
        _digits(digits)
        self.system._path([point])
        point=_need_qqi(point);p=_balls(_at(self.system.inverse_gauge,self.system.variable,point))
        for extra in (10,30,70,150):
            jet=_connect(self.system.scalar,[point],self.scalar_basis,None,None,digits+extra)
            result=p@jet
            if _good(result,digits):return result
        raise NumericalPrecisionError('local basis gauge conversion failed requested accuracy')


@dataclass
class LinearSystemSolution:
    system: RationalLinearSystem
    basepoint: QQi
    initial: tuple | None
    conditions: tuple = ()
    paths: dict | None = None

    def _initial(self,digits):
        if self.initial is not None:return _balls([[v] for v in self.initial]),'initial data'
        rows=[];rhs=[]
        for point,weights,value in self.conditions:
            path=self.paths.get(point,self.paths.get(point.expr(),[self.basepoint,point]))
            path=path if isinstance(path,ContinuationPath) else ContinuationPath(path)
            if path.start!=self.basepoint or path.end!=point:raise ValueError('boundary condition path has wrong endpoints')
            T=self.system.transport(path,digits=digits+10).matrix
            row=(_balls([weights])@T).row(0);rows.append(row);rhs.append([value])
        M=BallMatrix(len(rows),len(rows),[v for row in rows for v in row])
        data=M.inv()@_balls(rhs)
        residual=M@data-_balls(rhs)
        if any(not e.contains_zero() for e in residual.entries):raise NumericalPrecisionError('boundary residual does not enclose zero')
        return data,_condition(M)

    def evaluate(self,point=None,*,path=None,digits=30):
        _digits(digits)
        if path is None:
            if point is None:raise ValueError('provide a point or path')
            path=ContinuationPath([self.basepoint,point])
        else:path=path if isinstance(path,ContinuationPath) else ContinuationPath(path)
        if path.start!=self.basepoint:raise ValueError('solution path must start at its initial point')
        if point is not None and path.end!=_need_qqi(point):raise ValueError('point disagrees with path endpoint')
        for extra in (10,30,70,150):
            try:
                data,condition=self._initial(digits+extra)
                report=self.system.transport(path,digits=digits+extra)
            except NumericalPrecisionError:continue
            value=report.matrix@data
            if _good(value,digits):
                value.info.update(path=path,word=report.word,digits=digits,condition_estimate=condition,certified=True)
                return value
        raise NumericalPrecisionError('solution/boundary conditioning exhausted precision escalation')

    __call__=evaluate
