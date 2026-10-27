"""Exact Q counterpart of cpp/holonomic's canonical logarithmic recurrence.

Uses the existing LocalBasis groups and theta polynomials; it does not implement
transport or a second basis convention. All recurrence residuals are checked.
"""
from fractions import Fraction
from math import comb,factorial
from .. import api
from ..errors import NoCertifiedMethod


def coefficients(basis,nterms):
    if isinstance(nterms,bool) or not isinstance(nterms,int) or not 1<=nterms<=10000:
        raise ValueError('nterms must be 1..10000')
    def rational(e):
        try:return Fraction(e.to_python())
        except (TypeError,ValueError,AttributeError):
            raise NoCertifiedMethod('exact Frobenius coefficients currently require rational theta coefficients and exponents') from None
    Q=[[rational(c) for c in row] for row in basis.Q]
    def shift(row,x,k):
        return [sum((row[j]*comb(j,p)*x**(j-p) for j in range(p,len(row))),Fraction(0)) for p in range(k)]
    result=[]
    for leader,offsets,mults in basis.groups:
        leader=rational(leader);K=sum(mults)
        if nterms<=max(offsets):raise ValueError('nterms must include every indicial root offset')
        elements=[(i,k) for i,m in enumerate(mults) for k in range(m)]
        U=[[] for _ in elements]
        for n in range(nterms):
            api.check_abort()
            ridx=offsets.index(n) if n in offsets else -1
            mu=mults[ridx] if ridx>=0 else 0
            q=shift(Q[0],leader+n,K+mu+1)
            if any(q[:mu]) or not q[mu]:raise NoCertifiedMethod('inconsistent exact indicial multiplicities')
            for e,(i,k) in enumerate(elements):
                rhs=[Fraction(0)]*K
                for j in range(1,min(n,len(Q)-1)+1):
                    qj=shift(Q[j],leader+n-j,K)
                    for l in range(K):rhs[l]-=sum(qj[p]*U[e][n-j][l+p] for p in range(K-l))
                un=[Fraction(0)]*K
                for m in range(K-1,mu-1,-1):un[m]=(rhs[m-mu]-sum(q[mu+p]*un[m+p] for p in range(1,K-m)))/q[mu]
                for l in range(mu):un[l]=Fraction(int(ridx==i and l==k))
                # Verify every log coefficient, including compatibility at resonance.
                if any(sum(q[p]*un[l+p] for p in range(K-l))!=rhs[l] for l in range(K)):
                    raise NoCertifiedMethod('exact logarithmic recurrence failed its residual check')
                U[e].append(tuple(un))
        result.extend(tuple(tuple(api.number(c) for c in row) for row in u) for u in U)
    return tuple(result)


def expressions(basis,nterms):
    coeffs=coefficients(basis,nterms);z=basis.system.variable
    if z is None:raise ValueError('series expressions require a named independent variable')
    t=basis.sigma/z if basis.at_infinity else basis.sigma*(z-api._as_expr(basis.point))
    out=[];e=0
    for leader,offsets,mults in basis.groups:
        for _ in range(sum(mults)):
            out.append(t**leader*sum((c*t**n*api.log(t)**l/factorial(l) for n,row in enumerate(coeffs[e]) for l,c in enumerate(row) if c!=0),api.number(0)))
            e+=1
    return tuple(out)
