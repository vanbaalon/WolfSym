"""Physics special functions with Mathematica argument conventions (roadmap Stage 4).

Exact expressions by default; evaluate(..., backend='arb') supplies certified values.
The theta nome is q=exp(i*pi*tau), and its argument is the classical z, not z/pi.
"""
from __future__ import annotations
from fractions import Fraction
from math import factorial
from . import api
from ._core import Expr
from .errors import UnsupportedDomainError

__all__ = ['harmonic_number', 'hurwitz_zeta', 'barnes_g', 'elliptic_theta',
           'stieltjes_gamma', 'whittaker_w', 'chebyshev_t', 'chebyshev_u',
           'gegenbauer_c', 'function_expand']

def _head(name, *args):
    ctx=next((a.context for a in args if isinstance(a,Expr)),None)
    xs=[api._as_expr(a,ctx) for a in args]
    return api._core.builtin_function(name,xs[0].context,len(xs))(*xs)

def _int(x):
    try:
        return int(str(x)) if isinstance(x,Expr) and x.kind=='number' else None
    except ValueError:
        return None

def _nodes(e):
    seen=set();stack=[e]
    while stack:
        n=stack.pop()
        if n in seen:continue
        seen.add(n);yield n
        stack.extend(n.args)

def harmonic_number(n, r=None):
    """H_n or H_n^(r); finite rational sums for integer n>=0 and integer |r|<=32."""
    value=_head('harmonicNumber',n) if r is None else _head('harmonicNumber',n,r)
    if value.kind=='call' and value.name=='harmonicNumber':
        args=value.args
        exact=api._core.harmonic_finite(args[0],args[1] if len(args)==2 else api.number(1,args[0].context))
        if exact is not None:return exact
    return value

def hurwitz_zeta(s,a):
    """Hurwitz zeta zeta(s,a), with the principal branch in a and a pole at s=1."""
    return _head('hurwitzZeta',s,a)

def barnes_g(z):
    """The entire Barnes G function, G(1)=1 and G(z+1)=Gamma(z)G(z)."""
    return _head('barnesG',z)

def elliptic_theta(j,z,q=None):
    """theta_j(z,q); the two-argument form theta_j(q) sets z=0, |q|<1."""
    return _head('ellipticTheta',j,z) if q is None else _head('ellipticTheta',j,z,q)

def stieltjes_gamma(n,a=None):
    """Stieltjes constant gamma_n(a), the regular Laurent coefficients of Hurwitz zeta."""
    return _head('stieltjesGamma',n) if a is None else _head('stieltjesGamma',n,a)

def whittaker_w(k,m,z):
    """Principal Whittaker W through the existing confluent hypergeometric U engine."""
    ctx=next((a.context for a in (k,m,z) if isinstance(a,Expr)),None)
    k,m,z=(api._as_expr(a,ctx) for a in (k,m,z));half=api.number(Fraction(1,2),z.context)
    return api.exp(-z/2)*z**(m+half)*api.hypergeometricU(m-k+half,1+2*m,z)

def _degree(n):
    n=_int(api._as_expr(n))
    if n is None or not 0<=n<=256:
        raise UnsupportedDomainError('orthogonal polynomial degree must be an integer from 0 to 256')
    return n

def _chebyshev(n,x,second):
    n=_degree(n);x=api._as_expr(x);p=api.number(1,x.context)
    if n==0:return p
    q=(2*x if second else x)
    for _ in range(1,n):p,q=q,api.expand(2*x*q-p)
    return q

def chebyshev_t(n,x):
    """Exact Chebyshev polynomial T_n(x), 0<=n<=256."""
    return _chebyshev(n,x,False)

def chebyshev_u(n,x):
    """Exact Chebyshev polynomial U_n(x), 0<=n<=256."""
    return _chebyshev(n,x,True)

def gegenbauer_c(n,lam,x=None):
    """Exact Gegenbauer C_n^lambda(x); the two-argument form is 2*T_n(x)/n, n>0."""
    n=_degree(n)
    if x is None:
        if n==0:
            raise UnsupportedDomainError('two-argument GegenbauerC has a pole at degree zero')
        return 2*chebyshev_t(n,lam)/n
    ctx=next((a.context for a in (lam,x) if isinstance(a,Expr)),None)
    lam,x=api._as_expr(lam,ctx),api._as_expr(x,ctx);p=api.number(1,x.context)
    if n==0:return p
    q=2*lam*x
    for k in range(1,n):p,q=q,api.expand((2*(k+lam)*x*q-(k+2*lam-1)*p)/(k+1))
    return q

def _incomplete_gamma_closed(n):
    """Gamma(a, z) and Q(a, z) in closed form for a positive integer a <= 30, a half-integer m + 1/2 <= 20.5, and
    Gamma(0, z) = E_1(z): (n-1)! exp(-z) sum_(k<n) z^k/k! (DLMF 8.4.8), and Gamma(1/2, z) = sqrt(pi) erfc(sqrt(z)),
    Gamma(a+1, z) = a Gamma(a, z) + z^a exp(-z) (DLMF 8.4.6, 8.8.1); Q = Gamma(a, z)/Gamma(a). None when not closed."""
    reg=n.name=='gammaRegularized';a,z=n.args;ctx=z.context
    if a.kind!='number' or 'I' in str(a):return None
    q=Fraction(str(a))
    if q==0 and not reg:return api.expIntegralE(1,z)
    if q<=0:return None
    em=api.exp(-z)
    if q.denominator==1 and q<=30:
        k=int(q);terms=[];c=1
        for j in range(k-1,-1,-1):
            terms.append(c*z**j);c*=j
        v=em*sum(terms[1:],terms[0])
        return v/factorial(k-1) if reg else v
    if q.denominator==2 and q<=Fraction(41,2):
        m=int(q-Fraction(1,2));sz=api.sqrt(z);sp=api.sqrt(api.import_(api.pi,ctx))
        G=sp*api.erfc(sz)
        for j in range(m):G=Fraction(2*j+1,2)*G+z**j*sz*em
        # Gamma(m + 1/2) = (2m)! sqrt(pi)/(4^m m!)
        return G/(Fraction(factorial(2*m),4**m*factorial(m))*sp) if reg else G
    return None

def _rewrite(n):
    if n.kind!='call' or n.head.orders:return n
    a=n.args
    if n.name in ('Gamma','gammaRegularized') and len(a)==2:
        closed=_incomplete_gamma_closed(n)
        return n if closed is None else closed
    if n.name=='harmonicNumber':
        z=a[0];r=a[1] if len(a)>1 else api.number(1,z.context)
        finite=api._core.harmonic_finite(z,r)
        if finite is not None:return finite
        if r==1:return api.polygamma(0,z+1)+api.parse('EulerGamma',context=z.context)
        m=_int(r)
        if m is not None:return api.zeta(r)-hurwitz_zeta(r,z+1)
    if n.name=='hurwitzZeta':
        s,z=a;m=_int(s);k=_int(z)
        if k is not None and 1<=k<=128 and s!=1:
            value=api.zeta(s)
            if m is not None and 2<=m<=32 and m%2==0:
                # Euler's identity, using the same native Bernoulli polynomial
                # as the nonpositive-order Hurwitz values (no second value table).
                bernoulli=-m*hurwitz_zeta(1-m,api.number(1,z.context))
                pi=api.import_(api.pi,z.context)
                value=(-1)**(m//2+1)*bernoulli*(2*pi)**m/(2*factorial(m))
            return value-sum((api.number(j,z.context)**(-s) for j in range(1,k)),api.number(0,z.context))
        if m is not None and 2<=m<=32:
            return (-1)**m*api.polygamma(m-1,z)/factorial(m-1)
    return n

def function_expand(expr, *, assumptions=None, report=False):
    """Bounded special-function identities, preserving source restrictions in reports.

    Reuses the Gamma, polygamma, hypergeometric and special-value engines.
    Unsupported identities remain unchanged.
    """
    from .assumptions import Assumptions,current_assumptions,refine
    from .domain import domain_info
    e=api._as_expr(expr);facts=Assumptions(current_assumptions(),assumptions)
    required=list(domain_info(e).conditions());applied=[]
    if any(facts.ask(p) is False for p in required):
        raise UnsupportedDomainError('FunctionExpand assumptions select an excluded source domain')
    value=refine(e,facts)
    for _ in range(4):
        replacements={}
        for n in _nodes(value):
            changed=_rewrite(n)
            if changed!=n:replacements[n]=changed;applied.append((n,changed))
        if not replacements:break
        for old,new in replacements.items():value=api.replace(value,old,new)
    from .hypergeom import hyper_simplify
    value=hyper_simplify(value)
    from .gammasimp import gamma_simplify
    from .specialvalues import special_values
    result=gamma_simplify(value,report=True,facts=facts)
    # C3's conditions are explanatory strings, not predicate syntax. Preserve
    # them separately; derive typed restrictions from the pre-rewrite DAG.
    if result['removable']:required+=domain_info(value).conditions()
    value=result['value']
    value=special_values(value)
    value=refine(value,facts)
    if not report:return value
    return dict(value=value,required_conditions=sorted({p for p in required if facts.ask(p) is not True},key=str),
                assumptions=list(facts.predicates),residual_assumptions=list(facts.residual),
                source_domain=domain_info(e).to_json(),identity_conditions=result['conditions'],applied=applied)

def _register_values():
    from .specialvalues import register
    register('hurwitzZeta',lambda a:len(a)==2 and _int(a[0]) is not None and 2<=_int(a[0])<=32 and _int(a[1]) is not None and 2<=_int(a[1])<=128,
             lambda a:_rewrite(hurwitz_zeta(*a)),source='DLMF 25.11.3',samples=[(2,3),(3,2)],name='physics-positive-integer-shift')
_register_values()

SCRIPT_FUNCTIONS={'harmonicNumber':harmonic_number,'hurwitzZeta':hurwitz_zeta,'barnesG':barnes_g,
                  'ellipticTheta':elliptic_theta,'stieltjesGamma':stieltjes_gamma,
                  'whittakerW':whittaker_w,'chebyshevT':chebyshev_t,'chebyshevU':chebyshev_u,
                  'gegenbauerC':gegenbauer_c,'functionExpand':function_expand}
