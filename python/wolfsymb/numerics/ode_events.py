"""Bounded exact isolation of event polynomials, not certified ODE trajectories.

Biscani & Izzo (2022), doi:10.1093/mnras/stac1092, motivate within-step
polynomial isolation. This original adapter uses WolfSymb/FLINT root_intervals;
it does not port heyoka's event integration or discontinuity/reset algorithm.
Bernstein subdivision follows Mourrain, Rouillier & Roy (2005), The Bernstein
Basis and Real Root Isolation, MSRI Publications 52, pp. 459-478 (original code).
"""
from fractions import Fraction as F
from math import comb,lcm
from .. import api
from .functions import _walk_many
from .values import scalar


class PolynomialEventUnavailable(Exception):pass


def _fraction(x):
    if hasattr(x,'_mpf_'):
        sign,man,exp,bc=x._mpf_
        if bc<0:raise PolynomialEventUnavailable('nonfinite polynomial coefficient')
        return F((-1 if sign else 1)*man)*F(2)**exp
    return F(x)


def _trim(p):
    while len(p)>1 and p[-1]==0:p.pop()
    if len(p)>97:raise PolynomialEventUnavailable('event polynomial exceeds degree 96')
    if any(max(v.numerator.bit_length(),v.denominator.bit_length())>32768 for v in p):
        raise PolynomialEventUnavailable('event coefficient exceeds 32768-bit budget')
    return p


def _add(a,b):
    p=list(a)+[F(0)]*max(0,len(b)-len(a))
    for i,v in enumerate(b):p[i]+=v
    return _trim(p)


def _mul(a,b):
    if len(a)+len(b)>98:raise PolynomialEventUnavailable('event polynomial exceeds degree 96')
    p=[F(0)]*(len(a)+len(b)-1)
    for i,x in enumerate(a):
        api.check_abort()
        for j,y in enumerate(b):p[i+j]+=x*y
    return _trim(p)


def _eval(p,x):
    v=F(0)
    for a in reversed(p):v=v*x+a
    return v


def _interval_roots(p,width):
    """Exact Bernstein/Descartes subdivision on [0,1], with a finite work cap.

    A single sign variation proves one simple interior root; zero proves none.
    Low degrees use the existing square-free isolator for arbitrary multiplicity.
    High-degree unresolved multiple clusters fail explicitly at the budget.
    """
    from ..polytools import RootInterval,_sgn_at
    if len(p)<=17:
        from ..polytools import root_intervals
        q=api.symbol('odeEventCoordinate')
        expression=sum((api.number(v)*q**i for i,v in enumerate(p) if v),api.number(0))
        for _ in range(17):
            isolated=root_intervals(expression,q,width=width)
            if not any(r.lo<bound<r.hi for r in isolated for bound in (0,1)):
                return [r for r in isolated if r.lo>=0 and r.hi<=1]
            width/=16
        raise PolynomialEventUnavailable('event roots unresolved at step boundary')
    n=len(p)-1
    den=lcm(*(v.denominator for v in p));integers=[int(v*den) for v in p]
    # A common positive scale clears both power-basis and binomial denominators.
    # Root-count signs need no Fraction normalization or coefficient gcds.
    binomials=[comb(n,j) for j in range(n+1)];scale=lcm(*binomials)
    weights=[v*(scale//b) for v,b in zip(integers,binomials)]
    bern=[sum(weights[j]*comb(k,j) for j in range(k+1)) for k in range(n+1)]
    roots={};intervals=[];stack=[(F(0),F(1),bern)];work=0
    def endpoint(x):
        if x in roots or _sgn_at(integers,x):return
        derivative=p;mult=0
        while derivative and _eval(derivative,x)==0:
            mult+=1;derivative=[i*derivative[i] for i in range(1,len(derivative))]
        roots[x]=RootInterval(x,x,mult)
    while stack:
        api.check_abort();lo,hi,b=stack.pop();work+=1
        if work>512:raise PolynomialEventUnavailable('event isolation exceeds 512 subdivisions')
        endpoint(lo);endpoint(hi)
        signs=[1 if v>0 else -1 for v in b if v]
        variation=sum(a!=z for a,z in zip(signs,signs[1:]))
        if not variation:continue
        if variation==1 and b[0] and b[-1]:
            gl=_sgn_at(integers,lo)
            for _ in range(4*width.denominator.bit_length()+32):
                mid=(lo+hi)/2;gm=_sgn_at(integers,mid)
                if not gm:endpoint(mid);break
                if hi-lo<=width:
                    intervals.append(RootInterval(lo,hi,1));break
                if gm==gl:lo=mid
                else:hi=mid
            else:raise PolynomialEventUnavailable('event refinement budget exceeded')
            continue
        # de Casteljau at one half, scaled uniformly by 2**n. Sign variations
        # are invariant under this positive scale; all arithmetic stays integer.
        left=[b[0]<<n];right=[b[-1]<<n];row=b
        while len(row)>1:
            row=[a+z for a,z in zip(row,row[1:])]
            shift=len(row)-1;left.append(row[0]<<shift);right.append(row[-1]<<shift)
        mid=(lo+hi)/2
        stack.append((mid,hi,list(reversed(right))));stack.append((lo,mid,left))
    return sorted([*intervals,*roots.values()],key=lambda r:r.lo)


class PolynomialEvent:
    def __init__(self,expression,system,ctx,digits,interval):
        self.c=ctx;self.digits=digits;self.interval=interval;self.cached=None
        self.reason=None;self.ops=[];self.state_dependent=False;self.outer_power=1
        if not isinstance(expression,api.Expr):self.reason='callback event';return
        # Isolate the base of a positive integer power. This preserves repeated
        # roots without expanding a high-degree square of a dense polynomial.
        if expression.kind=='pow' and expression.args[1].is_number():
            n=expression.args[1].to_python()
            if isinstance(n,(int,F)) and int(n)==n and 1<=n<=64:
                self.outer_power=int(n);expression=expression.args[0]
        nodes=_walk_many([expression],max_nodes=256,max_edges=1024)
        if nodes is None:self.reason='event graph exceeds 256-node/1024-edge budget';return
        positions={e:i for i,e in enumerate(nodes)};variables={system.time:0,**{v:i+1 for i,v in enumerate(system.states)}}
        try:
            for n in nodes:
                if n in variables:
                    self.ops.append(('input',variables[n]));self.state_dependent|=variables[n]>0
                elif not api.free_symbols(n):
                    # Preserve exact rational constants; freeze other real constants
                    # at the guarded working precision, with explicit approximation.
                    value=n.to_python() if n.is_number() else scalar(n,ctx)
                    if not isinstance(value,(int,F)):
                        value=scalar(n,ctx)
                        if ctx.im(value) or not ctx.isfinite(value):raise PolynomialEventUnavailable('nonreal polynomial coefficient')
                        value=ctx.re(value)
                    self.ops.append(('constant',_fraction(value)))
                elif n.kind in ('add','mul'):self.ops.append((n.kind,[positions[a] for a in n.args]))
                elif n.kind=='pow' and n.args[1].is_number():
                    exponent=n.args[1].to_python()
                    if not isinstance(exponent,(int,F)) or int(exponent)!=exponent or not 0<=exponent<=64:
                        raise PolynomialEventUnavailable('event requires nonnegative integer powers through 64')
                    self.ops.append(('pow',(positions[n.args[0]],int(exponent))))
                else:raise PolynomialEventUnavailable('nonpolynomial symbolic event')
        except PolynomialEventUnavailable as exc:self.reason=str(exc)

    def _compose(self,inputs):
        values=[];work=0
        for op,args in self.ops:
            api.check_abort()
            if op=='input':out=inputs[args]
            elif op=='constant':out=[args]
            elif op=='add':
                out=[F(0)]
                for i in args:out=_add(out,values[i])
            elif op=='mul':
                out=[F(1)]
                for i in args:
                    work+=len(out)*len(values[i]);out=_mul(out,values[i])
            else:
                i,n=args;out=[F(1)];base=values[i]
                while n:
                    if n&1:work+=len(out)*len(base);out=_mul(out,base)
                    n//=2
                    if n:work+=len(base)**2;base=_mul(base,base)
            if work>100000:raise PolynomialEventUnavailable('event composition exceeds work budget')
            values.append(_trim(list(out)))
        return values[-1]

    def roots(self,left,right,dense):
        if self.reason:raise PolynomialEventUnavailable(self.reason)
        if not self.state_dependent and self.cached is not None:return self.cached
        c=self.c
        if self.state_dependent:
            if not hasattr(dense,'coefficients'):raise PolynomialEventUnavailable('state polynomial requires Taylor dense output')
            if dense.t0!=left:raise PolynomialEventUnavailable('Taylor origin mismatch')
            a,h=_fraction(left),_fraction(right)-_fraction(left)
            inputs=[[a,h]]+[None]*len(dense.coefficients)
            # Only referenced states matter. Unused complex/high-degree states
            # must neither consume preparation work nor disable a real event.
            for index in {args for op,args in self.ops if op=='input' and args}:
                row=list(dense.coefficients[index-1])
                while len(row)>1 and row[-1]==0:row.pop()
                if any(c.im(v) or not c.isfinite(v) for v in row):raise PolynomialEventUnavailable('nonreal dense coefficients')
                inputs[index]=_trim([_fraction(c.re(v))*h**i for i,v in enumerate(row)])
        else:
            a=_fraction(self.interval[0]);h=_fraction(self.interval[1])-a;inputs=[[a,h]]
        p=self._compose(inputs)
        if all(v==0 for v in p):return [],True
        if len(p)==1:return [],False
        isolated=_interval_roots(p,F(1,10**(self.digits+3)))
        roots=[]
        for r in isolated:
            if r.lo<0 or r.hi>1:continue
            multiplicity=r.multiplicity*self.outer_power
            if multiplicity%2==0:crossing=0
            elif r.lo!=r.hi:crossing=1 if _eval(p,r.hi)>0 else -1
            else:
                derivative=p
                for _ in range(r.multiplicity):derivative=[i*derivative[i] for i in range(1,len(derivative))]
                crossing=1 if _eval(derivative,r.lo)>0 else -1
            bounds=sorted((a+h*r.lo,a+h*r.hi));mid=sum(bounds,F(0))/2
            time=c.mpf(mid.numerator)/mid.denominator
            roots.append((time,crossing,multiplicity,tuple(bounds)))
        result=(roots,False)
        if not self.state_dependent:self.cached=result
        return result
