"""One-dimensional sampled polynomial interpolation with explicit methods."""
from bisect import bisect_right, bisect_left
from dataclasses import dataclass
from decimal import Decimal
from fractions import Fraction
from .. import api
from ..errors import UnsupportedDomainError
from .values import context,scalar,input_precision,flatten,from_point,NumericArray,NumericValue
from .functions import NumericFunction


class InterpolatingFunction:
    """Prepared one-dimensional interpolant with explicit method and data precision."""
    def __init__(self,knots,values,*,derivatives=None,method=None,extrapolation='error',source_error=None,interpolation_error=None):
        method=('hermite' if derivatives is not None else 'linear') if method is None else method
        if method not in ('linear','hermite','cubic','local-cubic','pchip'):raise ValueError('method must be linear, hermite, cubic, local-cubic or pchip')
        if (method=='hermite')!=(derivatives is not None):raise ValueError('only hermite requires/accepts supplied derivatives')
        self.method=method
        if extrapolation not in ('error','polynomial'):raise ValueError('extrapolation must be error or polynomial')
        self.knots=tuple(knots);self.data=tuple(values)
        if len(self.knots)<2 or len(self.knots)!=len(self.data):raise ValueError('need at least two knots and one value per knot')
        shapes,rows=zip(*(flatten(v) for v in self.data))
        if any(s!=shapes[0] for s in shapes) or len(shapes[0])>1:raise ValueError('interpolation values must have one consistent scalar/vector shape')
        self.shape=shapes[0];self._rows=rows
        self.slopes=None
        if derivatives is not None:
            if len(derivatives)!=len(knots):raise ValueError('one derivative per knot required')
            ds,dr=zip(*(flatten(v) for v in derivatives))
            if any(s!=self.shape for s in ds):raise ValueError('derivative shape must match value shape')
            self.slopes=dr
        data=list(self.knots)+[v for row in rows for v in row]+([] if self.slopes is None else [v for row in self.slopes for v in row])
        self.precision_limit=min((p for v in data if (p:=input_precision(v)) is not None),default=None)
        # Builtin binary floats need no MP conversion to check
        # finiteness or ordering. Mixed/exact inputs keep the guarded check.
        machine_data=all(type(v) is float for v in data)
        check=context(15 if machine_data else max(30,self.precision_limit or 50));xs=[scalar(v,check) for v in self.knots]
        if any(check.im(v) or not check.isfinite(v) for v in xs) or any(a>=b for a,b in zip(xs,xs[1:])):
            raise ValueError('knots must be finite, real and strictly increasing')
        if any(not check.isfinite(scalar(v,check)) for v in data):raise ValueError('interpolation data must be finite')
        self.domain=(self.knots[0],self.knots[-1]);self.extrapolation=extrapolation
        self.error_info={'source_error':source_error,'interpolation_error':interpolation_error,'certified':False}
        error_check=context(max(30,self.precision_limit or 50)) if source_error is not None or interpolation_error is not None else check
        for error in (source_error,interpolation_error):
            if error is not None and (not error_check.isfinite(scalar(error,error_check)) or error_check.im(scalar(error,error_check)) or scalar(error,error_check)<0):raise ValueError('error estimates must be nonnegative and finite')
        self._prepared={};self._native={}

    def _prepare(self,ctx,digits,order):
        if self.precision_limit is not None and digits>self.precision_limit:raise UnsupportedDomainError('interpolation cannot promote source-data precision')
        if order not in (0,1,2,3):raise ValueError('supported derivative orders are 0..3')
        key=(ctx.prec,id(ctx) if ctx.dps>15 else None)
        if key not in self._prepared:
            if len(self._prepared)>=8:self._prepared.clear()
            xs=[scalar(v,ctx) for v in self.knots];ys=[[scalar(v,ctx) for v in row] for row in self._rows]
            if any(a>=b for a,b in zip(xs,xs[1:])):raise UnsupportedDomainError('knots collapse at working precision')
            if ctx.dps<=15 and self.method=='local-cubic' and len(xs)>=32 and len(xs)*max(1,len(ys[0]))<=250000:
                coeffs=_machine_local_pieces(xs,ys)
                if coeffs is not None:
                    self._prepared[key]=(xs,coeffs);return xs,coeffs
            ds=None if self.slopes is None else [[scalar(v,ctx) for v in row] for row in self.slopes]
            if self.method in ('cubic','pchip'):ds=_estimated_slopes(xs,ys,ctx,self.method)
            coeffs=[]
            for i,h in enumerate(b-a for a,b in zip(xs,xs[1:])):
                api.check_abort()
                if self.method=='local-cubic':
                    coeffs.append(_local_piece(xs,ys,i,ctx));continue
                row=[]
                for k,y in enumerate(ys[i]):
                    delta=(ys[i+1][k]-y)/h
                    row.append((y,delta,0,0) if ds is None else (y,ds[i][k],(3*delta-2*ds[i][k]-ds[i+1][k])/h,(ds[i][k]+ds[i+1][k]-2*delta)/(h*h)))
                coeffs.append(row)
            self._prepared[key]=(xs,coeffs)
        return self._prepared[key]

    def _values(self,x,ctx,digits,order=0):
        xs,coeffs=self._prepare(ctx,digits,order)
        if ctx.im(x) or not ctx.isfinite(x):raise UnsupportedDomainError('interpolation argument must be finite and real')
        if self.extrapolation=='error' and (x<xs[0] or x>xs[-1]):raise UnsupportedDomainError('interpolation point outside domain')
        i=min(max((bisect_left if self.method=='local-cubic' else bisect_right)(xs,x)-1,0),len(xs)-2);t=x-xs[i];values=[]
        row=coeffs[i].tolist() if hasattr(coeffs,'shape') else coeffs[i]
        for a,b,c,d in row:
            values.append(((d*t+c)*t+b)*t+a if order==0 else (3*d*t+2*c)*t+b if order==1 else 6*d*t+2*c if order==2 else 6*d)
        return values

    def __call__(self,x,*,digits=15):return self.derivative(x,order=0,digits=digits)

    def derivative(self,x,order=1,*,digits=15):
        if 15<digits<=1200 and hasattr(api._core,'NFloatInterpolant'):
            out=self.evaluate_many([x],order=order,digits=digits)
            return out.values[0] if not self.shape else NumericArray(self.shape,out.values)
        p=input_precision(x)
        if p is not None and digits>p:raise UnsupportedDomainError('interpolation argument has insufficient source precision')
        ctx=context(digits,shared=True);vals=self._values(scalar(x,ctx),ctx,digits,order)
        out=tuple(from_point(v,digits,ctx,source='interpolant; data and interpolation errors separate') for v in vals)
        return out[0] if not self.shape else NumericArray(self.shape,out)

    def evaluate_many(self,points,*,digits=15,order=0):
        """Evaluate a one-dimensional sequence in one native batch.

        Returns a NumericArray of shape (number_of_points, *value_shape). Higher
        precision uses FLINT nfloat when available (up to 1200 digits); the
        portable fallback retains the same approximate-data contract.
        """
        if not isinstance(digits,int) or isinstance(digits,bool) or not 2<=digits<=10000:
            raise ValueError('digits must be an integer from 2 to 10000')
        points=tuple(points)
        for x in points:
            p=input_precision(x)
            if p is not None and digits>p:raise UnsupportedDomainError('interpolation argument has insufficient source precision')
        ctx=context(digits if digits<=15 else digits+20,shared=True)
        key=(digits,order)
        if self.precision_limit is not None and digits>self.precision_limit:raise UnsupportedDomainError('interpolation cannot promote source-data precision')
        if order not in (0,1,2,3):raise ValueError('supported derivative orders are 0..3')
        native=hasattr(api._core,'DoubleInterpolant') if digits<=15 else digits<=1200 and hasattr(api._core,'NFloatInterpolant')
        native=native and bool(self._rows[0]) and not (self.method=='local-cubic' and order)
        source='interpolant; data and interpolation errors separate'
        if native:
            if key not in self._native:
                xs,coeffs=self._prepare(ctx,digits,order)
                if len(self._native)>=8:self._native.clear()
                array=hasattr(coeffs,'shape')
                complex_=bool((coeffs.imag!=0).any()) if array else any(ctx.im(v) for row in coeffs for c in row for v in c)
                degree=max(0,(1 if self.method=='linear' else 3)-order)
                packed=[]
                if array:
                    import numpy as np
                    poly=coeffs if order==0 else coeffs[:,:,1:]*[1,2,3] if order==1 else coeffs[:,:,2:]*[2,6] if order==2 else coeffs[:,:,3:]*6
                    packed=(np.concatenate((poly.real,poly.imag),axis=2) if complex_ else poly.real).ravel().tolist()
                for row in (() if array else coeffs):
                    for a,b,c,d in row:
                        poly=(a,b,c,d) if order==0 else (b,2*c,3*d) if order==1 else (2*c,6*d) if order==2 else (6*d,)
                        packed.extend(ctx.re(v) for v in poly[:degree+1])
                        if complex_:packed.extend(ctx.im(v) for v in poly[:degree+1])
                width=len(self._rows[0])*(2 if complex_ else 1)
                if not width:return NumericArray((len(points),)+self.shape,())
                ext=self.extrapolation=='polynomial'
                if digits<=15:backend=api._core.DoubleInterpolant(xs,packed,width,degree,ext)
                else:backend=api._core.NFloatInterpolant([_native_argument(x,ctx) for x in self.knots],[ctx.nstr(v,ctx.dps) for v in packed],width,degree,digits,ext)
                self._native[key]=(backend,complex_)
            backend,complex_=self._native[key]
            args=[_native_argument(x,ctx) for x in points]
            try:raw=backend.evaluate(args)
            except (IndexError,ValueError) as exc:raise UnsupportedDomainError(str(exc)) from exc
            if digits<=15:raw=[ctx.nstr(x,digits) for x in raw]
            step=2 if complex_ else 1
            out=tuple(NumericValue(raw[i],raw[i+1] if complex_ else '0',digits,source=source) for i in range(0,len(raw),step))
        else:
            # Validate even an empty query (including empty-vector data).
            self._prepare(ctx,digits,order)
            args=[scalar(x,ctx) for x in points]
            out=tuple(from_point(v,digits,ctx,source=source) for x in args for v in self._values(x,ctx,digits,order))
        return NumericArray((len(points),)+self.shape,out)

    def as_numeric_function(self):
        def f(x,*,ctx):
            v=self._values(x,ctx,ctx.dps)
            return v[0] if not self.shape else v
        def j(x,*,ctx):return [[v] for v in self._values(x,ctx,ctx.dps,1)]
        if self.precision_limit is None:
            out=NumericFunction(f,shape=self.shape,precision='arbitrary',jacobian=j,
                                   domain=(self.domain,) if self.extrapolation=='error' else None)
        else:
            ctx=context(self.precision_limit)
            out=NumericFunction(lambda x:f(x,ctx=ctx),shape=self.shape,precision=self.precision_limit,
                                jacobian=lambda x:j(x,ctx=ctx),domain=(self.domain,) if self.extrapolation=='error' else None)
        out.error_info=dict(self.error_info)
        return out

    def integrate(self,a,b,*,digits=15,report=False):
        """Integrate the stored polynomial pieces; source/model errors remain separate."""
        if not isinstance(digits,int) or isinstance(digits,bool) or not 2<=digits<=10000:raise ValueError('digits must be 2..10000')
        for v in (a,b):
            precision=input_precision(v)
            if precision is not None and precision<digits:raise UnsupportedDomainError('integration bound has insufficient source precision')
        c=context(digits if digits<=15 else digits+20,shared=True);xs,polys=self._prepare(c,digits,0)
        a,b=scalar(a,c),scalar(b,c)
        if any(c.im(v) or not c.isfinite(v) for v in (a,b)):raise ValueError('finite real integration bounds required')
        sign=1 if b>=a else -1;lo,hi=sorted((a,b))
        if self.extrapolation=='error' and (lo<xs[0] or hi>xs[-1]):raise UnsupportedDomainError('integration outside interpolation domain')
        cuts=[lo,*[x for x in xs if lo<x<hi],hi];terms=[[] for _ in self._rows[0]]
        if hasattr(polys,'shape'):
            import numpy as np
            api.check_abort();left=np.asarray(cuts[:-1]);h=np.diff(cuts)[:,None]
            ids=np.clip(np.searchsorted(xs,left,side='right')-1,0,len(xs)-2)
            u=(left-np.asarray(xs)[ids])[:,None];aa,bb,cc,dd=np.moveaxis(polys[ids],-1,0)
            with np.errstate(all='ignore'):
                pieces=h*(aa+bb*(u+h/2)+cc*(u*u+u*h+h*h/3)+dd*(u**3+3*u*u*h/2+u*h*h+h**3/4))
            terms=pieces.T.tolist()
        for left,right in (() if hasattr(polys,'shape') else zip(cuts,cuts[1:])):
            api.check_abort();i=min(max(bisect_right(xs,left)-1,0),len(xs)-2);u=left-xs[i];h=right-left
            for out,(aa,bb,cc,dd) in zip(terms,polys[i]):
                out.append(h*(aa+bb*(u+h/2)+cc*(u*u+u*h+h*h/3)+dd*(u**3+3*u*u*h/2+u*h*h+h**3/4)))
        values=tuple(from_point(sign*c.fsum(row),digits,c,source='integral of interpolant; source/model errors separate') for row in terms)
        value=NumericArray(self.shape,values) if self.shape else values[0]
        return InterpolationIntegral(value,dict(self.error_info),digits) if report else value

    def __repr__(self):return f'InterpolatingFunction({self.method}, {len(self.knots)} knots, shape={self.shape}, domain={self.domain})'


@dataclass(frozen=True)
class InterpolationIntegral:
    value: object
    error_info: dict
    working_digits: int
    quadrature_error: int = 0
    roundoff_error: object = None
    certified: bool = False


def _machine_local_pieces(xs,ys):
    """Vectorize the same local Newton recurrence; exceptional inputs fall back."""
    try:import numpy as np
    except ImportError:return None
    x=np.asarray(xs);y=np.asarray(ys)
    if not y.shape[1]:return None
    if x.dtype.kind not in 'fi' or y.dtype.kind not in 'fci':return None
    n=len(x);interval=np.arange(n-1);start=interval.copy();end=start+1
    with np.errstate(all='ignore'):
        mid=x[:-1]+x[1:]
        for _ in range(2):
            left=mid-2*x[np.maximum(start-1,0)];right=2*x[np.minimum(end+1,n-1)]-mid
            take_left=(start>0)&((end+1==n)|(left<right)|((left==right)&(start==interval)))
            start-=take_left;end+=~take_left
        ids=start[:,None]+np.arange(4);divided=y[ids];coeff=[divided[:,0,:]]
        for order in range(1,4):
            divided=(divided[:,1:,:]-divided[:,:-1,:])/(x[ids[:,order:]]-x[ids[:,:-order]])[:,:,None]
            coeff.append(divided[:,0,:])
        poly=[coeff[-1]]
        for j in range(2,-1,-1):
            offset=(x[ids[:,j]]-x[:-1])[:,None];out=[np.zeros_like(poly[0]) for _ in range(len(poly)+1)]
            for power,value in enumerate(poly):out[power]-=offset*value;out[power+1]+=value
            out[0]+=coeff[j];poly=out
        poly[0]=y[:-1];result=np.stack(poly,axis=-1)
    api.check_abort()
    return result if np.all(np.isfinite(result)) else None


def _local_piece(xs,ys,i,c):
    """Local degree <=3 Lagrange polynomial, in powers of x-xs[i]."""
    # Pick the nearest knots to the interval midpoint, always retaining both
    # endpoints. Prefer a centered window on exact distance ties. This matches the tested 1D
    # Mathematica default on nonuniform grids; uniform grids use centered pieces.
    start=i;end=i+1;mid_sum=xs[i]+xs[i+1]
    for _ in range(min(4,len(xs))-2):
        left=mid_sum-2*xs[start-1] if start>0 else None
        right=2*xs[end+1]-mid_sum if end+1<len(xs) else None
        if left is not None and (right is None or left<right or left==right and start==i):start-=1
        else:end+=1
    ids=list(range(start,end+1))
    rows=[]
    for k in range(len(ys[0])):
        divided=[ys[j][k] for j in ids];coeff=[divided[0]]
        for order in range(1,len(ids)):
            divided=[(divided[j+1]-divided[j])/(xs[ids[j+order]]-xs[ids[j]]) for j in range(len(divided)-1)]
            coeff.append(divided[0])
        poly=[coeff[-1]]
        for j in range(len(ids)-2,-1,-1):
            offset=xs[ids[j]]-xs[i];out=[c.zero]*(len(poly)+1)
            for power,value in enumerate(poly):out[power]-=offset*value;out[power+1]+=value
            out[0]+=coeff[j];poly=out
        poly[0]=ys[i][k];rows.append(tuple(poly+[c.zero]*(4-len(poly))))
    return rows


def _estimated_slopes(xs,ys,c,method):
    """Original implementation of local polynomial slopes / Fritsch–Butland PCHIP."""
    n=len(xs);width=len(ys[0]);out=[[c.zero]*width for _ in xs]
    if method=='cubic':
        # Differentiate the local interpolating polynomial at each knot. Four
        # knots reproduce a cubic; small tables reduce to quadratic/linear.
        for i,x in enumerate(xs):
            api.check_abort();start=min(max(i-1,0),max(0,n-4));ids=list(range(start,min(start+4,n)))
            weights=[]
            for j in ids:
                if j==i:weight=sum(1/(x-xs[k]) for k in ids if k!=i)
                else:
                    weight=1/(xs[j]-x)
                    for k in ids:
                        if k not in (i,j):weight*=(x-xs[k])/(xs[j]-xs[k])
                weights.append(weight)
            out[i]=[sum(weight*ys[j][k] for j,weight in zip(ids,weights)) for k in range(width)]
        return out
    if any(c.im(v) for row in ys for v in row):raise UnsupportedDomainError('PCHIP requires real data; use cubic or Hermite for complex values')
    hs=[b-a for a,b in zip(xs,xs[1:])]
    for k in range(width):
        delta=[(ys[i+1][k]-ys[i][k])/hs[i] for i in range(n-1)]
        if n==2:out[0][k]=out[1][k]=delta[0];continue
        for i in range(1,n-1):
            api.check_abort();a,b=delta[i-1:i+1]
            if a*b<=0:out[i][k]=c.zero
            else:
                w1=2*hs[i]+hs[i-1];w2=hs[i]+2*hs[i-1]
                out[i][k]=(w1+w2)/(w1/a+w2/b)
        for i,h0,h1,m0,m1 in [(0,hs[0],hs[1],delta[0],delta[1]),(n-1,hs[-1],hs[-2],delta[-1],delta[-2])]:
            slope=((2*h0+h1)*m0-h0*m1)/(h0+h1)
            if slope*m0<=0:slope=c.zero
            elif m0*m1<=0 and abs(slope)>3*abs(m0):slope=3*m0
            out[i][k]=slope
    return out


def interpolation(knots,values=None,**kwargs):
    """interpolation(x,y,derivatives=...) or interpolation([(x0,y0),...])."""
    if values is None:
        knots,values=zip(*knots)
    return InterpolatingFunction(knots,values,**kwargs)


def _native_argument(x,ctx):
    # Pass exact rational/decimal inputs directly; decimalizing an mpmath point
    # for every query costs more than the native polynomial evaluation itself.
    if ctx.dps>15:
        if isinstance(x,int):return str(int(x))
        if isinstance(x,Fraction):return str(x)
        if isinstance(x,NumericValue):
            if Decimal(x.imag):raise UnsupportedDomainError('interpolation argument must be real')
            return x.real
        if isinstance(x,(str,Decimal)):
            if not Decimal(x).is_finite():raise UnsupportedDomainError('interpolation argument must be finite')
            return str(x)
    value=scalar(x,ctx)
    if ctx.im(value) or not ctx.isfinite(value):raise UnsupportedDomainError('interpolation argument must be finite and real')
    return ctx.re(value) if ctx.dps<=15 else ctx.nstr(ctx.re(value),ctx.dps)
