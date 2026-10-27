"""One-dimensional sampled linear / supplied-slope cubic Hermite interpolation."""
from bisect import bisect_right
from ..errors import UnsupportedDomainError
from .values import context,scalar,input_precision,flatten,from_point,NumericArray
from .functions import NumericFunction


class InterpolatingFunction:
    def __init__(self,knots,values,*,derivatives=None,extrapolation='error',source_error=None,interpolation_error=None):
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
        check=context(max(30,self.precision_limit or 50));xs=[scalar(v,check) for v in self.knots]
        if any(check.im(v) or not check.isfinite(v) for v in xs) or any(a>=b for a,b in zip(xs,xs[1:])):
            raise ValueError('knots must be finite, real and strictly increasing')
        if any(not check.isfinite(scalar(v,check)) for v in data):raise ValueError('interpolation data must be finite')
        self.domain=(self.knots[0],self.knots[-1]);self.extrapolation=extrapolation
        self.error_info={'source_error':source_error,'interpolation_error':interpolation_error,'certified':False}
        for error in (source_error,interpolation_error):
            if error is not None and (not check.isfinite(scalar(error,check)) or scalar(error,check)<0):raise ValueError('error estimates must be nonnegative and finite')
        self._prepared={}

    def _values(self,x,ctx,digits,order=0):
        if self.precision_limit is not None and digits>self.precision_limit:raise UnsupportedDomainError('interpolation cannot promote source-data precision')
        if order not in (0,1,2,3):raise ValueError('supported derivative orders are 0..3')
        key=(ctx.prec,id(ctx) if ctx.dps>15 else None)
        if key not in self._prepared:
            if len(self._prepared)>=8:self._prepared.clear()
            xs=[scalar(v,ctx) for v in self.knots];ys=[[scalar(v,ctx) for v in row] for row in self._rows]
            ds=None if self.slopes is None else [[scalar(v,ctx) for v in row] for row in self.slopes]
            coeffs=[]
            for i,h in enumerate(b-a for a,b in zip(xs,xs[1:])):
                row=[]
                for k,y in enumerate(ys[i]):
                    delta=(ys[i+1][k]-y)/h
                    row.append((y,delta,0,0) if ds is None else (y,ds[i][k],(3*delta-2*ds[i][k]-ds[i+1][k])/h,(ds[i][k]+ds[i+1][k]-2*delta)/(h*h)))
                coeffs.append(row)
            self._prepared[key]=(xs,coeffs)
        xs,coeffs=self._prepared[key]
        if ctx.im(x) or not ctx.isfinite(x):raise UnsupportedDomainError('interpolation argument must be finite and real')
        if self.extrapolation=='error' and (x<xs[0] or x>xs[-1]):raise UnsupportedDomainError('interpolation point outside domain')
        i=min(max(bisect_right(xs,x)-1,0),len(xs)-2);t=x-xs[i];values=[]
        for a,b,c,d in coeffs[i]:
            values.append(((d*t+c)*t+b)*t+a if order==0 else (3*d*t+2*c)*t+b if order==1 else 6*d*t+2*c if order==2 else 6*d)
        return values

    def __call__(self,x,*,digits=15):return self.derivative(x,order=0,digits=digits)

    def derivative(self,x,order=1,*,digits=15):
        p=input_precision(x)
        if p is not None and digits>p:raise UnsupportedDomainError('interpolation argument has insufficient source precision')
        ctx=context(digits,shared=True);vals=self._values(scalar(x,ctx),ctx,digits,order)
        out=tuple(from_point(v,digits,ctx,source='interpolant; data and interpolation errors separate') for v in vals)
        return out[0] if not self.shape else NumericArray(self.shape,out)

    def as_numeric_function(self):
        def f(x,*,ctx):
            v=self._values(x,ctx,ctx.dps)
            return v[0] if not self.shape else v
        def j(x,*,ctx):return [[v] for v in self._values(x,ctx,ctx.dps,1)]
        if self.precision_limit is None:
            return NumericFunction(f,shape=self.shape,precision='arbitrary',jacobian=j,
                                   domain=(self.domain,) if self.extrapolation=='error' else None)
        ctx=context(self.precision_limit)
        return NumericFunction(lambda x:f(x,ctx=ctx),shape=self.shape,precision=self.precision_limit,
                               jacobian=lambda x:j(x,ctx=ctx),domain=(self.domain,) if self.extrapolation=='error' else None)

    def __repr__(self):return f'InterpolatingFunction({"cubic Hermite" if self.slopes is not None else "linear"}, {len(self.knots)} knots, shape={self.shape}, domain={self.domain})'


def interpolation(knots,values=None,**kwargs):
    """interpolation(x,y,derivatives=...) or interpolation([(x0,y0),...])."""
    if values is None:
        knots,values=zip(*knots)
    return InterpolatingFunction(knots,values,**kwargs)
