"""Bound-aware derivatives of numerical observables, explicitly estimated."""
from .. import api
from ..errors import UnsupportedDomainError
from .functions import NumericFunction
from .values import scalar


def adapt(objective,n):
    if hasattr(objective,'as_numeric_function'):objective=objective.as_numeric_function()
    if not isinstance(objective,NumericFunction):objective=NumericFunction(objective,dimension=n)
    if objective.dimension!=n or objective.shape:raise ValueError('optimization requires a scalar numerical objective with matching dimension')
    return objective


def difference(function,x,k,ctx,digits,bounds,*,power=3):
    """Two second-order stencils, moving one-sided at a domain boundary."""
    step=ctx.mpf(10)**(-ctx.mpf(digits)/power)*max(1,abs(x[k]))
    lo,hi=bounds[k]
    if lo is not None and hi is not None:step=min(step,(hi-lo)/8)
    estimates=[]
    for h in (step,step/2):
        central=(lo is None or x[k]-h>=lo) and (hi is None or x[k]+h<=hi)
        direction=1 if hi is None or hi-x[k]>=2*h else -1
        offsets=(-1,1) if central else (0,direction,2*direction)
        values=[]
        for offset in offsets:
            point=list(x);point[k]+=offset*h
            if point[k]==x[k] and offset:raise UnsupportedDomainError('numerical derivative step underflow')
            values.append(function(point))
        if central:estimates.append([(b-a)/(2*h) for a,b in zip(*values)])
        else:estimates.append([direction*(-3*a+4*b-d)/(2*h) for a,b,d in zip(*values)])
    return estimates[-1],max((abs(a-b) for a,b in zip(*estimates)),default=ctx.zero)


class ObservableDerivatives:
    def __init__(self,function,bounds,digits):
        self.function=function;self.bounds=bounds;self.digits=digits
        self.gradient_error=0;self.hessian_error=0
        self.supplied=function.derivative_method in ('symbolic','supplied')
        self.derivative_method=function.derivative_method if self.supplied else 'bounded finite difference (estimated)'
        self.curvature_method='difference of gradient (estimated)'
    def value(self,x,c,digits):
        api.check_abort();values=self.function._values(x,c,digits)
        if any(c.im(v) or not c.isfinite(v) for v in values):raise UnsupportedDomainError('optimization requires finite real callback values')
        return values
    def gradient(self,x,c,digits):
        if self.supplied:
            result=list(self.function._jacobian(x,c,digits).values[0]);error=0
        else:
            result=[];error=0
            for k in range(len(x)):
                value,err=difference(lambda p:self.value(p,c,digits),x,k,c,digits,self.bounds)
                result.append(value[0]);error=max(error,err)
        if any(c.im(v) or not c.isfinite(v) for v in result):raise UnsupportedDomainError('optimization requires finite real derivatives')
        self.gradient_error=error
        return result
    def hessian(self,x,c,digits):
        columns=[];error=0
        for k in range(len(x)):
            column,err=difference(lambda p:self.gradient(p,c,digits),x,k,c,digits,self.bounds,power=3 if self.supplied else 4)
            columns.append(column);error=max(error,err)
        skew=max((abs(columns[i][j]-columns[j][i])/2 for i in range(len(x)) for j in range(len(x))),default=0)
        self.gradient(x,c,digits)  # Keep the gradient error at the reported point.
        self.hessian_error=error+skew
        return [(columns[i][j]+columns[j][i])/2 for i in range(len(x)) for j in range(len(x))]


class PreparedObservable:
    def __init__(self,owner,kind):self.owner=owner;self.kind=kind
    def values(self,x,ctx,digits):return getattr(self.owner,self.kind)(x,ctx,digits)


class ObservableHessian(PreparedObservable):
    def __init__(self,owner,n):super().__init__(owner,'hessian');self.n=n
    def matrix(self,values,scale,ctx,*,banded=False):
        rows=[[values[i*self.n+j]*scale[i]*scale[j] for j in range(self.n)] for i in range(self.n)]
        if ctx.dps>15:return rows
        import numpy as np
        return np.asarray(rows,dtype=float)
    def eigenvalues(self,values,scale,ctx):
        import numpy as np
        return np.linalg.eigvalsh(self.matrix(values,scale,ctx))
