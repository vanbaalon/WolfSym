"""Prepared scalar inverse on a caller-declared smooth monotone branch.

Implicit differentiation gives dx/dz=1/f'(x). Sampled branch checks are
numerical diagnostics, never a proof of monotonicity or global root uniqueness.
"""
from collections import OrderedDict
from .. import api
from ..errors import UnsupportedDomainError,NumericalPrecisionError
from .functions import numeric_function,NumericFunction
from .roots import find_root
from .values import context,scalar,from_point
from .ode import _precision


class InverseBranch:
    """Reusable real scalar inverse with explicit branch and singularity checks."""
    def __init__(self,function,interval,*,monotonic,digits=15,min_slope=None,max_iterations=100,max_evaluations=2000):
        if monotonic not in ('increasing','decreasing'):raise ValueError('declare monotonic="increasing" or "decreasing"')
        if isinstance(digits,bool) or not isinstance(digits,int) or not 2<=digits<=200:raise ValueError('digits must be 2..200')
        self.function=numeric_function(function)
        if self.function.dimension!=1 or self.function.shape:raise UnsupportedDomainError('inverse branches require a scalar function of one real variable')
        if self.function._expressions is None and self.function._jac_callback is None:
            raise UnsupportedDomainError('callback inverse branches require a supplied derivative')
        if len(interval)!=2:raise ValueError('two branch endpoints required')
        _precision(interval,digits);self._c=context(digits if digits<=15 else digits+20);c=self._c
        a,b=[scalar(v,c) for v in interval]
        if any(c.im(v) or not c.isfinite(v) for v in (a,b)) or a>=b:raise ValueError('increasing finite real branch bounds required')
        self.interval=tuple(interval);self.working_digits=digits;self.monotonic=monotonic
        self.max_iterations=max_iterations;self.max_evaluations=max_evaluations
        for v in (max_iterations,max_evaluations):
            if isinstance(v,bool) or not isinstance(v,int) or v<1:raise ValueError('positive integer root budgets required')
        self._bounds=(a,b);self._sign=1 if monotonic=='increasing' else -1
        fa,fb=self._f(a),self._f(b)
        if self._sign*(fb-fa)<=0:raise UnsupportedDomainError('branch endpoints contradict the monotonic declaration')
        self._range=tuple(sorted((fa,fb)))
        scale=abs((fb-fa)/(b-a))
        self.min_slope=scale*c.mpf(10)**(-max(3,digits//2)) if min_slope is None else scalar(min_slope,c)
        if c.im(self.min_slope) or not c.isfinite(self.min_slope) or self.min_slope<0:raise ValueError('min_slope must be finite and nonnegative')
        for k in range(33):self._slope(a+(b-a)*k/32)
        self.certified=False;self.accuracy_digits=None;self.root_solves=0;self.cache_hits=0;self._cache=OrderedDict()
    def _f(self,x):
        v=self.function._values([x],self._c,self.working_digits)[0]
        if self._c.im(v) or not self._c.isfinite(v):raise UnsupportedDomainError('inverse branch function must be finite and real')
        return v
    def _slope(self,x):
        v=self.function._jacobian([x],self._c,self.working_digits).values[0][0]
        if self._c.im(v) or not self._c.isfinite(v) or self._sign*v<=self.min_slope:
            raise UnsupportedDomainError('inverse branch derivative is singular, too small or contradicts monotonicity')
        return v
    @property
    def domain(self):return tuple(from_point(v,self.working_digits,self._c) for v in self._range)
    def _point(self,value,internal=False):
        api.check_abort();c=self._c
        if not internal:_precision([value],self.working_digits)
        z=scalar(value,c)
        if c.im(z) or not c.isfinite(z):raise UnsupportedDomainError('inverse target must be finite and real')
        lo,hi=self._range
        if not lo<=z<=hi:
            for bound in self._range:
                if z==scalar(from_point(bound,self.working_digits,c),c):z=bound;break
            else:raise UnsupportedDomainError('inverse target is outside the declared branch range')
        if z in self._cache:
            self.cache_hits+=1;x=self._cache.pop(z);self._cache[z]=x;return x
        if z==self._f(self._bounds[0]):x=self._bounds[0]
        elif z==self._f(self._bounds[1]):x=self._bounds[1]
        else:
            # Guard all root solver evaluations against a detected local fold.
            def f(x,ctx):self._slope(x);return self._f(x)-z
            fn=NumericFunction(f,precision='arbitrary',jacobian=lambda x,ctx:[[self._slope(x)]])
            self.root_solves+=1
            tol=c.mpf(10)**(-max(3,self.working_digits-3))
            # A step tolerance as large as the residual tolerance can let a
            # steep branch stop before its residual passes. Leave two orders
            # of step margin, and scale the residual to the target magnitude.
            r=find_root(fn,bracket=self.interval,digits=self.working_digits,atol=tol/100,rtol=tol/100,
                        residual_atol=tol*(1+abs(z)),max_iterations=self.max_iterations,max_evaluations=self.max_evaluations)
            if not r.converged:raise NumericalPrecisionError('inverse branch root failed: '+r.reason)
            x=scalar(r.root,c)
        self._slope(x);self._cache[z]=x
        while len(self._cache)>4:self._cache.popitem(last=False)
        return x
    def __call__(self,value):return from_point(self._point(value),self.working_digits,self._c,source='inverse branch root; uniqueness declared, not certified')
    def derivative(self,value):return from_point(1/self._slope(self._point(value)),self.working_digits,self._c,source='implicit inverse derivative; source error unproved')
    def as_numeric_function(self):
        def evaluate(z,derivative=False):
            x=self._point(z,internal=True)
            return from_point(1/self._slope(x) if derivative else x,self.working_digits,self._c)
        return NumericFunction(evaluate,precision=self.working_digits,jacobian=lambda z:[[evaluate(z,True)]],domain=(self.domain,))


def inverse_branch(function,interval,*,monotonic,digits=15,min_slope=None,max_iterations=100,max_evaluations=2000):
    """Prepare f(x)=z on a declared real monotone interval, with dx/dz=1/f'(x).

    Thirty-three derivative samples and checks at solved/evaluated points reject
    detected folds and singularities; they cannot prove a global branch. Use only
    a known smooth monotone restriction. The last four roots are cached. Callbacks
    require a supplied derivative. Source data must remain unchanged after preparation.
    """
    return InverseBranch(function,interval,monotonic=monotonic,digits=digits,min_slope=min_slope,max_iterations=max_iterations,max_evaluations=max_evaluations)
