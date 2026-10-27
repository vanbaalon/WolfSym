"""Approximate data are separate from the exact Expr DAG; precision is never inferred from padding."""
from dataclasses import dataclass
from decimal import Decimal
from fractions import Fraction
import math
import threading
from collections import OrderedDict

_CONTEXTS=threading.local()
from .. import api
from ..errors import UnsupportedDomainError

class _MachineContext:
    dps=15
    prec=53
    zero=0.0
    def __init__(self,fp):self._fp=fp
    def __getattr__(self,name):return getattr(self._fp,name)
    @staticmethod
    def mpc(real=0,imag=None):return complex(real) if imag is None else complex(float(real),float(imag))
    @staticmethod
    def isfinite(v):return math.isfinite(abs(v))
    @staticmethod
    def nstr(v,digits=15):return format(v,f'.{digits}g')


def context(digits, *, shared=False):
    try:
        import mpmath
    except ImportError as exc:
        raise UnsupportedDomainError('numerical workflows require mpmath; install mpmath>=1.3') from exc
    if digits <= 15:
        return _MachineContext(mpmath.fp)
    if shared:
        if not hasattr(_CONTEXTS,'cache'):_CONTEXTS.cache=OrderedDict()
        cache=_CONTEXTS.cache
        if digits in cache and cache[digits].dps==digits:
            cache.move_to_end(digits)
            return cache[digits]
    ctx = mpmath.mp.clone()
    ctx.dps = digits
    if shared:
        cache[digits]=ctx
        if len(cache)>8:cache.popitem(last=False)
    return ctx


def scalar(value, ctx):
    """Convert a point without decimalizing binary floats. This does not upgrade its accuracy."""
    if type(value) is float and isinstance(ctx,_MachineContext):return value
    if hasattr(value,'item') and getattr(value,'ndim',None)==0:
        item=value.item()
        if isinstance(item,(int,float,complex)):value=item
    if isinstance(value, NumericValue):
        return value.to_mpmath(ctx)
    if isinstance(value, api.Ball):
        return ctx.mpc(value.real, value.imag) if value._im else ctx.mpf(value.real)
    if isinstance(value, api.Expr):
        b = api.evaluate(value, backend='arb', digits=max(16, ctx.dps))
        return ctx.mpc(b.real, b.imag) if b.imag != '0' else ctx.mpf(b.real)
    if isinstance(value, Fraction):
        return ctx.mpf(value.numerator) / value.denominator
    if isinstance(value, Decimal):
        return ctx.mpf(str(value))
    if isinstance(value, complex) or type(value).__name__.startswith('complex'):
        return ctx.mpc(value.real, value.imag)
    return ctx.convert(value)


def input_precision(value):
    if isinstance(value, NumericValue):
        return value.digits
    if isinstance(value, api.Ball):
        raise UnsupportedDomainError('adapt a Ball with approx(ball, digits=...) before using it as uncertain input')
    dtype=getattr(value,'dtype',None)
    if dtype is not None and getattr(dtype,'kind',None) in ('f','c'):
        size=dtype.itemsize//(2 if dtype.kind=='c' else 1)
        if size in (2,4,8):return {2:3,4:6,8:15}[size]
    if isinstance(value, (float, complex)) or type(value).__name__.startswith(('float','complex')):
        return 15
    if isinstance(value, (str, Decimal)):
        return len(Decimal(value).as_tuple().digits)
    if hasattr(value, '_mpf_') or hasattr(value, '_mpc_'):
        raise UnsupportedDomainError('mpmath data need explicit provenance: approx(value, digits=...)')
    return None  # exact integers, Fractions and Expr


@dataclass(frozen=True)
class NumericValue:
    """Decimal midpoint, available digits, and optional absolute error. Not an Expr or an enclosure by default."""
    real: str
    imag: str = '0'
    digits: int = 15
    error: str | None = None
    certified: bool = False
    source: str = 'approximate'

    def __post_init__(self):
        if not isinstance(self.digits,int) or isinstance(self.digits,bool) or self.digits<1:
            raise ValueError('digits must be a positive integer')
        if not Decimal(self.real).is_finite() or not Decimal(self.imag).is_finite():
            raise ValueError('numeric midpoint must be finite')
        if self.error is not None and (not Decimal(self.error).is_finite() or Decimal(self.error)<0):
            raise ValueError('numeric error must be finite and nonnegative')
        if self.certified and self.error is None:raise ValueError('a certified value requires an error bound')

    def to_mpmath(self, ctx=None):
        ctx = ctx or context(self.digits)
        return ctx.mpc(self.real, self.imag) if Decimal(self.imag) else ctx.mpf(self.real)

    def __float__(self):
        if Decimal(self.imag):
            raise TypeError('complex numeric value cannot be converted to float')
        return float(self.real)

    def __complex__(self):
        return complex(float(self.real), float(self.imag))

    def __str__(self):
        return self.real if not Decimal(self.imag) else f'({self.real}+{self.imag}*I)'


def from_point(value, digits, ctx, *, error=None, certified=False, source='computed'):
    if digits<=15 and type(value) is float:
        return NumericValue(format(value,f'.{digits}g'),'0',digits,error,certified,source)
    re, im = ctx.re(value), ctx.im(value)
    return NumericValue(ctx.nstr(re, digits), ctx.nstr(im, digits), digits, error, certified, source)


def approx(value, *, digits=None):
    """Adapt approximate input; asking for more digits than supplied raises a typed error."""
    if isinstance(value, NumericValue):
        if digits is not None and digits > value.digits:
            raise UnsupportedDomainError('working precision cannot create accurate input digits')
        return value
    if isinstance(value, api.Ball):
        if digits is None:
            raise UnsupportedDomainError('specify the requested digits when adapting a Ball')
        if value.radius_exact is None:
            raise UnsupportedDomainError('cannot adapt an unbounded Ball')
        available=min((len(Decimal(s).as_tuple().digits) for s in (value.real,value.imag) if Decimal(s)),default=digits)
        if value.radius_exact and digits>available:
            raise UnsupportedDomainError('Ball midpoint was printed at lower precision; reevaluate the original expression')
        # The public Ball midpoint is printed to finite precision: include its rounding.
        ctx = context(max(30, digits+10));v = scalar(value,ctx)
        rad = scalar(value.radius_exact,ctx)
        rad += max(1,abs(v),rad)*ctx.mpf(10)**(1-digits)
        return from_point(v,digits,ctx,error=ctx.nstr(rad,digits),certified=value.certified,source='Arb Ball')
    if hasattr(value, '_mpf_') or hasattr(value, '_mpc_'):
        if digits is None or digits > value.context.dps:
            raise UnsupportedDomainError('declare digits no greater than the mpmath source context')
        available = digits
    else:
        available = input_precision(value)
    if digits is None:
        digits = available or 15
    if not isinstance(digits,int) or isinstance(digits,bool) or digits < 1:
        raise ValueError('digits must be a positive integer')
    if available is not None and digits > available:
        raise UnsupportedDomainError(f'input provides at most {available} digits; requested {digits}')
    ctx = context(max(30,digits+5),shared=True);v = scalar(value,ctx)
    if not ctx.isfinite(v):
        raise UnsupportedDomainError('approximate values must be finite')
    return from_point(v,digits,ctx,source='machine' if available == 15 and isinstance(value,(float,complex)) else 'declared data')


def flatten(values):
    if hasattr(values,'tolist'):
        values=values.tolist()
    if not isinstance(values,(tuple,list)):
        return (),[values]
    if not values:
        return (0,),[]
    parts=[flatten(v) for v in values]
    if any(p[0]!=parts[0][0] for p in parts):
        raise ValueError('numeric arrays must be rectangular')
    return (len(values),)+parts[0][0],[v for _,part in parts for v in part]


@dataclass(frozen=True)
class NumericArray:
    shape: tuple
    values: tuple

    def __post_init__(self):
        if not self.shape or any(not isinstance(n,int) or n<0 for n in self.shape) or math.prod(self.shape)!=len(self.values):
            raise ValueError("array shape must match its flat values")
        if any(not isinstance(v,NumericValue) for v in self.values):
            raise TypeError("numeric arrays require NumericValue entries")

    def to_numpy(self):
        """Explicit conversion to machine precision; source metadata stays on this object."""
        import numpy as np
        complex_ = any(Decimal(v.imag) for v in self.values)
        return np.asarray([complex(v) if complex_ else float(v) for v in self.values]).reshape(self.shape)

    def __getitem__(self,index):
        if len(self.shape)!=1:
            raise TypeError('use values for flat access to a multidimensional numeric array')
        return self.values[index]

    def __len__(self):
        return self.shape[0]


def numeric_array(values, *, digits=None):
    shape,flat=flatten(values)
    return NumericArray(shape,tuple(approx(v,digits=digits) for v in flat))
