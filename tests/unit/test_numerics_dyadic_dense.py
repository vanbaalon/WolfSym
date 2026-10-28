"""Binary point transport, old-extension fallback and high-order dense output."""
import math
from fractions import Fraction as F
import pytest
import wolfsymb as w
from wolfsymb.numerics.ode import _Polynomial
from wolfsymb.numerics.values import context


def native():
    cls=getattr(w._core,'NFloatInterpolant',None)
    if not hasattr(cls,'from_mpf'):pytest.skip('CPython 3.13+ little-endian dyadic binding required')
    return cls


@pytest.mark.parametrize('digits',[30,50,100,200,1195])
def test_roundtrip_real_points_and_large_exponents(digits):
    cls=native();c=context(digits)
    for x in (c.zero,c.one,-c.one,c.mpf(1)/3,c.ldexp(c.mpf(11),10000),c.ldexp(c.mpf(-7),-10000)):
        engine=cls.from_mpf([c.zero,c.one],[x],1,0,digits+5,True)
        raw=engine.evaluate_mpf([c.zero])[0]
        assert c.mpf(raw)==x
        sign,man,exponent,bits=raw
        assert bits==man.bit_length() and (man%2==1 or raw==(0,0,0,0))


@pytest.mark.parametrize('digits',[30,50,100,200])
@pytest.mark.parametrize('complex_',[False,True])
def test_horner_values_derivatives_and_current_rounding(digits,complex_):
    native();c=context(digits);ref=context(digits+70)
    rows=[[c.mpf((-1)**i)/(i+1) for i in range(261)],[],[c.mpf(3)]]
    if complex_:rows[0]=[v*c.mpc(1,(-1)**i) for i,v in enumerate(rows[0])]
    poly=_Polynomial(c.mpf(2),rows,c)
    for k in range(20):
        xx=c.mpf((k%7)-3)/5
        for order in (0,1):
            got=poly(c.mpf(2)+xx,order)
            # Use the represented query displacement, not an exact rational the
            # public caller never supplied at this working precision.
            x=ref.convert(c.mpf(2)+xx-c.mpf(2))
            for row,z in zip(rows,got):
                exact=sum((ref.convert(a)*x**i if order==0 else i*ref.convert(a)*x**(i-1)) for i,a in enumerate(row) if order==0 or i)
                assert abs(ref.convert(z)-exact)<ref.mpf(10)**(-digits+2)*max(1,abs(exact))
                for part in (c.re(z),c.im(z)):assert part._mpf_[3]<=c.prec
    assert len(poly._native)==2


def test_no_decimal_formatting_after_binary_preparation(monkeypatch):
    native();c=context(80);poly=_Polynomial(c.zero,[[c.one,c.mpf(3)]],c)
    def forbidden(*args,**kwargs):raise AssertionError('decimal transport was used')
    monkeypatch.setattr(c,'nstr',forbidden)
    for _ in range(12):assert poly(c.mpf(2))==[c.mpf(7)]
    assert poly._native


def test_old_decimal_extension_fallback(monkeypatch):
    cls=native();calls=[]
    class Old:
        def __init__(self,*args):self.impl=cls(*args)
        def evaluate(self,points):calls.append(1);return self.impl.evaluate(points)
    monkeypatch.setattr(w._core,'NFloatInterpolant',Old)
    c=context(80);poly=_Polynomial(c.zero,[[c.one,c.one]],c)
    for _ in range(12):assert poly(c.one)==[c.mpf(2)]
    assert len(calls)==5


def test_malformed_native_points_and_domain():
    cls=native();c=context(60)
    class Bad:
        def __init__(self,t):self._mpf_=t
    for bad in (1,complex(1,2),c.inf,c.nan,Bad((0,2,0,2)),Bad((0,1,0,20)),Bad((0,0,1,0)),Bad((2,1,0,1)),Bad((0,))):
        with pytest.raises((ValueError,TypeError,OverflowError)):
            cls.from_mpf([c.zero,c.one],[bad],1,0,60,False)
    engine=cls.from_mpf([c.zero,c.one],[c.one,c.one],1,1,60,False)
    with pytest.raises(IndexError):engine.evaluate_mpf([c.mpf(-1)])
    with pytest.raises(ValueError):engine.evaluate_mpf([c.nan])
    with pytest.raises(ValueError):engine.evaluate_mpf([c.zero]*100001)
    with pytest.raises(ValueError):cls.from_mpf([c.zero,c.zero],[c.one],1,0,60,False)
    with pytest.raises(ValueError):cls.from_mpf([c.zero,c.one],[c.one],2,0,60,False)
    assert engine.evaluate_mpf([])==[]


def test_cancellation_and_deadline():
    cls=native();c=context(50);engine=cls.from_mpf([c.zero,c.one],[c.one],1,0,50,True)
    with pytest.raises(w.errors.OperationAborted):
        with w.abort_scope() as controller:
            controller.abort();engine.evaluate_mpf([c.one])
            pytest.fail('native evaluation ignored abort')
    with pytest.raises(w.errors.TimeBudgetExceeded):
        with w.time_limit(1e-6):
            import time
            time.sleep(.001);engine.evaluate_mpf([c.one])


def test_out_of_range_points_keep_mpmath_fallback():
    cls=native();c=context(60)
    huge=c.ldexp(c.one,2**70)
    with pytest.raises(ValueError):
        cls.from_mpf([c.zero,c.one],[huge],1,0,60,True)
    p=_Polynomial(c.zero,[[huge]],c)
    for _ in range(12):assert p(c.zero)==[huge]
    assert p._native_failed=={0}
    high=context(1300)
    with pytest.raises(ValueError):
        cls.from_mpf([c.zero,c.one],[high.mpf(1)/3],1,0,60,True)


def test_bound_and_failure_fallback(monkeypatch):
    cls=native();c=context(100)
    class Fails:
        @staticmethod
        def from_mpf(*args):raise ValueError('unsupported exponent')
    monkeypatch.setattr(w._core,'NFloatInterpolant',Fails)
    p=_Polynomial(c.zero,[[c.one,c.one]],c)
    for _ in range(12):assert p(c.one)==[c.mpf(2)]
    assert p._native_failed=={0}
    monkeypatch.setattr(w._core,'NFloatInterpolant',cls)
    degree=w._core.DENSE_POLYNOMIAL_MAX_DEGREE
    p=_Polynomial(c.zero,[[c.one]+[c.zero]*(degree-1)+[c.one]],c)
    for _ in range(12):assert p(c.one)==[c.mpf(2)]
    assert p._native
    high=context(1200);p=_Polynomial(high.zero,[[high.one]],high)
    for _ in range(12):assert p(high.zero)==[high.one]
    assert not p._native
