"""Native dense output versus independently evaluated high-precision polynomials."""
from fractions import Fraction as F
import pytest
import wolfsymb as w
from wolfsymb.errors import UnsupportedDomainError
from wolfsymb.numerics.ode import _Polynomial
from wolfsymb.numerics.values import context


@pytest.mark.parametrize('digits',[30,80,200])
@pytest.mark.parametrize('complex_',[False,True])
def test_prepared_dense_polynomial_and_derivative(digits,complex_):
    if not all(hasattr(w._core,k) for k in ('DENSE_POLYNOMIAL_MAX_DEGREE','NFloatInterpolant')):pytest.skip('new native interpolation extension required')
    c=context(digits);ref=context(digits+60)
    # Mixed degree, zero rows and cancellation at positive/negative displacements.
    rows=[[c.mpf((-1)**k)/(k+1) for k in range(40)],[],[c.mpf(7)]]
    if complex_:rows[0]=[v*c.mpc(1,(-1)**k) for k,v in enumerate(rows[0])]
    poly=_Polynomial(c.mpf(2),rows,c)
    for j in range(24):
        x=c.mpf(j%7-3)/4
        for order in [0,1]:
            got=poly(c.mpf(2)+x,order)
            for row,value in zip(rows,got):
                rr=[ref.convert(v) for v in row]
                expected=sum((v*ref.convert(x)**k if order==0 else k*v*ref.convert(x)**(k-1)) for k,v in enumerate(rr) if order==0 or k)
                assert abs(ref.convert(value)-expected)<ref.mpf(10)**(-digits+3)*max(1,abs(expected))
    assert len(poly._native)==2


def test_old_extension_and_oversize_polynomial_fall_back(monkeypatch):
    c=context(50);limit=getattr(w._core,'DENSE_POLYNOMIAL_MAX_DEGREE',256)
    poly=_Polynomial(c.zero,[[c.one]*(limit+2)],c)
    for _ in range(10):assert abs(poly(c.mpf('.1'))[0]-c.mpf(10)/9)<c.mpf('1e-48')
    assert not poly._native
    monkeypatch.delattr(w._core,'DENSE_POLYNOMIAL_MAX_DEGREE',raising=False)
    poly=_Polynomial(c.zero,[[c.one,c.one]],c)
    for _ in range(10):assert poly(c.one)==[c.mpf(2)]
    assert not poly._native


def test_native_failure_retains_point_semantics(monkeypatch):
    monkeypatch.setattr(w._core,'DENSE_POLYNOMIAL_MAX_DEGREE',256,raising=False)
    calls=[]
    def unavailable(*args):
        calls.append(1);raise ValueError('unrepresentable native coefficient')
    monkeypatch.setattr(w._core,'NFloatInterpolant',unavailable,raising=False)
    c=context(50);poly=_Polynomial(c.zero,[[c.one,c.one]],c)
    for _ in range(12):assert poly(c.one)==[c.mpf(2)]
    assert calls==[1] and not poly._native


def test_complex_backward_taylor_dense_domain_and_precision():
    t,y=w.symbols('denseNativeTime denseNativeState')
    s=w.solve_ivp(w.ODESystem([w.I*y],[y],t),(1,0),[1],digits=50,method='Taylor',rtol=F(1,10**40),atol=F(1,10**42))
    assert s.complete;c=context(90)
    for j in range(49):
        x=F(j,48);z=c.exp(c.j*(c.mpf(j)/48-1))
        assert abs(s(x).values[0].to_mpmath(c)-z)<c.mpf('1e-38')
        assert abs(s.derivative(x).values[0].to_mpmath(c)-c.j*z)<c.mpf('1e-37')
    with pytest.raises(UnsupportedDomainError):s(F(-1,100))
    with pytest.raises(UnsupportedDomainError):s(0,digits=60)


def test_native_degree_bound():
    if not all(hasattr(w._core,k) for k in ('DENSE_POLYNOMIAL_MAX_DEGREE','NFloatInterpolant')):pytest.skip('native dense extension required')
    native=w._core.NFloatInterpolant(['0','1'],['1']+['0']*255+['1'],1,256,80,False)
    c=context(100)
    assert c.mpf(native.evaluate(['1'])[0])==2
    limit=w._core.DENSE_POLYNOMIAL_MAX_DEGREE
    with pytest.raises(ValueError):w._core.NFloatInterpolant(['0','1'],['0']*(limit+2),1,limit+1,80,False)
