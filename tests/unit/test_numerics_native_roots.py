from fractions import Fraction as Q
import mpmath as mp
import pytest
import wolfsymb as w
from wolfsymb.errors import UnsupportedDomainError, TimeBudgetExceeded
x=w.symbol('nativeRootX')

@pytest.mark.parametrize('digits',[15,50,80])
@pytest.mark.parametrize('method',['itp','bisect','newton'])
def test_bracket_methods_and_residuals(digits,method):
    for expr,bracket,expected in [(w.cos(x)-x,(0,1),None),(x**3-2,(0,2),None),(x-1,(1,2),1),(x-1,(0,2),1)]:
        out=w.find_root(expr,x,bracket=bracket,digits=digits,method=method,max_iterations=500)
        assert out.converged,(expr,method,digits,out)
        c=mp.mp.clone();c.dps=digits+30;v=out.root.to_mpmath(c)
        residual=abs(c.cos(v)-v) if expr==w.cos(x)-x else abs(v**3-2) if expr==x**3-2 else abs(v-1)
        assert residual<c.mpf(10)**(-digits+3)
        if expected is not None:assert v==expected
        assert not out.certified

@pytest.mark.parametrize('method',['itp','bisect','brent','toms748'])
def test_bracket_failure_and_budget(method):
    out=w.find_root(1/x,x,bracket=(-1,2),method=method)
    assert not out.converged
    out=w.find_root(w.cos(x)-x,x,bracket=(0,1),method=method,max_evaluations=2)
    assert not out.converged and out.reason=='evaluation_limit' and out.evaluations<=2
    with pytest.raises(ValueError):w.find_root(x*x+1,x,bracket=(-1,1),method=method)
    with pytest.raises(ValueError):w.find_root(x,x,initial=3,bracket=(-1,1),method=method)

@pytest.mark.parametrize('digits',[15,50,80])
def test_portable_itp_and_output_rounding(digits):
    fn=w.numeric_function(lambda t,ctx:ctx.cos(t)-t,precision='arbitrary')
    a=w.find_root(fn,bracket=(0,1),digits=digits,method='itp')
    assert a.converged and a.derivative_method=='portable itp'
    b=w.find_root(w.cos(x)-x,x,bracket=(0,1),digits=digits,method='itp',atol=Q(1,10**(digits+10)),rtol=0,residual_atol=Q(1,10**(digits+10)))
    assert not b.converged and b.reason=='output_precision_limit'


def test_native_domains_options_and_deadline():
    for kw in [dict(method='bogus'),dict(method='itp',initial=1),dict(method='toms748',digits=50,bracket=(0,1))]:
        with pytest.raises((ValueError,UnsupportedDomainError)):w.find_root(w.cos(x)-x,x,**kw)
    with pytest.raises(ValueError):w.find_root(x,x,bracket=(1,0),method='itp')
    with pytest.raises(ValueError):w.find_root(x,x,initial=[0,1],bracket=(-1,1),method='itp')
    out=w.find_root(w.log(x),x,bracket=(-1,2),method='itp')
    assert not out.converged and out.reason=='nonfinite_bracket'
    fn=w.numeric_function(w.cos(x)-x,x,domain=[(0,1)])
    assert w.find_root(fn,bracket=(0,1),digits=50,method='itp').converged
    with pytest.raises(UnsupportedDomainError):w.find_root(fn,bracket=(-1,1),digits=50,method='itp')
    with pytest.raises(TimeBudgetExceeded):
        with w.time_limit(1e-9):w.find_root(w.cos(x)-x,x,bracket=(0,1),digits=50,method='itp')


def test_native_heads_powers_and_decreasing_sign():
    cases=[(w.sin(x)-Q(1,2),(0,1)),(w.exp(x)-3,(0,2)),(w.log(x)-1,(1,4)),
           (w.sqrt(x)-2,(1,5)),(w.tan(x)-1,(0,1)),(w.sinh(x)-1,(0,1)),
           (w.cosh(x)-2,(0,2)),(w.tanh(x)-Q(1,2),(0,1)),(x**Q(1,3)-2,(1,10)),
           (1-x**2,(0,2)),(x**(-2)-2,(Q(1,2),1))]
    for expr,bracket in cases:
        out=w.find_root(expr,x,bracket=bracket,digits=50,method='itp')
        assert out.converged,(expr,out)
        value=w.numeric_function(expr,x)(out.root,digits=50)
        assert abs(float(value))<1e-46
