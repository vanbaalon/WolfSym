from fractions import Fraction as Q
import mpmath as mp
import pytest
import wolfsymb as w
from wolfsymb.numerics.native import real_program
from wolfsymb.errors import UnsupportedDomainError,TimeBudgetExceeded
x=w.symbol('taylorX')

@pytest.mark.parametrize('digits',[15,50,80])
def test_taylor_jets_against_independent_derivatives(digits):
    c=mp.mp.clone();c.dps=digits+35
    cases=[(w.sin(x)*w.exp(x),lambda z:c.sin(z)*c.exp(z)),(w.log(x),c.log),
           (w.cos(x),c.cos),(w.sqrt(x),c.sqrt),(w.tan(x),c.tan),(w.sinh(x),c.sinh),
           (w.cosh(x),c.cosh),(w.tanh(x),c.tanh),(x**(-3),lambda z:z**-3),
           (x**x,lambda z:z**z),(x**3+2*x,lambda z:z**3+2*z)]
    for e,f in cases:
        program=real_program(w.numeric_function(e,x),digits)
        for point in ['0.5','1.25']:
            jet=program.derivatives(point)
            for order,s in enumerate(jet):
                expected=c.diff(f,c.mpf(point),order)
                assert abs(c.mpf(s)-expected)<max(1,abs(expected))*c.mpf(10)**(-digits+2),(e,point,order)

@pytest.mark.parametrize('digits',[15,50,80])
@pytest.mark.parametrize('method',['newton','halley'])
def test_native_local_accuracy_and_convergence(digits,method):
    cases=[(w.cos(x)-x,1),(x**3-2,1),(w.exp(x)-3,1),(w.log(x)-1,2),
           (w.sin(20*x)-Q(1,2),Q(1,40)),(x**3-x-1,Q(3,5))]
    for e,guess in cases:
        out=w.find_root(e,x,guess,digits=digits,method=method)
        assert out.converged,(e,guess,out)
        assert out.derivative_method=='native Taylor '+method
        residual=w.numeric_function(e,x)(out.root,digits=digits)
        assert abs(float(residual))<10**(-digits+3)


def test_halley_safeguards_budgets_and_output():
    a=w.find_root(w.cos(x)-x,x,1,digits=80,method='halley')
    b=w.find_root(w.cos(x)-x,x,1,digits=80,method='newton')
    assert a.converged and a.iterations<b.iterations
    # At x=1, f=x^2+3 has zero Halley denominator. Newton fallback must not divide by it.
    out=w.find_root(x*x+3,x,1,method='halley')
    assert not out.converged and out.reason in ('singular_jacobian','stagnation')
    out=w.find_root(w.log(x)-1,x,10,method='halley')
    assert out.converged  # rejected out-of-domain trials may backtrack
    for budget in [1,2,3]:
        out=w.find_root(w.cos(x)-x,x,1,method='halley',max_evaluations=budget)
        assert not out.converged and out.evaluations<=budget and out.reason=='evaluation_limit'
    out=w.find_root(w.cos(x)-x,x,1,digits=50,method='halley',atol=Q(1,10**60),rtol=0,residual_atol=Q(1,10**60))
    assert not out.converged and out.reason=='output_precision_limit'
    with pytest.raises(TimeBudgetExceeded):
        with w.time_limit(1e-9):w.find_root(w.cos(x)-x,x,1,method='halley')
    for function,guess in [(lambda x:x*x-2,1),(w.gamma(x)-2,1),(x*x+1,1j)]:
        with pytest.raises(UnsupportedDomainError):w.find_root(function,initial=guess,method='halley')
