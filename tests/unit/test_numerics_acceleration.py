"""Native numerical paths must retain source precision and independent accuracy checks."""
from fractions import Fraction as Q
import mpmath as mp
import pytest
import wolfsymb as w
from wolfsymb.errors import UnsupportedDomainError


@pytest.mark.parametrize('digits',[15,50,80,1200,1300])
@pytest.mark.parametrize('order',[0,1,2,3])
def test_batch_hermite_independent_polynomial(digits,order):
    knots=[Q(-2),Q(-1,3),Q(1,2),Q(3)]
    f=w.interpolation(knots,[x**3-2*x+1 for x in knots],derivatives=[3*x*x-2 for x in knots])
    points=[Q(3),Q(1,3),Q(-2),Q(-1,3),Q(0),Q(1,2)]
    result=f.evaluate_many(points,digits=digits,order=order)
    assert result.shape==(len(points),)
    ctx=mp.mp.clone();ctx.dps=digits+30
    for x,y in zip(points,result.values):
        exact=(x**3-2*x+1,3*x*x-2,6*x,6)[order]
        expected=ctx.mpf(exact.numerator)/exact.denominator if isinstance(exact,Q) else exact
        assert abs(y.to_mpmath(ctx)-expected)<ctx.mpf(10)**(-digits+2)
        assert not y.certified and y.error is None


@pytest.mark.parametrize('digits',[15,50,80])
def test_batch_complex_vector_and_empty(digits):
    f=w.interpolation([0,1,2],[[0,1],[w.I,2],[2*w.I,3]])
    a=f.evaluate_many([Q(1,3),2,0],digits=digits)
    assert a.shape==(3,2)
    ctx=mp.mp.clone();ctx.dps=digits+20
    assert abs(a.values[0].to_mpmath(ctx)-ctx.j/3)<ctx.mpf(10)**(-digits+1)
    assert abs(a.values[1].to_mpmath(ctx)-ctx.mpf(4)/3)<ctx.mpf(10)**(-digits+1)
    assert f.evaluate_many([],digits=digits).shape==(0,2)
    assert all(complex(v)==0 for v in f.evaluate_many([0,1],digits=digits,order=2).values)
    assert w.interpolation([0,1],[[],[]]).evaluate_many([Q(1,2)],digits=digits).shape==(1,0)


def test_batch_contracts_and_fallback(monkeypatch):
    f=w.interpolation([0,1,2],[0,2,3])
    assert float(f.derivative(1))==1  # interior knots choose the interval on their right
    for points in [[-1],[3],[complex(1,1)],[float('nan')]]:
        with pytest.raises(UnsupportedDomainError):f.evaluate_many(points)
    for digits in [True,1,15.5,10001]:
        with pytest.raises(ValueError):f.evaluate_many([],digits=digits)
    with pytest.raises(ValueError):f.evaluate_many([],order=4)
    with pytest.raises(UnsupportedDomainError):f.evaluate_many([0.5],digits=50)
    with pytest.raises(UnsupportedDomainError):w.interpolation([0,1],[0.,1.]).evaluate_many([],digits=50)
    g=w.interpolation([0,1],[0,2],extrapolation='polynomial')
    assert [float(v) for v in g.evaluate_many([-1,2]).values]==[-2,4]
    from wolfsymb import api
    expected=f.evaluate_many([Q(1,3)],digits=50)
    if hasattr(api._core,'NFloatInterpolant'):monkeypatch.delattr(api._core,'NFloatInterpolant')
    actual=f.evaluate_many([Q(1,3)],digits=50)
    assert abs(float(expected[0])-float(actual[0]))<1e-15


def test_close_knots_and_native_layout_validation():
    f=w.interpolation([1,1+Q(1,10**40),2],[0,1,2])
    with pytest.raises(UnsupportedDomainError):f.evaluate_many([1])
    assert float(f(1+Q(1,2*10**40),digits=80))==0.5
    from wolfsymb import api
    with pytest.raises(ValueError):api._core.DoubleInterpolant([0,1],[1],0,0,False)
    if hasattr(api._core,'NFloatInterpolant'):
        with pytest.raises(ValueError):api._core.NFloatInterpolant(['0','1'],['nan'],1,0,50,False)
