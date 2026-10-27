"""Optimized paths checked against the full scalar contracts and analytic controls."""
from fractions import Fraction as F
import math
import numpy as np
import pytest
import wolfsymb as w
from wolfsymb.errors import UnsupportedDomainError
import wolfsymb.numerics.fitting as fitting
import importlib
interp=importlib.import_module('wolfsymb.numerics.interpolation')
x,a,b,c=w.symbols('perfX perfA perfB perfC')

@pytest.mark.parametrize('basis',[a+b*x+c*x*x, a+b/x+c/x**2, a+b*w.sin(x)+c*w.exp(-x)])
@pytest.mark.parametrize('digits',[15,50])
def test_design_preparation_against_scalar(basis,digits,monkeypatch):
    data=[(F(i+1,37),w.substitute(basis,{x:w.number(F(i+1,37)),a:2,b:-3,c:1})) for i in range(96)]
    # Exact sample data exercises the generic data/precision boundary too.
    fast=w.find_fit(data,basis,[a,b,c],x,digits=digits,weights=[1+(i%3) for i in range(96)])
    monkeypatch.setattr(fitting,'_design_values',lambda design,xs,ctx,d:[design._values([t],ctx,d) for t in xs])
    slow=w.find_fit(data,basis,[a,b,c],x,digits=digits,weights=[1+(i%3) for i in range(96)])
    assert fast.rank==slow.rank==3 and fast.converged and slow.converged
    assert [float(v) for v in fast.point]==pytest.approx([2,-3,1],abs=1e-11)
    assert [float(v) for v in fast.residuals.values]==pytest.approx([float(v) for v in slow.residuals.values],abs=1e-10)
    if digits==50:
        import mpmath
        ctx=mpmath.mp.clone();ctx.dps=70
        assert max(abs(z.to_mpmath(ctx)-r.to_mpmath(ctx)) for z,r in zip(fast.point,slow.point))<ctx.mpf('1e-44')


def test_batched_fit_rank_source_precision_and_domain_errors():
    data=[(i/63,1.) for i in range(64)]
    r=w.find_fit(data,a+b,[a,b],x)
    assert r.rank==1 and not r.identifiable and r.condition_number=='inf'
    assert [float(v) for v in r.point]==pytest.approx([.5,.5])
    with pytest.raises(UnsupportedDomainError):w.find_fit([(np.float32(t),z) for t,z in data],a+b*x,[a,b],x)
    with pytest.raises((ValueError,ZeroDivisionError,UnsupportedDomainError)):w.find_fit(data,a+b/x,[a,b],x)
    with pytest.raises(UnsupportedDomainError):w.find_fit(data,a+w.I*b*x,[a,b],x)

@pytest.mark.parametrize('complex_values',[False,True])
@pytest.mark.parametrize('size',[32,257])
def test_batched_local_polynomials_against_scalar(size,complex_values,monkeypatch):
    xs=np.cumsum([1+(i%7)/10 for i in range(size)]).tolist()
    ys=[[math.sin(t),math.cos(t)] for t in xs]
    if complex_values:ys=[[a+2j*b,b-1j*a] for a,b in ys]
    points=[xs[0],xs[-1],*xs[::7],*[(a+b)/2 for a,b in zip(xs,xs[1:])]]
    fast=w.interpolation(xs,ys,method='local-cubic',extrapolation='polynomial')
    fv=fast.evaluate_many(points);fd=fast.evaluate_many(points,order=1)
    fi=fast.integrate(xs[0]-.2,xs[-1]+.3)
    assert hasattr(next(iter(fast._prepared.values()))[1],'shape')
    monkeypatch.setattr(interp,'_machine_local_pieces',lambda *a:None)
    slow=w.interpolation(xs,ys,method='local-cubic',extrapolation='polynomial')
    assert [complex(v) for v in fv.values]==pytest.approx([complex(v) for v in slow.evaluate_many(points).values],rel=1e-12,abs=1e-12)
    assert [complex(v) for v in fd.values]==pytest.approx([complex(v) for v in slow.evaluate_many(points,order=1).values],rel=1e-12,abs=1e-12)
    assert [complex(v) for v in fi.values]==pytest.approx([complex(v) for v in slow.integrate(xs[0]-.2,xs[-1]+.3).values],rel=1e-12,abs=1e-12)
    for lo,hi in [(xs[3]+.1,xs[10]-.1),(xs[8],xs[3]),(xs[9],xs[9])]:
        assert [complex(v) for v in fast.integrate(lo,hi).values]==pytest.approx([complex(v) for v in slow.integrate(lo,hi).values],abs=1e-12)


def test_scalar_float_fast_paths_preserve_validation():
    from wolfsymb.numerics.values import context,scalar,from_point
    ctx=context(15)
    assert scalar(-0.,ctx)==0 and str(from_point(-0.,15,ctx))=='-0'
    with pytest.raises(ValueError):from_point(float('nan'),15,ctx)
    with pytest.raises(ValueError):w.interpolation([float(i) for i in range(32)],[float('inf')]*32)
    with pytest.raises(ValueError):w.interpolation([float(i) for i in range(32)],[1.+2j]*32,source_error=1j)


def test_vector_design_does_not_fill_removable_numeric_poles():
    # Zero at the final vector operation must not hide a failed inner division.
    data=[(i/63,1.) for i in range(64)]
    with pytest.raises((ZeroDivisionError,UnsupportedDomainError,ValueError)):
        w.find_fit(data,a+b/(1+1/x),[a,b],x)
    f=w.interpolation([float(i) for i in range(32)],[1.]*32,source_error=10**1000)
    assert f.error_info['source_error']==10**1000


def test_interpolation_numpy_remains_optional(monkeypatch):
    import sys
    monkeypatch.setitem(sys.modules,'numpy',None)
    f=w.interpolation([float(i) for i in range(32)],[float(i*i) for i in range(32)],method='local-cubic')
    assert float(f(.5))==pytest.approx(.25)
    assert not hasattr(next(iter(f._prepared.values()))[1],'shape')
