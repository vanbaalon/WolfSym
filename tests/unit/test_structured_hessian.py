"""Structure must preserve full curvature and constrained KKT diagnostics."""
from unittest.mock import patch
import numpy as np
import pytest
import wolfsymb as w
from wolfsymb.numerics import optimize as opt
from wolfsymb.numerics.cache import clear_caches,caches
from wolfsymb.numerics.values import context

@pytest.mark.parametrize('band',[0,1,2,5,11])
def test_full_spectrum_matches_dense_with_scaling(band):
    n=12;vs=w.symbols(' '.join('bandX'+str(i) for i in range(n)))
    f=sum((i+1)*v*v for i,v in enumerate(vs))
    H=np.diag(2*np.arange(1,n+1,dtype=float))
    for d in range(1,band+1):
        f+=sum((vs[i]-vs[i+d])**2 for i in range(n-d))
        for i in range(n-d):
            H[i,i]+=2;H[i+d,i+d]+=2;H[i,i+d]-=2;H[i+d,i]-=2
    scales=[1+i%3 for i in range(n)]
    expected=np.linalg.eigvalsh(H*np.outer(scales,scales))
    r=w.classify_extremum(f,vs,[0]*n,variable_scale=scales)
    assert r.classification=='strict_local_minimum'
    assert np.allclose([float(e) for e in r.tangent_eigenvalues],expected,rtol=1e-12,atol=1e-12)
    for initial in ([1]*n,[2]*n):
        result=w.find_minimum(f,vs,initial,variable_scale=scales)
        assert result.method=='quadratic-cholesky' and result.converged
        assert max(abs(float(v)) for v in result.point)<1e-12


def test_nonlinear_layout_is_not_inferred_from_sample_zeros():
    x,y=w.symbols('dynamicX dynamicY');f=x*x*y*y+x*x+y*y
    bundle=opt._prepared_derivatives(f,(x,y),context(15,shared=True));h=bundle[5]
    assert len(h.layout.expressions)==4
    for point,scales in [([0,0],[1,1]),([1,2],[2,3]),([2,1],[3,1])]:
        a,b=point
        expected=np.array([[2*b*b+2,4*a*b],[4*a*b,2*a*a+2]])*np.outer(scales,scales)
        values=h.values(point,context(15),15)
        assert np.allclose(h.matrix(values,scales,context(15)),expected)
        assert np.allclose(h.eigenvalues(values,scales,context(15)),np.linalg.eigvalsh(expected))


def test_zero_modes_small_coefficients_and_indefinite_fallback():
    x,y=w.symbols('modeX modeY')
    assert w.classify_extremum(x*x,(x,y),(0,0)).classification=='unresolved_zero_modes'
    r=w.classify_extremum(x*x-w.rational(1,10**10)*y*y,(x,y),(0,0),curvature_tol='1e-13')
    assert r.classification=='saddle' and float(r.tangent_eigenvalues[0])<0
    assert w.classify_extremum(-x*x-y*y,(x,y),(0,0)).classification=='negative_tangent_curvature'
    p=opt._Problem(x*x-y*y,(x,y),(0,0),None,(),15,None,None)
    assert opt._quadratic_candidate(p) is None
    # Zero Hessian is a valid empty compact layout.
    r=w.classify_extremum(0,(x,y),(0,0))
    assert r.classification=='unresolved_zero_modes' and len(r.tangent_eigenvalues)==2


def test_banded_solve_with_equality_and_nonlinear_lagrangian_curvature():
    vs=w.symbols(' '.join('eqBand'+str(i) for i in range(8)))
    f=sum(v*v for v in vs)+sum((a-b)**2 for a,b in zip(vs,vs[1:]))
    r=w.find_minimum(f,vs,[0]*8,constraints=[w.eq(sum(vs),8)])
    assert r.converged and len(r.stability.tangent_eigenvalues)==7
    assert np.allclose([float(v) for v in r.point],1)
    x,y=w.symbols('curveX curveY')
    r=w.classify_extremum(x,(x,y),(-1,0),constraints=[w.eq(x*x+y*y,1)])
    assert r.classification=='strict_local_minimum'
    assert np.allclose([float(e) for e in r.tangent_eigenvalues],[1])
    r=w.classify_extremum(x,(x,y),(1,0),constraints=[w.eq(x*x+y*y,1)])
    assert r.classification=='negative_tangent_curvature'


@pytest.mark.parametrize('digits',[15,50])
def test_box_and_precision_paths(digits):
    x,y=w.symbols('boxX boxY');f=(x+1)**2+3*(y-2)**2
    r=w.find_minimum(f,(x,y),(1,1),bounds=[(0,3),(-3,3)],digits=digits)
    assert r.converged and r.stability.classification=='strict_local_minimum'
    assert np.allclose([float(v) for v in r.point],[0,2])
    assert len(r.stability.tangent_eigenvalues)==1
    weak=w.classify_extremum(x*x,(x,y),(0,0),bounds=[(0,3),(None,None)],digits=digits)
    assert weak.classification=='unresolved_critical_cone'


def test_thousand_variable_layout_fits_cache_and_skips_dense_derivatives():
    clear_caches();opt._derivatives.cache_clear()
    n=1000;vs=w.symbols(' '.join('largeBand'+str(i) for i in range(n)))
    f=sum((v-1)**2 for v in vs)
    with patch.object(opt.api,'diff',wraps=opt.api.diff) as derivative:
        r=w.find_minimum(f,vs,[0]*n)
    assert derivative.call_count==n
    assert r.converged and len(r.stability.tangent_eigenvalues)==n
    layout=opt._derivatives(f,vs)[1]
    assert len(layout.expressions)==n and layout.bandwidth==0
    assert caches()[1].bypasses==0 and caches()[1].weight<caches()[1].budget
    with patch.object(opt,'_Prepared',side_effect=AssertionError('warm preparation')):
        r=w.find_minimum(f,vs,[2]*n,variable_scale=[3]*n)
    assert np.allclose([float(v) for v in r.point],1)
