"""Exact affine recognition and numerical optimizer integration."""
from fractions import Fraction as F
from unittest.mock import patch
import numpy as np
import pytest
import wolfsymb as w
from wolfsymb.numerics import optimize as opt
from wolfsymb.numerics.cache import clear_caches,caches
from wolfsymb.numerics.values import context

@pytest.fixture(autouse=True)
def reset():
    clear_caches();opt._derivatives.cache_clear()
    yield
    clear_caches();opt._derivatives.cache_clear()


def fixture(n=20):
    vs=tuple(w.symbols(' '.join('affineTest'+str(i) for i in range(n))))
    M=np.array([[((i+3)*(j+5)+i*j*j)%11-5 for j in range(n)] for i in range(n)],dtype=int)
    H=M.T@M+np.eye(n,dtype=int)
    target=[w.rational(i-7,11) for i in range(n)]
    f=sum(int(H[i,j])*(vs[i]-target[i])*(vs[j]-target[j]) for i in range(n) for j in range(n))
    return vs,H,target,f


def test_affine_proof_and_exact_constant_part():
    x,y,z=w.symbols('affineX affineY affineZ')
    expressions=(w.pi*(x+2*y-3)+w.sqrt(2), (2*x+3)*(w.pi-1),y-z,F(2,3)*x+7)
    offsets=opt._affine_offsets(expressions,(z,y,x))
    assert offsets==tuple(w.substitute(e,{x:0,y:0,z:0}) for e in expressions)
    for e in (x*y,x**2,1/(1+x),w.sin(x),w.abs(x),z+x):
        assert opt._affine_offsets((e,),(x,y)) is None


def test_dense_gradient_values_match_independent_high_precision_derivatives():
    vs,H,target,f=fixture();ctx=context(15,shared=True)
    bundle=opt._prepared_derivatives(f,vs,ctx);g=bundle[4]
    assert isinstance(g,opt._AffineGradient)
    assert g.matrix is bundle[5].cached
    assert not g.matrix.flags.writeable and not g.offsets.flags.writeable
    assert g.storage_bytes==len(vs)*8
    for point in ([F(i-3,7) for i in range(len(vs))], [0]*len(vs),[2]*len(vs)):
        actual=g.values([float(x) for x in point],ctx,15)
        reference=[float(w.approx(w.substitute(w.diff(f,v),dict(zip(vs,point))),digits=50)) for v in vs]
        np.testing.assert_allclose(actual,reference,rtol=1e-12,atol=1e-10)
    with pytest.raises(w.errors.UnsupportedDomainError,match='nonfinite'):
        g.values([float('inf')]*len(vs),ctx,15)


@pytest.mark.parametrize('reverse',[False,True])
def test_public_solve_keeps_full_spectrum_changed_start_scale_and_equality(reverse):
    vs,H,target,f=fixture()
    if reverse:vs=vs[::-1];target=target[::-1];H=H[::-1,::-1]
    for start in (0,2):
        r=w.find_minimum(f,vs,[start]*len(vs),variable_scale=[1]*len(vs))
        assert r.converged and r.stability.classification=='strict_local_minimum'
        np.testing.assert_allclose([float(v) for v in r.point],[float(w.approx(v)) for v in target],atol=1e-11)
        np.testing.assert_allclose([float(v) for v in r.stability.tangent_eigenvalues],np.linalg.eigvalsh(2*H),rtol=1e-10)
    # A changed active affine equality changes the solution; it is not answer caching.
    r=w.find_minimum(f,vs,[0]*len(vs),constraints=[w.eq(vs[0],2)],variable_scale=[1]*len(vs))
    assert r.converged and abs(float(r.point[0])-2)<1e-10
    assert len(r.stability.tangent_eigenvalues)==len(vs)-1


def test_multiprecision_and_nonlinear_paths_remain_generic():
    vs,H,target,f=fixture();ctx=context(60,shared=True)
    assert isinstance(opt._prepared_derivatives(f,vs,ctx)[4],opt._Prepared)
    nonlinear=f+w.exp(vs[0]+vs[1])
    assert isinstance(opt._prepared_derivatives(nonlinear,vs,context(15,shared=True))[4],opt._Prepared)
    # A syntactically non-affine gradient must not enter this path even if a
    # derivative backend were to label its Hessian constant.
    with patch.object(opt,'_affine_offsets',return_value=None):
        r=w.find_minimum(f,vs,[0]*len(vs))
    assert r.converged


def test_cache_accounts_bias_and_abort_does_not_publish_partial_bundle():
    vs,H,target,f=fixture();ctx=context(15,shared=True)
    ctrl=w.AbortController();real=opt._affine_offsets
    def abort(*args):
        ctrl.abort();return real(*args)
    with patch.object(opt,'_affine_offsets',side_effect=abort):
        with pytest.raises(w.errors.OperationAborted):
            with w.abort_scope(ctrl):opt._prepared_derivatives(f,vs,ctx)
    assert caches()[1].info()['entries']==0
    bundle=opt._prepared_derivatives(f,vs,ctx)
    assert caches()[1].weight>=bundle[4].storage_bytes+bundle[5].storage_bytes
    cache=caches()[1];clear_caches();old=cache.budget
    try:
        cache.budget=1
        r=w.find_minimum(f,vs,[0]*len(vs));assert r.converged
        assert cache.weight==0 and cache.bypasses==1
    finally:cache.budget=old


def test_dense_600_retains_one_numeric_matrix_and_fits_preparation_budget():
    n=600;vs=tuple(w.symbols(' '.join('affineBudget'+str(i) for i in range(n))))
    f=sum((i+1)*(v-1)**2 for i,v in enumerate(vs))+sum(v-1 for v in vs)**2
    ctx=context(15,shared=True);bundle=opt._prepared_derivatives(f,vs,ctx);h=bundle[5]
    assert h.prepared is None and h.full and h.storage_bytes==8*n*n
    values=h.values([0]*n,ctx,15)
    assert np.shares_memory(values,h.cached) and not values.flags.writeable
    assert len({id(e) for e in h.layout.expressions})==len(set(h.layout.expressions))
    assert caches()[1].bypasses==0 and caches()[1].weight<caches()[1].budget
    with patch.object(opt,'_Prepared',side_effect=AssertionError('re-prepared warm bundle')):
        r=w.find_minimum(f,vs,[0]*n)
    assert r.converged and len(r.stability.tangent_eigenvalues)==n
    assert max(abs(float(v)-1) for v in r.point)<1e-10


def test_unrepresentable_affine_offset_keeps_factored_evaluator():
    vs=tuple(w.symbols(' '.join('affineRange'+str(i) for i in range(20))))
    target=10**20
    f=sum((v-target)**2 for v in vs)+10**300*(sum(vs)-20*target)**2
    bundle=opt._prepared_derivatives(f,vs,context(15,shared=True))
    assert isinstance(bundle[4],opt._Prepared)
    # Preserve the ordinary evaluator's range failure instead of admitting a
    # matrix evaluator with an infinite bias to the preparation cache.
    with pytest.raises(w.errors.UnsupportedDomainError,match='nonfinite'):
        bundle[4].values([float(target)]*20,context(15,shared=True),15)


def test_dense_box_and_indefinite_curvature_use_same_affine_layout():
    vs=tuple(w.symbols(' '.join('affineBox'+str(i) for i in range(20))))
    f=sum((v-1)**2 for v in vs)+sum(v-1 for v in vs)**2
    r=w.find_minimum(f,vs,[0]*20,bounds=[(-2,F(1,2))]*20,variable_scale=[1]*20)
    assert r.converged and r.stability.classification=='strict_local_minimum'
    np.testing.assert_allclose([float(v) for v in r.point],.5,atol=1e-9)
    assert len(r.stability.tangent_eigenvalues)==0
    saddle=sum(vs)**2-2*sum(v*v for v in vs)
    r=w.classify_extremum(saddle,vs,[0]*20,variable_scale=[1]*20)
    assert r.classification=='saddle'
    np.testing.assert_allclose([float(v) for v in r.tangent_eigenvalues],[-4]*19+[36],atol=1e-12)
