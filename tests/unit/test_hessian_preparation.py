"""Independent entry checks for dependency-selected reverse Hessian rows."""
from unittest.mock import patch
import numpy as np
import pytest
import wolfsymb as w
from wolfsymb.numerics import optimize as opt
from wolfsymb.numerics.cache import clear_caches

@pytest.fixture(autouse=True)
def reset():
    opt._derivatives.cache_clear();clear_caches()
    yield
    opt._derivatives.cache_clear();clear_caches()


def dense(layout):
    out=[[w.number(0)]*layout.n for _ in range(layout.n)]
    for k,e in zip(layout.positions,layout.expressions):
        i,j=divmod(k,layout.n);out[i][j]=e
    return out

@pytest.mark.parametrize('kind',['quadratic','nonlinear','rational','product'])
def test_every_entry_matches_scalar_differentiation(kind):
    vs=tuple(w.symbols('prepA prepB prepC prepD'))
    a,b,c,d=vs
    f={'quadratic':sum((i+1)*v*v for i,v in enumerate(vs))+(a+2*b-3*c+4*d)**2,
       'nonlinear':w.exp(a+b+c+d)+w.sin(a*b+c*d)+a*a*b*c,
       'rational':(a+b*c+d)**2/(1+a*a+b*b+c*c+d*d),
       'product':a*b*c*d*(a+b+c+d)}[kind]
    for variables in (vs,vs[::-1]):
        g,h,q=opt._derivatives(f,variables);actual=dense(h)
        for i in range(len(vs)):
            for j in range(len(vs)):
                expected=w.diff(g[i],variables[j])
                assert w.expand(actual[i][j]-expected)==0,(kind,i,j)
        assert q==(kind=='quadratic')

@pytest.mark.parametrize('digits',[15,50])
def test_genuinely_dense_quadratic_known_hessian_and_minimum(digits):
    n=8;vs=tuple(w.symbols(' '.join('prepDense'+str(i) for i in range(n))))
    M=np.array([[((i+3)*(j+5)+i*j*j)%11-5 for j in range(n)] for i in range(n)],dtype=int)
    H=M.T@M+np.eye(n,dtype=int)
    f=sum(int(H[i,j])*(vs[i]-1)*(vs[j]-1) for i in range(n) for j in range(n))
    g,h,q=opt._derivatives(f,vs)
    assert q and [[int(e) for e in row] for row in dense(h)]==(2*H).tolist()
    r=w.find_minimum(f,vs,[0]*n,digits=digits)
    assert r.converged and r.stability.classification=='strict_local_minimum'
    assert np.allclose([float(v) for v in r.point],1,atol=1e-12)
    assert np.allclose([float(v) for v in r.stability.tangent_eigenvalues],np.linalg.eigvalsh(2*H))


def test_small_rows_retain_scalar_path_and_coupled_rows_batch():
    a,b,c=w.symbols('dispatchA dispatchB dispatchC')
    for f,expected_diff,expected_gradient in [(a*a+b*b+c*c,3,1),((a+b)**2+c*c,5,1),((a+b+c)**2,0,4)]:
        with patch.object(opt.api,'diff',wraps=opt.api.diff) as diff,patch.object(opt.api,'gradient',wraps=opt.api.gradient) as gradient:
            opt._derivatives(f,(a,b,c))
            assert (diff.call_count,gradient.call_count)==(expected_diff,expected_gradient)


def test_unsupported_reverse_row_falls_back_and_preserves_entries():
    vs=tuple(w.symbols('fallbackA fallbackB fallbackC'));f=sum(vs)**2
    real=opt.api.gradient;calls=0
    def wrapped(expr,variables):
        nonlocal calls
        calls+=1
        if calls>1:raise w.errors.UnsupportedDomainError('unsupported reverse row')
        return real(expr,variables)
    with patch.object(opt.api,'gradient',side_effect=wrapped):
        g,h,q=opt._derivatives(f,vs)
    assert q and dense(h)==[[w.number(2)]*3 for _ in range(3)]


def test_abort_during_reverse_row_does_not_cache_partial_derivatives():
    from wolfsymb import AbortController,abort_scope
    vs=tuple(w.symbols('abortRowA abortRowB abortRowC'));f=sum(vs)**2
    ctrl=AbortController();real=opt.api.gradient;calls=0
    def wrapped(expr,variables):
        nonlocal calls
        calls+=1
        if calls==2:ctrl.abort()
        return real(expr,variables)
    with patch.object(opt.api,'gradient',side_effect=wrapped):
        with pytest.raises(w.errors.OperationAborted):
            with abort_scope(ctrl):opt._derivatives(f,vs)
    assert opt._derivatives.cache_info().currsize==0
    assert len(opt._derivatives(f,vs)[1].expressions)==9

@pytest.mark.parametrize('nonanalytic',[False,True])
def test_shared_preparation_keeps_holomorphy_and_all_outputs(nonanalytic):
    a,b=w.symbols('holomorphicRowA holomorphicRowB');shared=w.sin(a+b)
    expressions=[shared**2,shared+a,shared+b]
    if nonanalytic:expressions.append(w.conjugate(a))
    f=w.NumericFunction(expressions,(a,b))
    assert f.holomorphic is (not nonanalytic)
    result=f(1+2j,3)
    expected=[w.approx(w.substitute(e,{a:1+2*w.I,b:3}),digits=30) for e in expressions]
    assert np.allclose([complex(v) for v in result.values],[complex(v) for v in expected])
