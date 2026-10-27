import numpy as np
import scipy.sparse as sp
import mpmath as mp
import pytest
import wolfsymb as w
from wolfsymb.numerics.linear import solve_step
from wolfsymb.numerics.values import context
from wolfsymb.errors import UnsupportedDomainError

@pytest.mark.parametrize('digits',[15,50,80])
@pytest.mark.parametrize('mode',['dense','mixed','auto'])
def test_linear_refinement_original_precision(digits,mode):
    c=context(digits if digits<=15 else digits+20)
    n=12
    a=[[c.mpf(4) if i==j else c.mpf(1)/(i+j+3) for j in range(n)] for i in range(n)]
    exact=[c.mpf(i+1)/7 for i in range(n)]
    b=[c.fdot(row,exact) for row in a]
    result,condition,backend,iterations=solve_step(a,b,c,digits,mode)
    assert max(abs(c.fdot(row,result)-v) for row,v in zip(a,b))<c.mpf(10)**(-digits+3)
    assert max(abs(x-y) for x,y in zip(result,exact))<c.mpf(10)**(-digits+3)
    if mode=='mixed' and digits>15:assert iterations>=3 and backend=='double LU + multiprecision refinement'
    if mode=='mixed' and digits==15:assert 'refinement' in backend
    assert condition<100


def test_mixed_precision_ill_conditioned_fallback_and_tiny_rhs():
    c=context(100)
    a=[[c.mpf(1),c.mpf(1),c.mpf(0)],[c.mpf(1),1+c.mpf('1e-60'),c.mpf(0)],[c.mpf(0),c.mpf(0),c.mpf(1)]]
    exact=[c.mpf(1),c.mpf(2),c.mpf(3)];b=[c.fdot(row,exact) for row in a]
    result,cond,label,_=solve_step(a,b,c,80,'mixed')
    assert 'fallback' in label and max(abs(x-y) for x,y in zip(result,exact))<c.mpf('1e-35')
    c=context(400);a=[[c.mpf(4 if i==j else 1) for j in range(4)] for i in range(4)];b=[c.mpf('1e-350')]*4
    result,_,label,_=solve_step(a,b,c,380,'mixed')
    assert 'refinement' in label
    assert max(abs(c.fdot(row,result)-v) for row,v in zip(a,b))<c.mpf('1e-730')


@pytest.mark.parametrize('mode',['auto','dense','mixed','sparse'])
def test_sparse_nonlinear_system(mode):
    n=64;a=sp.diags([-np.ones(n-1),4*np.ones(n),-np.ones(n-1)],[-1,0,1],format='csc')
    target=np.linspace(.25,1,n);rhs=a@target+.01*target**2
    def fun(*xs):
        z=np.asarray(xs);return a@z+.01*z*z-rhs
    def jac(*xs):return a+sp.diags(.02*np.asarray(xs),format='csc')
    fn=w.numeric_function(fun,dimension=n,shape=(n,),jacobian=jac)
    out=w.find_root(fn,initial=[0]*n,linear_solver=mode)
    assert out.converged,out
    actual=out.root.to_numpy();assert np.linalg.norm(a@actual+.01*actual**2-rhs,np.inf)<1e-11
    assert np.max(np.abs(actual-target))<1e-11
    if mode!='dense':assert 'sparse' in out.linear_solver


def test_symbolic_sparse_jacobian_and_precision_guards():
    xs=w.symbols(' '.join('sparseX'+str(i) for i in range(40)))
    expr=[4*x-(xs[i-1] if i else 0)-(xs[i+1] if i+1<len(xs) else 0)-1 for i,x in enumerate(xs)]
    fn=w.numeric_function(expr,xs)
    out=w.find_root(fn,initial=[0]*len(xs))
    assert out.converged and out.derivative_method=='symbolic sparse' and out.linear_solver.startswith('sparse')
    fn=w.numeric_function(lambda *x:x,dimension=3,shape=(3,),jacobian=lambda *x:sp.eye(3))
    assert sp.issparse(fn.jacobian(0,0,0).values)
    fn=w.numeric_function(lambda *x,ctx:x,precision='arbitrary',dimension=3,shape=(3,),jacobian=lambda *x,ctx:sp.eye(3))
    with pytest.raises(UnsupportedDomainError):w.find_root(fn,initial=[1]*3,digits=50)
    with pytest.raises(UnsupportedDomainError):w.approx(np.float32(.1),digits=15)
    with pytest.raises(ValueError):w.find_root(lambda x:x,initial=1,linear_solver='gpu')


def test_complex_refinement_and_sparse_singular():
    c=context(70);a=[[c.mpc(4,1) if i==j else c.mpf(1)/7 for j in range(5)] for i in range(5)]
    exact=[c.mpc(i,1) for i in range(5)];b=[c.fdot(row,exact) for row in a]
    result,_,_,_=solve_step(a,b,c,50,'mixed')
    assert max(abs(x-y) for x,y in zip(result,exact))<c.mpf('1e-60')
    fn=w.numeric_function(lambda *x:[1,2,3],dimension=3,shape=(3,),jacobian=lambda *x:sp.csc_matrix((3,3)))
    out=w.find_root(fn,initial=[1,1,1]);assert not out.converged and out.reason=='singular_jacobian'


def test_native_residual_transfer_and_invalid_shapes():
    from wolfsymb import api
    if not hasattr(api._core,'NFloatResidualMatrix'):pytest.skip('nfloat unavailable')
    c=context(100);a=[[c.mpf(1),c.mpf(2)],[c.mpf(3),c.mpf(4)]];b=[c.mpf(1),c.mpf(2)]
    matrix=api._core.NFloatResidualMatrix(a,b,c.prec)
    z=[c.mpf(1)/3,c.mpf(2)/7]
    r=list(map(c.mpf,matrix.residual(z)))
    assert max(abs(u-(v-c.fdot(row,z))) for u,v,row in zip(r,b,a))<c.mpf('1e-95')
    for rows,rhs in [([[c.mpf(1)]],b),([[c.inf]],[c.mpf(1)]),([[]],[c.mpf(1)]),([1],[c.mpf(1)])]:
        with pytest.raises(ValueError):api._core.NFloatResidualMatrix(rows,rhs,c.prec)
    with pytest.raises(ValueError):matrix.residual([c.mpf(1)])


def test_multiprecision_nonlinear_system_uses_refinement():
    n=6
    def function(*xs,ctx):
        return [4*z+ctx.fsum(xs)/10+z*z/100-ctx.mpf(461)/100 for z in xs]
    def jacobian(*xs,ctx):
        return [[ctx.mpf(1)/10+(4+xs[i]/50 if i==k else 0) for k in range(n)] for i in range(n)]
    fn=w.numeric_function(function,dimension=n,shape=(n,),precision='arbitrary',jacobian=jacobian)
    out=w.find_root(fn,initial=[0]*n,digits=80,linear_solver='mixed')
    assert out.converged and 'refinement' in out.linear_solver and out.linear_refinements>0
    c=context(100)
    assert max(abs(v.to_mpmath(c)-1) for v in out.root.values)<c.mpf('1e-77')


def test_sparse_offband_and_optional_acceleration_fallback(monkeypatch):
    from wolfsymb import api
    import sys
    a=sp.diags([-np.ones(7),4*np.ones(8),-np.ones(7)],[-1,0,1],format='lil');a[0,7]=.25;a=a.tocsc()
    result,_,label,_=solve_step(a,[1]*8,context(15),15)
    assert label=='sparse LU' and np.max(np.abs(a@result-1))<1e-14
    assert w.approx(np.float32(.1),digits=6).digits==6
    c=context(70);j=[[c.mpf(4 if i==k else 1) for k in range(4)] for i in range(4)];b=[c.mpf(1)]*4
    if hasattr(api._core,'NFloatResidualMatrix'):monkeypatch.delattr(api._core,'NFloatResidualMatrix')
    result,_,label,_=solve_step(j,b,c,50,'mixed')
    assert 'refinement' in label and max(abs(c.fdot(row,result)-1) for row in j)<c.mpf('1e-60')
    monkeypatch.setitem(sys.modules,'scipy.linalg',None)
    result,_,label,_=solve_step(j,b,c,50,'auto')
    assert label=='multiprecision LU' and max(abs(c.fdot(row,result)-1) for row in j)<c.mpf('1e-60')
