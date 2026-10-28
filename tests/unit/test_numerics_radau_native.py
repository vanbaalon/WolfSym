"""Native MP Radau assembly/factors, audited independently in Python precision."""
from types import SimpleNamespace
from fractions import Fraction as F
import pytest
import wolfsymb as w
from wolfsymb.numerics.values import context
from wolfsymb.numerics.ode_radau import Radau


def native():
    cls=getattr(w._core,'NFloatLUFactor',None)
    if cls is None:pytest.skip('rebuilt native MP LU extension required')
    return cls


def engine(c,s=17):
    return Radau(c,s,lambda t,y:y,lambda t,y:None,SimpleNamespace(jacobian_evaluations=0,linear_factorizations=0),c.mpf('1e-20'),c.mpf('1e-22'))


def audit(c,M,b,x):
    return c.norm(M*x-b,'inf')/(1+c.norm(b,'inf')+c.mnorm(M,'inf')*c.norm(x,'inf'))


@pytest.mark.parametrize('digits',[30,50,100,200])
@pytest.mark.parametrize('dependent',[False,True])
@pytest.mark.parametrize('diagonal',[False,True])
def test_native_assembly_matches_every_represented_entry(digits,dependent,diagonal):
    cls=native();c=context(digits);e=engine(c,5);h=-c.mpf(1)/7
    if diagonal:J=[-c.mpf(i+1)/3 for i in range(5)] if dependent else -c.mpf(7)/3
    else:
        block=[[-c.mpf(2)/3,c.mpf(1)/7],[c.mpf(1)/11,-c.mpf(5)/13]]
        J=[[[v*(i+1) for v in row] for row in block] for i in range(5)] if dependent else block
    factor=cls.radau(e.A,J,h,diagonal,dependent,c.prec)
    M=e._matrix(h,diagonal,J,dependent)
    got=c.matrix([[c.mpf(v) for v in row] for row in factor.matrix()])
    assert got==M
    for k in (1,2):
        b=c.matrix([c.mpf((-1)**i)/(i+k) for i in range(M.rows)])
        raw,res=factor.solve_checked(list(b));x=c.matrix([c.mpf(v) for v in raw])
        assert audit(c,M,b,x)<=1000*len(b)*c.eps
        assert c.norm(x-c.lu_solve(M,b),'inf')<c.mpf(10)**(-digits+3)
        assert 0<=c.mpf(res)<=1000*len(b)*c.eps
        assert all(v._mpf_[3]<=c.prec for v in x)


def test_pivoted_factor_repeated_rhs_and_condition_gate():
    cls=native();c=context(80)
    M=c.matrix([[0,2,1],[1,0,3],[4,1,1]])
    factor=cls(M.tolist(),c.prec)
    for b in ([1,2,3],[0,0,0],[-1,5,7]):
        b=c.matrix(b);raw,res=factor.solve_checked(list(b));x=c.matrix([c.mpf(v) for v in raw])
        assert audit(c,M,b,x)<c.mpf('1e-77')
    condition,invres=map(c.mpf,factor.diagnostics())
    assert condition>=1 and invres<c.eps
    with pytest.raises(ValueError,match='conditioning|inverse residual'):
        cls([[c.one,c.zero],[c.zero,c.mpf('1e-50')]],c.prec)
    with pytest.raises(ValueError):cls([[c.one,c.one],[c.one,c.one]],c.prec)


def test_native_hot_path_does_not_assemble_or_residual_in_python(monkeypatch):
    native();c=context(60);e=engine(c)
    def forbidden(*a,**kw):raise AssertionError('portable matrix/solve was used')
    monkeypatch.setattr(e,'_matrix',forbidden)
    monkeypatch.setattr(c,'LU_decomp',forbidden)
    monkeypatch.setattr(c,'U_solve',forbidden)
    monkeypatch.setattr(c,'norm',forbidden)
    f=e.factor(c.mpf(1)/10,True,-c.one)
    x=e.linear(f,c.ones(17,1));assert len(x)==17
    assert f[0] is None and f[4] is None and e.info['native_linear_solves']==1
    assert e.factor(c.mpf(1)/10,True,-c.one) is f
    e.linear(f,c.ones(17,1));assert e.info['factor_reuses']==1
    e.clear_factors();assert not e.factors


def test_failed_native_correction_rebuilds_once_from_original_inputs():
    native();c=context(60);e=engine(c)
    J=[[-c.one,c.mpf(1)/3],[c.zero,-2*c.one]];f=e.factor(c.mpf(1)/10,False,J)
    original=e._matrix(c.mpf(1)/10,False,J)
    J[0][0]=c.mpf(12345)  # Fallback must use the immutable captured values.
    class Bad:
        def solve_checked(self,r):return [c.zero._mpf_]*len(r),c.one._mpf_
    f[1]=Bad();b=c.ones(34,1);x=e.linear(f,b)
    assert f[0]==original and audit(c,original,b,x)<1000*len(b)*c.eps
    assert e.info['native_fallbacks']==1 and f[2] is not None
    e.linear(f,b);assert e.info['native_fallbacks']==1


def test_constructor_rejection_and_old_extension_fallback(monkeypatch):
    native();c=context(60)
    class Reject:
        @staticmethod
        def radau(*a):raise ValueError('condition limit')
    monkeypatch.setattr(w._core,'NFloatLUFactor',Reject)
    e=engine(c);f=e.factor(c.mpf(1)/10,True,-c.one);assert f[0] is not None
    assert e.info['native_fallbacks']==1
    monkeypatch.delattr(w._core,'NFloatLUFactor')
    e=engine(c);f=e.factor(c.mpf(1)/10,True,-c.one);e.linear(f,c.ones(17,1))
    assert e.info['native_factorizations']==0 and f[0] is not None


def test_bounds_ranges_abort_and_deadline():
    cls=native();c=context(50)
    for rows in ([],[[c.one,c.zero]],[[c.nan]],[[c.ldexp(c.one,2**70)]]):
        with pytest.raises(ValueError):cls(rows,c.prec)
    with pytest.raises(ValueError):cls([[c.one]],4001)
    with pytest.raises(ValueError,match='storage'):
        cls([[c.one]*256 for _ in range(256)],4000)
    f=cls([[c.one]],c.prec)
    with pytest.raises(ValueError):f.solve_checked([])
    with pytest.raises(ValueError):f.solve_checked([c.inf])
    with pytest.raises(w.errors.OperationAborted):
        with w.abort_scope() as ctl:
            ctl.abort();f.solve_checked([c.one])
    with pytest.raises(w.errors.TimeBudgetExceeded):
        with w.time_limit(1e-6):
            import time
            time.sleep(.001);cls([[c.one]],c.prec)


def test_native_full_solve_dense_values_and_backward_event():
    native();t,y=w.symbols('n5cTime n5cState');c=context(90)
    s=w.solve_ivp(w.ODESystem([-y],[y],t),(0,1),[1],digits=30,method='Radau')
    assert s.complete and s.implicit_diagnostics['native_factorizations']>0
    for k in range(33):
        xx=F(k,32);x=c.mpf(k)/32
        assert abs(s(xx).values[0].to_mpmath(c)-c.exp(-x))<c.mpf('1e-27')
    s=w.solve_ivp(w.ODESystem([-y],[y],t),(0,-1),[1],digits=30,method='Radau',events=[w.ODEEvent(t+F(1,2),terminal=True)])
    assert s.complete and s.reason=='terminal_event'
    assert abs(s(F(-1,2)).values[0].to_mpmath(c)-c.exp(c.mpf(1)/2))<c.mpf('1e-27')


def test_factor_cache_does_not_retain_engine_after_release():
    import gc,weakref
    native();c=context(50);e=engine(c)
    f=e.factor(c.mpf(1)/10,True,-c.one);ref=weakref.ref(e)
    enabled=gc.isenabled();gc.disable()
    try:
        del e
        assert ref() is None
        # Caller-owned native factors remain usable after their engine is gone.
        values,residual=f[1].solve_checked([c.one]*17)
        assert len(values)==17 and c.mpf(residual)<c.eps
    finally:
        if enabled:gc.enable()


def test_native_coupled_nonlinear_full_output():
    native();t,u,v=w.symbols('n5cNonlinearTime n5cU n5cV')
    a=(u+v)/2;b=(u-v)/2;f=-a-a*a;g=-100*b-b*b
    sol=w.solve_ivp(w.ODESystem([f+g,f-g],[u,v],t),(0,F(1,10)),[2,0],digits=30,
        method='Radau',radau_stages=9,rtol='1e-17',atol='1e-19')
    assert sol.complete and sol.implicit_diagnostics['native_factorizations']>0
    c=context(70)
    for k in range(1,17):
        x=c.mpf(k)/160;a=c.exp(-x)/(2-c.exp(-x));b=100*c.exp(-100*x)/(101-c.exp(-100*x))
        actual=sol(F(k,160)).values
        assert abs(actual[0].to_mpmath(c)-a-b)<c.mpf('1e-16')
        assert abs(actual[1].to_mpmath(c)-a+b)<c.mpf('1e-16')


def test_native_stage_dependent_newton_acceptance():
    native();c=context(85)
    e=Radau(c,17,lambda t,y:[-1000*y[0]**2],lambda t,y:(True,[-2000*y[0]],'test'),
        SimpleNamespace(jacobian_evaluations=0,linear_factorizations=0),c.mpf('1e-50'),c.mpf('1e-50'))
    y,dense=e.step(c.zero,[c.one],c.mpf(1)/10000)
    assert e.info['full_newton_iterations']>0 and e.info['native_linear_solves']>0
    assert c.mpf(e.info['max_stage_residual_ratio'])<=c.mpf(1)/100
    assert all(c.isfinite(v) for v in y)
