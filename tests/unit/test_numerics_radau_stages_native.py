"""Native stage/dense arithmetic against the original represented operations."""
from fractions import Fraction as F
from types import SimpleNamespace
import pytest
import wolfsymb as w
from wolfsymb.numerics.values import context
from wolfsymb.numerics.ode_radau import coefficients,Radau,Dense


def native():
    cls=getattr(w._core,'ArfRadauPlan',None)
    if cls is None:pytest.skip('rebuilt native Radau stage extension required')
    return cls


def engine(c,s=17):
    return Radau(c,s,lambda t,y:[-v-v*v for v in y],lambda t,y:(True,[-1-2*v for v in y],'analytic'),
        SimpleNamespace(linear_factorizations=0,jacobian_evaluations=0),c.mpf('1e-30'),c.mpf('1e-32'))


def rows(c,raw):return [[c.make_mpf(v) for v in row] for row in raw]


@pytest.mark.parametrize('digits',[30,50,100,200])
@pytest.mark.parametrize('s',[3,9,17,41])
def test_stage_and_dense_match_represented_python_operations(digits,s):
    cls=native();c=context(digits);e=engine(c,s);y=[-c.mpf(1)/3,c.mpf(2),c.mpf(1)/11];h=-c.mpf(1)/7
    plan=cls(e.A,e.basis,c.prec);stage=plan.start(y,h,e.rtol,e.atol);Z=[list(y) for _ in range(s)]
    for iteration in range(2):
        K=[[c.mpf((-1)**(i+j))/(i+j+iteration+2) for j in range(3)] for i in range(s)]
        R,scales,res=e._residual(y,h,K,Z);raw,ratio=stage.residual(K)
        assert rows(c,raw)==R and c.mpf(ratio)==res
        D=[[c.mpf((-1)**(i+j))/(i+j+3)*c.mpf('1e-5') for j in range(3)] for i in range(s)]
        expected=max(abs(D[i][j])/scales[i][j] for i in range(s) for j in range(3))
        raw,ratio=stage.correct(D);Z=[[Z[i][j]+D[i][j] for j in range(3)] for i in range(s)]
        assert rows(c,raw)==Z and c.mpf(ratio)==expected
    nd=plan.dense(y,h,K);pd=Dense(c.zero,h,y,K,e.basis,c)
    assert tuple(map(tuple,rows(c,nd.coefficients())))==pd._coefficients
    for x in [c.zero,c.mpf(1)/13,c.mpf(1)/2,c.one]:
        for order in (0,1):
            # Match the wrapper's rounded coordinate transform as well.
            t=h*x;q=t/h
            assert [c.mpf(v) for v in nd.evaluate(q,order)]==pd(t,order)


def test_native_hot_path_and_dense_lazy_export(monkeypatch):
    native();c=context(70);e=engine(c)
    def forbidden(*a,**kw):raise AssertionError('Python stage/dense arithmetic used')
    monkeypatch.setattr(e,'_residual',forbidden);monkeypatch.setattr(e,'_scales',forbidden)
    monkeypatch.setattr(c,'fsum',forbidden);monkeypatch.setattr(c,'polyval',forbidden)
    end,dense=e.step(c.zero,[c.one],c.mpf('0.0001'))
    assert e.info['native_stage_evaluations']>0 and e.info['native_stage_updates']>0
    assert dense._portable_coefficients is None and dense._native is not None
    assert dense(c.mpf('0.00005')) and dense(c.mpf('0.00005'),1)
    assert dense._portable_coefficients is None
    assert len(dense._coefficients[0])==18


@pytest.mark.parametrize('operation',['residual','correct'])
def test_late_native_failure_preserves_current_python_iterate(operation):
    native();c=context(70);e=engine(c);reference=engine(c);reference._native_plan=None;real=e._native_plan
    class Wrapper:
        def dense(self,*a):return real.dense(*a)
        def start(self,*a):
            inner=real.start(*a)
            class Stage:
                calls=0
                def residual(self,K):
                    self.calls+=1
                    if operation=='residual' and self.calls==2:raise ValueError('injected range failure')
                    return inner.residual(K)
                def correct(self,D):
                    if operation=='correct' and self.calls==2:raise ValueError('injected range failure')
                    return inner.correct(D)
            return Stage()
    e._native_plan=Wrapper()
    expected,pd=reference.step(c.zero,[c.one],c.mpf('0.0001'))
    actual,nd=e.step(c.zero,[c.one],c.mpf('0.0001'))
    assert actual==expected and nd._coefficients==pd._coefficients
    assert e.info['native_stage_fallbacks']==1


def test_dense_precision_change_and_evaluation_fallback():
    native();c=context(80);e=engine(c);K=[[c.mpf(1)/(i+2)] for i in range(17)];y=[c.mpf(1)/7];h=-c.mpf(1)/3
    nd=Dense(c.zero,h,y,K,e.basis,c,e._native_plan,e.info);pd=Dense(c.zero,h,y,K,e.basis,c)
    c.dps=30
    assert nd(h/7)==pd(h/7) and nd(h/7,1)==pd(h/7,1)
    assert nd._coefficients==pd._coefficients
    c.dps=80;real=nd._native
    class Fail:
        def evaluate(self,*a):raise ValueError('injected evaluation failure')
        def coefficients(self):return real.coefficients()
    nd._native=Fail();assert nd(h/7)==pd(h/7) and nd._native is None


def test_extreme_sum_spread_and_transactional_correction():
    cls=native();c=context(50);s=3;A=[[c.mpf('1e-500'),c.mpf('1e500'),-c.mpf('1e500')]]*s
    basis=[[c.zero]*(s+1) for _ in range(s)];p=cls(A,basis,c.prec);state=p.start([c.one],c.one,c.one,c.one)
    with pytest.raises(ValueError,match='span'):state.residual([[c.one]]*s)
    with pytest.raises(ValueError,match='residual required'):state.correct([[c.zero]]*s)
    e=engine(c,3);p=cls(e.A,e.basis,c.prec);state=p.start([c.one],c.one,c.one,c.one)
    state.residual([[c.one]]*3)
    with pytest.raises(ValueError):state.correct([[c.one],[c.nan],[c.one]])
    raw,ratio=state.correct([[c.zero]]*3)
    assert rows(c,raw)==[[c.one]]*3


def test_ownership_bounds_abort_and_old_extension(monkeypatch):
    import gc
    cls=native();c=context(50);e=engine(c,3);p=cls(e.A,e.basis,c.prec)
    state=p.start([c.one],c.one,c.one,c.one);dense=p.dense([c.one],c.one,[[c.one]]*3)
    del p;gc.collect();assert state.residual([[c.one]]*3);assert dense.evaluate(c.zero,0)
    for a,b,bits in [([],[],c.prec),(e.A,e.basis,4001),(e.A,[],c.prec)]:
        with pytest.raises(ValueError):cls(a,b,bits)
    p=cls(e.A,e.basis,c.prec)
    with pytest.raises(ValueError):p.start([],c.one,c.one,c.one)
    big=cls([[c.zero]*41 for _ in range(41)],[[c.zero]*42 for _ in range(41)],4000)
    with pytest.raises(ValueError,match='storage'):big.start([c.one]*1024,c.one,c.one,c.one)
    with pytest.raises(ValueError,match='storage'):big.dense([c.one]*1024,c.one,[])
    with pytest.raises(ValueError,match='state bound'):p.start([c.one]*1025,c.one,c.one,c.one)
    with pytest.raises(ValueError):p.start([c.one],c.zero,c.one,c.one)
    with pytest.raises(ValueError):dense.evaluate(c.one,2)
    with pytest.raises(ValueError):dense.evaluate(c.nan,0)
    with pytest.raises(ValueError):dense.evaluate(c.ldexp(c.one,1000001),0)
    with pytest.raises(w.errors.OperationAborted):
        with w.abort_scope() as ctl:
            ctl.abort();state.residual([[c.one]]*3)
    with pytest.raises(w.errors.TimeBudgetExceeded):
        with w.time_limit(1e-6):
            import time
            time.sleep(.001);dense.evaluate(c.zero,0)
    monkeypatch.delattr(w._core,'ArfRadauPlan');e=engine(c);assert e._native_plan is None
    assert e.step(c.zero,[c.one],c.mpf('0.0001'))


@pytest.mark.parametrize('backward',[False,True])
def test_complete_solve_dense_derivative_and_time_event(backward):
    native();t,y=w.symbols('n5dTime n5dState');end=-1 if backward else 1;stop=F(end,2)
    s=w.solve_ivp(w.ODESystem([-y],[y],t),(0,end),[1],digits=30,method='Radau',events=[w.ODEEvent(t-stop,terminal=True)])
    assert s.complete and s.reason=='terminal_event' and s.implicit_diagnostics['native_dense_preparations']>0
    c=context(70)
    for k in range(17):
        xx=stop*F(k,16);x=c.mpf(xx.numerator)/xx.denominator
        assert abs(s(xx).values[0].to_mpmath(c)-c.exp(-x))<c.mpf('1e-27')
        assert abs(s.derivative(xx).values[0].to_mpmath(c)+c.exp(-x))<c.mpf('1e-25')
