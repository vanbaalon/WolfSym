"""Native ordered ODE tapes: represented arithmetic, independent IVPs and fallbacks."""
from fractions import Fraction as F
from concurrent.futures import ThreadPoolExecutor
import pytest
import wolfsymb as w
from wolfsymb.numerics.functions import NumericFunction
from wolfsymb.numerics.values import context
from wolfsymb.numerics.ode_native import Evaluator,statistics,state_jacobian


def native():
    cls=getattr(w._core,'ArfODEProgram',None)
    if cls is None:pytest.skip('rebuilt native ODE extension required')
    return cls


def snap(values):return tuple(v._mpf_ for v in values)


@pytest.mark.parametrize('digits',[30,50,100,200,1195])
def test_ordered_arithmetic_matches_portable_bitwise(digits):
    native();c=context(digits);t,x,y=w.symbols('nativeT nativeX nativeY')
    fn=NumericFunction([x*x+y*t+F(1,7),1/(1+x*x),x*y*(t+F(1,3)),x+y+t],[t,x,y])
    stats=statistics();e=Evaluator(fn,c,stats,'rhs');assert e.program is not None
    for sign in [-1,1]:
        xs=[c.mpf(1)/7,sign*c.mpf(11)/3,-c.mpf(5)/13]
        assert snap(e(xs))==snap(fn._values(xs,c,digits))
    assert stats['rhs_evaluations']==2


def test_square_reciprocal_rounding_cancellation_and_concurrency():
    cls=native();c=context(70)
    # Output selection, repeated references, cancellation, intermediate rounding.
    p=cls([(0,[0]),(0,[1]),(0,[2]),(2,[0,1,2]),(4,[0]),(5,[0])],[3,4,5,3],[c.zero]*6,3,c.prec)
    def run(i):
        xs=[c.mpf(i+1)/7,c.mpf('1e100'),-c.mpf('1e100')]
        actual=[c.make_mpf(v) for v in p.evaluate(xs)]
        expected=[xs[0]+xs[1]+xs[2],xs[0]**2,1/xs[0],xs[0]+xs[1]+xs[2]]
        return snap(actual)==snap(expected)
    with ThreadPoolExecutor(max_workers=2) as pool:assert all(pool.map(run,range(12)))


def test_unsupported_graphs_precision_change_and_range_fallback():
    native();c=context(60);x=w.symbol('nativeUnsupported');stats=statistics()
    for expression in [w.sin(x),x**3,w.sqrt(x),w.I*x]:
        assert Evaluator(NumericFunction([expression],[x]),c,stats,'rhs').program is None
    e=Evaluator(NumericFunction([1/x],[x]),c,stats,'rhs')
    assert e([c.zero]) is None
    assert e([c.mpf(2)**1000001]) is None
    assert e([c.mpc(1,1)]) is None
    c.dps=70;assert e([c.one]) is None
    assert stats['rhs_fallbacks']==4


def test_malformed_native_tapes_and_abort():
    cls=native();c=context(60)
    invalid=[([],[],[],1,c.prec), ([(0,[1])],[0],[c.zero],1,c.prec),
      ([(2,[0])],[0],[c.zero],1,c.prec), ([(1,[])],[1],[c.one],1,c.prec),
      ([(5,[])],[0],[c.zero],1,c.prec), ([(1,[])],[0],[c.inf],1,c.prec),
      ([(1,[])],[0],[c.one],1,4001), ([(0,[0])]*8193,[0],[c.zero]*8193,1,c.prec),
      ([(1,[]),(2,[0]*65537)],[1],[c.one,c.zero],1,c.prec)]
    for args in invalid:
        with pytest.raises(ValueError):cls(*args)
    p=cls([(0,[0])],[0],[c.zero],1,c.prec)
    with pytest.raises(ValueError):p.evaluate([])
    with pytest.raises(w.errors.OperationAborted):
        with w.abort_scope() as ctl:ctl.abort();p.evaluate([c.one])
    assert c.make_mpf(p.evaluate([c.one])[0])==1


def test_state_only_jacobian_matches_symbolic_derivatives():
    native();c=context(60);t,x,y=w.symbols('nativeJT nativeJX nativeJY')
    z,q=w.symbols('nativeJZ nativeJQ')
    system=w.ODESystem([-x*x+t*y,1/(1+y*y),-z,-q],[x,y,z,q],t);stats=statistics()
    # Reciprocal derivative has a -2 exponent and is unsupported by this packet.
    assert state_jacobian(system,c,stats) is None
    system=w.ODESystem([-x*x+t*y,-y*y,-z,-q],[x,y,z,q],t)
    e,positions=state_jacobian(system,c,stats);xs=[c.mpf(1)/7,c.mpf(1)/3,c.mpf(1)/5,c.one,c.one]
    got=e(xs);full=system.function._jacobian(xs,c,30).values
    assert all(value==full[i][j+1] for (i,j),value in zip(positions,got))
    assert positions==[(0,0),(0,1),(1,1),(2,2),(3,3)]


@pytest.mark.parametrize('digits',[30,50])
def test_full_ivp_exact_match_native_off_and_analytic_oracle(monkeypatch,digits):
    native();t,u,v=w.symbols('nativeIVPT nativeIVPU nativeIVPV')
    ys=w.symbols(' '.join('nativeIVP'+str(i) for i in range(8)))
    system=w.ODESystem([-x-x*x for x in ys],ys,t)
    args=dict(digits=digits,method='Radau',radau_stages=9,rtol=F(1,10**(digits-10)),atol=F(1,10**(digits-8)))
    actual=w.solve_ivp(system,(0,F(1,50)),[1]*8,**args)
    assert actual.complete;stats=actual.implicit_diagnostics['native_expressions']
    assert stats['rhs_evaluations']>0 and stats['jacobian_evaluations']>0
    monkeypatch.delattr(w._core,'ArfODEProgram')
    expected=w.solve_ivp(system,(0,F(1,50)),[1]*8,**args)
    assert (actual.steps,actual.evaluations,actual.linear_factorizations)==(expected.steps,expected.evaluations,expected.linear_factorizations)
    c=actual._c
    for x in [F(1,150),F(1,100),F(1,50)]:
        assert actual(x)==expected(x)
        xx=c.mpf(x.numerator)/x.denominator
        for i,k in enumerate([1]*8):
            truth=k*c.exp(-k*xx)/(k+1-c.exp(-k*xx))
            assert abs(actual(x)[i].to_mpmath(c)-truth)<c.mpf(10)**(-digits+9)


def test_solver_fallback_budget_singularity_and_callbacks(monkeypatch):
    cls=native();t,x=w.symbols('nativeFailT nativeFailX')
    class Fail:
        def __init__(self,*a):pass
        def evaluate(self,xs):raise ValueError('injected arithmetic rejection')
    monkeypatch.setattr(w._core,'ArfODEProgram',Fail)
    ys=w.symbols(' '.join('nativeFail'+str(i) for i in range(8)))
    s=w.solve_ivp(w.ODESystem([-v-v*v for v in ys],ys,t),(0,1),[1]*8,digits=30,method='Radau',max_evaluations=7)
    assert not s.complete and s.reason=='evaluation_limit' and s.evaluations==7
    assert s.implicit_diagnostics['native_expressions']['rhs_fallbacks']>0
    with pytest.raises(ZeroDivisionError):w.solve_ivp(w.ODESystem([1/x],[x],t),(0,1),[0],digits=30,method='Radau')
    callback=w.ODESystem(lambda t,y,ctx:[-y[0]],dimension=1,precision='arbitrary',jacobian=lambda t,y,ctx:[[-1]])
    s=w.solve_ivp(callback,(0,F(1,100)),[1],digits=30,method='Radau')
    assert s.complete and 'native_expressions' not in s.implicit_diagnostics


def test_automatic_dispatch_gate():
    native();c=context(60);xs=w.symbols(' '.join('nativeGate'+str(i) for i in range(16)))
    for expressions in [[-xs[0]-xs[0]**2],[-x for x in xs]]:
        assert Evaluator(NumericFunction(expressions,xs),c,statistics(),'rhs',automatic=True).program is None
    assert Evaluator(NumericFunction([-x-x*x for x in xs],xs),c,statistics(),'rhs',automatic=True).program is not None
