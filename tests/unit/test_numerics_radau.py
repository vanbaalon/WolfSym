"""MP stiff IVPs: independent oracles, dense errors, partial domains and events."""
from fractions import Fraction as F
import pytest
import wolfsymb as w
from wolfsymb.errors import UnsupportedDomainError
from wolfsymb.numerics.values import context
from wolfsymb.numerics.ode_radau import coefficients,stage_count,Radau,RadauFailure

t,u,v=w.symbols('radauTime radauU radauV')


def value(solution,x,i=0):return solution(x).values[i].to_mpmath(solution._c)


@pytest.mark.parametrize('digits',[30,50,80])
def test_exponential_dense_accuracy_precision_and_derivative(digits):
    s=w.solve_ivp(w.ODESystem([-u],[u],t),(0,1),[1],digits=digits,method='Radau')
    assert s.complete and s.backend=='Radau MP'
    c=s._c;tol=c.mpf(10)**(-digits+3)
    for x in [F(1,7),F(2,7),F(3,7),1]:
        z=c.mpf(x.numerator)/x.denominator
        assert abs(value(s,x)-c.exp(-z))<tol
        assert abs(s.derivative(x).values[0].to_mpmath(c)+c.exp(-z))<c.sqrt(tol)
    d=s.implicit_diagnostics
    assert d['arithmetic_digits']>digits and c.mpf(d['max_accepted_error_ratio'])<=1
    assert c.mpf(d['max_stage_residual_ratio'])<=c.mpf(1)/100
    assert d['factor_reuses']>0 and s.linear_factorizations>0 and s.jacobian_evaluations>0
    assert s.accuracy_digits is None and not s.certified


@pytest.mark.parametrize('stiffness',[100,10**5,10**8])
def test_nonlinear_transient_and_slow_state(stiffness):
    p=w.ODESystem([-u-u*u,-stiffness*v-v*v],[u,v],t)
    s=w.solve_ivp(p,(0,F(10,stiffness)),[1,1],digits=30,method='Radau',radau_stages=9,rtol='1e-20',atol='1e-22')
    assert s.complete
    c=s._c
    for fraction in [F(1,13),F(6,13),1]:
        x=F(10,stiffness)*fraction;xx=c.mpf(x.numerator)/x.denominator
        for i,k in enumerate([1,stiffness]):
            truth=k*c.exp(-k*xx)/(k+1-c.exp(-k*xx))
            assert abs(value(s,x,i)-truth)<c.mpf('1e-20')
    assert s.implicit_diagnostics['linear_structure']==['diagonal']


def test_full_block_nonlinear_oracle_and_supplied_jacobian():
    # Transform two Riccati equations with P=[[1,1],[1,-1]].
    a=(u+v)/2;b=(u-v)/2;f=-a-a*a;g=-100*b-b*b
    s=w.solve_ivp(w.ODESystem([f+g,f-g],[u,v],t),(0,F(1,10)),[2,0],digits=30,method='Radau',radau_stages=7,rtol='1e-15',atol='1e-17')
    assert s.complete and s.implicit_diagnostics['linear_structure']==['dense block']
    c=s._c;x=c.mpf(1)/10
    a=c.exp(-x)/(2-c.exp(-x));b=100*c.exp(-100*x)/(101-c.exp(-100*x))
    assert abs(value(s,F(1,10))-(a+b))<c.mpf('1e-15')
    assert abs(value(s,F(1,10),1)-(a-b))<c.mpf('1e-15')
    p=w.ODESystem(lambda t,y,ctx:[-y[0]],dimension=1,precision='arbitrary',jacobian=lambda t,y,ctx:[[-1]])
    s=w.solve_ivp(p,(0,1),[1],digits=30,method='Radau')
    assert s.complete and s.implicit_diagnostics['jacobian_methods']==['supplied']


def test_callback_difference_jacobian_and_evaluation_budget():
    p=w.ODESystem(lambda t,y,ctx:[-y[0]-y[0]**2],dimension=1,precision='arbitrary')
    s=w.solve_ivp(p,(0,F(1,10)),[1],digits=30,method='Radau',radau_stages=7,rtol='1e-15',atol='1e-17')
    assert s.complete and s.implicit_diagnostics['jacobian_methods']==['central difference']
    c=s._c;truth=c.exp(-c.mpf(1)/10)/(2-c.exp(-c.mpf(1)/10))
    assert abs(value(s,F(1,10))-truth)<c.mpf('1e-15')
    s=w.solve_ivp(p,(0,1),[1],digits=30,method='Radau',max_evaluations=7)
    assert not s.complete and s.reason=='evaluation_limit' and s.evaluations==7
    assert s.steps==0 and value(s,0)==1
    with pytest.raises(UnsupportedDomainError):s(F(1,100))


@pytest.mark.parametrize('backward',[False,True])
def test_time_polynomial_events_and_state_fallback(backward):
    interval=(1,0) if backward else (0,1)
    s=w.solve_ivp(w.ODESystem([1],[u],t),interval,[interval[0]],digits=30,method='Radau',
                  events=[w.ODEEvent((t-F(1,4))*(t-F(3,4)),detection='polynomial'),w.ODEEvent(u-F(1,2))])
    assert s.complete
    assert [float(e.time) for e in s.events]==([.75,.5,.25] if backward else [.25,.5,.75])
    assert s.event_detection[1]['fallback_reasons']==['state polynomial requires Taylor dense output']
    assert all(e.detection=='polynomial-time' for e in s.events if e.index==0)
    with pytest.raises(UnsupportedDomainError,match='Taylor'):
        w.solve_ivp(w.ODESystem([1],[u],t),interval,[interval[0]],digits=30,method='Radau',events=[w.ODEEvent(u-F(1,2),detection='polynomial')])


def test_terminal_domain_dense_derivative_and_restart():
    p=w.ODESystem([1],[u],t)
    s=w.solve_ivp(p,(0,1),[0],digits=30,method='Radau',events=[w.ODEEvent(u-F(1,3),terminal=True)])
    assert s.complete and s.reason=='terminal_event'
    assert abs(float(s.domain[1])-1/3)<1e-15
    with pytest.raises(UnsupportedDomainError):s(F(1,2))
    assert abs(float(s.derivative(F(1,10))[0])-1)<1e-15
    r=s.restart(1,method='Radau');assert r.complete and abs(float(r(1)[0])-1)<1e-15


def test_step_storage_limits_and_newton_failure(monkeypatch):
    p=w.ODESystem([-u],[u],t)
    s=w.solve_ivp(p,(0,1),[1],digits=30,method='Radau',max_steps=1)
    assert not s.complete and s.reason=='step_limit' and s.steps==1
    assert 0<float(s.domain[1])<1
    with pytest.raises(UnsupportedDomainError):s(1)
    monkeypatch.setattr(Radau,'max_coefficients',1)
    s=w.solve_ivp(p,(0,1),[1],digits=30,method='Radau')
    assert not s.complete and s.reason=='dense_output_limit' and s.steps==0
    monkeypatch.setattr(Radau,'max_coefficients',1000000)
    monkeypatch.setattr(Radau,'max_iterations',0)
    monkeypatch.setattr(Radau,'max_rejections',3)
    s=w.solve_ivp(p,(0,1),[1],digits=30,method='Radau')
    assert not s.complete and s.reason=='radau_rejection_limit'
    assert s.implicit_diagnostics['newton_failures']==3 and s.steps==0


def test_breakpoints_and_interior_initial_data():
    p=w.ODESystem(lambda x,y,ctx:[ctx.one if x<ctx.mpf(1)/2 else -2*ctx.one],dimension=1,precision='arbitrary',jacobian=lambda x,y,ctx:[[0]])
    for interval,initial,expected in [((0,1),[0],F(-1,2)),((1,0),[F(-1,2)],0)]:
        s=w.solve_ivp(p,interval,initial,digits=30,method='Radau',breakpoints=[F(1,2)])
        assert s.complete and abs(float(s(interval[1])[0])-float(expected))<1e-25
    f=w.function('radauF',1)
    s=w.ndsolve([(w.diff(f(t),t),-f(t)),(f(0),1)],f(t),(t,-1,1),digits=30,method='Radau',radau_stages=9,rtol='1e-17',atol='1e-19')
    assert s.complete and set(s.implicit_diagnostics)=={'left','right'}
    assert abs(float(s(-1)[0])-2.718281828459045)<1e-14


def test_precision_domains_and_unchanged_automatic_selection():
    p=w.ODESystem([-u],[u],t)
    assert w.solve_ivp(p,(0,1),[1],digits=30).backend=='Exponential'
    for stages in [True,2,42,3.5]:
        with pytest.raises(ValueError):w.solve_ivp(p,(0,1),[1],digits=30,method='Radau',radau_stages=stages)
    with pytest.raises(ValueError):w.solve_ivp(p,(0,1),[1],radau_stages=3)
    with pytest.raises(UnsupportedDomainError):w.solve_ivp(p,(0,1),[1j],digits=30,method='Radau')
    with pytest.raises(UnsupportedDomainError):w.solve_ivp(p,(0,1),[1.0],digits=30,method='Radau')
    with pytest.raises(UnsupportedDomainError):w.solve_ivp(w.ODESystem([w.I],[u],t),(0,1),[0],digits=30,method='Radau')
    with pytest.raises(UnsupportedDomainError):w.solve_ivp(p,(0,1),[1],digits=30,method='Radau',atol='1e-1000')


def test_dense_matrix_guard_before_factorization():
    ys=w.symbols(' '.join('radauLarge'+str(i) for i in range(16)))
    p=w.ODESystem([sum(ys)]*16,ys,t)
    with pytest.raises(UnsupportedDomainError,match='256'):
        w.solve_ivp(p,(0,1),[1]*16,digits=30,method='Radau')


@pytest.mark.parametrize('stages',[3,9,17,41])
def test_generated_tableau_moments(stages):
    c=context(80+stages+12);nodes,A,basis=coefficients(c,stages);tol=c.mpf('1e-80')
    for k in range(2*stages-1):
        assert abs(sum(A[-1][i]*nodes[i]**k for i in range(stages))-c.one/(k+1))<tol
    assert max(abs(sum(row)-x) for row,x in zip(A,nodes))<tol


def engine(c):
    from types import SimpleNamespace
    result=SimpleNamespace(jacobian_evaluations=0,linear_factorizations=0)
    return Radau(c,5,lambda t,y:[-1000*y[0]**2],lambda t,y:(True,[-2000*y[0]],'analytic'),result,c.mpf('1e-14'),c.mpf('1e-16'))


def test_real_newton_retries_and_refreshed_jacobian():
    c=context(50);solver=engine(c)
    h,_,_,dense=solver.advance(c.zero,[c.one],c.one)
    assert solver.info['newton_failures']>0 and solver.info['jacobian_refreshes']>0
    assert solver.info['rejected_steps']>0 and 0<h<1
    assert abs(dense(h)[0]-1/(1+1000*h))<c.mpf('1e-14')


def test_factor_keys_and_corruption_residual_guard():
    from wolfsymb.numerics.ode_radau import _NewtonFailure
    c=context(50);s=engine(c);h=c.mpf(1)/10
    first=s.factor(h,True,c.mpf(-1));assert s.factor(h,True,c.mpf(-1)) is first
    assert s.factor(h/2,True,c.mpf(-1)) is not first
    assert s.factor(h,True,c.mpf(-2)) is not first
    c.dps+=5
    assert s.factor(h,True,c.mpf(-1)) is not first
    c.dps-=5
    first[1][0,0]+=1
    with pytest.raises(_NewtonFailure,match='residual'):s.linear(first,c.ones(5,1))
    assert len(s.factors)<=4


def test_stage_dependent_newton_matrix_and_frozen_policy():
    c=context(60);s=engine(c);h=c.mpf(1)/10
    j=[-c.mpf(i+1) for i in range(s.s)]
    d=s.factor(h,True,j,True)
    assert all(d[0][i,k]==(i==k)-h*s.A[i][k]*j[k] for i in range(s.s) for k in range(s.s))
    blocks=[[[x,c.one],[c.zero,2*x]] for x in j]
    f=s.factor(h,False,blocks,True)
    for i in range(s.s):
        for k in range(2):
            for z in range(s.s):
                for l in range(2):
                    assert f[0][2*i+k,2*z+l]==(i==z and k==l)-h*s.A[i][z]*blocks[z][k][l]
    s.advance(c.zero,[c.one],c.mpf(1)/10000)
    assert s.frozen is not None
    s.clear_factors()
    assert s.frozen is None and s.jac_age==0 and not s.factors


def test_full_newton_converges_for_high_precision_nonlinear_step():
    c=context(85);s=engine(c);s.rtol=s.atol=c.mpf('1e-50')
    y,dense=s.step(c.zero,[c.one],c.mpf(1)/10000)
    assert s.info['full_newton_iterations']>0
    # This tests Newton's collocation residual, not high-order truncation error.
    assert c.mpf(s.info['max_stage_residual_ratio'])<=c.mpf(1)/100
    assert all(c.isfinite(v) for v in y)


def test_converted_explicit_mp_radau_option_and_dense_component():
    from wolfsymb.convert import convert_text
    from wolfsymb.script import run_text
    source='s=NDSolveValue[{y\'[t]==-y[t]-y[t]^2,y[0]==1},y,{t,0,1/10},WorkingPrecision->30,AccuracyGoal->20,PrecisionGoal->20,Method->"Radau"]; a=s[1/20];'
    out=run_text(convert_text(source))
    c=context(50);x=c.mpf(1)/20;truth=c.exp(-x)/(2-c.exp(-x))
    a=out.env['a']
    assert abs(a.to_mpmath(c)-truth)<c.mpf('1e-20')
