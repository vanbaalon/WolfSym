from fractions import Fraction as F
import pytest
import wolfsymb as w
from wolfsymb.errors import UnsupportedDomainError
from wolfsymb.algebraic import algebraic_compare
x,y,g,L=w.symbols('x y g L')


def test_poles_algebraic_endpoints_and_boolean_sign_chart():
    r=w.reduce_real(w.ge((x*x-2)/(x-1),0),x)
    assert len(r.intervals)==2
    assert algebraic_compare(r.intervals[0].lower,-w.sqrt(2))==0
    assert r.intervals[0].lower_closed and not r.intervals[0].upper_closed
    for p,truth in [(-2,False),(-1,True),(1,False),(F(3,2),True),(w.sqrt(2),True)]:assert r.contains(p)==truth
    r=w.reduce_real(w.or_(w.eq(x*x,2),w.and_(w.gt(x,3),w.le(x,4))),x)
    assert len(r.intervals)==3 and r.contains(-w.sqrt(2)) and not r.contains(3) and r.contains(4)
    r=w.reduce_real(w.not_(w.gt((x-1)**2,0)),x)
    assert len(r.intervals)==1 and r.contains(1) and not r.contains(0)
    r=w.reduce_real(w.ge(x*x,0),x,excluded=[w.ne(x,0)])
    assert len(r.intervals)==2 and not r.contains(0)


def test_repeated_roots_quintic_constant_sets_and_contracts():
    r=w.reduce_real(w.le((x-2)**2*(x**5-x+1),0),x)
    assert r.contains(-2) and r.contains(2) and not r.contains(0)
    assert len(r.intervals)==2
    assert w.reduce_real(True,x).contains(100) and not w.reduce_real(False,x).contains(0)
    assert w.reduce_real(w.lt(x,y),x,parameters={y:2}).contains(1)
    for cond in [w.lt(w.sin(x),0),w.lt(x,y),w.eq(x**65,1)]:
        with pytest.raises(UnsupportedDomainError):w.reduce_real(cond,x)


def test_real_witnesses_exact_and_discrete_exhaustion():
    r=w.find_instance(w.eq(x*x,2),x,count=3)
    assert r.exhaustive and r.status=='exhausted' and len(r.witnesses)==2
    r=w.find_instance(w.and_(w.gt(x,0),w.lt(x,1)),x,count=8)
    assert len({str(a[x]) for a in r.witnesses})==8 and not r.exhaustive
    assert all(w.reduce_real(w.and_(w.gt(x,0),w.lt(x,1)),x).contains(a[x]) for a in r.witnesses)


def test_bounded_integer_search_budgets_and_large_bounds():
    cond=w.eq(x*x+y*y,25)
    r=w.find_instance(cond,[x,y],domain='integers',bounds=[(-5,5),(-5,5)],count=30)
    assert r.exhaustive and len(r.witnesses)==12 and r.candidates_checked==121
    assert all(w.truth(cond,row) is True for row in r.witnesses)
    for opts,status in [({'max_candidates':2},'candidate_limit'),({'time_limit':0},'time_limit')]:
        r=w.find_instance(cond,[x,y],domain='integers',bounds=[(-100,100)]*2,count=30,**opts)
        assert r.status==status and not r.exhaustive
    r=w.find_instance(w.eq(x,1),x,domain='integers',bounds=[(-10**100,10**100)],max_candidates=1)
    assert r.status=='candidate_limit' and r.candidates_checked==1
    r=w.find_instance(w.eq(x*x,2),x,domain='integers',bounds=[(-3,3)])
    assert r.status=='exhausted' and not r.witnesses
    with pytest.raises(ValueError):w.find_instance(cond,[x,y],domain='integers')
    with pytest.raises(UnsupportedDomainError):w.find_instance(w.gt(1/x,0),x,domain='integers',bounds=[(1,3)])


@pytest.mark.parametrize('digits',[15,50])
def test_interior_boundary_and_saddle(digits):
    r=w.find_minimum((x-2)**2+(y-1)**2,[x,y],[0,0],digits=digits)
    assert r.converged and r.stability.classification=='strict_local_minimum'
    assert float(r.value)<1e-16 and float(r.stability.stationarity)<1e-8
    r=w.find_minimum((x+1)**2,x,1,bounds=[(0,3)],digits=digits)
    assert r.converged and abs(float(r.point[0]))<1e-12 and r.stability.constraint_violation in ('0','0.0')
    r=w.find_minimum(x*x-y*y,[x,y],[0,0],digits=digits)
    assert not r.converged and r.stability.classification=='saddle'
    r=w.classify_extremum(x**4,x,0,digits=digits)
    assert r.classification=='unresolved_zero_modes'


def test_lagrangian_curvature_and_weak_active_cone():
    # Full objective Hessian is indefinite, but feasible tangent is stable.
    r=w.classify_extremum(x*x-y*y,[x,y],[0,0],constraints=[w.eq(y,0)])
    assert r.classification=='strict_local_minimum'
    # Objective Hessian is zero; nonlinear constraint curvature creates stability.
    r=w.classify_extremum(y,[x,y],[0,0],constraints=[w.eq(y,x*x)])
    assert r.classification=='strict_local_minimum' and float(r.tangent_eigenvalues[0])==2
    # All-active nullspace is empty, but a negative feasible direction remains.
    r=w.classify_extremum(-x*x,x,0,bounds=[(0,2)])
    assert r.classification=='unresolved_critical_cone'
    r=w.classify_extremum(x*x+y*y,[x,y],[1,0],constraints=[w.eq(x+y,2)])
    assert r.classification=='infeasible' and float(r.constraint_violation)==1
    r=w.classify_extremum(x*x+y*y,[x,y],[0,0],constraints=[w.eq(x,0),w.eq(2*x,0)])
    assert r.classification=='unresolved_constraint_rank'


def test_nonlinear_minimum_scaling_and_stopping():
    r=w.find_minimum(x*x+y*y,[x,y],[1,1],constraints=[w.ge(x*y,1)],max_iterations=100)
    assert r.converged and abs(float(r.value)-2)<1e-10
    r=w.find_minimum((x-10**6)**2/10**12+(y-1)**2,[x,y],[0,0],variable_scale=[10**6,1])
    assert r.converged and abs(float(r.point[0])-10**6)<1e-5
    r=w.find_minimum((1-x)**2+100*(y-x*x)**2,[x,y],[-1,1],max_iterations=1)
    assert not r.converged and 'limit' in r.reason.lower()
    with pytest.raises(UnsupportedDomainError):w.find_minimum(x*x,x,1,constraints=[w.gt(x,0)])
    with pytest.raises(UnsupportedDomainError):w.find_minimum(x*x,x,1,constraints=[w.le(x,2)],digits=50)
    with pytest.raises(UnsupportedDomainError):w.find_minimum(x*x,x,1,bounds=[(0.,2)],digits=50)


def test_precision_refinement_and_cancellation():
    f=(x-(1+w.rational(1,10**30)))**2
    r=w.find_minimum(f,x,1,digits=70,tol='1e-55')
    ctx=r.point[0].to_mpmath().context
    assert abs(r.point[0].to_mpmath(ctx)-1-ctx.mpf('1e-30'))<ctx.mpf('1e-55')
    assert w.classify_extremum(x*x/10**30,x,0).classification=='unresolved_zero_modes'
    assert w.classify_extremum(x*x/10**30,x,0,digits=80).classification=='strict_local_minimum'


def test_multistart_explicit_reproducible_candidate_contract():
    opts=dict(bounds=[(-2,2)],starts=5,seed=123,max_iterations=100)
    a=w.multistart_minimum((x*x-1)**2,x,**opts)
    b=w.multistart_minimum((x*x-1)**2,x,**opts)
    assert a==b and a.best is not None and float(a.best.value)<1e-14
    assert not a.global_certified and a.status=='local_candidates'


def test_vacuum_slice_and_bounded_tadpole():
    # Two residual channels of 2403.07065 cell 56, with explicit fixed parameters.
    f=(3-6*g*L*L)**2+(w.rational(1,2)-g*L)**2
    admissible=w.reduce_real(w.and_(w.gt(g,0),w.le(g,1)),g)
    r=w.find_minimum(f,[g,L],[F(2,5),F(6,5)],bounds=[(F(1,10),1),(F(1,10),3)],tol='1e-8')
    assert r.converged and float(r.value)<1e-18
    assert abs(float(r.point[0])-.5)<1e-7 and abs(float(r.point[1])-1)<1e-7
    assert admissible.contains(F(1,2)) and float(r.stability.scaled_violation)<1e-9
    # Quantized F,H source pair from 2503.16599 cell 88 with pairing from cell 21.
    omega=(-1+w.I*w.sqrt(3))/2
    jab=3**10*(1-omega**2)**6*(1-omega)**3
    jba=3**10*(1-omega)**6*(1-omega**2)**3
    f1=-w.rational(1,1458)-w.I/(486*w.sqrt(3)); f2=-w.rational(1,1458)+w.I/(486*w.sqrt(3))
    tad=w.root_reduce((f1*jab+f2*jba)/729)
    assert tad==w.number(27)
    r=w.find_instance(w.eq(tad*x*y,27),[x,y],domain='integers',bounds=[(-3,3)]*2,count=20)
    assert r.exhaustive and len(r.witnesses)==2
    assert all(w.truth(w.eq(tad*x*y,27),row) is True for row in r.witnesses)
    assert not w.find_instance(w.eq(tad*x*y,12),[x,y],domain='integers',bounds=[(-3,3)]*2).witnesses


def test_mathematica_conversion_binding_poles_and_rejections():
    from wolfsymb.mathematica_bridge import Session
    s=Session()
    for code in ['Reduce[(x^2-2)/(x-1)>=0,x,Reals]', 'FindInstance[x^2==4 && -3<=x<=3,{x},Integers,3]', 'FindMinimum[{x^2+y^2,x+y==1},{x,0},{y,0}]','FindMinimum[(x-2)^2,{x,0},WorkingPrecision->50,AccuracyGoal->30]']:
        r=s.eval(code);assert r['ok'],r
    r=s.eval('Reduce[x/x==1,x,Reals]');assert r['ok'] and '0' in r['output'],r
    assert s.eval('x=17')['ok']
    r=s.eval('FindMinimum[(x-2)^2,{x,0}]');assert r['ok'] and '2' in r['output'],r
    for code in ['Reduce[x+y>0,{x,y},Reals]','Reduce[x>0,x,Integers]','FindInstance[x^2==2,x,Integers]', 'FindMinimum[{x^2,x>0},{x,1}]','FindMinimum[x^2,{x,1},Method->"Newton"]','NMinimize[x^2,x]', 'FindMinimum[x^4,{x,0}]', 'FindMinimum[0.1*x^2,{x,1},WorkingPrecision->50]']:
        assert not s.eval(code)['ok'],code


def test_nested_rational_domains_and_explicit_real_compatibility():
    r=w.reduce_real(w.gt(1/(1+1/x),0),x)
    assert not r.contains(0) and not r.contains(-1) and r.contains(-2) and r.contains(1)
    assert not r.contains(F(-1,2))
    with pytest.raises(ValueError):w.reduce_real(w.gt(x,0),x,parameters={x:1})
    from wolfsymb.mathematica_bridge import Session
    s=Session()
    for code in ['Reduce[x^2+1==0,x]','FindInstance[x^2+1==0,x]','FindMinimum[x^2,{x,1,0.,2},WorkingPrecision->50]']:
        assert not s.eval(code)['ok'],code
