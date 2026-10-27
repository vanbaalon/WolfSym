"""Independent numerical checks of D1 research code; no public backend change."""
import importlib.util
from pathlib import Path
import sys
import pytest

PATH=Path(__file__).parents[1]/'benchmarks'/'physics_r3b_methods.py'
spec=importlib.util.spec_from_file_location('physics_r3b_methods',PATH)
m=importlib.util.module_from_spec(spec);sys.modules[spec.name]=m;spec.loader.exec_module(m)

@pytest.mark.parametrize('method',['sdirk3','esdirk4','radau3','radau5','radau9'])
@pytest.mark.parametrize('digits',[30,80])
def test_genuine_mp_tableaux_and_stiff_accuracy(method,digits):
    c=m.context(digits);A,b,nodes,_=m.tableau(c,method);s=len(nodes);eps=c.mpf(10)**(-digits)
    assert c.norm(A*c.ones(s,1)-c.matrix(nodes),'inf')<eps
    assert c.norm(A[s-1,:].T-b,'inf')<eps
    assert abs(sum(b)-1)<eps
    assert abs(sum(b[i]*nodes[i] for i in range(s))-c.mpf(1)/2)<eps
    assert abs(sum(b[i]*nodes[i]**2 for i in range(s))-c.mpf(1)/3)<eps
    assert abs((b.T*A*c.matrix(nodes))[0]-c.mpf(1)/6)<eps
    # Quadrature exactness through degree 2s-2 for right Radau nodes.
    if method.startswith('radau'):
        for k in range(2*s-1):
            assert abs(sum(b[i]*nodes[i]**k for i in range(s))-c.mpf(1)/(k+1))<eps
    if method == 'esdirk4':
        assert abs(sum(b[i]*nodes[i]**3 for i in range(s))-c.mpf(1)/4)<eps
        assert abs((b.T*A*c.matrix([x*x for x in nodes]))[0]-c.mpf(1)/12)<eps
        assert abs((b.T*A*A*c.matrix(nodes))[0]-c.mpf(1)/24)<eps
        assert abs(sum(b[i]*nodes[i]*(A*c.matrix(nodes))[i] for i in range(s))-c.mpf(1)/8)<eps
    z=-c.mpf(10)**20
    stability=1+z*(b.T*c.lu_solve(c.eye(s)-z*A,c.ones(s,1)))[0]
    assert abs(stability)<c.mpf('1e-17')


def solve(method,steps,name='slow',diagonal=True):
    c=m.context(40);f,j,exact,y,end,d=m.analytic_fixture(c,name,2,100)
    if not diagonal and d:
        old=j;j=lambda t,y:c.diag(old(t,y)).tolist()
    p=m.Prototype(c,method,f,j,diagonal=diagonal and d)
    error=c.zero;h=end/steps
    for k in range(steps):
        y,dense=p.step(k*h,y,h)
        for q in [c.mpf(1)/3,c.mpf(2)/3]:
            error=max(error,c.norm(dense(q)-exact((k+q)*h),'inf'))
    return c.norm(y-exact(end),'inf'),error,p,y

@pytest.mark.parametrize('method',['sdirk3','esdirk4','radau3','radau5'])
def test_step_and_dense_convergence(method):
    e1,d1,_,_=solve(method,4);e2,d2,p,_=solve(method,8)
    # Stiff order reduction is measured, not mistaken for classical order.
    assert e2<e1/2 and d2<d1/2
    assert p.work.max_stage_residual<p.tol
    assert p.work.max_linear_residual<p.tol
    assert p.work.factor_reuses>0

@pytest.mark.parametrize('method',['sdirk3','esdirk4','radau3'])
def test_diagonal_and_coupled_solve_agree(method):
    _,_,a,ya=solve(method,4)
    _,_,b,yb=solve(method,4,diagonal=False)
    assert a.c.norm(ya-a.c.matrix(list(yb)),'inf')<a.c.mpf('1e-38')
    _,_,d,yd=solve(method,4,name='coupled',diagonal=False)
    assert abs(yd[0]-ya[0]-ya[1])<a.c.mpf('1e-37')
    assert abs(yd[1]-ya[0]+ya[1])<a.c.mpf('1e-37')


def test_bounded_failure_and_budget():
    c=m.context(30);f,j,_,y,h,d=m.analytic_fixture(c,'transient',2,100)
    p=m.Prototype(c,'radau3',f,j,diagonal=d,max_newton=1)
    with pytest.raises(m.StudyFailure,match='iteration limit'):p.step(0,y,h)
    assert p.work.newton_failures==1 and p.work.steps==0
    p=m.Prototype(c,'radau3',f,j,diagonal=d,seconds=-1)
    with pytest.raises(m.StudyFailure,match='budget'):p.step(0,y,h)


def test_backward_dense_and_pivoting():
    c=m.context(40)
    p=m.Prototype(c,'radau5',lambda t,y:[y[1],-y[0]],lambda t,y:[[0,1],[-1,0]])
    y,dense=p.step(0,[0,1],-c.mpf(1)/10)
    for q in [c.zero,c.mpf(1)/3,c.one]:
        t=-q/10
        assert c.norm(dense(q)-c.matrix([c.sin(t),c.cos(t)]),'inf')<c.mpf('1e-10')
    M=c.matrix([[0,1],[1,2]]);r=c.matrix([1,3])
    assert c.norm(p.linear(p.factors([M])[0],r,False)-c.matrix([1,1]),'inf')<p.tol

@pytest.mark.parametrize('name',['slow','gamma','transient','coupled'])
def test_fixture_oracle_and_jacobian_independently(name):
    c=m.context(40);f,j,exact,y,end,diagonal=m.analytic_fixture(c,name,2,100)
    t=end/7;z=exact(t)
    deriv=c.matrix([c.diff(lambda x:exact(x)[i],t) for i in range(2)])
    assert c.norm(deriv-c.matrix(f(t,list(z))),'inf')<c.mpf('1e-40')
    z += c.matrix([c.mpf(1)/100,c.mpf(2)/100])
    analytic=c.diag(j(t,list(z))) if diagonal else c.matrix(j(t,list(z)))
    for k in range(2):
        numeric=c.matrix([c.diff(lambda x:f(t,[x,z[1]] if k==0 else [z[0],x])[i],z[k]) for i in range(2)])
        assert c.norm(numeric-analytic[:,k],'inf')<c.mpf('1e-40')


def test_reject_corrupted_linear_solution():
    c=m.context(30)
    p=m.Prototype(c,'sdirk3',lambda t,y:y,lambda t,y:[[1]])
    factor=p.factors([c.matrix([[2]])])[0]
    factor[1][0,0]=3  # A corrupt/stale LU must never silently produce a step.
    with pytest.raises(m.StudyFailure,match='linear residual'):
        p.linear(factor,c.matrix([1]),True)

@pytest.mark.parametrize('method',['sdirk3','esdirk4','radau3','radau9'])
def test_vector_dense_derivative_matches_independent_differentiation(method):
    c=m.context(50);f,j,exact,y,end,d=m.analytic_fixture(c,'slow',2,100)
    p=m.Prototype(c,method,f,j,diagonal=d)
    h=c.mpf(1)/16;_,dense=p.step(0,y,h);q=c.mpf(2)/7
    numeric=c.matrix([c.diff(lambda x:dense(x)[i],q)/h for i in range(2)])
    assert c.norm(dense.derivative(q)-numeric,'inf')<c.mpf('1e-48')
