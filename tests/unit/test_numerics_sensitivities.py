from fractions import Fraction as F
import pytest
import wolfsymb as w
from wolfsymb.errors import UnsupportedDomainError,NumericalPrecisionError
from wolfsymb.numerics.values import context

t,u,v,p=w.symbols('sensTime sensU sensV sensP')

def values(a,c):return [x.to_mpmath(c) for x in a.values]

@pytest.mark.parametrize('digits',[15,30,50])
@pytest.mark.parametrize('count',[1,4,20])
def test_parameters_and_initial_state_against_exact_and_refined_perturbations(digits,count):
    ps=w.symbols(' '.join('sensParam'+str(i) for i in range(count)))
    system=w.ODESystem([sum(ps)*u],[u],t,parameters={x:F(1,count) for x in ps})
    s=w.solve_sensitivities(system,(0,1),[1],parameters=ps,initial_state=True,digits=digits)
    assert s.complete and len(s.sensitivity_columns)==count+1 and s(1).shape==(1,)
    c=context(80);tol=c.mpf(10)**(-max(10,digits-4))
    for x in [F(1,7),F(2,3),1]:
        xx=c.mpf(x.numerator)/x.denominator;vs=values(s.sensitivities(x),c)
        assert max(abs(z-xx*c.exp(xx)) for z in vs[:-1])<tol
        assert abs(vs[-1]-c.exp(xx))<tol
    # Independent refined solves; no differentiated solver or approximate input padding.
    h=F(1,10**25)
    for i in [0,count-1]:
        outputs=[]
        for sign in [-1,1]:
            bindings={x:F(1,count)+(sign*h if j==i else 0) for j,x in enumerate(ps)}
            q=w.solve_ivp(w.ODESystem([sum(ps)*u],[u],t,parameters=bindings),(0,1),[1],digits=70)
            outputs.append(values(q(1),c)[0])
        fd=(outputs[1]-outputs[0])/(2*c.mpf(h.numerator)/h.denominator)
        assert abs(fd-values(s.sensitivities(1),c)[i])<max(tol,c.mpf('1e-42'))
    assert not s.certified and s.accuracy_digits is None

@pytest.mark.parametrize('method',['Taylor','Radau'])
def test_nonlinear_sensitivity_dense_derivative_and_seeds(method):
    s=w.solve_sensitivities(w.ODESystem([p*u*u],[u],t,parameters={p:2}),(0,F(1,10)),[1],parameters=[p],initial_state=True,initial_jacobian=[[3]],digits=30,method=method,rtol='1e-20',atol='1e-22')
    assert s.complete;c=s._c;x=c.mpf(1)/10
    S=values(s.sensitivities(F(1,10)),c)
    assert abs(S[0]-(x+3)/(1-2*x)**2)<c.mpf('1e-18')
    assert abs(S[1]-1/(1-2*x)**2)<c.mpf('1e-18')
    D=values(s.sensitivities(F(1,10),order=1),c)
    y=1/(1-2*x)
    assert abs(D[0]-(4*y*S[0]+y*y))<c.mpf('1e-16')
    assert abs(float(s.component(0)(F(1,10)))-1.25)<1e-12
    with pytest.raises(UnsupportedDomainError):s.restart(1)


def test_backward_initial_transition_coupled_oscillator():
    s=w.solve_sensitivities(w.ODESystem([v,-p*p*u],[u,v],t,parameters={p:2}),(0,-1),[1,0],parameters=[p],initial_state=True,digits=30)
    c=s._c;x=-c.one;rows=values(s.sensitivities(-1),c)
    ref=[-x*c.sin(2*x),c.cos(2*x),c.sin(2*x)/2,-c.sin(2*x)-2*x*c.cos(2*x),-2*c.sin(2*x),c.cos(2*x)]
    assert max(abs(a-b) for a,b in zip(rows,ref))<c.mpf('1e-26')
    assert s.derivative(-1).shape==(2,)


def test_callbacks_partial_domain_shapes_and_rejections():
    system=w.ODESystem(lambda t,y,ctx:[2*y[0]],dimension=1,precision='arbitrary',jacobian=lambda t,y,ctx:[[2]])
    s=w.solve_sensitivities(system,(0,1),[1],parameters=['rate'],parameter_jacobian=lambda t,y,ctx:[[y[0]]],initial_state=True,max_steps=1,method='DOP853')
    assert not s.complete and s.reason=='step_limit'
    with pytest.raises(UnsupportedDomainError):s.sensitivities(1)
    with pytest.raises(UnsupportedDomainError):w.solve_sensitivities(system,(0,1),[1],parameters=['rate'])
    with pytest.raises(UnsupportedDomainError):w.solve_sensitivities(system,(0,1),[1],initial_state=True,events=[w.ODEEvent(lambda t,y:1)])
    with pytest.raises(UnsupportedDomainError):w.solve_sensitivities(system,(0,1),[1],initial_state=True,breakpoints=[F(1,2)])
    with pytest.raises(ValueError):w.solve_sensitivities(system,(0,1),[1],parameters=['a'],parameter_jacobian=lambda t,y,ctx:[[1,2]])
    with pytest.raises(UnsupportedDomainError):w.solve_sensitivities(system,(0,1),[1j],initial_state=True)
    with pytest.raises(UnsupportedDomainError):w.solve_sensitivities(system,(0,1),[1],parameters=list(range(65)),parameter_jacobian=lambda t,y,ctx:[[0]*65])
    with pytest.raises(UnsupportedDomainError):w.solve_sensitivities(w.ODESystem(lambda t,y:[y[0]],dimension=1),(0,1),[1],initial_state=True)

@pytest.mark.parametrize('multiple',[False,True])
@pytest.mark.parametrize('digits',[15,30])
def test_sensitivity_shooting_matches_finite_difference_and_analytic(multiple,digits):
    factory=lambda p,ctx:w.ODESystem(lambda t,y,ctx:[p[0]*y[0]],dimension=1,precision='arbitrary',jacobian=lambda t,y,ctx:[[p[0]]])
    args=(factory,lambda p,ctx:[1],lambda a,b,p,ctx:[b[0]-2],(0,1),[1])
    options=dict(digits=digits,residual_tolerance=F(1,10**14),ode_options={'method':'Radau','radau_stages':7,'rtol':F(1,10**17),'atol':F(1,10**19)} if digits>15 else {},nodes=[F(1,2)] if multiple else None,state_guesses=[[F(3,2)]] if multiple else None)
    r=w.shooting_solve(*args,**options,sensitivity_rhs=lambda t,y,p,ctx:[[y[0]]],initial_jacobian=lambda p,ctx:[[0]],boundary_jacobian=lambda a,b,p,ctx:([[0]],[[1]],[[0]]))
    q=w.shooting_solve(*args,**options)
    assert r.converged and q.converged
    c=context(70);tol=c.mpf('1e-12')
    assert abs(r.parameters.values[0].to_mpmath(c)-c.log(2))<tol
    assert abs(r.parameters.values[0].to_mpmath(c)-q.parameters.values[0].to_mpmath(c))<tol
    assert r.jacobian_method=='forward sensitivities' and r.root_result.derivative_method=='supplied'
    assert r.flow_integrations<q.flow_integrations


def test_shooting_initial_and_boundary_parameter_chain_rules():
    factory=lambda p,ctx:w.ODESystem(lambda t,y,ctx:[ctx.zero],dimension=1,precision='arbitrary',jacobian=lambda t,y,ctx:[[0]])
    r=w.shooting_solve(factory,lambda p,ctx:[p[0]**2],lambda a,b,p,ctx:[a[0]+2*b[0]+p[0]-4],(0,1),[F(4,5)],
       nodes=[F(1,2)],state_guesses=[[1]],sensitivity_rhs=lambda t,y,p,ctx:[[0]],initial_jacobian=lambda p,ctx:[[2*p[0]]],boundary_jacobian=lambda a,b,p,ctx:([[1]],[[2]],[[1]]))
    assert r.converged and abs(float(r.parameters.values[0])-1)<1e-8

@pytest.mark.parametrize('digits',[15,30,50])
def test_inverse_branch_derivative_cache_and_composition(digits):
    f=w.inverse_branch(u+u**3,(0,2),monotonic='increasing',digits=digits)
    c=context(80);z=F(5,8);x=f(z)
    assert abs(x.to_mpmath(c)-c.mpf(1)/2)<c.mpf(10)**(-max(10,digits-4))
    assert abs(f.derivative(z).to_mpmath(c)-c.mpf(4)/7)<c.mpf(10)**(-max(10,digits-4))
    assert f.root_solves==1 and f.cache_hits==1
    assert float(f.as_numeric_function()(z,digits=digits))==float(x)
    with pytest.raises(UnsupportedDomainError):f(11)
    for z in [1,2,3,4,5,6]:f(z)
    assert len(f._cache)==4
    g=w.inverse_branch(-u-u**3,(0,2),monotonic='decreasing',digits=digits)
    assert abs(float(g.derivative(-2))+.25)<1e-10


def test_inverse_branch_singular_ambiguous_precision_and_budget():
    with pytest.raises(UnsupportedDomainError):w.inverse_branch(u*u,(-1,1),monotonic='increasing')
    with pytest.raises(UnsupportedDomainError):w.inverse_branch(u**3,(0,1),monotonic='increasing')
    with pytest.raises(UnsupportedDomainError):w.inverse_branch(u,(0.0,1.0),monotonic='increasing',digits=30)
    with pytest.raises(UnsupportedDomainError):w.inverse_branch(lambda x:x,(0,1),monotonic='increasing')
    f=w.inverse_branch(u+u**3,(0,2),monotonic='increasing',max_evaluations=1)
    with pytest.raises(NumericalPrecisionError):f(1)


def test_nonsmooth_complex_and_finite_precision_parameter_guards():
    for rhs in [w.abs(u),w.I*t]:
        with pytest.raises(UnsupportedDomainError):w.solve_sensitivities(w.ODESystem([rhs],[u],t),(0,1),[1],initial_state=True)
    with pytest.raises(UnsupportedDomainError):w.solve_sensitivities(w.ODESystem([p*u],[u],t,parameters={p:2.0}),(0,1),[1],parameters=[p],digits=30)


def test_sensitivity_shooting_reports_unstable_flow():
    factory=lambda p,ctx:w.ODESystem(lambda t,y,ctx:[10*y[0]],dimension=1,precision='arbitrary',jacobian=lambda t,y,ctx:[[10]])
    r=w.shooting_solve(factory,lambda p,ctx:[p[0]],lambda a,b,p,ctx:[b[0]-1],(0,1),[F(1,20000)],max_amplification=1000,
       sensitivity_rhs=lambda t,y,p,ctx:[[0]],initial_jacobian=lambda p,ctx:[[1]],boundary_jacobian=lambda a,b,p,ctx:([[0]],[[1]],[[0]]))
    assert not r.converged and r.reason.startswith('ill_conditioned_flow') and float(r.flow_amplification)>20000


def test_inverse_branch_quadrature_and_callback_precision():
    branch=w.inverse_branch(u+u**3,(0,2),monotonic='increasing')
    result=w.nintegrate(branch.as_numeric_function(),(u,0,2))
    assert abs(float(result.value)-1.25)<1e-8
    import numpy as np
    system=w.ODESystem(lambda t,y,ctx:[y[0]],dimension=1,precision='arbitrary',jacobian=lambda t,y,ctx:[[np.float32(1)]])
    with pytest.raises(UnsupportedDomainError):w.solve_sensitivities(system,(0,1),[1],initial_state=True)


def test_normalized_dirichlet_mode_with_sensitivity_shooting():
    import importlib.util
    from pathlib import Path
    path=Path(__file__).parents[1]/'benchmarks'/'physics_d3_mode.py'
    spec=importlib.util.spec_from_file_location('d3_mode_fixture',path);mod=importlib.util.module_from_spec(spec);spec.loader.exec_module(mod)
    r=mod.solve();c=context(50)
    assert r.converged
    assert abs(r.parameters.values[0].to_mpmath(c)-c.pi**2)<c.mpf('1e-8')
    assert abs(r.parameters.values[1].to_mpmath(c)-c.pi*c.sqrt(2))<c.mpf('1e-8')
    assert abs(float(r(F(1,2)).values[0])-2**.5)<1e-8
