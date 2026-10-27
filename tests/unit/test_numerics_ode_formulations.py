"""R1: original-equation residuals, interior branches and output selections."""
from fractions import Fraction as F
import math
import pytest
import mpmath as mp
import wolfsymb as w
from wolfsymb.errors import UnsupportedDomainError, NumericalPrecisionError

t=w.symbol('t');f=w.function('f',1);g=w.function('g',1);v=w.function('potential',1)
df=w.diff(f(t),t);dg=w.diff(g(t),t)

@pytest.mark.parametrize('digits',[15,30,50])
def test_interior_oscillator_outputs_and_separate_reference_runs(digits):
    eq=[(w.diff(f(t),t,2),-f(t)),(f(0),1),(w.substitute(df,{t:0}),0)]
    s=w.ndsolve(eq,[f(t),df],(t,-1,1),digits=digits)
    left=w.ndsolve(eq,f(t),(t,-1,0),digits=digits)
    right=w.ndsolve(eq,f(t),(t,0,1),digits=digits)
    c=mp.mp.clone();c.dps=digits+20;tol=c.mpf(10)**(-max(9,digits-5))
    assert s.complete and s.steps==left.steps+right.steps
    assert s.initial_time==0 and set(s.branches)=={'left','right'}
    for x,ref in [(F(-3,4),left),(0,right),(F(2,3),right)]:
        xx=c.mpf(x.numerator)/x.denominator if isinstance(x,F) else c.mpf(x)
        assert abs(s.outputs[0](x).to_mpmath(c)-c.cos(xx))<tol
        assert abs(s.outputs[1](x).to_mpmath(c)+c.sin(xx))<tol
        assert abs(s(x).values[0].to_mpmath(c)-ref(x).values[0].to_mpmath(c))<tol
    with pytest.raises(ValueError):s.restart(2)
    assert s.restart(2,branch='right').complete

@pytest.mark.parametrize('digits',[15,50])
def test_branch_events_direction_actual_domains_and_breakpoints(digits):
    s=w.ndsolve([(df,1),(f(0),0)],f(t),(t,-2,2),digits=digits,
        breakpoints=[-1,0,1],events=[w.ODEEvent(f(t)+F(1,2),True,-1,'left'),w.ODEEvent(f(t)-1,True,1,'right')])
    assert s.complete and s.reason=='terminal_event'
    assert [e.name for e in s.events]==['left','right']
    assert abs(float(s.domain[0])+0.5)<1e-12 and abs(float(s.domain[1])-1)<1e-12
    for x in [-1,2]:
        with pytest.raises(UnsupportedDomainError):s.outputs[0](x)
    assert s.branches['left'].events[0].name=='left'
    assert s.branches['right'].events[0].name=='right'
    assert abs(float(s.outputs[0].as_numeric_function()(F(-1,4)))+.25)<1e-12


def test_partial_branch_retained_and_initial_event_recorded_per_branch():
    s=w.ndsolve([(df,-f(t)),(f(0),1)],f(t),(t,-2,2),method='DOP853',max_steps=1)
    assert not s.complete and s.steps==2 and all(not b.complete for b in s.branches.values())
    with pytest.raises(UnsupportedDomainError):s(2)
    initial=w.ndsolve([(df,1),(f(0),0)],f(t),(t,-1,1),events=[w.ODEEvent(f(t),True)])
    assert initial.complete and initial.steps==0 and len(initial.events)==2
    assert all(float(x)==0 for x in initial.domain)

@pytest.mark.parametrize('digits',[15,30,50])
def test_state_dependent_mass_original_residuals_and_observables(digits):
    # M=[[1,f],[g,1]], exact f=exp(t), g=2exp(-t): det M=-1.
    eq=[(df+f(t)*dg,f(t)-f(t)*g(t)),(g(t)*df+dg,f(t)*g(t)-g(t)),
        (f(0),1),(g(0),2),(v(t),f(t)**2+g(t))]
    s=w.ndsolve(eq,[f(t),g(t),df,v(t)],(t,F(-1,4),F(1,4)),digits=digits)
    assert s.complete
    c=mp.mp.clone();c.dps=digits+20;tol=c.mpf(10)**(-max(7,digits-6))
    for x in [F(-1,5),0,F(1,5)]:
        xx=c.mpf(x.numerator)/x.denominator if isinstance(x,F) else c.mpf(x)
        a,b=[z.to_mpmath(c) for z in s(x).values];da,db=[z.to_mpmath(c) for z in s.derivative(x).values]
        assert max(abs(a-c.exp(xx)),abs(b-2*c.exp(-xx)))<tol
        assert abs(da+a*db-a+a*b)<tol and abs(b*da+db-a*b+b)<tol
        assert abs(s.outputs[2](x).to_mpmath(c)-da)<tol
        assert abs(s.outputs[3](x).to_mpmath(c)-a*a-b)<tol
        assert abs(s.outputs[3].derivative(x).to_mpmath(c)-(2*a*da+db))<tol


def test_mass_singular_ill_conditioned_nonlinear_and_algebraic_cycles():
    for eq,match in [([(df+dg,1),(df+dg,2)],'singular'),
                     ([(df+dg,1),(df+(1+w.rational(1,10**14))*dg,2)],'conditioned')]:
        with pytest.raises(NumericalPrecisionError,match=match):
            w.ndsolve([*eq,(f(0),0),(g(0),0)],[f(t),g(t)],(t,0,1))
    with pytest.raises(UnsupportedDomainError,match='linearly'):
        w.ndsolve([(df*dg,1),(df+dg,2),(f(0),0),(g(0),0)],[f(t),g(t)],(t,0,1))
    with pytest.raises(UnsupportedDomainError,match='cyclic'):
        w.ndsolve([(df,-f(t)),(g(t),v(t)+1),(v(t),g(t)),(f(0),1)],[f(t),g(t),v(t)],(t,0,1))
    with pytest.raises(NumericalPrecisionError,match='singular'):
        w.ndsolve([(f(t)*df,f(t)),(f(0),0)],f(t),(t,0,1))


def test_approximate_parameter_precision_and_initial_point_validation():
    a=w.symbol('a')
    with pytest.raises(UnsupportedDomainError):
        w.ndsolve([(a*df,-f(t)),(f(0),1)],f(t),(t,-1,1),parameters={a:2.0},digits=50)
    s=w.ndsolve([(a*df,-f(t)),(f(0),1)],f(t),(t,-1,1),parameters={a:2.0})
    assert abs(float(s(1).values[0])-math.exp(-.5))<1e-10
    for interval,point in [((t,0,1),2),((t,1,0),0),((t,0,0),0)]:
        with pytest.raises(ValueError):w.ndsolve([(df,1),(f(point),0)],f(t),interval)
    with pytest.raises(ValueError):w.ndsolve([(df,1),(f(0),0)],f(t),(t,-1,1),breakpoints=[0,0])


def test_conversion_derivative_alias_and_algebraic_observable():
    from wolfsymb.convert import convert_text
    from wolfsymb.script import run_text
    code="s=NDSolveValue[{f''[t]==-f[t],f[0]==1,f'[0]==0,v[t]==f[t]^2},{f[t],f'[t],v[t]},{t,-1,1}]; sf=s[[1]]; sd=s[[2]]; sv=s[[3]]; a=sf[-1/2]; b=sd[1/2]; c=sv[1/2];"
    out=run_text(convert_text(code))
    assert abs(float(out.env['a'])-math.cos(.5))<1e-10
    assert abs(float(out.env['b'])+math.sin(.5))<1e-10
    assert abs(float(out.env['c'])-math.cos(.5)**2)<1e-10
    code="s=NDSolve[{f''[t]==-f[t],f[0]==1,f'[0]==0},{f[t],f'[t]},{t,-1,1}]; a=f'[t]/.First[s]/.t->1/2; b=f[t]/.First[s]/.t->1/2;"
    out=run_text(convert_text(code))
    assert abs(float(out.env['a'])+math.sin(.5))<1e-10
    assert abs(float(out.env['b'])-math.cos(.5))<1e-10

@pytest.mark.parametrize('digits',[15,30,50])
def test_short_cosmology_original_equations_and_precision_refinement(digits):
    import importlib.util
    from pathlib import Path
    spec=importlib.util.spec_from_file_location('r1fixture',Path(__file__).parents[1]/'benchmarks/physics_round2_r1.py')
    fixture=importlib.util.module_from_spec(spec);spec.loader.exec_module(fixture)
    eq,outputs,interval,_=fixture.cosmology()
    s=w.ndsolve(eq,outputs,interval,digits=digits)
    ref=w.ndsolve(eq,outputs,interval,digits=70)
    assert s.complete and ref.complete
    c=mp.mp.clone();c.dps=90;tol=c.mpf(10)**(-max(8,digits-6))
    r=c.mpf(1)/10000;m=c.mpf(3149)/10000;de=c.mpf(6850)/10000;eos=-c.mpf(76365999931)/100000000000
    l=c.sqrt(2);alpha=c.sqrt(c.mpf(2)/3);potential=3*de*(1-eos)/2
    for x in [F(-1,4),F(-1,7),0,F(1,7),F(1,4)]:
        h,p,q=[v.to_mpmath(c) for v in s(x).values];dh,dp,dq=[v.to_mpmath(c) for v in s.derivative(x).values]
        xx=c.mpf(x.numerator)/x.denominator if isinstance(x,F) else c.mpf(x)
        e1=h*h*dq+h*dh*q+3*h*h*q-l*potential*c.exp(-l*p)+3*m*c.exp(-3*xx)/8*alpha*c.exp(-alpha*p)
        e2=2*h*dh+4*r*c.exp(-4*xx)+3*m*c.exp(-3*xx)*(1+(1-c.exp(-alpha*p))/8)+h*h*q*q
        assert max(abs(e1),abs(e2),abs(dp-q))<tol
        assert max(abs(a.to_mpmath(c)-b.to_mpmath(c)) for a,b in zip(s(x).values,ref(x).values))<tol


def test_singular_boundary_returns_partial_and_preserves_valid_domain():
    s=w.ndsolve([((1-t)*df,1-t),(f(0),0)],f(t),(t,0,1),max_step=F(1,10))
    assert not s.complete and s.reason.startswith('mass_matrix_failure:') and s.steps>0
    assert float(s.domain[1])<1
    with pytest.raises(UnsupportedDomainError):s(1)
    assert abs(float(s.outputs[0](s.domain[1]))-float(s.domain[1]))<1e-10


def test_third_order_alias_chain_and_algebraic_dependency():
    d2=w.diff(f(t),t,2)
    eq=[(w.diff(f(t),t,3),0),(f(0),1),(w.substitute(df,{t:0}),2),(w.substitute(d2,{t:0}),6),
        (v(t),g(t)**2),(g(t),f(t)+1)]
    s=w.ndsolve(eq,[f(t),df,d2,g(t),v(t)],(t,-1,1))
    assert [round(float(out(1)),8) for out in s.outputs]==[6,8,6,7,49]
    assert abs(float(s.outputs[4].derivative(1))-112)<1e-10
    with pytest.raises(UnsupportedDomainError):s.outputs[4](2)


def test_taylor_prefix_extension_against_analytic_series_and_independent_states():
    from wolfsymb.numerics.ode_taylor import TaylorProgram
    from wolfsymb.numerics.values import context
    u,z=w.symbols('u z');c=context(70)
    program=TaylorProgram(w.ODESystem([u,w.sin(t)],[u,z],t),c)
    iterator=program.coefficient_orders(c.zero,[c.one,c.zero],[20,40])
    first=next(iterator);frozen=[row[:] for row in first];second=next(iterator)
    assert first==frozen and [row[:21] for row in second]==first
    for k in range(41):
        assert abs(second[0][k]-1/c.factorial(k))<c.mpf('1e-68')
        exact=0 if k==0 or k%2 else (-1)**(k//2+1)/c.factorial(k)
        assert abs(second[1][k]-exact)<c.mpf('1e-68')
    other=program.coefficients(c.zero,[2*c.one,c.zero],40)
    assert other[0]==[2*x for x in second[0]] and second[0][0]==1


def test_transcendental_mass_fallback_and_complex_coupling():
    coefficient=2+w.sin(t)
    s=w.ndsolve([(coefficient*df,coefficient),(f(0),0)],f(t),(t,0,F(1,10)),digits=30)
    assert s.complete and abs(float(s(F(1,10)).values[0])-.1)<1e-15
    s=w.ndsolve([(df+w.I*dg,-f(t)-w.I*g(t)),(2*df+dg,-2*f(t)-g(t)),(f(0),1),(g(0),w.I)],
        [f(t),g(t)],(t,F(-1,4),F(1,4)),digits=30)
    assert s.complete and abs(complex(s(F(1,4)).values[1])-1j*math.exp(-.25))<1e-14


def test_abort_formulation_does_not_poison_prior_solution_and_output_display():
    s=w.ndsolve([(df,-f(t)),(f(0),1)],f(t),(t,-1,1))
    with pytest.raises(w.errors.OperationAborted):
        with w.abort_scope(w.AbortController()) as controller:
            controller.abort();w.ndsolve([(df,-f(t)),(f(0),1)],f(t),(t,-1,1))
    assert abs(float(s(1).values[0])-math.exp(-1))<1e-12
    from wolfsymb.mathematica_bridge import Session
    result=Session().eval("NDSolveValue[{f'[t]==-f[t],f[0]==1,v[t]==f[t]^2},v,{t,-1,1}]")
    # v alone cannot declare the absent differential unknown f; require both.
    assert not result['ok']
    result=Session().eval("NDSolveValue[{f'[t]==-f[t],f[0]==1,v[t]==f[t]^2},{f,v},{t,-1,1}]")
    assert result['ok'] and 'ODEOutputData[' in result['output']


@pytest.mark.parametrize('digits',[15,30])
def test_parameterized_event_preserves_bindings(digits):
    a=w.symbol('rate')
    s=w.ndsolve([(df,a),(f(0),0)],f(t),(t,-1,1),parameters={a:2},digits=digits,
        events=[w.ODEEvent(f(t)-a/4,True,1)])
    assert s.complete and s.branches['right'].reason=='terminal_event'
    assert abs(float(s.domain[1])-.25)<1e-12
    assert s.branches['left'].reason=='end_of_interval'
