"""Independent IVP, event, precision and shooting acceptance for physics Stage 7."""
from fractions import Fraction as F
import math
import pytest
import mpmath as mp
import wolfsymb as w
from wolfsymb.errors import UnsupportedDomainError

t,u,v=w.symbols('t u v')

def values(sol,x):return [complex(a) for a in sol(x).values]

@pytest.mark.parametrize('method',['DOP853','Radau','BDF'])
def test_machine_oscillator_dense_and_residual(method):
 s=w.solve_ivp(w.ODESystem([v,-u],[u,v],t),(0,4),[1,0],method=method)
 assert s.complete and s.steps>0
 for x in [F(1,10),F(7,10),F(17,10),4]:
  z=values(s,x);dz=[complex(a) for a in s.derivative(x).values]
  assert max(abs(z[0]-math.cos(float(x))),abs(z[1]+math.sin(float(x))))<2e-9
  assert max(abs(dz[0]-z[1]),abs(dz[1]+z[0]))<2e-7
 assert s.domain[1].real=='4'
 with pytest.raises(UnsupportedDomainError):s(5)
 with pytest.raises(UnsupportedDomainError):s(1,digits=30)

@pytest.mark.parametrize('digits',[30,50,80])
def test_stiff_nonlinear_closed_lift(digits):
 s=w.solve_ivp(w.ODESystem([-1000*u+v*v,-v],[u,v],t),(0,1),[1,1],digits=digits)
 assert s.backend=='Exponential' and s.complete and s.steps==1
 c=mp.mp.clone();c.dps=digits+25
 for x in [F(1,1000),F(1,10),1]:
  xx=c.mpf(x.numerator)/x.denominator if isinstance(x,F) else c.mpf(x)
  y=[a.to_mpmath(c) for a in s(x).values];dy=[a.to_mpmath(c) for a in s.derivative(x).values]
  expected=c.exp(-1000*xx)+(c.exp(-2*xx)-c.exp(-1000*xx))/998
  assert abs(y[0]-expected)<c.mpf(10)**(-digits+2)
  assert abs(y[1]-c.exp(-xx))<c.mpf(10)**(-digits+2)
  assert abs(dy[0]+1000*y[0]-y[1]**2)<c.mpf(10)**(-digits+5)
 assert not s.certified and s.accuracy_digits is None

@pytest.mark.parametrize('digits',[30,50])
def test_taylor_nonclosed_nonlinear_and_backward(digits):
 system=w.ODESystem([u*u],[u],t)
 assert system.polynomial_lift() is None
 s=w.solve_ivp(system,(0,F(1,2)),[1],digits=digits,method='Taylor')
 back=w.solve_ivp(system,(F(1,2),0),[2],digits=digits,method='Taylor')
 assert s.complete and back.complete
 c=mp.mp.clone();c.dps=digits+20
 assert abs(s(F(1,2)).values[0].to_mpmath(c)-2)<c.mpf(10)**(-digits+4)
 assert abs(back(0).values[0].to_mpmath(c)-1)<c.mpf(10)**(-digits+4)

@pytest.mark.parametrize('method',['DOP853','Radau','BDF'])
def test_nonholomorphic_complex_split(method):
 s=w.solve_ivp(w.ODESystem([w.conjugate(u)],[u],t),(0,1),[w.number(1)+w.I],method=method)
 assert s.complete
 assert abs(values(s,1)[0]-complex(math.e,math.exp(-1)))<2e-9

@pytest.mark.parametrize('digits',[15,50])
def test_event_direction_terminal_actual_domain_and_restart(digits):
 system=w.ODESystem([1],[u],t)
 e=w.ODEEvent(u-F(1,3),True,1,'threshold')
 s=w.solve_ivp(system,(0,1),[0],digits=digits,events=[e],max_step=F(1,5))
 assert s.reason=='terminal_event' and s.complete and len(s.events)==1
 assert abs(float(s.events[0].time)-1/3)<1e-12
 assert abs(float(s.domain[1])-1/3)<1e-12
 with pytest.raises(UnsupportedDomainError):s(1)
 r=s.restart(1);assert r.complete and abs(float(r(1).values[0])-1)<1e-12
 wrong=w.solve_ivp(system,(0,1),[0],digits=digits,events=[w.ODEEvent(u-F(1,3),True,-1)])
 assert wrong.reason=='end_of_interval' and not wrong.events
 back=w.solve_ivp(system,(1,0),[1],digits=digits,events=[w.ODEEvent(u-F(1,3),True,-1)])
 assert back.reason=='terminal_event'


def test_initial_event_and_nonteminal_duplicate_suppression():
 system=w.ODESystem([1],[u],t)
 s=w.solve_ivp(system,(0,1),[0],events=[w.ODEEvent(u,True)])
 assert s.complete and s.steps==0 and s.reason=='terminal_event' and values(s,0)==[0j]
 s=w.solve_ivp(system,(0,1),[0],events=[w.ODEEvent(u-F(1,2))],breakpoints=[F(1,2)])
 assert len(s.events)==1 and s.complete


def test_breakpoint_and_restart_one_sided_rhs():
 system=w.ODESystem(lambda t,y:[1 if t<F(1,2) else -2],dimension=1)
 s=w.solve_ivp(system,(0,1),[0],breakpoints=[F(1,2)])
 assert s.complete and abs(values(s,1)[0]+F(1,2))<1e-11
 assert abs(values(s,F(1,4))[0]-F(1,4))<1e-12
 b=w.solve_ivp(system,(1,0),[-F(1,2)],breakpoints=[F(1,2)])
 assert abs(values(b,0)[0])<1e-11


def test_symbolic_parameters_sparsity_and_singular_initial():
 a=w.symbol('a');system=w.ODESystem([-a*u,v-u],[u,v],t,parameters={a:2})
 assert system.jacobian_sparsity==((True,False),(True,True))
 s=w.solve_ivp(system,(0,1),[1,0],method='Radau');assert s.complete and s.jacobian_evaluations>0
 with pytest.raises(ValueError):w.ODESystem([a*u],[u],t)
 with pytest.raises(Exception):w.solve_ivp(w.ODESystem([1/u],[u],t),(0,1),[0])


def test_precision_and_budget_contracts():
 s=w.ODESystem([-u],[u],t)
 for inputs in [(0,1.0),(0,1)]:
  with pytest.raises(UnsupportedDomainError):w.solve_ivp(s,inputs,[1.0],digits=50)
 with pytest.raises(UnsupportedDomainError):w.solve_ivp(w.ODESystem(lambda t,y:[-y[0]],dimension=1),(0,1),[1],digits=50)
 with pytest.raises(UnsupportedDomainError):w.solve_ivp(s,(0,1),[1],digits=50,method='Radau')
 with pytest.raises(ValueError):w.solve_ivp(s,(0,1),[1],breakpoints=[1])
 with pytest.raises(UnsupportedDomainError):w.solve_ivp(w.ODESystem([u*u],[u],t),(0,1),[1],digits=50,method='Exponential')
 a=w.solve_ivp(s,(0,10),[1],max_steps=1,method="DOP853")
 assert not a.complete and a.reason=='step_limit' and a.steps==1 and float(a.domain[1])<10
 a=w.solve_ivp(s,(0,10),[1],max_evaluations=10,method="DOP853")
 assert not a.complete and a.reason=='evaluation_limit'


def test_lowering_higher_derivatives_reverse_and_validation():
 f=w.function('f',1);g=w.function('g',1)
 eq=(w.diff(f(t),t,2),-f(t));ic=[(f(0),1),(w.substitute(w.diff(f(t),t),{t:0}),0)]
 s=w.ndsolve([eq,*ic],f(t),(t,0,1),digits=50)
 assert s.complete and abs(float(s(1).values[0])-math.cos(1))<1e-15
 reverse=w.ndsolve([(w.diff(f(t),t),-f(t)),(f(1),1)],f(t),(t,0,1))
 assert reverse.complete and abs(float(reverse(0).values[0])-math.e)<1e-10
 for bad in [[eq,ic[0]],[eq,*ic,ic[0]],[(w.diff(f(t),t)**2,f(t)),ic[0]],[(f(t),0),ic[0]]]:
  with pytest.raises((ValueError,UnsupportedDomainError)):w.ndsolve(bad,f(t),(t,0,1))
 with pytest.raises(UnsupportedDomainError):w.ndsolve([(w.diff(f(t),t),g(t)),(f(0),1)],f(t),(t,0,1))


def test_reuse_with_numeric_function_and_find_root():
 s=w.solve_ivp(w.ODESystem([v,-u],[u,v],t),(0,4),[1,0])
 f=s.component(0).as_numeric_function();r=w.find_root(f,bracket=(1,2),residual_atol=1e-10)
 assert r.converged and abs(float(r.root)-math.pi/2)<1e-10
 assert abs(float(f(1))-math.cos(1))<1e-10


def test_abort_does_not_poison_completed_solution():
 s=w.solve_ivp(w.ODESystem([-u],[u],t),(0,1),[1])
 with pytest.raises(w.errors.OperationAborted):
  with w.abort_scope(w.AbortController()) as controller:
   controller.abort();w.solve_ivp(w.ODESystem([-u],[u],t),(0,1),[1])
 assert abs(float(s(1).values[0])-math.exp(-1))<1e-10


def test_ndsolve_conversion_rules_derivatives_and_events():
 from wolfsymb.convert import convert_text
 from wolfsymb.script import run_text
 code='s=NDSolve[{y\'\'[t]==-y[t],y[0]==1,y\'[0]==0},y,{t,0,4}]; u=y[t]/.First[s]; a=u/.t->1; b=y\'[t]/.First[s]/.t->1;'
 out=run_text(convert_text(code));assert abs(float(out.env['a'])-math.cos(1))<1e-10
 assert abs(float(out.env['b'])+math.sin(1))<1e-10
 code='s=NDSolveValue[{y\'[t]==1,y[0]==0,WhenEvent[y[t]==1/3,"StopIntegration",Direction->1]},y,{t,0,1}]; a=s[1/4];'
 out=run_text(convert_text(code));assert abs(float(out.env['a'])-.25)<1e-12
 for bad in ['NDSolve[{y\'[t]==-y[t],y[0]==1.},y,{t,0,1},WorkingPrecision->50]', 'NDSolve[{y\'[t]==-y[t],y[0]==1},y,{t,0,1},Method->{"EventLocator"}]']:
  with pytest.raises(Exception):run_text(convert_text(bad))


def test_shooting_eigenvalue_and_normalization():
 def factory(p,ctx):return w.ODESystem(lambda t,y,ctx:[y[1],-p[0]*y[0],y[0]**2],dimension=3,precision='arbitrary')
 def initial(p,ctx):return [0,p[1],0]
 def boundary(a,b,p,ctx):return [b[0],b[2]-1]
 r=w.shooting_solve(factory,initial,boundary,(0,1),[9,4],residual_tolerance=1e-9)
 assert r.converged,r.reason
 assert abs(float(r.parameters.values[0])-math.pi**2)<1e-7
 assert abs(float(r(1).values[2])-1)<1e-8 and abs(float(r(1).values[0]))<1e-8


def test_multiple_shooting_unstable_flow():
 # y'=30y, y(0)=p, y(1)=1. Full-interval amplification is exp(30).
 def factory(p,ctx):return w.ODESystem([30*u],[u],t)
 def initial(p,ctx):return [p[0]]
 def boundary(a,b,p,ctx):return [b[0]-1]
 single=w.shooting_solve(factory,initial,boundary,(0,1),[F(1,10**13)],digits=30,residual_tolerance=F(1,10**20))
 assert not single.converged and 'ill_conditioned_flow' in single.reason
 nodes=[F(i,6) for i in range(1,6)];guesses=[[math.exp(30*(float(x)-1))] for x in nodes]
 multi=w.shooting_solve(factory,initial,boundary,(0,1),[F(1,10**13)],digits=30,nodes=nodes,state_guesses=guesses,residual_tolerance=F(1,10**20))
 assert multi.converged,multi.reason
 c=mp.mp.clone();c.dps=50
 assert abs(multi.parameters.values[0].to_mpmath(c)-c.exp(-30))<c.mpf('1e-28')
 assert float(multi.flow_amplification)<200

@pytest.mark.parametrize('rhs,exact',[([w.exp(t)],lambda c,x:c.exp(x)-1),([w.sin(t)],lambda c,x:1-c.cos(x)),([1/(1+t)],lambda c,x:c.log(1+x)),([w.sqrt(1+t)],lambda c,x:F(2,3)*((1+x)**F(3,2)-1))])
def test_taylor_dag_elementary_recurrences(rhs,exact):
 c=mp.mp.clone();c.dps=80
 sol=w.solve_ivp(w.ODESystem(rhs,[u],t),(0,F(1,2)),[0],digits=50)
 assert sol.complete and sol.backend=='Taylor DAG'
 x=c.mpf(1)/2
 # mpmath does not accept Fraction in every mixed operator.
 expected={'exp':c.exp(x)-1,'sin':1-c.cos(x),'log':c.log(1+x),'sqrt':c.mpf(2)/3*((1+x)**(c.mpf(3)/2)-1)}
 target=expected['exp' if rhs[0]==w.exp(t) else 'sin' if rhs[0]==w.sin(t) else 'log' if rhs[0]==1/(1+t) else 'sqrt']
 assert abs(sol(F(1,2)).values[0].to_mpmath(c)-target)<c.mpf('1e-44')


def test_taylor_vanishing_tail_defect_guard():
 s=w.solve_ivp(w.ODESystem([t**40],[u],t),(0,1),[0],digits=20)
 assert s.complete
 assert abs(float(s(1).values[0])-1/41)<1e-12


def test_mp_breakpoint_reverse_and_zero_event_boolean_rejection():
 system=w.ODESystem(lambda x,y,ctx:[ctx.mpf(1) if x<ctx.mpf(1)/2 else -ctx.mpf(2)],dimension=1,precision='arbitrary')
 for span,initial,target in [((0,1),[0],-F(1,2)),((1,0),[-F(1,2)],0)]:
  s=w.solve_ivp(system,span,initial,digits=50,breakpoints=[F(1,2)])
  assert s.complete and abs(float(s(span[1]).values[0])-float(target))<1e-40
 with pytest.raises(UnsupportedDomainError):w.solve_ivp(w.ODESystem([1],[u],t),(0,1),[0],events=[w.ODEEvent(lambda t,y:y[0]>0)])


def test_bridge_displays_ode_metadata_and_reuses_live_solution():
 from wolfsymb.mathematica_bridge import Session
 session=Session()
 out=session.eval("s=NDSolve[{y'[x]==-y[x],y[0]==1},y,{x,0,1}]")
 assert out['ok'] and 'ODESolutionData[' in out['output']
 assert session.eval('y[0]/.First[s]')['output']=='1`15'


def test_machine_callback_rejects_low_precision_array_and_list():
 import numpy as np
 for callback in (lambda t,y:np.array([1],dtype=np.float32),lambda t,y:[np.float32(1)]):
  with pytest.raises(UnsupportedDomainError):w.solve_ivp(w.ODESystem(callback,dimension=1),(0,1),[0])


@pytest.mark.parametrize('digits',[15,50])
def test_serialized_domain_endpoint_is_queryable(digits):
 sol=w.solve_ivp(w.ODESystem([1],[u],t),(0,F(2,3)),[0],digits=digits)
 assert abs(float(sol(sol.domain[1]).values[0])-2/3)<1e-14
 with pytest.raises(UnsupportedDomainError):sol(F(7,10))
