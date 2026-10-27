from fractions import Fraction as F
import math
import pytest
import mpmath as mp
import wolfsymb as w
from wolfsymb.errors import UnsupportedDomainError
x,y,z,t=w.symbols('x y z t')

@pytest.mark.parametrize('digits',[15,30,50])
def test_endpoint_infinite_and_reverse(digits):
 for expr,a,b,truth in [(1/w.sqrt(x),0,1,2),(w.exp(-x),0,w.oo,1),(x*x,1,0,-F(1,3))]:
  r=w.nintegrate(expr,(x,a,b),digits=digits)
  assert r.converged,r.reason
  c=mp.mp.clone();c.dps=digits+10
  assert abs(r.value.to_mpmath(c)-c.mpf(truth.numerator)/truth.denominator if isinstance(truth,F) else r.value.to_mpmath(c)-truth)<c.mpf(10)**(-digits+2)


def test_ordinary_pole_differs_from_pv():
 with pytest.raises(UnsupportedDomainError):w.nintegrate(1/x,(x,-1,1))
 r=w.nintegrate(1/x,(x,-1,1),principal_value=True)
 assert r.converged and abs(float(r.value))<1e-13 and not r.certified
 r=w.nintegrate((1+x)/x,(x,-1,2),principal_value=True,poles=[0],digits=30)
 assert abs(float(r.value)-3-math.log(2))<1e-14
 with pytest.raises(UnsupportedDomainError):w.nintegrate(1/x**2,(x,-1,1),principal_value=True)


def test_contour_and_polygon_orientation():
 q=w.Contour(z,w.exp(w.I*t),t,0,2*w.pi)
 r=w.nintegrate(1/z,q,digits=30)
 assert r.converged and abs(complex(r.value)-2j*math.pi)<1e-13
 r=w.nintegrate(z,(z,0,1+w.I,2*w.I),digits=30)
 s=w.nintegrate(z,(z,2*w.I,1+w.I,0),digits=30)
 assert abs(complex(r.value)+2)<1e-13 and abs(complex(r.value)+complex(s.value))<1e-13

@pytest.mark.parametrize('method',['auto','cubature'])
def test_low_dimensional_and_variable_bounds(method):
 r=w.nintegrate(x+y+z,(x,0,1),(y,0,1),(z,0,1),method=method)
 assert r.converged and abs(float(r.value)-1.5)<1e-10
 r=w.nintegrate(x+y,(x,0,1),(y,0,x),method="gauss-kronrod")
 assert r.converged and abs(float(r.value)-.5)<1e-12 and float(r.inner_error)>0
 with pytest.raises(UnsupportedDomainError):w.nintegrate(x+y,(x,0,1),(y,0,x),method='cubature')

@pytest.mark.parametrize('digits',[15,30])
def test_vector_complex_callbacks_and_precision(digits):
 f=w.NumericFunction(lambda a,ctx:[a*a,ctx.j*a],shape=(2,),precision='arbitrary')
 r=w.nintegrate(f,(x,0,1),digits=digits)
 assert r.converged and not r.certified and not r.accuracy_met and r.total_error is None
 assert abs(complex(r.value.values[0])-1/3)<1e-13 and abs(complex(r.value.values[1])-.5j)<1e-13
 with pytest.raises(UnsupportedDomainError):w.nintegrate(w.NumericFunction(lambda a:a),(x,0,1),digits=30)
 with pytest.raises(UnsupportedDomainError):w.nintegrate(x,(x,0.,1),digits=30)


def test_ode_and_interpolant_error_separation():
 u=w.symbol('u');sol=w.solve_ivp(w.ODESystem([-u],[u],t),(0,1),[1],digits=30)
 r=w.nintegrate(sol.component(0),(t,0,1),digits=30)
 assert r.converged and abs(float(r.value)-(1-math.exp(-1)))<1e-13
 assert r.source_error is None and r.interpolation_error is None and not r.accuracy_met
 p=w.interpolation([0,1,2],[0,1,4],source_error=F(1,100),interpolation_error=F(1,10))
 r=w.nintegrate(p,(x,0,2));assert r.converged
 assert abs(float(r.value)-3)<1e-12 and abs(float(r.source_error)-.02)<1e-14 and abs(float(r.interpolation_error)-.2)<1e-14
 assert not r.accuracy_met


def test_oscillatory_weight_and_budgets():
 f=w.NumericFunction(w.exp(-x),[x]);r=w.nintegrate(f,(x,0,w.oo),oscillation=('cos',100))
 assert r.converged and abs(float(r.value)-1/10001)<1e-11
 r=w.nintegrate(f,(x,0,1),max_evaluations=2)
 assert not r.converged and r.reason=='evaluation_limit' and r.failed_regions
 with pytest.raises(w.errors.OperationAborted):
  with w.abort_scope(w.AbortController()) as control:
   control.abort()
   w.nintegrate(x,(x,0,1))


def test_converted_nintegrate_options_and_rejections():
 from wolfsymb.mathematica_bridge import Session
 s=Session()
 for code,truth in [('NIntegrate[x+y,{x,0,1},{y,0,x}]',.5),('NIntegrate[1/x,{x,-1,1},PrincipalValue->True]',0)]:
  r=s.eval(code);assert r['ok'],r
  assert abs(float(r['output'].split('`')[0])-truth)<1e-12
 for code in ['NIntegrate[x,{x,0.,1},WorkingPrecision->50]','NIntegrate[x,{x,0,1},Method->"MonteCarlo"]','NIntegrate[x,{x,0,1},MaxRecursion->100]']:
  assert not s.eval(code)['ok']


def test_relative_only_goals_local_binding_and_numeric_guard():
 from wolfsymb.mathematica_bridge import Session
 s=Session()
 assert s.eval('x=17')['ok']
 r=s.eval('NIntegrate[x^2,{x,0,1},AccuracyGoal->Infinity,PrecisionGoal->8]')
 assert r['ok'],r
 assert abs(float(r['output'].split('`')[0])-1/3)<1e-12
 assert s.eval('f[a_?NumericQ]:=Exp[-a^2]')['ok']
 r=s.eval('NIntegrate[f[x],{x,0,1}]');assert r['ok'],r
 assert abs(float(r['output'].split('`')[0])-.746824132812427)<1e-12
 assert not s.eval('NIntegrate[x,{x,0,1},AccuracyGoal->-1]')['ok']
 with pytest.raises(UnsupportedDomainError):w.nintegrate(1/x,(x,-1,1),principal_value=True,max_evaluations=2)


def test_cubature_complex_branch_and_reverse():
 r=w.nintegrate([w.log(x),w.I*y],(x,-2,-1),(y,1,0),method='cubature')
 assert r.converged,r.reason
 assert abs(complex(r.value.values[0])-(1-2*math.log(2)-1j*math.pi))<1e-10
 assert abs(complex(r.value.values[1])+.5j)<1e-10


def test_multiprecision_weighted_orientation_and_empty_interval():
 f=w.NumericFunction(w.number(1),[x])
 r=w.nintegrate(f,(x,1,0),digits=30,oscillation=('sin',-3))
 assert r.converged and abs(float(r.value)-(1-math.cos(3))/3)<1e-14
 r=w.nintegrate(f,(x,0,0),digits=30,oscillation=('cos',3))
 assert r.converged and float(r.value)==0


def test_symbolic_segment_cancellation_retains_enclosure():
 assert float(w.nintegrate(1,(x,0,1)).value)==1
 r=w.nintegrate(10**16*x+1,(x,-1,0,1),digits=30)
 assert r.converged and r.certified
 c=mp.mp.clone();c.dps=50
 assert abs(r.value.to_mpmath(c)-2)<=c.mpf(r.quadrature_error)


def test_symbolic_function_binding_and_domain_contract():
 f=w.NumericFunction(y*y,[y]);r=w.nintegrate(f,(x,0,1),digits=30)
 assert r.converged and abs(float(r.value)-1/3)<1e-14
 restricted=w.NumericFunction(x,[x],domain=[(0,1)])
 with pytest.raises(UnsupportedDomainError):w.nintegrate(restricted,(x,0,2))
 with pytest.raises(UnsupportedDomainError):w.nintegrate(restricted,(x,0,2),method='arb')
