"""Stage 5 contracts, independent residuals, failure diagnostics and reusable function objects."""
from fractions import Fraction
import math
import pytest
import mpmath as mp
import wolfsymb as w
from wolfsymb.errors import UnsupportedDomainError
from wolfsymb.mathematica_bridge import Session

x,y=w.symbols('x y')

def test_values_and_no_precision_promotion():
    a=w.approx(0.1)
    assert a.digits==15 and not a.certified and a.error is None
    for value in [0.1,w.approx(0.1),'1.25']:
        with pytest.raises(UnsupportedDomainError):w.approx(value,digits=50)
    b=w.evaluate(w.sqrt(2),backend='arb',digits=60)
    a=w.approx(b,digits=50)
    assert a.certified and a.error
    with pytest.raises(UnsupportedDomainError):w.approx(b,digits=80)
    arr=w.numeric_array([[1.0,2.0],[3.0,4.0]])
    assert arr.shape==(2,2) and arr.to_numpy()[1,1]==4
    with pytest.raises(ValueError):w.numeric_array([[1,2],[3]])

@pytest.mark.parametrize('digits',[15,50,80])
def test_scalar_bracket_and_newton(digits):
    for kw in [dict(bracket=(0,1)),dict(initial=1)]:
        r=w.find_root(w.cos(x)-x,x,digits=digits,**kw)
        assert r.converged and not r.certified and r.accuracy_digits is None
        with mp.workdps(digits+30):
            z=mp.mpf(r.root.real)
            assert abs(mp.cos(z)-z)<mp.mpf(10)**(-digits+3)

@pytest.mark.parametrize('digits',[15,50,80])
def test_complex_and_system(digits):
    r=w.find_root(x*x+1,x,1+1j,digits=digits)
    assert r.converged
    c=mp.mp.clone();c.dps=digits+20
    assert abs(r.root.to_mpmath(c)-c.j)<c.mpf(10)**(-digits+3)
    r=w.find_root([x*x+y*y-1,x-y],[x,y],[1,1],digits=digits)
    assert r.converged
    a,b=[v.to_mpmath(c) for v in r.root.values]
    assert max(abs(a*a+b*b-1),abs(a-b))<c.mpf(10)**(-digits+3)

def test_singular_stagnant_and_budget_results():
    r=w.find_root([x+y-1,2*x+2*y-2],[x,y],[0,0])
    assert not r.converged and r.reason=='singular_jacobian'
    r=w.find_root(w.exp(x)+1,x,0,max_iterations=20)
    assert not r.converged and float(r.residual_norm)>=1
    r=w.find_root(w.cos(x)-x,x,1,max_evaluations=1)
    assert not r.converged and r.reason=='evaluation_limit' and r.evaluations==1
    r=w.find_root((x-1)**4,x,2,max_iterations=3)
    assert not r.converged and r.reason=='iteration_limit'
    with pytest.raises(ValueError):w.find_root(x*x+1,x,bracket=(-1,1))
    r=w.find_root(1/x,x,bracket=(-1,2))
    assert not r.converged

def test_callbacks_shapes_derivatives_precision_and_composition():
    machine=w.numeric_function(lambda a:math.cos(a)-a)
    with pytest.raises(UnsupportedDomainError):machine(1,digits=50)
    with pytest.raises(UnsupportedDomainError):w.find_root(machine,initial=1,digits=50)
    bad=w.numeric_function(lambda a,ctx:float(a),precision='arbitrary')
    with pytest.raises(UnsupportedDomainError):bad(1,digits=50)
    bad=w.numeric_function(lambda a,ctx:mp.cos(a),precision='arbitrary')
    with pytest.raises(UnsupportedDomainError):bad(1,digits=50)
    f=w.numeric_function(lambda a,ctx:ctx.cos(a)-a,precision='arbitrary',jacobian=lambda a,ctx:-ctx.sin(a)-1)
    r=w.find_root(f,initial=1,digits=50)
    assert r.converged and not r.certified
    inner=w.numeric_function(lambda a,ctx:a/3,precision='arbitrary')
    outer=w.numeric_function(lambda a,ctx:ctx.exp(a),precision='arbitrary')
    v=outer.compose(inner)(1,digits=80)
    with mp.workdps(100):assert abs(mp.mpf(v.real)-mp.exp(mp.mpf(1)/3))<mp.mpf('1e-78')
    estimate=machine.jacobian(1)
    assert estimate.method=='central difference' and estimate.error_estimate is not None and not estimate.certified
    with pytest.raises(ValueError):w.numeric_function(lambda a:[a,a])(1)
    with pytest.raises(UnsupportedDomainError):machine.enclose(1)
    assert w.numeric_function(w.cos(x),x).enclose(Fraction(1,3),digits=50).certified

def test_nonholomorphic_complex_split():
    f=w.numeric_function(lambda z,ctx:ctx.conj(z)-(1+ctx.j),precision='arbitrary')
    r=w.find_root(f,initial=1j,digits=50)
    assert r.converged and r.derivative_method=='central difference'
    assert abs(complex(r.root)-(1-1j))<1e-14
    with pytest.raises(UnsupportedDomainError):w.find_root(f,initial=1j,complex_mode='holomorphic')

@pytest.mark.parametrize('digits',[15,50,80])
def test_cubic_interpolation_derivatives_and_roots(digits):
    xs=[0,1,2,3];ys=[v**3-2*v+1 for v in xs];ds=[3*v*v-2 for v in xs]
    f=w.interpolation(xs,ys,derivatives=ds)
    for q in [Fraction(1,7),Fraction(5,3),Fraction(8,3)]:
        c=mp.mp.clone();c.dps=digits+10;z=c.mpf(q.numerator)/q.denominator
        for order,expected in [(0,z**3-2*z+1),(1,3*z*z-2),(2,6*z),(3,c.mpf(6))]:
            v=f.derivative(q,order=order,digits=digits)
            assert abs(c.mpf(v.real)-expected)<c.mpf(10)**(-digits+3)
    assert f.error_info['interpolation_error'] is None and f.error_info['source_error'] is None
    root=w.find_root(w.numeric_function(f),initial=Fraction(3,4),digits=digits)
    assert root.converged
    with pytest.raises(UnsupportedDomainError):f(-1)
    assert float(w.interpolation(xs,ys,derivatives=ds,extrapolation='polynomial')(-1))==2


def test_interpolation_data_precision_shapes_and_knots():
    f=w.interpolation([0,1],[[0,1j],[2,3j]])
    assert f(Fraction(1,2)).shape==(2,)
    assert abs(complex(f(Fraction(1,2))[1])-2j)<1e-14
    f=w.interpolation([0.,1.],[0.,1.],source_error='1e-10')
    with pytest.raises(UnsupportedDomainError):f(Fraction(1,2),digits=50)
    with pytest.raises(UnsupportedDomainError):w.find_root(f,initial=0,digits=50)
    for knots in ([0,0],[1,0],[0,float('nan')]):
        with pytest.raises(ValueError):w.interpolation(knots,[1,2])
    with pytest.raises(ValueError):w.interpolation([0,1],[[0],[1,2]])


def test_mma_bridge_options_and_callable_interpolation():
    s=Session()
    for source in ['FindRoot[Cos[x]==x,{x,1}]','FindRoot[Cos[x]==x,{x,1},WorkingPrecision->50,AccuracyGoal->45,PrecisionGoal->45]',
                   'f=Interpolation[{{0,0},{1,2}},InterpolationOrder->1];f[1/2]']:
        out=s.eval(source);assert out['ok'],out
    for source in ['FindRoot[Cos[x]==x,{x,1},Method->"Bogus"]','FindRoot[Cos[x]==0.1 x,{x,1},WorkingPrecision->50]',
                   'Interpolation[{{0,0},{1,2}}]']:
        out=s.eval(source);assert not out['ok'],out

@pytest.mark.parametrize('digits',[15,50,80])
def test_small_pivoted_and_general_dense_solves(digits):
    z=w.symbol('numeric5z')
    # Zero first diagonal requires pivoting; third dimension exercises backend LU.
    for expr,variables,expected in [([y-1,x+2*y-3],[x,y],[1,1]),
        ([2*x+y-4,x+3*y+z-10,y+4*z-14],[x,y,z],[1,2,3])]:
        result=w.find_root(expr,variables,[0]*len(variables),digits=digits)
        assert result.converged
        c=mp.mp.clone();c.dps=digits+20
        assert max(abs(v.to_mpmath(c)-e) for v,e in zip(result.root.values,expected))<c.mpf(10)**(-digits+3)
    eps=w.rational(1,10**(digits+10))
    bad=w.find_root([x+y-2,x+(1+eps)*y-2-eps],[x,y],[0,0],digits=digits)
    assert not bad.converged and bad.reason in ('singular_jacobian','ill_conditioned_jacobian')


def test_source_fixture_and_stiff_implicit_step():
    r=w.rational
    expr=w.gamma(r(2,3))/w.sqrt(w.pi)*3**r(1,3)*w.hypergeometric1F1(r(-1,6),r(1,2),-x*x)-2
    result=w.find_root(expr,x,bracket=(0,10),digits=80)
    assert result.converged
    c=mp.mp.clone();c.dps=110;t=result.root.to_mpmath(c)
    assert abs(c.gamma(c.mpf(2)/3)/c.sqrt(c.pi)*c.root(3,3)*c.hyp1f1(-c.mpf(1)/6,c.mpf(1)/2,-t*t)-2)<c.mpf('1e-77')
    result=w.find_root([101*x-1-y*y/10,11*y/10-1],[x,y],[1,1],digits=50)
    assert result.converged
    u,v=[a.to_mpmath(c) for a in result.root.values]
    assert max(abs(v-c.mpf(10)/11),abs(u-(1+(c.mpf(10)/11)**2/10)/101))<c.mpf('1e-49')


def test_precision_context_isolation_and_numerical_budget():
    f=w.numeric_function(w.cos(x)-x,x)
    for digits in [80,50,15,80]:
        result=w.find_root(f,initial=1,digits=digits)
        assert result.converged
    before=mp.mp.dps
    def callback(a,ctx):
        ctx.dps=40
        return ctx.cos(a)-a
    bad=w.numeric_function(callback,precision='arbitrary')
    with pytest.raises(UnsupportedDomainError):bad(1,digits=80)
    assert mp.mp.dps==before
    assert f(1,digits=80).digits==80
    # Central-difference probes count against the same budget.
    finite=w.numeric_function(lambda a:a*a-2)
    result=w.find_root(finite,initial=1,max_evaluations=3)
    assert not result.converged and result.reason=='evaluation_limit' and result.evaluations==3
    with pytest.raises(UnsupportedDomainError):f.jacobian(0.5,digits=50)


def test_mma_hermite_shapes_arrays_and_precision():
    s=Session()
    for src in ['f=Interpolation[{{{0},1,-2},{{1},0,1}},InterpolationOrder->3];f[1/2]',
                'f=Interpolation[{{0,{0,1}},{1,{2,3}}},InterpolationOrder->1];f[1/2]']:
        out=s.eval(src);assert out['ok'],out
    for src in ['Interpolation[{{0,1,-2},{1,0,1}},InterpolationOrder->3]',
                'Interpolation[{{{0,0},1},{{1,1},2}},InterpolationOrder->1]']:
        out=s.eval(src);assert not out['ok'],out
    with pytest.raises(ValueError):w.NumericArray((2,),())


def test_numerics_imports_lazily_and_missing_backend_is_typed():
    import subprocess,sys
    code='''import sys,importlib
import wolfsymb as w
# Existing core/viz modules eagerly import mpmath/NumPy. Verify this new package
# adds no eager imports and fails only when numerical computation is requested.
for key in list(sys.modules):
 if key.split('.')[0] in {'scipy','mpmath'}:del sys.modules[key]
class Block:
 def find_spec(self,name,*args):
  if name.split('.')[0] in {'scipy','mpmath'}:raise ImportError('blocked optional backend')
sys.meta_path.insert(0,Block())
for key,value in list(sys.modules.items()):
 if key.startswith('wolfsymb.numerics'):importlib.reload(value)
x=w.symbol('x')
assert w.expand((x+1)**2)==x*x+2*x+1
try:w.find_root(w.cos(x)-x,x,1)
except __import__("wolfsymb.errors",fromlist=["UnsupportedDomainError"]).UnsupportedDomainError:pass
else:raise AssertionError('missing backend was hidden')
'''
    result=subprocess.run([sys.executable,'-c',code],capture_output=True,text=True)
    assert result.returncode==0,result.stderr


def test_compiled_machine_adapter(tmp_path):
    import shutil
    if not shutil.which('cc'):pytest.skip('no C compiler')
    from wolfsymb.codegen import compile
    compiled=compile([x*x+y*y-1,x-y],[x,y],jacobian=True)
    fn=w.numeric_function(compiled)
    result=w.find_root(fn,initial=[1,1])
    assert result.converged and result.derivative_method=='compiled symbolic'
    with pytest.raises(UnsupportedDomainError):fn(1,1,digits=50)
    compiled=compile([x*x+1],[x],complex=True,jacobian=True)
    fn=w.numeric_function(compiled,holomorphic=True)
    for mode in ('split','holomorphic'):
        result=w.find_root(fn,initial=1+1j,complex_mode=mode)
        assert result.converged and abs(complex(result.root)-1j)<1e-12


def test_roots_honor_cooperative_abort():
    import time
    from wolfsymb.errors import TimeBudgetExceeded
    def slow(a):
        time.sleep(0.01)
        return a*a-2
    with pytest.raises(TimeBudgetExceeded):
        with w.time_limit(0.001):w.find_root(w.numeric_function(slow),initial=1)


def test_declared_heads_do_not_alias_backend_functions():
    # mpmath has this name, but it is an opaque user-defined head in WolfSymb.
    opaque=w.function('hyp1f1',3)(1,2,x)
    with pytest.raises(UnsupportedDomainError):w.numeric_function(opaque,x)(1,digits=50)


def test_find_root_rules_feed_numeric_calculations():
    s=Session()
    out=s.eval('x/.FindRoot[Cos[x]==x,{x,1},WorkingPrecision->50]')
    assert out['ok'],out
    out=s.eval('(Cos[x]-x)/.FindRoot[Cos[x]==x,{x,1},WorkingPrecision->50]')
    assert out['ok'],out
    out=s.eval('(x+y)/.FindRoot[Cos[x]==x,{x,1}]')
    assert not out['ok']


def test_returned_point_must_meet_tolerance_after_rounding():
    result=w.find_root(3*x-1,x,0,digits=50,residual_atol='1e-60')
    assert not result.converged and result.reason=='output_precision_limit'
    result=w.find_root(3*x-1,x,bracket=(0,1),digits=50,residual_atol='1e-60')
    assert not result.converged and result.reason=='output_precision_limit'
