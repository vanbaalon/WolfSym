import math
import numpy as np
import pytest
import wolfsymb as w
from wolfsymb.errors import UnsupportedDomainError,NumericalPrecisionError
from tests.benchmarks.physics_n4a_cases import normalized_mode,layer,unstable,parameters,bratu


@pytest.mark.parametrize('nodes',[20,100,500])
def test_normalized_eigenmode(nodes):
    s=w.solve_bvp(**normalized_mode(nodes),max_nodes=3000,tolerance=1e-7)
    assert s.converged,(s.reason,s.max_scaled_defect)
    assert abs(float(s.parameters.values[0])-math.pi**2)<2e-8
    x=np.linspace(0,1,201);v=s.sample(x)
    assert np.max(np.abs(v[0]-np.sqrt(2)*np.sin(np.pi*x)))<2e-8
    q,weights=np.polynomial.legendre.leggauss(100)
    norm=np.dot(weights,s.sample((q+1)/2)[0]**2)/2
    assert abs(norm-1)<2e-8
    assert s.boundary_residual<1e-7 and s.max_scaled_defect<5e-7
    assert s.defect_samples==3*(s.mesh.size-1)
    assert s.working_digits==15 and not s.certified


@pytest.mark.parametrize('nodes',[20,100,500])
def test_layer_and_unstable_shooting_equation(nodes):
    x=np.linspace(0,1,401)
    s=w.solve_bvp(**layer(nodes),max_nodes=4000,tolerance=1e-6)
    assert s.converged,(s.reason,s.max_scaled_defect)
    expected=(np.exp((x-1)/.01)-np.exp(-100))/(1-np.exp(-100))
    assert np.max(np.abs(s.sample(x)[0]-expected))<1e-7
    s=w.solve_bvp(**unstable(nodes),max_nodes=3000,tolerance=1e-7)
    assert s.converged and np.max(np.abs(s.sample(x)[0]-np.sin(x)))<1e-8


@pytest.mark.parametrize('count',[1,4,20])
def test_multiple_unknown_parameters_and_jacobian_shapes(count):
    s=w.solve_bvp(**parameters(count,100),max_nodes=1000)
    assert s.converged
    assert np.max(np.abs(s.parameters.to_numpy()-np.arange(1,count+1)))<1e-12
    assert np.allclose(s.sample(.4),np.arange(1,count+1)*.4,rtol=0,atol=1e-13)
    assert s.callback_counts['rhs_jacobian']>0 and s.callback_counts['boundary_jacobian']>0
    kw=parameters(count,20);kw['boundary_jacobian']=lambda a,b,p:(np.zeros((count,count)),)*3
    with pytest.raises(ValueError,match='shape'):w.solve_bvp(**kw)


def test_both_bratu_guesses_without_claiming_continuation():
    from scipy.optimize import brentq
    # Analytic family: lambda=2 theta^2/cosh(theta/2)^2, u(1/2)=2 log cosh(theta/2).
    expected=[2*math.log(math.cosh(brentq(lambda t:2*t*t/math.cosh(t/2)**2-1,*bounds)/2)) for bounds in ((.1,2),(4,10))]
    answers=[]
    for upper in (False,True):
        s=w.solve_bvp(**bratu(20,upper),max_nodes=3000,tolerance=1e-7)
        assert s.converged
        answers.append(s.sample(.5)[0])
    assert np.max(np.abs(np.array(answers)-expected))<2e-8
    assert answers[0]<1<answers[1]


def test_dense_output_domain_precision_shape_and_ownership():
    s=w.solve_bvp(**layer(30),max_nodes=3000)
    x=np.linspace(0,1,21)
    assert s.sample(x).shape==(2,21) and s(.5).shape==(2,)
    assert np.max(np.abs(s.sample(x,derivative=1)[0]-s.sample(x)[1]))<1e-4
    a=s.mesh;a[:]=-1
    y=s.values;y[:]=0
    assert s.mesh[0]==0 and s.values[0,-1]>.99
    for point in (-1,2):
        with pytest.raises(UnsupportedDomainError):s.sample(point)
    with pytest.raises(UnsupportedDomainError):s(.5,digits=30)
    with pytest.raises(ValueError):s.sample([float('nan')])
    with pytest.raises(ValueError):s.sample(.5,derivative=2)
    with pytest.raises(ValueError):s([.5])


def test_limits_and_singular_failure_are_not_solutions():
    s=w.solve_bvp(**layer(20),max_nodes=20,tolerance=1e-8)
    assert not s.converged and s.reason=='node_limit' and s.has_candidate
    with pytest.raises(NumericalPrecisionError):s(.5)
    assert np.isfinite(s.sample(.5,allow_unconverged=True)).all()
    s=w.solve_bvp(**layer(20),max_calls=1)
    assert not s.converged and s.reason=='callback_limit' and not s.has_candidate
    assert sum(s.callback_counts[k] for k in ('rhs','boundary','rhs_jacobian','boundary_jacobian'))==1
    with pytest.raises(NumericalPrecisionError):s.sample(.5,allow_unconverged=True)
    x=np.linspace(0,1,20)
    s=w.solve_bvp(lambda x,y:np.zeros_like(y),lambda a,b:[a[0]-1,a[0]-2],x,np.zeros((2,20)))
    assert not s.converged and s.reason=='singular_jacobian'


def test_callback_validation_and_mutation_isolation():
    kw=layer(20)
    original=kw['rhs']
    def mutating(x,y):
        out=original(x,y);x[:]=99;y[:]=99;return out
    kw['rhs']=mutating
    s=w.solve_bvp(**kw,max_nodes=3000)
    assert s.converged and s.mesh[-1]==1
    kw=layer(20);kw['boundary']=lambda a,b:[a[0]]
    with pytest.raises(ValueError,match='shape'):w.solve_bvp(**kw)
    kw=layer(20);kw['rhs']=lambda x,y:np.full_like(y,np.nan)
    with pytest.raises(ValueError,match='finite'):w.solve_bvp(**kw)
    kw=layer(20);kw['rhs']=lambda x,y:y.astype(np.complex128)
    with pytest.raises(ValueError,match='real'):w.solve_bvp(**kw)
    with pytest.raises(UnsupportedDomainError):w.solve_bvp(**layer(20),digits=50)
    with pytest.raises(ValueError):w.solve_bvp(**layer(20),tolerance=1e-14)
    kw=parameters(20,20)
    with pytest.raises(ValueError,match='budget'):w.solve_bvp(**kw,max_nodes=100000)
    kw=layer(20);kw['mesh']=kw['mesh'][::-1]
    with pytest.raises(ValueError,match='increasing'):w.solve_bvp(**kw)


def test_finite_difference_and_analytic_jacobians_agree():
    kw=normalized_mode(20)
    a=w.solve_bvp(**kw,max_nodes=3000,tolerance=1e-7)
    del kw['rhs_jacobian'];del kw['boundary_jacobian']
    b=w.solve_bvp(**kw,max_nodes=3000,tolerance=1e-7)
    assert a.converged and b.converged
    assert abs(float(a.parameters.values[0])-float(b.parameters.values[0]))<1e-10
    assert np.max(np.abs(a.sample(np.linspace(0,1,101))-b.sample(np.linspace(0,1,101))))<1e-9
    assert a.callback_counts['rhs']<b.callback_counts['rhs']


def test_independent_defect_rejects_false_backend_success(monkeypatch):
    import scipy.integrate
    from scipy.interpolate import CubicSpline
    from types import SimpleNamespace
    x=np.linspace(0,1,3);y=np.zeros((1,3))
    fake=SimpleNamespace(status=0,niter=1,success=True,x=x,y=y,p=None,
                         rms_residuals=np.zeros(2),sol=CubicSpline(x,y,axis=1))
    monkeypatch.setattr(scipy.integrate,'solve_bvp',lambda *args,**kwargs:fake)
    s=w.solve_bvp(lambda x,y:np.ones_like(y),lambda a,b:[a[0]],x,y)
    assert not s.converged and s.reason=='independent_residual_check_failed'
    assert s.max_rms_residual==0 and s.boundary_residual==0 and s.max_scaled_defect==.5


def test_final_audit_has_same_callback_budget():
    complete=w.solve_bvp(**layer(20),max_nodes=3000)
    count=sum(complete.callback_counts[k] for k in ('rhs','boundary','rhs_jacobian','boundary_jacobian'))
    limited=w.solve_bvp(**layer(20),max_nodes=3000,max_calls=count-1)
    assert limited.reason=='callback_limit' and not limited.converged and limited.has_candidate
    with pytest.raises(NumericalPrecisionError):limited(.5)


def test_owned_abort_and_input_ownership():
    from wolfsymb.errors import OperationAborted
    kw=normalized_mode(20)
    before=[kw[k].copy() for k in ('mesh','guess')]
    with pytest.raises(OperationAborted):
        with w.abort_scope() as controller:
            controller.abort()
            w.solve_bvp(**kw)
            pytest.fail("solver ignored the owned abort request")
    s=w.solve_bvp(**kw,max_nodes=3000)
    assert s.converged and np.array_equal(kw['mesh'],before[0]) and np.array_equal(kw['guess'],before[1])


def test_nonfinite_defect_cannot_pass_audit(monkeypatch):
    import scipy.integrate
    from types import SimpleNamespace
    class Spline:
        c=np.zeros((4,2,1))
        def __call__(self,x,nu=0):return np.full((1,np.size(x)),np.nan if nu else 0.)
    x=np.linspace(0,1,3);y=np.zeros((1,3))
    fake=SimpleNamespace(status=0,niter=1,success=True,x=x,y=y,p=None,rms_residuals=np.zeros(2),sol=Spline())
    monkeypatch.setattr(scipy.integrate,'solve_bvp',lambda *args,**kwargs:fake)
    s=w.solve_bvp(lambda x,y:np.zeros_like(y),lambda a,b:[a[0]],x,y)
    assert not s.converged and math.isinf(s.max_scaled_defect)
