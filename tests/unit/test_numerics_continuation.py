import math
import numpy as np
import pytest
import wolfsymb as w
from wolfsymb.errors import NumericalPrecisionError,OperationAborted
from examples.bratu_continuation import seeds,trace,rhs,boundary,rhs_jacobian,boundary_jacobian


def oracle(point,x):
    mid=point.solution.sample(.5)[0]
    theta=2*np.arccosh(np.exp(max(0.,mid)/2))
    value=2*np.log(np.cosh(theta/2)/np.cosh(theta*(x-.5)))
    derivative=-2*theta*np.tanh(theta*(x-.5))
    return 2*theta**2/np.cosh(theta/2)**2,np.vstack((value,derivative))


@pytest.mark.parametrize('nodes',[20,100,500])
def test_bratu_fold_and_both_branches(nodes):
    branch=trace(nodes=nodes,steps=30,tolerance=1e-7)
    assert branch.completed and len(branch.points)==32 and len(branch.turning_intervals)==1
    assert branch.branch_id=='bratu-positive' and not branch.certified
    x=np.linspace(0,1,201)
    for i,point in enumerate(branch.points):
        p,y=oracle(point,x)
        assert point.index==i and abs(point.parameter-p)<3e-7
        assert np.max(np.abs(point.solution.sample(x)-y))<3e-6
        assert point.arc_residual<=1e-7
        assert point.solution.values.shape[0]==2
        if i>1:
            assert point.correction_norm<=.5*point.step_size
            assert point.solution.boundary_residual<=1e-7
            assert point.solution.max_scaled_defect<=5e-7
        if i:assert point.arclength>branch.points[i-1].arclength
    lo,hi=branch.turning_intervals[0]
    # Independent exact fold: theta*tanh(theta/2)=2.
    from scipy.optimize import brentq
    t=brentq(lambda t:t*np.tanh(t/2)-2,2,3)
    fold_u=2*np.log(np.cosh(t/2))
    assert branch.points[lo].solution.sample(.5)[0]<fold_u<branch.points[hi].solution.sample(.5)[0]
    assert branch.points[-1].parameter<branch.points[hi].parameter
    assert branch.points[-1].solution.sample(.5)[0]>3.


def test_reverse_direction_and_restart():
    branch=trace(steps=20)
    a,b=branch.points[-2:]
    reverse=w.continue_bvp(rhs,boundary,(b.parameter,b.solution),(a.parameter,a.solution),steps=3,
        rhs_jacobian=rhs_jacobian,boundary_jacobian=boundary_jacobian,branch_id='reverse')
    assert reverse.completed and reverse.points[-1].solution.sample(.5)[0]<a.solution.sample(.5)[0]
    assert reverse.points[-1].parameter>a.parameter
    assert reverse.branch_id=='reverse'


def test_finite_differences_and_analytic_jacobians_agree():
    initial=seeds()
    a=w.continue_bvp(rhs,boundary,*initial,steps=8,rhs_jacobian=rhs_jacobian,boundary_jacobian=boundary_jacobian)
    b=w.continue_bvp(rhs,boundary,*initial,steps=8)
    assert a.completed and b.completed
    assert a.callback_calls<b.callback_calls
    assert np.max(np.abs(a.points[-1].solution.sample(np.linspace(0,1,51))-b.points[-1].solution.sample(np.linspace(0,1,51))))<1e-8


def test_rejection_halves_step_without_retaining_failed_candidate():
    branch=trace(steps=5,step_size=2.,max_step=2.,correction_limit=.02)
    assert branch.completed
    assert any(not a.accepted for a in branch.attempts)
    for i,a in enumerate(branch.attempts[:-1]):
        if not a.accepted:
            assert branch.attempts[i+1].index==a.index
            assert branch.attempts[i+1].step_size==a.step_size/2
    assert len(branch.points)==7
    assert all(a.reason=='accepted' for a in branch.attempts if a.accepted)


@pytest.mark.parametrize('options,reason',[({'max_retries':0},'retry_limit'),({'min_step':2.},'minimum_step')])
def test_failed_correction_is_partial(options,reason):
    branch=trace(steps=3,step_size=2.,max_step=2.,correction_limit=.001,**options)
    assert not branch.completed and branch.reason==reason and len(branch.points)==2
    assert len(branch.attempts)==1 and not branch.attempts[0].accepted


def test_callback_and_storage_limits():
    branch=trace(steps=4,max_calls=12)
    assert not branch.completed and branch.reason=='callback_limit' and branch.callback_calls<=12
    assert len(branch.attempts)==1 and branch.attempts[0].reason=='callback_limit'
    early=trace(steps=4,max_calls=1)
    assert not early.points and early.stored_array_bytes==0
    initial=seeds();baseline=w.continue_bvp(rhs,boundary,*initial,steps=0)
    limited=w.continue_bvp(rhs,boundary,*initial,steps=5,max_storage_bytes=baseline.stored_array_bytes)
    assert limited.reason=='storage_limit' and len(limited.points)==2
    assert limited.attempts[-1].reason=='storage_limit' and not limited.attempts[-1].accepted
    assert limited.stored_array_bytes==baseline.stored_array_bytes
    with pytest.raises(ValueError,match='seed arrays'):w.continue_bvp(rhs,boundary,*initial,max_storage_bytes=1)


def test_problem_seed_validation_and_ownership():
    initial=seeds();before=initial[0][1].values.copy()
    with pytest.raises(NumericalPrecisionError,match='residual'):
        w.continue_bvp(lambda x,y,p:rhs(x,y,p)+1,boundary,*initial,steps=0)
    with pytest.raises(ValueError,match='indistinguishable'):
        w.continue_bvp(rhs,boundary,initial[0],initial[0])
    with pytest.raises(ValueError,match='disagrees'):
        s=trace(steps=1).points[-1].solution
        w.continue_bvp(rhs,boundary,(123.,s),initial[0])
    branch=w.continue_bvp(rhs,boundary,*initial,steps=0)
    assert branch.completed and len(branch.points)==2
    branch.points[0].solution._values[:]=999
    assert np.array_equal(initial[0][1].values,before)


def test_targeted_abort_and_callback_exception():
    initial=seeds()
    with pytest.raises(OperationAborted):
        with w.abort_scope() as control:
            control.abort();w.continue_bvp(rhs,boundary,*initial)
            pytest.fail('continuation ignored cancellation')
    def broken(*args):raise RuntimeError('user callback')
    with pytest.raises(RuntimeError,match='user callback'):w.continue_bvp(broken,boundary,*initial)


@pytest.mark.parametrize('options',[{'steps':257},{'max_calls':True},{'state_weight':1.},{'min_step':1.},
    {'tolerance':1e-15},{'state_scale':[1.,0.]},{'parameter_scale':float('nan')},
    {'state_scale':[1.]},{'step_size':-1.},{'branch_id':''},{'max_nodes':10}])
def test_options_reject_invalid(options):
    with pytest.raises(ValueError):w.continue_bvp(rhs,boundary,*seeds(),**options)


def test_parameter_and_state_scaling():
    initial=seeds()
    # Change parameter units p_new=100*p and the metric scale correspondingly.
    a=w.continue_bvp(rhs,boundary,*initial,steps=5)
    b=w.continue_bvp(lambda x,y,p:rhs(x,y,p/100),boundary,
        (0.,initial[0][1]),(10.,initial[1][1]),steps=5,parameter_scale=100.)
    assert a.completed and b.completed
    assert abs(a.points[-1].parameter-b.points[-1].parameter/100)<1e-8
    assert np.max(np.abs(a.points[-1].solution.values-b.points[-1].solution.values))<1e-8


def test_reference_cache_is_local_bounded_and_preserves_values():
    from wolfsymb.numerics.continuation import _reference_cache
    calls=[]
    def compute(x):calls.append(x.copy());return x*x
    cached=_reference_cache(compute)
    a=np.array([1.,2.]);b=np.array([3.,4.]);c=np.array([5.,6.])
    assert np.array_equal(cached(a),a*a)
    cached(a.copy());assert len(calls)==1
    cached(b);cached(c);cached(a)
    assert len(calls)==4  # a was evicted, rather than retaining every adapted mesh


def test_wrong_jacobian_and_bad_callback_shapes():
    initial=seeds()
    with pytest.raises(ValueError,match='df_dy'):
        w.continue_bvp(rhs,boundary,*initial,rhs_jacobian=lambda *a:(np.zeros(2),np.zeros(2)))
    with pytest.raises(ValueError,match='shape'):
        w.continue_bvp(lambda x,y,p:np.zeros(2),boundary,*initial)
    with pytest.raises(ValueError,match='finite'):
        w.continue_bvp(lambda x,y,p:y*np.nan,boundary,*initial)


def test_callback_mutation_does_not_change_reference_seeds():
    initial=seeds();before=[s.values for p,s in initial]
    def mutating(x,y,p):
        value=rhs(x,y,p);x[:]=999;y[:]=999
        return value
    b=w.continue_bvp(mutating,boundary,*initial,steps=3)
    a=w.continue_bvp(rhs,boundary,*initial,steps=3)
    assert b.completed and np.array_equal(b.points[-1].solution.values,a.points[-1].solution.values)
    assert all(np.array_equal(s.values,y) for (_,s),y in zip(initial,before))
