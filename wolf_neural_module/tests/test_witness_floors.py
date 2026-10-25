import numpy as np
import pytest

from wolfsymb_neural.learning import controller as M
from wolfsymb_neural.learning import witness_floors as W


def test_only_admitted_censored_feasible_witnesses_supply_bounds():
    arrays={'mask':np.array([0,0,1,0],np.float32),'cost_mask':np.array([1,1,1,0],np.float32),
            'benefit':np.array([.4,.9,.8,.7],np.float32),'ns2_benefit':np.array([.38,.88,.78,.68],np.float32)}
    case={'observations':[{'status':s} for s in ('timing_censored','unknown','checked','timing_censored')]}
    result=W.from_case(case,arrays)
    assert result['witness_floor_mask'].tolist()==[1,0,0,0]
    assert result['witness_benefit'][0]==arrays['benefit'][0]
    assert not np.any(W.from_case({},arrays)['witness_floor_mask'])
    arrays['ns2_benefit'][0]=.5
    with pytest.raises(ValueError):W.from_case(case,arrays)


def test_floor_never_penalizes_better_scores_or_unknown_alternatives():
    b={'witness_floor_mask':np.array([[1,0]],np.float32),'witness_benefit':np.array([[.4,99]],np.float32),
       'witness_ns2_benefit':np.array([[.38,99]],np.float32)}
    assert W.loss(np.array([[.5,-100]],np.float32),b)==0
    assert np.isclose(W.loss(np.array([[.1,-100]],np.float32),b),.09)
    b['witness_benefit'][0,1]=np.nan
    assert np.isfinite(W.loss(np.array([[.1,-100]],np.float32),b))
    assert np.isclose(W.loss(np.array([[.1,-100]],np.float32),b,objective='ns2'),.28**2)


def test_floor_is_opt_in_and_separate_from_policy_masks():
    p=M.initialize(width=0,catalogue='v3');p['input.w'].fill(0);p['input.b'].fill(0)
    b={'x':np.zeros((1,2,413),np.float32),'mask':np.zeros((1,2),np.float32),
       'benefit':np.zeros((1,2),np.float32),'witness_floor_mask':np.array([[1,0]],np.float32),
       'witness_benefit':np.array([[.4,0]],np.float32)}
    assert M.loss(p,b,components='policy_only')==0
    assert np.isclose(M.loss(p,b,components='policy_only',witness_floor_weight=1),.16)
    assert not np.any(b['mask'])


def test_numpy_mlx_floor_parity_and_one_sided_gradient():
    mx=pytest.importorskip('mlx.core')
    b={'witness_floor_mask':np.array([[1,1,0]],np.float32),'witness_benefit':np.array([[.4,.4,0]],np.float32)}
    scores=np.array([[.1,.5,-2]],np.float32)
    accelerated={k:mx.array(v) for k,v in b.items()}
    value,grad=mx.value_and_grad(lambda s:W.loss(s,accelerated,xp=mx))(mx.array(scores))
    assert np.allclose(float(value),W.loss(scores,b),atol=1e-5,rtol=1e-4)
    assert np.isfinite(np.asarray(grad)).all() and np.asarray(grad)[0,0]<0
    assert np.asarray(grad)[0,1]==np.asarray(grad)[0,2]==0
