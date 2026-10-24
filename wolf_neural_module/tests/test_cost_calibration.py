import numpy as np
import pytest

from wolfsymb_neural.learning import cost_calibration as C, controller as M


def test_product_limit_median_retains_censoring_and_tied_event_order():
    assert C.censored_median([1,2,3],[False,False,True])['log2_seconds']==2
    tail=C.censored_median([1,2,3],[True,True,False])
    assert tail['identified'] and tail['log2_seconds']==3
    assert C.censored_median([1,2],[True,True])=={'identified':False,'log2_seconds':None,
        'lower_bound_log2_seconds':2.,'survival_at_last_observation':1.}
    # Event mass is removed from the full at-risk set before tied censoring.
    assert C.censored_median([1,1,2],[True,False,False])['log2_seconds']==2
    assert C.censored_median([1,2],[False,False],[9,1])['log2_seconds']==1
    with pytest.raises(ValueError):C.censored_median([np.nan],[False])


def samples():
    return [{'split':'train','panel':f'{c}/{i}','component':c,'operation':'factor',
             'target':-15 if c=='a' else -13,'censored':False}
            for c in ('a','b') for i in range(8)]


def test_train_ancestry_weighting_support_and_sparse_fallback():
    rows=samples();rows.extend([{**rows[0],'panel':'extra','operation':'expand','target':-3,'censored':True}])
    estimate=C.fit(rows)
    assert estimate['operations']['factor']['uses_global_fallback'] is False
    assert estimate['operations']['expand']['median']['identified'] is False
    assert estimate['operations']['expand']['uses_global_fallback'] is True
    assert C.weights(rows).sum()==pytest.approx(1)
    rows[0]['split']='validation'
    with pytest.raises(ValueError,match='TRAIN'):C.fit(rows)


def test_cost_only_export_preserves_all_policy_stop_and_semantic_parameters():
    estimate=C.fit(samples());p=M.initialize(1,0,conditional=True,catalogue='v3')
    for mode in ('floor','global','per_operation'):
        changed=C.apply_cost(p,estimate,mode=mode)
        for k in p:
            if k=='input.w':np.testing.assert_array_equal(p[k][:,[0,2]],changed[k][:,[0,2]])
            elif k=='input.b':np.testing.assert_array_equal(p[k][[0,2]],changed[k][[0,2]])
            else:np.testing.assert_array_equal(p[k],changed[k])
        x=np.zeros((11,413),np.float32);x[np.arange(11),C.OP_COLUMNS]=1
        before=M.forward(p,x);after=M.forward(changed,x)
        np.testing.assert_array_equal(before[:,[0,2]],after[:,[0,2]])
        target=[-30]*11 if mode=='floor' else ([estimate['global']['log2_seconds']]*11 if mode=='global'
            else [estimate['operations'][name]['log2_seconds'] for name in C.OPERATIONS_V3])
        np.testing.assert_allclose(after[:,1],target,atol=1e-6)


def test_calibration_metrics_do_not_assign_exact_errors_to_censored_costs():
    rows=samples();rows[0]['censored']=True;rows[0]['target']=20
    predictions=np.asarray([r['target'] for r in rows]);predictions[0]=10
    result=C.metrics(rows,predictions)['overall']
    assert result['log2_mae']==0 and result['censored_lower_bound_violations']==1
    assert result['censored_mean_shortfall']==10
