import numpy as np
import pytest
from wolfsymb_neural.learning import controller as M,controller_training as T


def test_default_initialization_is_unchanged_and_zero_keeps_other_heads():
    original=M.initialize(2,0,conditional=True,catalogue='v3')
    random=T.initial_parameters(2,0,True,'v3')
    for key in original:np.testing.assert_array_equal(original[key],random[key])
    zero=T.initial_parameters(2,0,True,'v3','zero')
    x=np.random.default_rng(1).normal(size=(3,4,413)).astype(np.float32)
    np.testing.assert_array_equal(M.forward(zero,x)[:,:,0],np.zeros((3,4),np.float32))
    np.testing.assert_array_equal(M.forward(zero,x)[:,:,1:],M.forward(random,x)[:,:,1:])
    np.testing.assert_array_equal(zero['semantic.w'],random['semantic.w'])


def test_zero_initializer_rejects_shared_nonlinear_or_nondiagnostic_use(tmp_path):
    with pytest.raises(ValueError,match='linear'):T.initial_parameters(0,32,True,'v3','zero')
    with pytest.raises(ValueError,match='unknown'):T.initial_parameters(0,0,True,'v3','guess')
    with pytest.raises(ValueError,match='diagnostic'):
        T.train(tmp_path/'not-opened',tmp_path/'not-written',benefit_initialization='zero',width=0,benefit_only=True)
    assert not (tmp_path/'not-written').exists()


def test_gate_requires_every_seed_retention_and_reproduced_control():
    from wolfsymb_neural.learning.initialization_probe import gate
    fits=[{'arm':arm,'seed':seed,'final_new':{'mean_best_known_regret':0.005},
        'final_old':{'mean_best_known_regret':0.02},'prior_random_weights_identical':True}
        for arm in ('random','zero') for seed in (0,1,2)]
    assert gate(fits,[0,1,2],.01,.01)['passed']
    fits[-1]['final_new']['mean_best_known_regret']=.02
    assert not gate(fits,[0,1,2],.01,.01)['passed']
    fits[-1]['final_new']['mean_best_known_regret']=.005;fits[-1]['final_old']['mean_best_known_regret']=.04
    assert not gate(fits,[0,1,2],.01,.01)['passed']
    fits[-1]['final_old']['mean_best_known_regret']=.02;fits[0]['prior_random_weights_identical']=False
    assert not gate(fits,[0,1,2],.01,.01)['passed']
    with pytest.raises(ValueError,match='incomplete'):gate(fits[:-1],[0,1,2],.01,.01)
    fits[0]['prior_random_weights_identical']=True
    renamed=[{**f,'arm':'reference' if f['arm']=='random' else 'candidate',
        'prior_reference_weights_identical':True} for f in fits]
    assert gate(renamed,[0,1,2],.01,.01,'reference','candidate')['passed']
