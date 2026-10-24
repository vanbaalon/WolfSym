import numpy as np
import pytest
from wolfsymb_neural import kernel, Budget
from wolfsymb_neural.contracts import Action
from wolfsymb_neural.learning.control_views import inverse_targets, path_to
from wolfsymb_neural.learning import controller as M, model
from wolfsymb_neural.learning.features import encode, Shape, batch
from wolfsymb_neural.learning.training import losses


def test_inverse_control_keeps_unknown_masked_and_feasible_sibling_bounds():
    a=Action('a'*64,'a'*64,'factor');b=Action('a'*64,'a'*64,'cancel');c=Action('a'*64,'a'*64,'expand')
    arrays={'mask':np.array([1,1,0],np.float32),'benefit':np.zeros(3,np.float32),
            'steps':np.zeros(3,np.float32),'ns2_benefit':np.zeros(3,np.float32),'x':np.zeros((3,412),np.float32)}
    first={'id':'e1','source':'root','target':'grow','action':a}
    finish={'id':'e2','source':'grow','target':'end','action':b}
    other={'id':'e3','source':'root','target':'other','action':b}
    graph={'costs':{'root':100,'grow':120,'end':10,'other':50},'edges':[first,finish,other]}
    result=inverse_targets(arrays,[a.to_dict(),b.to_dict(),c.to_dict()],graph,'root',[first,finish])
    np.testing.assert_array_equal(result['mask'],[1,1,0])
    np.testing.assert_allclose(result['benefit'][:2],[.9,.5])
    assert result['steps'][0]==2 and arrays['benefit'][0]==0
    assert path_to('root','end',graph['edges'],2)==(first,finish)
    assert path_to('end','root',graph['edges'],2) is None


def test_original_ns_s_can_use_identical_controller_objective():
    from wolfsymb_neural.actions import enumerate_actions
    expr=kernel.parse('x^2+2*x+1');budget=Budget(catalogue='v2',max_candidates=1,max_subsets=1)
    actions,_=enumerate_actions(expr,budget=budget);actions=actions[:2]
    b=batch([encode(expr,actions,shape=Shape(nodes=16,actions=2,variables=2),budget=budget)])
    b.update(mask=np.ones((1,2),np.float32),benefit=np.array([[.5,0]],np.float32),
        ns2_benefit=np.array([[.49,-.01]],np.float32),cost_mask=np.ones((1,2),np.float32),
        log_seconds=np.zeros((1,2),np.float32),censored=np.zeros((1,2),np.float32))
    p=model.initialize(0);out=model.forward(p,b)
    predictions=np.stack((out['policy'],out['cost'][:,:,0],np.broadcast_to(out['stop'][:,None],(1,2))),axis=-1)
    expected=M.loss(p,b,predictions=predictions,semantic_weight=0)
    np.testing.assert_allclose(losses(p,b,objective='matched_controller'),expected)
    assert np.isfinite(expected)
    with pytest.raises(ValueError):losses(p,b,objective='arbitrary')
