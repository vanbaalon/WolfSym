from types import SimpleNamespace

import numpy as np
import pytest

from wolfsymb_neural.learning.inverse_control import reversible_path
from wolfsymb_neural.learning.controller import loss


def edge(a,b,ident):
    return {'source':a,'target':b,'id':ident,'action':SimpleNamespace(id=ident),'seconds':.001}


def test_inverse_eligibility_requires_reverse_construction_not_just_forward_trace():
    graph={'root':'a','costs':{'a':100,'b':10},'edges':[edge('a','b','forward')]}
    assert reversible_path(graph) is None
    graph['edges'].append(edge('b','a','reverse'))
    path=reversible_path(graph)
    assert [e['id'] for e in path['simplification']]==['forward']
    assert [e['id'] for e in path['construction']]==['reverse']


def test_every_step_of_multistep_control_requires_its_own_checked_reverse():
    graph={'root':'a','costs':{'a':100,'b':150,'c':10},'edges':[
        edge('a','b','ab'),edge('b','c','bc'),edge('c','b','cb')]}
    assert reversible_path(graph) is None
    graph['edges'].append(edge('b','a','ba'))
    path=reversible_path(graph)
    assert [e['id'] for e in path['construction']]==['cb','ba']


def batch():
    return {'mask':np.array([[1,0]],np.float32),'benefit':np.array([[.4,0]],np.float32),
        'ns2_benefit':np.array([[.39,0]],np.float32),'policy_candidates':np.ones((1,2),np.float32),
        'demonstration':np.array([[1,0]],np.float32)}


def test_demonstration_policy_learns_without_inventing_unknown_value_labels():
    b=batch();flat=np.zeros((1,2,3),np.float32);better=flat.copy();better[0,0,0]=.1
    before=loss({},b,predictions=flat,mode='imitation',components='policy_only')
    after=loss({},b,predictions=better,mode='imitation',components='policy_only')
    assert before==pytest.approx(np.log(2)) and after<before
    b['benefit'][0,1]=1000;b['ns2_benefit'][0,1]=-1000
    assert loss({},b,predictions=better,mode='imitation',components='policy_only')==after
    assert np.array_equal(b['mask'],[[1,0]]) and np.array_equal(b['demonstration'],[[1,0]])


def test_empty_demonstrations_are_masked_not_stop_targets():
    b=batch();b['demonstration'].fill(0)
    assert loss({},b,predictions=np.zeros((1,2,3),np.float32),mode='imitation',components='policy_only')==0


def test_owned_scramble_controls_are_reproducible_and_one_ancestry():
    from wolfsymb_neural.learning import inverse_seeds as S
    rows=list(S.seeds(5))
    assert len({r['component'] for r in rows})==1
    assert all(r==S.regenerate(r['provenance']) for r in rows)
    assert all(r['provenance']['control']=='verified_inverse_scramble' and r['split']=='train' for r in rows)


def test_imitation_numpy_mlx_parity_and_finite_nonzero_gradients():
    mx=pytest.importorskip('mlx.core');b=batch();values=np.zeros((1,2,3),np.float32)
    reference=loss({},b,predictions=values,mode='imitation',components='policy_only')
    accelerated={k:mx.array(v) for k,v in b.items()}
    fn=lambda p:loss({},accelerated,predictions=p,xp=mx,mode='imitation',components='policy_only')
    value,gradient=mx.value_and_grad(fn)(mx.array(values));mx.eval(value,gradient)
    assert float(value)==pytest.approx(reference,abs=1e-5)
    assert np.isfinite(np.asarray(gradient)).all() and np.linalg.norm(np.asarray(gradient))>0
