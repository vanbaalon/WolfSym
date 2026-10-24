import copy
import numpy as np
import pytest
from wolfsymb_neural import Budget, kernel
from wolfsymb_neural.learning import mined_recipes as R
from wolfsymb_neural.learning.search_diagnostics import replay_guarded
from wolfsymb_neural.search.native import available
from wolfsymb_neural.serialization import digest_json


def library(scope='root'):
    steps=[{'operation':op,'inner_op':'','coeff_op':'','scope':scope,'target_kind':'mul'} for op in ('expand','cancel')]
    p={'id':digest_json(steps),'steps':steps,'examples':[{'split':'train'}]}
    body={'schema':R.VERSION,'patterns':[p]}
    return {**body,'id':digest_json(body)}


def test_library_is_data_only_and_rejects_held_examples():
    lib=library();R.validate_library(lib)
    bad=copy.deepcopy(lib);bad['patterns'][0]['examples'][0]['split']='validation'
    bad.pop('id');bad['id']=digest_json(bad)
    with pytest.raises(ValueError,match='validation'):R.validate_library(bad)
    bad=library();bad['patterns'][0]['steps'][0]['operation']='eval'
    bad.pop('id');bad['id']=digest_json(bad)
    with pytest.raises(ValueError):R.validate_library(bad)


@pytest.mark.skipif(not available(),reason='native operations required')
@pytest.mark.parametrize('scope,text',[('root','(x^2-1)/(x-1)'),('subtree','z+(x^2-1)/(x-1)')])
def test_mined_local_primitives_replay_and_obey_resource_limits(scope,text):
    lib=library(scope);expr=kernel.parse(text)
    b=Budget(seconds=2,catalogue='v2',max_actions=8,max_candidates=16,max_subsets=4,max_depth=4)
    result=R.search(expr,lib,budget=b)
    replay_guarded(result)
    assert result['result']['stats']['actions_attempted']<=8
    assert result['result']['stats']['max_depth_reached']<=2
    zero=R.search(expr,lib,budget=Budget(seconds=0,catalogue='v2'))
    assert zero['result']['trace']==[] and zero['result']['stats']['actions_attempted']==0
    one=R.search(expr,lib,budget=Budget(seconds=2,catalogue='v2',max_actions=1,max_candidates=16))
    assert one['result']['stats']['actions_attempted']<=1
    replay_guarded(one)


def test_dynamic_selector_is_safe_and_train_only(tmp_path):
    lib=library();selector=R.Selector(lib,np.zeros((1,97,2),np.float32))
    selector.save(tmp_path,{'split':'train'})
    assert R.Selector.load(tmp_path,lib).rank(kernel.parse('x+y'),[lib['patterns'][0]['id']],1)==(lib['patterns'][0]['id'],)
    with pytest.raises(ValueError,match='train-only'):R.fit(lib,[{'split':'validation'}])
    m=tmp_path/'checkpoint.json';m.write_text(m.read_text().replace('"features": "arithmetic-relations/4"','"features": "wrong"'))
    with pytest.raises(ValueError):R.Selector.load(tmp_path,lib)


@pytest.mark.skipif(not available(),reason='native operations required')
def test_recipe_preserves_a_guard_absent_from_the_expression():
    expr=kernel.parse('(x^2-1)/(x-1)');guard=kernel.parse('z')
    condition={'kind':'nonzero','digest':kernel.digest(guard),'expression':kernel.text(guard),'expression_cbor':kernel.encode(guard)}
    result=R.search(expr,library(),budget=Budget(seconds=2,catalogue='v2'),conditions=(condition,))
    replay_guarded(result)
    assert condition in result['result']['conditions']
