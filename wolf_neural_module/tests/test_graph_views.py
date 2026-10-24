from dataclasses import replace
from types import SimpleNamespace

import numpy as np
import pytest

from wolfsymb_neural.learning.graph_views import targets,panels,horizon_targets
from wolfsymb_neural.learning.search_diagnostics import GraphArchive
from wolfsymb_neural.search.native import available


def edge(source,target,ident):
    return {'source':source,'target':target,'action':SimpleNamespace(id=ident),'seconds':.001}


def test_graph_targets_include_first_action_and_allow_temporary_growth():
    edges=[edge('root','grow','a'),edge('grow','small','b'),edge('root','greedy','c'),edge('grow','root','cycle')]
    result=targets('root',edges,{'root':100,'grow':150,'small':10,'greedy':50})
    assert result['a']['q']==pytest.approx(.12)
    assert result['a']['steps']==2 and result['a']['terminal_cost']==10
    assert result['c']['q']==pytest.approx(.51)
    assert 'unexecuted' not in result


def test_graph_work_cost_can_prefer_stopping_and_cycles_do_not_improve_value():
    result=targets('a',[edge('a','b','x'),edge('b','a','y')],{'a':100,'b':100})
    assert result['x']['q']==pytest.approx(1.01) and result['x']['steps']==1


def test_horizons_include_selected_action_and_keep_a_single_witness():
    edges=[edge('root','grow','a'),edge('grow','small','b'),edge('root','greedy','c'),edge('grow','root','cycle')]
    costs={'root':100,'grow':150,'small':10,'greedy':50}
    values=horizon_targets('root',edges,costs)
    assert values[1]['a']['q']==pytest.approx(1.51)
    assert values[1]['a']['witness_actions']==['a']
    assert values[2]['a']['q']==pytest.approx(.12)
    assert values[2]['a']['witness_actions']==['a','b']
    assert values[8]['a']['steps']==2 and values[8]['a']['endpoint']=='small'
    assert 'unexecuted' not in values[8]
    # Graph edge ordering cannot change a tie's witness.
    assert horizon_targets('root',list(reversed(edges)),costs)==values
    with pytest.raises(ValueError):horizon_targets('root',edges,costs,horizons=(0,))


def test_horizon_work_objective_does_not_mix_terminal_and_step_minima():
    edges=[edge('root','middle','a'),edge('middle','best','b')]
    values=horizon_targets('root',edges,{'root':100,'middle':50,'best':49.5})
    assert values[2]['a']['steps']==1 and values[2]['a']['terminal_cost']==50
    assert values[2]['a']['q']==pytest.approx(.51)


def test_validation_graphs_cannot_supply_mined_intermediate_training():
    with pytest.raises(ValueError,match='TRAIN'):list(panels(None,{'split':'validation'}))


@pytest.mark.skipif(not available(),reason='optional native teachers')
def test_real_checked_graph_panels_keep_mask_domain_and_family(tmp_path):
    from wolfsymb_neural import kernel
    from wolfsymb_neural.contracts import Budget
    from wolfsymb_neural.garden.store import GardenStore
    from wolfsymb_neural.learning import controller_data as D
    from wolfsymb_neural.learning.reversible import seeds
    row=next(seeds(1));budget=Budget(seconds=1,catalogue='v3',max_actions=24,max_states=12,max_candidates=8,max_subsets=4,max_depth=5)
    arrays,metadata,record=D.matched(row,budget=budget,panel_size=8,maximum=64)
    with GardenStore(tmp_path) as store:assert store.admit(record)
    with GraphArchive(tmp_path) as archive:
        graph=archive.graph(record['family']['id']);views=list(panels(archive,graph,panel_size=32,per_family=2))
    assert views
    for values,case in views:
        assert case['split']=='train' and case['component']==row['component']
        assert values['mask'].sum()>=2 and np.any(values['mask']==0)
        assert len(values['mask'])==32 and values['x'].shape==(32,413)
        assert case['provenance']['label_scope']=='observed_graph_only'


@pytest.mark.skipif(not available(),reason='optional native teachers')
def test_intermediate_view_over_existing_view_keeps_unique_case_identities(tmp_path):
    from wolfsymb_neural.contracts import Budget
    from wolfsymb_neural.learning import controller_data as D
    from wolfsymb_neural.learning.reversible import seeds
    from wolfsymb_neural.learning.graph_views import prepare
    from wolfsymb_neural.data import owned_extensions as X
    partition={'records':[{'family':r,'split':'train','component':c[7:]} for r,c in X.RECIPES.values() if r]}
    row=X.row(next(X.descriptors(partition)))
    budget=Budget(seconds=1,catalogue='v3',max_actions=64,max_states=128,max_candidates=8,max_subsets=8,max_depth=8)
    source=tmp_path/'base';one=tmp_path/'one';two=tmp_path/'two'
    D.prepare([row],source,budget=budget,panel_size=12,maximum=64,workers=1)
    first=prepare(source,one,per_family=2,seconds=10)
    assert first['derived_train_decisions']>0
    second=prepare(one,two,per_family=2,seconds=10)
    assert second['derived_train_decisions']==0
    assert len({r['id'] for r in second['cases']})==len(first['cases'])==len(second['cases'])
    assert {r['id']:r['tensors'] for r in first['cases']}=={r['id']:r['tensors'] for r in second['cases']}
