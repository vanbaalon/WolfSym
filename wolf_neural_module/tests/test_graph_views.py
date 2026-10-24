from dataclasses import replace
from types import SimpleNamespace

import numpy as np
import pytest

from wolfsymb_neural.learning.graph_views import targets,panels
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
