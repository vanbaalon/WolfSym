import numpy as np
import pytest
from dataclasses import replace
import json

from wolfsymb_neural.learning.data_yield import panel_metrics
from wolfsymb_neural.learning import controller_data as D, data_yield as Y
from wolfsymb_neural.data import owned_extensions as X
from wolfsymb_neural.search.native import available


def test_useful_panel_yield_masks_unknown_targets_and_counts_censoring():
    arrays = {'mask': np.array([1, 0, 1, 1]), 'ns2_benefit': np.array([.1, np.nan, .2, .2]),
              'steps': np.array([1, 8, 2, 3]), 'censored': np.array([0, 1, 0, 0])}
    assert panel_metrics(arrays) == {'known_actions': 3, 'panel_slots': 4, 'informative_panels': 1,
                                     'known_multistep_actions': 2, 'censored_cost_actions': 1}
    arrays['ns2_benefit'][[0, 2, 3]] = .1
    assert panel_metrics(arrays)['informative_panels'] == 0
    arrays['mask'][:] = 0
    assert panel_metrics(arrays)['informative_panels'] == 0
    arrays['mask'][1] = 1
    with pytest.raises(ValueError, match='nonfinite'): panel_metrics(arrays)


@pytest.mark.skipif(not available(),reason='native checked teacher')
def test_source_yield_and_scoped_audit_resume_detect_changed_graph(tmp_path):
    partition={'records':[{'family':r,'split':'train','component':c[7:]} for r,c in X.RECIPES.values() if r]}
    descriptor=next(d for d in X.descriptors(partition) if d['recipe']=='newton_residual' and d['stage']==0)
    directory=tmp_path/'dataset'
    D.prepare([X.row(descriptor)],directory,workers=1,panel_size=6,maximum=16,
              budget=replace(D.DEFAULT,catalogue='v3',seconds=1,max_actions=8,max_depth=3))
    report=Y.summarize(directory,tmp_path/'yield.json',constructor=X.VERSION)
    assert report['total']['admitted_panels']==1
    assert report['total']['teacher_cpu_seconds']>0
    assert report['new_independent_ancestry_claimed'] is False
    path=tmp_path/'audit.json'
    checked=Y.audit(directory,path,constructor=X.VERSION,seconds=10)
    assert checked['status']=='complete' and checked['regenerated_families']==1
    assert Y.audit(directory,path,constructor=X.VERSION,seconds=10)==checked
    from wolfsymb_neural.garden.store import GardenStore
    with GardenStore(directory/'garden') as store:
        with store.db:store.db.execute('UPDATE families SET provenance=?',(json.dumps({'corrupt':True}),))
    with pytest.raises(ValueError,match='identity changed'):Y.audit(directory,path,constructor=X.VERSION,seconds=10)


def test_scoped_acquisition_selection_includes_students_and_rejects_held_or_unknown(monkeypatch):
    original={'id':'original','split':'train','provenance':{'constructor_version':X.VERSION,'external_expression_used':False}}
    student={'id':'student','split':'train','provenance':{**original['provenance'],'student_segments':[{'trace':[]}]}}
    held={'id':'held','split':'validation','provenance':original['provenance']}
    monkeypatch.setattr(D,'load',lambda _:({}, {'cases':[original,student,held]}))
    assert Y._selected('unused',X.VERSION,['student'])[1]==[student]
    with pytest.raises(ValueError,match='TRAIN'):Y._selected('unused',X.VERSION,['held'])
    with pytest.raises(ValueError,match='identity'):Y._selected('unused',X.VERSION,['unknown'])
