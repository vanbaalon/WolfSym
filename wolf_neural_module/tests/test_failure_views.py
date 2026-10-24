from dataclasses import replace
import pytest

from wolfsymb_neural import kernel
from wolfsymb_neural.learning import controller_data as D
from wolfsymb_neural.learning.failure_coverage import matched_views
from wolfsymb_neural.serialization import digest_json
from wolfsymb_neural.search.native import available


@pytest.mark.skipif(not available(),reason='optional checked native teachers')
def test_paired_views_keep_sampler_ancestries_validation_and_root_binding(tmp_path):
    rows=list(D.contrast_seeds(2));held={**rows[-1],'id':'b'*64,'component':'held-control','split':'validation',
        'expression_cbor':kernel.encode(kernel.parse('x/(x+1)+3/(x+2)'))}
    base=tmp_path/'base';extra=tmp_path/'extra'
    limits=replace(D.DEFAULT,catalogue='v3',seconds=1,max_actions=8,max_candidates=4,max_subsets=4)
    D.prepare([*rows,held],base,budget=limits,panel_size=6,maximum=12,workers=1)
    new={**rows[0],'id':digest_json(['test-derived-panel',rows[0]['id']]),
         'provenance':{**rows[0]['provenance'],'student_root_id':rows[0]['id'],'teacher_allocation':'failure'}}
    D.augment(base,[new],extra,budget=limits,panel_size=6,maximum=12,workers=1)
    report=matched_views(base,extra,tmp_path/'views')
    assert report['replaced_panels']==1 and report['sampler_owner_positions_identical']
    _,a=D.load(tmp_path/'views/control');_,b=D.load(tmp_path/'views/failure')
    assert [(r['split'],r['component']) for r in a['cases']]==[(r['split'],r['component']) for r in b['cases']]
    assert [r for r in a['cases'] if r['split']=='validation']==[r for r in b['cases'] if r['split']=='validation']
    assert report==matched_views(base,extra,tmp_path/'views')
