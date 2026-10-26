from copy import deepcopy
from dataclasses import replace
import os
import numpy as np
import pytest

from wolfsymb_neural.learning import root_holdout as H,inner_partition as P,teacher_lineage as L
from wolfsymb_neural.learning import controller as M,controller_data as D
from wolfsymb_neural.serialization import digest_json
from wolfsymb_neural.search.native import available


def test_large_frozen_view_pin_reuses_metadata_without_relaxing_small_json_limits(tmp_path):
    from wolfsymb_neural.learning.failure_coverage import _pin
    from wolfsymb_neural.serialization import load_json
    path=tmp_path/'view.json';body={'metadata':'x'*(9<<20)}
    _pin(path,body);_pin(path,body)
    with pytest.raises(ValueError,match='JSON exceeds'):load_json(path)
    assert load_json(path,max_bytes=128<<20)==body
    with pytest.raises(ValueError,match='configuration changed'):_pin(path,{'metadata':'different'})
    assert load_json(path,max_bytes=128<<20)==body


def fixture():
    roots=[{'id':str(i),'component':f'g-{i}','split':'train','provenance':{'external_expression_used':False}}
           for i in range(16)]
    partition=P.freeze(roots,{},identity={});parents=P.select(roots,partition,'fit')[:8];cases=[]
    for parent in parents:
        for index in range(2):
            cases.append({**parent,'id':digest_json([parent['id'],index]),'tensors':{},
                'path_context':{'source':digest_json(['state',parent['id'],index])},
                'provenance':{**parent['provenance'],'source_root_id':parent['id'],
                    'teacher_lineage':L.make(partition['id'],[{'kind':'deterministic_b2','checkpoint':None,
                        'path':'fixture.json.gz','sha256':'a'*64}])}})
    fold=H.freeze(cases,partition)
    data={'train':{'x':np.arange(len(cases),dtype=np.float32)[:,None], 'mask':np.ones((len(cases),1),np.float32)}}
    return cases,partition,fold,data


def test_root_folds_keep_prefixes_and_global_roles_and_reject_crossings():
    cases,partition,fold,data=fixture()
    assert fold==H.freeze(cases,partition)
    assert len(fold['roots'])==8 and list(fold['roots'].values()).count('validation')==2
    split,rows=H.apply(data,{'cases':cases,'root_holdout':fold})
    roots={s:{r['provenance']['source_root_id'] for r in v} for s,v in rows.items()}
    assert not roots['train'] & roots['validation']
    assert len(split['train']['x'])==12 and len(split['validation']['x'])==4
    assert all(r['split']=='train' for v in rows.values() for r in v)
    bad=deepcopy(cases);bad[0]['provenance']['source_root_id']=next(r for r,v in fold['roots'].items() if v!=fold['case_roles'][bad[0]['id']])
    with pytest.raises(ValueError,match='prefix crossed'):H.apply(data,{'cases':bad,'root_holdout':fold})
    bad=deepcopy(cases);other=next(c for c in bad if fold['case_roles'][c['id']]!=fold['case_roles'][bad[0]['id']])
    other['path_context']['source']=bad[0]['path_context']['source']
    with pytest.raises(ValueError,match='full state crosses'):H.freeze(bad,partition)
    held=deepcopy(cases);held[0]['split']='validation'
    with pytest.raises(ValueError,match='outer validation'):H.apply(data,{'cases':held,'root_holdout':fold})
    changed=deepcopy(fold);first=next(iter(changed['roots']));changed['roots'][first]='changed'
    with pytest.raises(ValueError,match='partition identity'):H.apply(data,{'cases':cases,'root_holdout':changed})


@pytest.mark.skipif(not available('v3'),reason='native data teachers optional')
@pytest.mark.parametrize('sampler',['ancestry_uniform','mechanism_uniform','uniform'])
@pytest.mark.parametrize('benefit_initialization',['random','zero'])
def test_benefit_only_diagnostic_resume_preserves_frozen_heads_and_cannot_guide_search(tmp_path,sampler,benefit_initialization):
    if os.environ.get('MLX_ENABLE_TF32')!='0':pytest.skip('float32 preflight required')
    pytest.importorskip('mlx.core')
    from wolfsymb_neural.learning.controller_training import train
    rows=list(D.contrast_seeds(3));held={**rows[-1],'id':'b'*64,'component':'held','split':'validation'}
    for row in [*rows,held]:
        row['provenance']={**row['provenance'],'descriptor':{'schema':'test-constructor/1','kind':'legacy',
            'family':'contrast','component':row['component']}}
    dataset=tmp_path/'data';D.prepare([*rows[:2],held],dataset,
        budget=replace(D.DEFAULT,catalogue='v3',seconds=2,max_actions=4,max_candidates=2,max_subsets=2),
        panel_size=3,maximum=8,workers=1)
    options=dict(seed=3,width=0,epochs=2,batch_size=1,seconds=30,diagnostic=True,benefit_only=True,
                 conditional=True,semantic_weight=0,objective='ns2',sampler=sampler,benefit_initialization=benefit_initialization)
    train(dataset,tmp_path/'full',**options)
    assert train(dataset,tmp_path/'resume',max_steps=1,**options)['status']=='checkpointed'
    train(dataset,tmp_path/'resume',**options)
    full,_=M.load(tmp_path/'full');resumed,_=M.load(tmp_path/'resume');initial=M.initialize(3,0,True,'v3')
    for key in full:np.testing.assert_array_equal(full[key],resumed[key])
    with pytest.raises(ValueError,match='configuration differs'):
        train(dataset,tmp_path/'resume',**{**options,'benefit_initialization':'zero' if benefit_initialization=='random' else 'random'})
    np.testing.assert_array_equal(full['input.w'][:,1:],initial['input.w'][:,1:])
    np.testing.assert_array_equal(full['input.b'][1:],initial['input.b'][1:])
    np.testing.assert_array_equal(full['semantic.w'],initial['semantic.w'])
    assert not np.array_equal(full['input.w'][:,0],initial['input.w'][:,0])
    with pytest.raises(ValueError,match='diagnostic fitting'):M.ControllerPolicy(tmp_path/'full')
