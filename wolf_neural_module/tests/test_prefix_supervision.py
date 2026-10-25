from copy import deepcopy
from dataclasses import replace
import json
import pytest

from wolfsymb_neural import Budget,kernel
from wolfsymb_neural.actions import execute,domain_digest
from wolfsymb_neural.check import verify,domain_conditions
from wolfsymb_neural.contracts import Action,ActionArguments,ACTION_V3,SimplifyResult,Statistics,Step,Goal
from wolfsymb_neural.errors import VerificationError
from wolfsymb_neural.learning import path_context as C,teacher_lineage as L,prefix_supervision as S
from wolfsymb_neural.learning import inner_partition as P,route_bounds as R,controller_data as D
from wolfsymb_neural.learning.decision_pilot import write_checked
from wolfsymb_neural.learning.checkpoint import sha,write_tensors
from wolfsymb_neural.learning.arithmetic import contract
from wolfsymb_neural.search.native import available
from wolfsymb_neural.serialization import digest_json


def source(kind='deterministic_b2'):
    return {'kind':kind,'checkpoint':'a'*64 if kind=='legacy_r7' else None,'path':'observations/fixture.json.gz','sha256':'b'*64}


def test_teacher_lineage_stays_tainted_after_merging_candidate_nominations(tmp_path):
    clean=L.make('partition',[source()]);L.validate(clean,require_clean=True)
    mixed=L.make('partition',[source(),source('legacy_r7')])
    with pytest.raises(ValueError,match='legacy teacher'):L.validate(mixed,require_clean=True)
    action={'source':'s','target':'t','operation':'factor'}
    def item(e):return {'row':{'id':'same','component':'g','provenance':{}},'budget':{},
        'candidates':[{'trace':[{'action':action}],'evidence':{}}],'sources':[e], 'growth_first':False,'prefix_index':1}
    a=item(source());b=item(source('legacy_r7'))
    deterministic=S.registry([deepcopy(a)],{'id':'partition'},8)
    engineering=S.registry([a,b],{'id':'partition'},8)
    L.validate_case(deterministic[0]['row'],require_clean=True)
    with pytest.raises(ValueError,match='legacy teacher'):L.validate_case(engineering[0]['row'],require_clean=True)
    manifest={'schema':D.VERSION,'identity':{'features':contract('v3')[0]},'cases':[{
        'id':'c'*64,'component':'g','split':'train','provenance':{'teacher_lineage':mixed}}]}
    manifest['id']=digest_json(manifest);(tmp_path/'dataset.json').write_text(json.dumps(manifest))
    assert D.load(tmp_path)[0]=={}
    with pytest.raises(ValueError,match='legacy teacher'):D.load(tmp_path,require_clean_teacher=True)
    manifest['cases'][0]['provenance']={};manifest.pop('id');manifest['id']=digest_json(manifest)
    (tmp_path/'dataset.json').write_text(json.dumps(manifest))
    with pytest.raises(ValueError,match='lineage is required'):D.load(tmp_path,require_clean_teacher=True)
    fake=source();fake['checkpoint']='a'*64
    with pytest.raises(ValueError,match='carries a checkpoint'):L.make('partition',[fake])
    with pytest.raises(ValueError,match='unresolved raw teacher'):S.lineage_source({'strategy':'b2','model_digest':'a'*64},'p','b'*64,'a'*64)


def fixture():
    roots=[{'id':str(i),'component':f'group-{i}','split':'train','provenance':{'external_expression_used':False}} for i in range(16)]
    partition=P.freeze(roots,{},identity={});parent=P.select(roots,partition,'fit')[0]
    expr=kernel.parse('(x^2-1)/(x-1)+(y^2-1)/(y-1)')
    budget=Budget(seconds=10,catalogue='v3',max_depth=2,max_actions=64,max_candidates=16,max_subsets=8)
    guards=kernel.conditions(expr,budget);current=expr;steps=[]
    for name in ('x','y'):
        target=kernel.parse(f'({name}^2-1)/({name}-1)')
        action=Action(kernel.digest(current),kernel.digest(target),'cancel',ACTION_V3,ActionArguments(),domain_digest(current,guards,budget))
        current=execute(current,action,budget=budget,conditions=guards);steps.append(Step(action,kernel.digest(current)))
    result=SimplifyResult(current,tuple(steps),kernel.ws.leaf_count(expr),kernel.ws.leaf_count(current),verify(expr,current,budget=budget),
        domain_conditions(expr,current,budget),Statistics(),'fixture',Goal(),'b2',False,kernel.encode(expr),kernel.digest(expr),budget)
    return {**parent,'expression_cbor':kernel.encode(expr),'conditions':guards},result.to_dict(),partition,budget


@pytest.mark.skipif(not available('v3'),reason='native path contexts optional')
def test_prefix_targets_crop_depth_and_replay_context_without_injecting_moves(tmp_path):
    root,document,partition,budget=fixture();study=replace(budget,max_depth=1,seconds=30)
    items=list(S.prefixes(root,document,source(),partition,study));assert len(items)==2
    assert all(len(c['trace'])==1 for item in items for c in item['candidates'])
    assert items[0]['candidates'][0]['after']!=document['complexity_after']
    assert items[1]['row']['path_context']['recent']
    assert items[1]['row']['provenance']['source_root_id']==root['id']
    P.role(items[1]['row'],partition)
    for item in S.registry(items,partition,8):
        row=item['row'];limits=Budget(**item['budget'])
        raw,_=C.enumerate_panel(row,limits);assert raw
        result=R.admit(row,item['candidates'][0],partition,limits,{})
        assert result['status']=='checked'
        proof=result['proof'];arrays,case=R.pack_panel(row,[proof],partition,limits,panel_size=12)
        assert case['path_context']['id']==proof['path_context_id']
        path=tmp_path/'routes'/(proof['id']+'.json.gz');write_checked(path,{'proof':proof})
        case['route_proofs']=[{'id':proof['id'],'sha256':sha(path)}]
        R.validate_case(case,tmp_path,arrays)
        broken=deepcopy(case);broken['path_context']['recent']=[]
        if broken['path_context']!=case['path_context']:
            with pytest.raises(ValueError,match='context identity'):R.validate_case(broken,tmp_path,arrays)
        tensor=tmp_path/'cases'/(case['id']+'.safetensors');write_tensors(tensor,arrays)
        case['tensors']={'sha256':sha(tensor),'shapes':{k:list(v.shape) for k,v in arrays.items()}}
        manifest={'schema':D.VERSION,'identity':{'features':contract('v3')[0]},'cases':[case]};manifest['id']=digest_json(manifest)
        (tmp_path/'dataset.json').write_text(json.dumps(manifest));assert 'train' in D.load(tmp_path,require_clean_teacher=True)[0]
    bad=deepcopy(items[1]['row']);bad['path_context']['recent']=['f'*64]
    body=dict(bad['path_context']);body.pop('id');bad['path_context']['id']=digest_json(body)
    with pytest.raises(VerificationError,match='stale recent'):C.enumerate_panel(bad,Budget(**items[1]['budget']))
    with pytest.raises(VerificationError,match='resource limits'):C.enumerate_panel(items[1]['row'],replace(study,max_depth=2))


@pytest.mark.skipif(not available('v3'),reason='native path contexts optional')
def test_path_prefixes_can_form_unguided_contrasts_with_the_same_context():
    root,document,partition,budget=fixture()
    item=S.registry(list(S.prefixes(root,document,source(),partition,replace(budget,seconds=30))),partition,8)[-1]
    row=item['row'];row={**row,'required_panel_actions':[item['candidates'][0]['trace'][0]['action']],'panel_action_limit':3}
    arrays,case,_=D.matched(row,budget=replace(budget,seconds=2,max_depth=8),panel_size=12,maximum=192)
    assert case['path_context']==row['path_context']
    assert row['required_panel_actions'][0] in case['actions']
    assert not any(o.get('guided_actions') for o in case['observations'])
    assert not arrays['mask'][len(case['actions']):].any()
