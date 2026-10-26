from copy import deepcopy
from dataclasses import asdict
import numpy as np
import pytest
from wolfsymb_neural import kernel,Budget
from wolfsymb_neural.learning import contrast_coverage as C,controller_data as D,root_holdout as H
from wolfsymb_neural.learning.checkpoint import sha,read_tensors
from wolfsymb_neural.learning.performance import save
from wolfsymb_neural.serialization import digest_json
from wolfsymb_neural.search.native import available
from test_typed_coverage import store,lineage
from test_clean_fit import fixture
from test_fresh_confirmation import inputs


def test_evaluation_only_loader_rejects_top_level_case_and_provenance_markers(tmp_path):
    case,_=store(tmp_path,'c'*64)
    for place in ('manifest','case','provenance'):
        row=deepcopy(case);m={'schema':D.VERSION,'identity':{'features':'arithmetic-relations/5'},'cases':[row]}
        target=m if place=='manifest' else row if place=='case' else row['provenance']
        target['evaluation_only']=True;m['id']=digest_json(m);save(tmp_path/'dataset.json',m)
        with pytest.raises(ValueError,match='evaluation-only'):D.load(tmp_path)
        data,_=D.load(tmp_path,allow_evaluation=True,require_clean_teacher=True)
        assert len(data['train']['x'])==1


def test_fitting_view_skips_old_held_files_and_preserves_bounds_and_new_masks(tmp_path):
    originals,partition,fold,_=fixture();base=tmp_path/'base';new=tmp_path/'new'
    train=next(c for c in originals if fold['case_roles'][c['id']]=='train')
    held=next(c for c in originals if fold['case_roles'][c['id']]=='validation')
    old,_=store(base,train['id']);old.update(provenance=train['provenance'],component=train['component'])
    missing={**held,'tensors':{'sha256':'missing','shapes':{}},'artifact_directory':'/not-read-held'}
    bm={'schema':D.VERSION,'identity':{'features':'arithmetic-relations/5'},'cases':[old,missing]};bm['id']=digest_json(bm);save(base/'dataset.json',bm)
    extra,_=store(new,'e'*64);extra.update(provenance=train['provenance'],component=train['component'])
    nm={'schema':D.VERSION,'identity':{'features':'arithmetic-relations/5'},'cases':[extra]};nm['id']=digest_json(nm);save(new/'dataset.json',nm)
    for hidden in (True,False):
        out=tmp_path/str(hidden);manifest=C.fit_view(base,new,out,fold,hidden)
        data,_=D.load(out/'fit-view',require_clean_teacher=True);parts,_=H.apply(data,manifest)
        assert len(parts['validation']['x'])==0 and len(parts['train']['x'])==2
        assert manifest['root_holdout']['roots']==fold['roots']
        assert parts['train']['mask'][1].sum()==(0 if hidden else 3)
        assert parts['train']['witness_floor_mask'][1].sum()==0
    assert sha(new/'cases'/('e'*64+'.safetensors'))==extra['tensors']['sha256']
    pytest.importorskip('mlx.core')
    from wolfsymb_neural.learning import controller_training as T,controller as M
    out=tmp_path/'False'
    report=T.train(out/'fit-view',tmp_path/'fit',seed=0,width=0,epochs=1,batch_size=8,seconds=20,
        diagnostic=True,root_holdout=True,require_clean_teacher=True,benefit_only=True,conditional=True)
    assert report['executed_steps']==1 and report['selected_on']=='train'
    with pytest.raises(ValueError,match='diagnostic fitting'):M.ControllerPolicy(tmp_path/'fit')
    with pytest.raises(ValueError,match='independent validation'):
        T.train(out/'fit-view',tmp_path/'normal',width=0,epochs=1,seconds=20)


def test_fresh_shortages_remain_excluded_without_relaxing_default_gate():
    from wolfsymb_neural.learning import fresh_confirmation as E
    rows,index,base,families,partition=inputs()
    group=next(g['canonical_component'] for g in partition['groups'] if g['inner_split']=='fit')
    blocked=[r['renaming'] for r in index.values() if r['descriptor']['component']==group]
    with pytest.raises(ValueError,match='insufficient'):E.select(rows,index,base,families,partition,identity={},protected_keys=blocked)
    cohort=E.select(rows,index,base,families,partition,identity={},protected_keys=blocked,allow_shortages=True)
    assert cohort['shortages']=={group:2} and all(c['component']!=group for c in cohort['cases'])


@pytest.mark.skipif(not available('v3'),reason='native catalogue required')
def test_queries_filter_held_before_decoding_and_select_unobserved_real_operands(tmp_path):
    from wolfsymb_neural.learning import path_context as P
    b=Budget(seconds=2,catalogue='v3',max_depth=8,max_actions=512,max_states=128,max_candidates=8,max_subsets=8,max_terms=20000)
    expr=kernel.parse('(x^2-1)/(x-1)+(y^2-1)/(y-1)');context=P.capture(expr,None,kernel.conditions(expr,b),b,{})
    row={'id':'c'*64,'component':'g','split':'train','expression_cbor':kernel.encode(expr),'path_context':context,
        'conditions':kernel.conditions(expr,b),'provenance':{'source_root_id':'r','teacher_lineage':lineage()}}
    held={**row,'id':'d'*64,'expression_cbor':'never-decode','provenance':{**row['provenance'],'source_root_id':'held'}}
    view={'root_holdout':{'roots':{'r':'train','held':'validation'},'case_roles':{}},'cases':[]}
    selected,_=C.fitting_queries(view,[{'row':held},{'row':row}],b,10,3)
    assert len(selected)==1 and selected[0]['source_root']=='r'
    a=next(a for a in context['actions'] if a['id']==selected[0]['action'])
    role=selected[0]['signature'][-1]
    assert a['operation'] not in ('num','den') or role.endswith('rational')
    assert selected==C.fitting_queries(view,[{'row':row},{'row':held}],b,10,3)[0]
    from wolfsymb_neural.learning.failure_coverage import _pin
    _pin(tmp_path/'plan.json',selected);_pin(tmp_path/'plan.json',selected)
