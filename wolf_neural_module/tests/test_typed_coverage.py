from copy import deepcopy
from dataclasses import asdict
import numpy as np
import pytest

from wolfsymb_neural import kernel,Budget
from wolfsymb_neural.learning import typed_coverage as C,controller_data as D,path_context as P,teacher_lineage as L
from wolfsymb_neural.learning.checkpoint import write_tensors,sha
from wolfsymb_neural.learning.performance import save
from wolfsymb_neural.serialization import digest_json
from wolfsymb_neural.search.native import available


def lineage():
    return L.make('partition',[{'kind':'deterministic_b2','checkpoint':None,'path':'fixture','sha256':'a'*64}])


def store(directory,ident,component='focus',context=None):
    arrays={'x':np.ones((12,413),np.float32),**{k:np.zeros(12,np.float32) for k in (
        'mask','benefit','steps','ns2_benefit','cost_mask','censored','log_seconds')},
        'semantic_left':np.zeros(96,np.float32),'semantic_right':np.zeros(96,np.float32),
        'semantic_equal':np.array(1,np.float32),'semantic_mask':np.array(0,np.float32)}
    arrays['mask'][:3]=1;arrays['cost_mask'][:3]=1;arrays['benefit'][:3]=[.3,.2,.1]
    arrays['ns2_benefit'][:3]=[.28,.18,.08]
    path=directory/'cases'/(ident+'.safetensors');write_tensors(path,arrays)
    case={'id':ident,'component':component,'split':'train','provenance':{'source_root_id':'b'*64,
        'external_expression_used':False,'teacher_lineage':lineage()},'contrast_panel':{},
        'actions':[{'id':str(i),'source':'s','target':'s','operation':op} for i,op in enumerate(('factor','num','den'))],
        'observations':[],'tensors':{'sha256':sha(path),'shapes':{k:list(v.shape) for k,v in arrays.items()}}}
    if context:case['path_context']=context
    manifest={'schema':D.VERSION,'identity':{'features':'arithmetic-relations/5','budget':{'catalogue':'v3'}},'cases':[case]}
    manifest['id']=digest_json(manifest);save(directory/'dataset.json',manifest)
    return case,arrays


def test_composition_changes_only_new_return_labels_and_keeps_sources_immutable(tmp_path):
    base=tmp_path/'base';new=tmp_path/'new';old,old_arrays=store(base,'c'*64);extra,extra_arrays=store(new,'d'*64)
    checksum=sha(new/'cases'/('d'*64+'.safetensors'))
    C.compose(base,new,tmp_path/'control',hide_returns=True)
    C.compose(base,new,tmp_path/'labels',hide_returns=False)
    control,cm=D.load(tmp_path/'control',require_clean_teacher=True);labels,lm=D.load(tmp_path/'labels',require_clean_teacher=True)
    np.testing.assert_array_equal(control['train']['x'],labels['train']['x'])
    np.testing.assert_array_equal(control['train']['mask'][0],old_arrays['mask'])
    assert not control['train']['mask'][1].any() and labels['train']['mask'][1].sum()==3
    assert not control['train']['benefit'][1].any() and not control['train']['witness_floor_mask'][1].any()
    np.testing.assert_array_equal(control['train']['cost_mask'],labels['train']['cost_mask'])
    assert sha(new/'cases'/('d'*64+'.safetensors'))==checksum
    assert cm['cases'][1]['masked_source_case']==extra['id']


def test_relative_output_reaches_fit_with_module_relative_anchor_reference(tmp_path,monkeypatch):
    module=tmp_path/'module';module.mkdir();monkeypatch.chdir(tmp_path)
    save(module/'base-config.json',{'inputs':{}})
    save(module/'view.json',{'root_holdout':{'roots':{'root':'train'}}})
    save(module/'rows.json',[]);save(module/'anchors.json',{})
    config={'inputs':{key:{'path':name,'sha256':sha(module/name)} for key,name in (
        ('base_config','base-config.json'),('view','view.json'),('rows','rows.json'),('anchors','anchors.json'))},
        'teacher_budget':{},'maximum_panels':1,'focus_component':'focus','source_cases':['case'],
        'planned_panels':[{'source_case':'case','operand_role':'role','target_action_id':'action'}]}
    save(module/'config.json',config)
    monkeypatch.setattr(C,'plan',lambda *args:([{'source_case':'case','component':'focus','source_root':'root',
        'operand_role':'role','target_action':{'id':'action'},'row':{}}],[]))
    monkeypatch.setattr(D,'prepare',lambda *args,**kwargs:{'id':'new','cases':[]})
    monkeypatch.setattr(C,'compose',lambda base,new,out,**kwargs:save(out/'dataset.json',{}))
    def fit(module_path,directory,config_path,**kwargs):
        from wolfsymb_neural.serialization import load_json
        ref=load_json(config_path)['inputs']['anchors']['path']
        assert ref=='out/control/anchors/dataset.json' and (module_path/ref).exists()
        raise RuntimeError('fit reached')
    monkeypatch.setattr(C.F,'run',fit)
    with pytest.raises(RuntimeError,match='fit reached'):
        C.run(module,'module/out',module/'config.json')


@pytest.mark.skipif(not available('v3'),reason='native context catalogue optional')
def test_planner_uses_fit_only_and_preserves_polynomial_and_rational_operand_roles(tmp_path):
    b=Budget(seconds=2,catalogue='v3',max_depth=8,max_actions=512,max_states=128,max_candidates=8,max_subsets=8,max_terms=20000)
    expr=kernel.parse('(x^2-1)/(x-1)+(y^2-1)/(y-1)');guards=kernel.conditions(expr,b)
    context=P.capture(expr,None,guards,b,{'fixture':True});raw=context['actions']
    first=next(a for a in raw if a['operation']=='factor' and a['source']==a['target'])
    num=next(a for a in raw if a['operation']=='num' and a['arguments']['inner_op']=='factor' and a['source']==a['target'])
    case,_=store(tmp_path,'c'*64,context=context);case['actions']=[first,num];case['artifact_directory']=str(tmp_path)
    # This fixture has exactly two observed candidate slots.
    from wolfsymb_neural.learning.checkpoint import read_tensors
    path=tmp_path/'cases'/('c'*64+'.safetensors');arrays=read_tensors(path,case['tensors']['shapes']);arrays['mask'][2]=0
    write_tensors(path,arrays);case['tensors']['sha256']=sha(path)
    row={**case,'expression_cbor':kernel.encode(expr),'conditions':guards,'path_context':context}
    view={'cases':[case],'coverage_budget':asdict(b),'root_holdout':{'case_roles':{case['id']:'train'},'roots':{'b'*64:'train'}}}
    planned,_=C.plan(view,{case['id']:row},3,'focus')
    assert planned and all(p['target_action']['id'] in {a['id'] for a in raw} for p in planned)
    assert {p['operand_role'] for p in planned}=={'observed_operand_counterpart','proper_rational_operand'}
    held=deepcopy(view);held['root_holdout']['case_roles'][case['id']]='validation'
    assert C.plan(held,{},3,'focus')[0]==[]
    bad=deepcopy(row);bad['provenance']['source_root_id']='other'
    with pytest.raises(ValueError,match='parent differs'):C.plan(view,{case['id']:bad},3,'focus')
