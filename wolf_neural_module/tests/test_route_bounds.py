from copy import deepcopy
from dataclasses import asdict
import numpy as np
import pytest

from wolfsymb_neural import Budget,kernel
from wolfsymb_neural.contracts import Action,ActionArguments,ACTION_V3
from wolfsymb_neural.actions import execute
from wolfsymb_neural.errors import VerificationError
from wolfsymb_neural.learning import route_bounds as R,witness_floors as W,controller as M
from wolfsymb_neural.learning.inner_partition import freeze,select
from wolfsymb_neural.learning.decision_pilot import write_checked
from wolfsymb_neural.learning.checkpoint import sha,write_tensors
from wolfsymb_neural.serialization import digest_json
from wolfsymb_neural.search.native import available,native_limits,from_raw_action


def route(ident,action,after,steps=1):
    return {'id':ident,'source':action.source,'before':100,'after':after,
            'trace':[{'action':action.to_dict(),'after':'b'*64} for _ in range(steps)]}


def test_selection_keeps_terminal_and_penalized_witnesses_and_full_first_action_identity():
    a=Action('a'*64,'a'*64,'factor',ACTION_V3,ActionArguments(), 'c'*64)
    other=Action('a'*64,'d'*64,'factor',ACTION_V3,ActionArguments(), 'c'*64)
    candidates=[route('long',a,70,5),route('short',a,72),route('different-target',other,50)]
    selected=R.select_routes(candidates)
    assert {e['route']['id']:e['objectives'] for e in selected}=={
        'long':['terminal'],'short':['ns2'],'different-target':['terminal','ns2']}
    assert selected==R.select_routes(list(reversed(candidates)))
    assert R.select_routes([route('identity',a,100)])==[]
    with pytest.raises(ValueError):R.select_routes(candidates,penalty=float('nan'))
    forged=route('forged',a,20);forged['source']='f'*64
    with pytest.raises(ValueError):R.select_routes([forged])


def test_bound_arrays_keep_unknown_and_timing_masks_and_reject_wrong_credit():
    action={'id':'first'}
    case={'route_bounds_schema':R.VERSION,'split':'train','inner_split':'fit','actions':[action,{'id':'unknown'}],
          'route_bounds':[{'action_id':'first','benefit':.3,'ns2_benefit':.27},None]}
    arrays={k:np.zeros(3,np.float32) for k in ('mask','cost_mask','censored')};arrays['semantic_mask']=np.array(0,np.float32)
    floors=W.from_case(case,arrays)
    assert floors['witness_floor_mask'].tolist()==[1,0,0] and floors['witness_benefit'][0]==np.float32(.3)
    assert not np.any(arrays['mask']) and not np.any(arrays['cost_mask'])
    broken=deepcopy(case);broken['route_bounds'][0]['action_id']='unknown'
    with pytest.raises(ValueError):W.from_case(broken,arrays)
    arrays['mask'][0]=1
    with pytest.raises(ValueError):W.from_case(case,arrays)


@pytest.mark.skipif(not available('v3'),reason='native v3 optional')
def test_checked_proofs_loader_corruption_and_bound_loss_integration(tmp_path):
    rows=[{'id':str(i),'component':f'group-{i}','split':'train','provenance':{'external_expression_used':False}} for i in range(16)]
    partition=freeze(rows,{},identity={});parent=select(rows,partition,'fit')[0]
    source=kernel.parse('(x^2-1)/(x-1)+(y^2-1)/(y-1)')
    budget=Budget(seconds=30,catalogue='v3',max_candidates=8,max_subsets=8,max_depth=8)
    root_guards=kernel.conditions(source,budget)
    guards=(*root_guards,*kernel.conditions(kernel.parse('1/(z+17)'),budget))
    row={**parent,'expression_cbor':kernel.encode(source),'conditions':guards}
    session=kernel.ws._core.neural.Session();session.search_profile('audit-lazy')
    raw,_=session.enumerate(source,native_limits(budget))
    a=from_raw_action(next(a for a in raw if a['operation']=='cancel' and a['target']==source),budget,root_guards)
    child=execute(source,a,budget=budget,conditions=root_guards)
    candidate={'id':'fixture','origin_kind':'live_search','source':kernel.digest(source),'before':kernel.ws.leaf_count(source),
        'after':kernel.ws.leaf_count(child),'trace':[{'action':a.to_dict(),'after':kernel.digest(child)}],
        'evidence':{'kind':'fixture'}}
    admitted=R.admit(row,candidate,partition,budget,{})
    assert admitted['status']=='checked'
    proof=admitted['proof'];assert proof['identity_mappings'][0]['observed_id']!=proof['identity_mappings'][0]['rebound_id']
    arrays,case=R.pack_panel(row,[proof],partition,budget,panel_size=12)
    assert not any(np.any(arrays[k]) for k in ('mask','cost_mask','censored','semantic_mask'))
    path=tmp_path/'routes'/(proof['id']+'.json.gz');write_checked(path,{'proof':proof})
    case['route_proofs']=[{'id':proof['id'],'sha256':sha(path)}]
    R.validate_case(case,tmp_path,arrays)
    floors=W.from_case(case,arrays);assert floors['witness_floor_mask'].sum()==1
    tensor=tmp_path/'cases'/(case['id']+'.safetensors');write_tensors(tensor,arrays)
    case['tensors']={'sha256':sha(tensor),'shapes':{k:list(v.shape) for k,v in arrays.items()}}
    from wolfsymb_neural.learning.controller_data import VERSION,load
    from wolfsymb_neural.learning.arithmetic import contract
    manifest={'schema':VERSION,'identity':{'features':contract('v3')[0]},'cases':[case]}
    manifest['id']=digest_json(manifest);(tmp_path/'dataset.json').write_text(__import__('json').dumps(manifest))
    data,_=load(tmp_path);batch=data['train']
    p=M.initialize(width=0,catalogue='v3');p['input.w'].fill(0);p['input.b'].fill(0)
    assert M.loss(p,batch,components='policy_only')==0
    assert M.loss(p,batch,components='policy_only',witness_floor_weight=1)>0
    assert not np.any(batch['reference_known'])
    damaged=deepcopy(case);damaged['route_bounds'][0]['action_id']='0'*64
    with pytest.raises(ValueError):R.validate_case(damaged,tmp_path,arrays)
    path.write_bytes(b'corrupt')
    with pytest.raises(ValueError):load(tmp_path)
    stale=deepcopy(candidate);stale['trace'][0]['action']['domain_digest']='0'*64
    # Recompute serialized ID so this specifically reaches observed guard validation.
    action=dict(stale['trace'][0]['action']);action.pop('id');stale['trace'][0]['action']['id']=digest_json(action)
    with pytest.raises((VerificationError,ValueError)):R.admit(row,stale,partition,budget,{})
    with pytest.raises(ValueError):R.admit({**row,'split':'validation'},candidate,partition,budget,{})
