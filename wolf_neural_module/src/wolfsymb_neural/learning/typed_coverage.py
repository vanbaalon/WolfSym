"""Fitting-only typed-operation coverage repair and a masked-label control.

This follows inspection of the old root holdout. That holdout stays unchanged
and all follow-up results on it are exploratory, not fresh validation.
"""
from collections import Counter
from dataclasses import replace
from pathlib import Path
import os
import time
import numpy as np

from .. import kernel
from ..contracts import Action,Budget
from ..serialization import digest_json,load_json
from . import controller_data as D,root_holdout as H,teacher_lineage as L,clean_fit as F
from . import path_context as C
from .checkpoint import sha,read_tensors,write_tensors
from .failure_coverage import _pin
from .performance import save

VERSION='fit-typed-coverage/1'


def plan(view, input_rows, maximum, focus_component):
    """Read fitting tensors only; select missing den(expand) on known targets."""
    fold=view['root_holdout'];counts=Counter();eligible=[]
    for case in view['cases']:
        if fold['case_roles'][case['id']]!='train' or 'contrast_panel' not in case or 'tensors' not in case:continue
        L.validate_case(case,require_clean=True)
        path=Path(case['artifact_directory'])/'cases'/(case['id']+'.safetensors')
        if sha(path)!=case['tensors']['sha256']:raise ValueError('coverage input tensor changed')
        arrays=read_tensors(path,case['tensors']['shapes'])
        for i,a in enumerate(case['actions']):
            if arrays['mask'][i]:counts[(a['operation'],a['arguments']['inner_op'],a['arguments']['coeff_op'])]+=1
        if not arrays['mask'][0]:continue
        row=input_rows[case['id']];budget=Budget(**view['coverage_budget'])
        L.validate_case(row,require_clean=True)
        if (row['provenance']['source_root_id']!=case['provenance']['source_root_id']
                or row['path_context']['id']!=case['path_context']['id']):
            raise ValueError('coverage row/context parent differs')
        budget=replace(budget,max_depth=min(budget.max_depth,row['path_context']['remaining_depth']),
                       max_actions=min(budget.max_actions,row['path_context']['remaining_actions']))
        C.enumerate_panel(row,budget)
        live={a['id']:a for a in row['path_context']['actions']}
        expr=kernel.decode(row['expression_cbor']);nodes={kernel.digest(n):n for n in kernel.validate(expr,budget)}
        proposals={}
        for i,raw in enumerate(case['actions']):
            if not arrays['mask'][i] or raw['operation'] not in ('num','den'):continue
            old=Action.from_dict(raw)
            proposed=replace(old,operation='den',arguments=replace(old.arguments,inner_op='expand'))
            if proposed.id not in live or proposed.id==case['actions'][0]['id']:continue
            proposals[proposed.id]=(proposed,'observed_operand_counterpart')
        rational=[]
        for raw in live.values():
            if raw['operation']!='den' or raw['arguments']['inner_op']!='expand' or raw['target']==raw['source']:continue
            target=nodes[raw['target']]
            if any(n.kind=='pow' and kernel.rational_value(n.args[1])<0 for n in kernel.validate(target,budget)):
                rational.append(raw)
        if rational:
            raw=min(rational,key=lambda a:(-kernel.ws.leaf_count(nodes[a['target']]),a['id']))
            proposals.setdefault(raw['id'],(Action.from_dict(raw),'proper_rational_operand'))
        for proposed,role in proposals.values():
            first=case['actions'][0]
            ident=digest_json([VERSION,case['id'],proposed.id])
            eligible.append({'row':{**row,'id':ident,'required_panel_actions':[first,proposed.to_dict()],
                'panel_action_limit':3,'provenance':{**row['provenance'],
                    'coverage_parent_case':case['id'],'coverage_operand_role':role,
                    'nomination_rule':'fixed den(expand) counterpart or largest proper rational target on a fitting state'}},
                'source_case':case['id'],'component':case['component'],'source_root':row['provenance']['source_root_id'],
                'target_action':proposed.to_dict(),'operand_role':role,'decision_leaves':kernel.ws.leaf_count(expr)})
    if counts['den','expand','']:
        raise ValueError('planned missing typed operation is already resolved')
    # Prefer the diagnosed family, then small fitting states and stable IDs.
    eligible.sort(key=lambda r:(r['component']!=focus_component,r['operand_role']!='observed_operand_counterpart',r['decision_leaves'],r['source_case']))
    chosen=[];groups=set();focus_roles=set()
    for item in eligible:
        if item['component']==focus_component:
            if item['operand_role'] in focus_roles:continue
            focus_roles.add(item['operand_role'])
        elif item['component'] in groups:continue
        chosen.append(item);groups.add(item['component'])
        if len(chosen)==maximum:break
    return chosen,[{'operation':a,'inner_op':b,'coeff_op':c,'resolved':n} for (a,b,c),n in sorted(counts.items())]


def compose(base_directory, new_directory, output, *, hide_returns):
    """Share immutable source tensors; only new return supervision is ablated."""
    base=D._manifest(base_directory/'dataset.json');new=D._manifest(new_directory/'dataset.json');cases=[]
    for source,manifest,is_new in ((base_directory,base,False),(new_directory,new,True)):
        for original in manifest['cases']:
            case=dict(original)
            if 'tensors' in case:
                path=source/'cases'/(case['id']+'.safetensors')
                if sha(path)!=case['tensors']['sha256']:raise ValueError('coverage composition input changed')
                if is_new and hide_returns:
                    arrays=read_tensors(path,case['tensors']['shapes'])
                    for field in ('mask','benefit','steps','ns2_benefit'):arrays[field].fill(0)
                    case['masked_source_case']=case['id']
                    case['id']=digest_json([VERSION,'masked-return-control',case['id']])
                    target=output/'cases'/(case['id']+'.safetensors');write_tensors(target,arrays)
                    case['tensors']={'sha256':sha(target),'shapes':{k:list(v.shape) for k,v in arrays.items()}}
                    case['return_label_ablation']='new return labels hidden; first-action timing evidence retained'
                else:
                    target=output/'cases'/(case['id']+'.safetensors');target.parent.mkdir(parents=True,exist_ok=True)
                    if not target.exists():os.link(path,target)
                    elif sha(target)!=sha(path):raise ValueError('shared coverage tensor differs')
            case['graph_directory']=str((source/'garden').resolve());cases.append(case)
    manifest={'schema':D.VERSION,'identity':{'features':base['identity']['features'],'budget':base['identity']['budget'],
        'base_dataset':base['id'],'new_dataset':new['id'],'hide_new_return_labels':hide_returns},
        'cases':cases,'shared_expression_stores':True,'frozen_test_opened':False,'production_promoted':False}
    manifest['id']=digest_json(manifest);_pin(output/'dataset.json',manifest)
    D.load(output,require_clean_teacher=True)
    return manifest


def run(module,directory,config_path,*,seconds=900,prepare=False):
    module,directory=Path(module).resolve(),Path(directory).resolve();config=load_json(config_path);started=time.monotonic()
    kernel.ws.set_threads(1)
    for ref in config['inputs'].values():
        if sha(module/ref['path'])!=ref['sha256']:raise ValueError('typed coverage input changed: '+ref['path'])
    view=D._manifest(module/config['inputs']['view']['path']);view['coverage_budget']=config['teacher_budget']
    input_rows={r['id']:r for r in D._manifest(module/config['inputs']['rows']['path'])}
    chosen,coverage=plan(view,input_rows,config['maximum_panels'],config['focus_component'])
    if not chosen or chosen[0]['component']!=config['focus_component']:raise ValueError('no eligible fitting HMM contrast')
    if [r['source_case'] for r in chosen]!=config['source_cases']:raise ValueError('typed coverage selection changed')
    panels=[{'source_case':r['source_case'],'operand_role':r['operand_role'],
        'target_action_id':r['target_action']['id']} for r in chosen]
    if panels!=config['planned_panels']:raise ValueError('typed coverage action or operand role changed')
    for item in chosen:
        if view['root_holdout']['roots'][item['source_root']]!='train':raise ValueError('coverage source is held')
    identity={'schema':VERSION,'config':config,'source_sha256':sha(__file__),'loader_sha256':sha(Path(D.__file__)),
        'kernel':kernel.provenance()}
    _pin(directory/'identity.json',identity);_pin(directory/'plan.json',{'selected':chosen,'coverage':coverage})
    if prepare:
        print({'fitting_panels':len(chosen),'components':[r['component'] for r in chosen]},flush=True);return
    if (directory/'report.json').exists():
        frozen=load_json(directory/'report.json')
        if frozen['identity']!=identity:raise ValueError('frozen coverage identity differs')
        for name,fit in frozen['fits'].items():
            for record in fit['fits']:
                checkpoint=directory/name/'fit'/record['checkpoint_path']/'checkpoint.json'
                if sha(checkpoint)!=record['checkpoint_sha256']:raise ValueError('frozen coverage checkpoint changed')
        print({'status':'complete','reused_report':True},flush=True);return
    generated=D.prepare([r['row'] for r in chosen],directory/'teachers',budget=Budget(**config['teacher_budget']),
        panel_size=12,maximum=192,workers=1,seconds=min(3600,seconds-(time.monotonic()-started)))
    if generated.get('status')=='checkpointed':return
    base=(module/config['inputs']['anchors']['path']).parent;variants={};fits={}
    for name,hidden in (('control',True),('labels',False)):
        variants[name]=compose(base,directory/'teachers',directory/name/'anchors',hide_returns=hidden)
        fit_config=load_json(module/config['inputs']['base_config']['path'])
        fit_config.update({'status':'frozen_before_followup_model_updates','floor_weights':[1],
            'scope':'exploratory typed-coverage follow-up on the previously inspected root holdout',
            'paired_arm':name,'new_return_labels_hidden':hidden})
        fit_config['inputs']={k:v for k,v in fit_config['inputs'].items() if k not in ('anchors','source_receipt','consistency')}
        fit_config['inputs']['anchors']={'path':str((directory/name/'anchors/dataset.json').relative_to(module)),
            'sha256':sha(directory/name/'anchors/dataset.json')}
        _pin(directory/name/'fit-config.json',fit_config)
        remaining=seconds-(time.monotonic()-started)
        if remaining<60:return
        F.run(module,directory/name/'fit',directory/name/'fit-config.json',seconds=remaining,prepare=True)
        if load_json(directory/name/'fit/root-partition.json')['roots']!=view['root_holdout']['roots']:
            raise ValueError('coverage changed original root roles')
        F.run(module,directory/name/'fit',directory/name/'fit-config.json',seconds=remaining)
        if not (directory/name/'fit/report.json').exists():return
        fits[name]=load_json(directory/name/'fit/report.json')
        if load_json(directory/name/'fit/root-partition.json')['roots']!=view['root_holdout']['roots']:
            raise ValueError('coverage changed original root roles')
    # Identical added inputs and unchanged held arrays; only fitting returns vary.
    arrays={};cases={}
    for name in fits:
        batch,manifest=D.load(directory/name/'fit/view',require_clean_teacher=True);arrays[name],cases[name]=H.apply(batch,manifest)
    for key in arrays['control']['validation']:
        np.testing.assert_array_equal(arrays['control']['validation'][key],arrays['labels']['validation'][key])
    original_data,original_manifest=D.load((module/config['inputs']['view']['path']).parent,require_clean_teacher=True)
    original_data,_=H.apply(original_data,original_manifest)
    for key in original_data['validation']:
        np.testing.assert_array_equal(arrays['control']['validation'][key],original_data['validation'][key])
    np.testing.assert_array_equal(arrays['control']['train']['x'],arrays['labels']['train']['x'])
    save(directory/'report.json',{'identity':identity,'selected_panels':len(chosen),'generated_dataset_id':generated['id'],
        'teacher_cases':[{'id':c['id'],'component':c['component'],'observations':c.get('observations',[])} for c in generated['cases']],
        'fits':fits,'held_arrays_identical':True,'fitting_inputs_identical':True,'root_roles_unchanged':True,
        'scope':'inspected-holdout exploratory follow-up; not independent validation or a solver comparison',
        'production_promoted':False,'original_curriculum_gate_passed':False})
