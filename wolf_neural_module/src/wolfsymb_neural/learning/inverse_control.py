"""Matched eligible-seed garden versus verified inverse-path supervision.

Only graph edges with a checked reverse edge form a construction path. Seeds
without that path are excluded from BOTH arms. No held input is mined.
"""
from dataclasses import replace
import json
from pathlib import Path
import time

import numpy as np

from .. import kernel
from ..actions import execute,StateCache
from ..contracts import Budget
from ..serialization import digest_json
from . import controller_data as D
from .checkpoint import atomic,sha,read_tensors,write_tensors
from .graph_views import targets
from .multistep import GuardedChecker
from .search_diagnostics import GraphArchive,best_path

VERSION='verified-inverse-control/1'


def reversible_path(graph,max_depth=8):
    directions={(e['source'],e['target']) for e in graph['edges']}
    bidirectional=[e for e in graph['edges'] if (e['target'],e['source']) in directions]
    path=best_path(graph['root'],bidirectional,graph['costs'],max_depth)
    if not path['path'] or path['cost']>=graph['costs'][graph['root']]:return None
    reverse=[]
    for edge in reversed(path['path']):
        reverse.append(min((e for e in bidirectional if e['source']==edge['target'] and e['target']==edge['source']),key=lambda e:e['id']))
    return {'simplification':path['path'],'construction':reverse,'endpoint':path['endpoint'],'cost':path['cost']}


def verify(archive,graph,path):
    budget=Budget(**graph['provenance']['budget']);conditions=graph['provenance']['conditions']
    root,_,_=archive.node(graph['root']);checker=GuardedChecker(root,[kernel.decode(c['expression_cbor']) for c in conditions],budget,point_count=8)
    memo=StateCache(budget)
    for direction in ('simplification','construction'):
        for edge in path[direction]:
            before,_,_=archive.node(edge['source']);expected,_,_=archive.node(edge['target'])
            after=execute(before,edge['action'],budget=budget,conditions=conditions,memo=memo)
            if after!=expected:raise ValueError('inverse control edge replay differs')
            checker.check(after)
    return {'exact_replay':True,'independent_points':8,'both_directions':True}


def prepare(dataset,output,*,seconds=3500):
    if not 0<seconds<=3600:raise ValueError('inverse-control job bound')
    dataset=Path(dataset);output=Path(output);D.load(dataset);base=D._manifest(dataset/'dataset.json')
    identity={'schema':VERSION,'source_dataset':base['id'],'source_sha256':sha(Path(__file__)),
        'label_source_sha256':sha(Path(__file__).with_name('graph_views.py')),'kernel':kernel.provenance()}
    output.mkdir(parents=True,exist_ok=True);pin=output/'identity.json'
    if pin.exists() and json.loads(pin.read_text())!=identity:raise ValueError('inverse control identity changed')
    atomic(pin,(json.dumps(identity)+'\n').encode());start=time.monotonic();eligible=[];excluded=[]
    garden=Path(base['garden_directory']);views={arm:[] for arm in ('garden','inverse')}
    with GraphArchive(garden) as archive:
        for case in base['cases']:
            if 'tensors' not in case:continue
            if time.monotonic()-start>=seconds:return {'status':'checkpointed','reviewed':len(eligible)+len(excluded)}
            path=None;graph=None
            if case['split']=='train':
                graph=archive.graph(case['family']);path=reversible_path(graph)
                if path is None:excluded.append({'id':case['id'],'reason':'no_smaller_bidirectional_endpoint'});continue
                chosen=path['simplification'][0]['action'].id
                if chosen not in {a['id'] for a in case['actions']}:
                    excluded.append({'id':case['id'],'reason':'inverse_action_outside_shared_panel'});continue
                checked=verify(archive,graph,path)
                eligible.append({'id':case['id'],'component':case['component'],'family':case['family'],'checks':checked,
                    'simplification_edges':[e['id'] for e in path['simplification']],
                    'construction_edges':[e['id'] for e in path['construction']]})
            original=read_tensors(Path(case.get('artifact_directory',dataset))/'cases'/f'{case["id"]}.safetensors',case['tensors']['shapes'])
            for arm in views:
                arrays={k:v.copy() for k,v in original.items()};n=len(arrays['mask'])
                if arm=='inverse':
                    arrays['policy_candidates']=np.zeros(n,np.float32);arrays['policy_candidates'][:len(case['actions'])]=1
                    arrays['demonstration']=np.zeros(n,np.float32)
                if path:
                    values=targets(graph['root'],graph['edges'],graph['costs']);scale=graph['costs'][graph['root']]
                    if arm=='inverse':
                        for key in ('mask','benefit','steps','ns2_benefit','cost_mask','censored','log_seconds'):arrays[key].fill(0)
                        i=next(i for i,a in enumerate(case['actions']) if a['id']==chosen)
                        arrays['mask'][i]=arrays['demonstration'][i]=1
                        arrays['benefit'][i]=1-path['cost']/scale;arrays['steps'][i]=len(path['simplification'])
                        arrays['ns2_benefit'][i]=arrays['benefit'][i]-.01*arrays['steps'][i]
                        arrays['cost_mask'][i]=1;arrays['log_seconds'][i]=np.log2(max(path['simplification'][0]['seconds'],1e-6))
                    else:
                        for i,a in enumerate(case['actions']):
                            value=values.get(a['id']);arrays['mask'][i]=value is not None
                            if value:
                                arrays['benefit'][i]=1-value['terminal_cost']/scale;arrays['steps'][i]=value['steps'];arrays['ns2_benefit'][i]=1-value['q']
                target=output/arm/'cases'/f'{case["id"]}.safetensors';write_tensors(target,arrays)
                row={**case,'artifact_directory':str((output/arm).resolve()),
                    'tensors':{'sha256':sha(target),'shapes':{k:list(v.shape) for k,v in arrays.items()}},
                    'label_source':VERSION+'/'+arm,'alternatives':'unknown cost stays masked; inverse arm uses demonstration policy only'}
                views[arm].append(row)
    for arm,cases in views.items():
        manifest={**base,'identity':{**base['identity'],'inverse_control':identity,'supervision':arm},'cases':cases,
            'validation_unchanged':True,'matched_eligible_seed_ids':[r['id'] for r in eligible],'promotion_ready':False}
        manifest.pop('id',None);manifest['id']=digest_json(manifest)
        atomic(output/arm/'dataset.json',(json.dumps(manifest,indent=2)+'\n').encode())
        if eligible:D.load(output/arm)
    report={**identity,'status':'complete','eligible_train_seeds':len(eligible),'eligible_train_components':len({r['component'] for r in eligible}),
        'eligible':eligible,'excluded':excluded,'same_seeds_both_arms':True,'validation_unchanged':True,
        'unknown_continuations_labeled_bad':False,'production_promoted':False,'seconds':time.monotonic()-start}
    atomic(output/'report.json',(json.dumps(report,indent=2)+'\n').encode());return report
