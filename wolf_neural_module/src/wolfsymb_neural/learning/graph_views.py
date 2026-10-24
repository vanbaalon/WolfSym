"""Cheap TRAIN-only intermediate decisions from an existing checked garden.

No new expression graph is copied. Unexecuted live actions remain masked, and
continuations are best known inside the observed graph, never global optima.
"""
from collections import defaultdict,deque
from dataclasses import replace
import heapq
import json
from pathlib import Path
import time

import numpy as np

from .. import kernel
from ..contracts import Action,Budget
from ..errors import ResourceLimit
from ..serialization import digest_json
from ..search.native import native_limits,from_raw_action
from . import controller_data as D
from .arithmetic import Encoder,contract
from .checkpoint import atomic,sha,write_tensors
from .search_diagnostics import GraphArchive

VERSION='checked-intermediate-view/1'


def horizon_targets(source, edges, costs, horizons=(1, 2, 4, 8), work_penalty=.01):
    """Finite observed-graph labels with a consistent endpoint/path witness.

    Every returned action was executed. Its selected action counts toward the
    horizon. Missing edges remain unknown; these are feasible best-known costs.
    """
    if (source not in costs or not horizons or any(type(h) is not int or not 1<=h<=64 for h in horizons)
            or len(set(horizons))!=len(horizons) or not np.isfinite(work_penalty) or not 0<=work_penalty<1
            or any(not np.isfinite(v) or v<1 for v in costs.values())):
        raise ValueError('horizon label contract')
    ordered=sorted(edges,key=lambda e:(e['source'],e['action'].id,e['target']))
    if any(e['source'] not in costs or e['target'] not in costs for e in ordered):raise ValueError('graph endpoint absent')
    scale=max(1,costs[source])
    # (normalized cost + work, steps, terminal cost, endpoint, action path)
    previous={n:(c/scale,0,c,n,()) for n,c in costs.items()};result={}
    for h in range(1,max(horizons)+1):
        choices={}
        for edge in ordered:
            q,steps,cost,endpoint,path=previous[edge['target']]
            value=(q+work_penalty,steps+1,cost,endpoint,(edge['action'].id,*path))
            key=(edge['source'],edge['action'].id)
            if key not in choices or value<choices[key]:choices[key]=value
        if h in horizons:
            result[h]={action:{'q':v[0],'steps':v[1],'terminal_cost':v[2],
                              'endpoint':v[3],'witness_actions':list(v[4]),'horizon':h,
                              'scope':'observed_graph_only','seconds':next(e['seconds'] for e in ordered if e['source']==source and e['action'].id==action)}
                       for (node,action),v in choices.items() if node==source}
        current={n:(c/scale,0,c,n,()) for n,c in costs.items()}
        for (node,_),value in choices.items():current[node]=min(current[node],value)
        previous=current
    return result


def targets(source,edges,costs,work_penalty=.01):
    """Normalized terminal cost plus work, including the chosen first action."""
    if source not in costs or not 0<=work_penalty<1:raise ValueError('graph label configuration')
    reverse=defaultdict(list);forward=defaultdict(list)
    for edge in edges:
        if edge['source'] not in costs or edge['target'] not in costs:raise ValueError('graph endpoint absent')
        reverse[edge['target']].append(edge['source']);forward[edge['source']].append(edge)
    scale=max(1,costs[source]);distance={n:(cost/scale,0,cost) for n,cost in costs.items()}
    queue=[(*value,node) for node,value in distance.items()];heapq.heapify(queue)
    while queue:
        q,steps,cost,node=heapq.heappop(queue)
        if (q,steps,cost)!=distance[node]:continue
        for parent in reverse[node]:
            candidate=(q+work_penalty,steps+1,cost)
            if candidate<distance[parent]:distance[parent]=candidate;heapq.heappush(queue,(*candidate,parent))
    values={}
    for edge in forward[source]:
        q,steps,cost=distance[edge['target']];value={'q':q+work_penalty,'steps':steps+1,'terminal_cost':cost,'seconds':edge['seconds']}
        old=values.get(edge['action'].id)
        if old is None or value['q']<old['q']:values[edge['action'].id]=value
    return values


def panels(archive,graph,*,panel_size=12,per_family=4):
    if graph['split']!='train':raise ValueError('intermediate mining accepts TRAIN only')
    budget=Budget(**graph['provenance']['budget']);_,dim=contract(budget.catalogue)
    conditions=tuple(graph['provenance']['conditions']);encoder=Encoder();forward=defaultdict(list)
    for edge in graph['edges']:forward[edge['source']].append(edge)
    # Candidate state order never consults endpoint quality. All remain in the
    # original construction component; validation roots are unchanged.
    sources=sorted(set(forward)-{graph['root']})
    emitted=0
    for source in sources:
        expr,domain,scale=archive.node(source)
        try:
            prepared=encoder.prepare(expr,budget=budget)
            raw,complete=kernel.ws._core.neural.Session().enumerate(expr,native_limits(budget))
            actions=[from_raw_action(a,budget,domain) for a in raw]
            # Choose a panel without observing outcomes, retaining op diversity.
            actions.sort(key=lambda a:digest_json([source,a.id]));chosen=[];ops=set()
            for action in actions:
                if action.operation not in ops:chosen.append(action);ops.add(action.operation)
                if len(chosen)>=panel_size:break
            for action in actions:
                if len(chosen)>=panel_size:break
                if action not in chosen:chosen.append(action)
            known=targets(source,graph['edges'],graph['costs'])
            x=np.zeros((panel_size,dim),np.float32);x[:len(chosen)]=prepared.actions(chosen,budget=budget,conditions=domain)
        except (ResourceLimit,ValueError):continue
        arrays={'x':x,**{k:np.zeros(panel_size,np.float32) for k in ('mask','benefit','steps','ns2_benefit','log_seconds','cost_mask','censored')},
            'semantic_left':prepared.local[expr].vector.copy(),'semantic_right':prepared.local[expr].vector.copy(),
            'semantic_equal':np.array(1,np.float32),'semantic_mask':np.array(0,np.float32)}
        for i,action in enumerate(chosen):
            value=known.get(action.id)
            if value is None:continue
            arrays['mask'][i]=1;arrays['benefit'][i]=1-value['terminal_cost']/scale
            arrays['steps'][i]=value['steps'];arrays['ns2_benefit'][i]=1-value['q']
            arrays['cost_mask'][i]=1;arrays['log_seconds'][i]=np.log2(max(value['seconds'],1e-6))
        # At least two executed alternatives; absent moves get no negative label.
        if arrays['mask'].sum()<2:continue
        ident=digest_json([VERSION,graph['family'],source,panel_size])
        metadata={'id':ident,'family':graph['family'],'root':source,'split':'train',
            'component':graph['provenance']['component'],'provenance':{'source':'checked_garden_intermediate','source_family':graph['family'],
            'source_state':source,'label_scope':'observed_graph_only','external_expression_used':False},
            'actions':[a.to_dict() for a in chosen],'catalogue_complete':complete,'graph_complete':False,'observations':[],
            'label_configuration':{'label_version':VERSION,'continuation_budget':None,'graph_family':graph['family'],
                'graph_edges_digest':digest_json(sorted(e['id'] for e in graph['edges']))}}
        yield arrays,metadata;emitted+=1
        if emitted>=per_family:return


def prepare(dataset,output,*,per_family=4,seconds=3500,constructor_version=None):
    if not 1<=per_family<=16 or not 0<seconds<=3600:raise ValueError('graph view job bound')
    dataset=Path(dataset);output=Path(output);base=D._manifest(dataset/'dataset.json')
    # Validate source checksums/ancestry before reusing tensor references.
    D.load(dataset);start=time.monotonic();output.mkdir(parents=True,exist_ok=True)
    identity={**base['identity'],'view':VERSION,'base_dataset':base['id'],'per_family':per_family,
              'constructor_version':constructor_version,'source_sha256':sha(Path(__file__))}
    pin=output/'identity.json'
    if pin.exists() and json.loads(pin.read_text())!=identity:raise ValueError('graph view identity changed')
    atomic(pin,(json.dumps(identity)+'\n').encode())
    atomic(output/'sources'/(identity['source_sha256']+'.py'),Path(__file__).read_bytes())
    if (output/'dataset.json').exists():return D.load(output)[1]
    cases=[{**r,'artifact_directory':r.get('artifact_directory',str(dataset.resolve()))} for r in base['cases']]
    seen={r['id'] for r in cases}
    if len(seen)!=len(cases):raise ValueError('duplicate case identities in source view')
    families=sorted({r['family'] for r in base['cases'] if r['split']=='train' and 'tensors' in r
                     and (constructor_version is None or r.get('provenance',{}).get('constructor_version')==constructor_version)})
    garden=Path(base.get('garden_directory',dataset/'garden'));added=0
    with GraphArchive(garden) as archive:
        for index,family in enumerate(families):
            if time.monotonic()-start>=seconds:return {'status':'checkpointed','families_completed':index,'total':len(families)}
            for arrays,metadata in panels(archive,archive.graph(family),per_family=per_family,panel_size=base['identity']['panel_size']):
                if metadata['id'] in seen:continue
                seen.add(metadata['id'])
                path=output/'cases'/f'{metadata["id"]}.safetensors';write_tensors(path,arrays)
                metadata['tensors']={'sha256':sha(path),'shapes':{k:list(v.shape) for k,v in arrays.items()}}
                atomic(path.with_suffix('.json'),(json.dumps(metadata)+'\n').encode());cases.append(metadata);added+=1
            if index%10==0:print(json.dumps({'graph_families':index+1,'total':len(families),'added_decisions':added}),flush=True)
    manifest={**base,'identity':identity,'cases':sorted(cases,key=lambda r:r['id']),'source_rows_count':len(cases),
        'garden_directory':str(garden.resolve()),'derived_train_decisions':added,'seconds':time.monotonic()-start,
        'graph_labels':'best observed normalized terminal cost + 0.01/action; unknown actions masked',
        'validation_unchanged':True,'promotion_ready':False}
    manifest.pop('id',None);manifest['id']=digest_json(manifest)
    atomic(output/'dataset.json',(json.dumps(manifest,indent=2)+'\n').encode());D.load(output);return manifest
