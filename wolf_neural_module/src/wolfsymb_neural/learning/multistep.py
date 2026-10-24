"""Checked trajectory supervision from the user-authorized authored collection.

The original export remains immutable and unassigned. This derived engineering
dataset reserves whole construction/motif components and retains admission limits.
"""
import argparse
from collections import defaultdict
from dataclasses import asdict,replace
from fractions import Fraction
import gzip
import hashlib
import json
import multiprocessing
from pathlib import Path
import random
import re
import time
import numpy as np

from .. import kernel
from ..actions import StateCache,enumerate_actions,execute
from ..check import evaluate_fraction
from ..contracts import Action,Budget
from ..data.authored_multistep import validate_row
from ..errors import ResourceLimit,VerificationError
from ..measures import leaf_count
from ..serialization import digest_json
from .checkpoint import atomic,sha,write_tensors,read_tensors
from .features import Shape,encode

VERSION='authored-trajectory-learning/1'
LIMITS=Budget(seconds=2,catalogue='v2',max_candidates=32,max_subsets=32,max_depth=16,
              max_nodes=400000,max_terms=20000,max_coefficient_bits=131072,max_actions=2048)


def source_rows(directory):
    directory=Path(directory);manifest=json.loads((directory/'export/manifest.json').read_text())
    path=directory/'export/authored_multistep_500.jsonl.gz'
    with gzip.open(path,'rb') as stream:raw=stream.read((128<<20)+1)
    if len(raw)>128<<20 or hashlib.sha256(raw).hexdigest()!=manifest['jsonl_sha256']:
        raise ValueError('multistep export checksum/size mismatch')
    identity=json.loads((directory/'identity.json').read_text())
    if digest_json(identity)!=manifest['identity_sha256']:raise ValueError('source identity checksum mismatch')
    root=Path(__file__).resolve().parents[1]
    if any(sha(root/name)!=value for name,value in identity['sources'].items()):
        raise ValueError('pinned construction/executor sources differ; use their recorded snapshot')
    rows=[validate_row(json.loads(line),{'slot':json.loads(line)['slot']}) for line in raw.splitlines()]
    if len(rows)!=manifest['records'] or len({r['id'] for r in rows})!=len(rows):raise ValueError('record count/identity mismatch')
    return rows,{'export_sha256':sha(path),'manifest_sha256':sha(directory/'export/manifest.json'),
                 'jsonl_sha256':manifest['jsonl_sha256'],'source_identity':identity}


def partition(rows):
    """Union family, construction group, shared motifs and known equivalences."""
    parent={r['family']:r['family'] for r in rows};owners={}
    def find(k):
        while parent[k]!=k:parent[k]=parent[parent[k]];k=parent[k]
        return k
    for row in rows:
        keys=[('group',row['group'])]+[('motif',m['motif_index']) for m in row['inspiration']['motifs']]
        keys += [(name,row['keys'][name]) for name in ('canonical_key','renaming_key') if row['keys'].get(name)]
        for key in keys:
            a,b=find(row['family']),find(owners.setdefault(key,row['family']));parent[max(a,b)]=min(a,b)
    components=defaultdict(list)
    for row in rows:components[find(row['family'])].append(row)
    if len(components)<2:raise ValueError('no disjoint construction/motif validation component')
    train=max(components,key=lambda k:(len(components[k]),k))
    records=[{'id':r['id'],'slot':r['slot'],'family':r['family'],'component':key,
              'split':'train' if key==train else 'validation'} for key,group in sorted(components.items()) for r in group]
    return {'schema':VERSION+'/partition','records':records,
            'policy':'largest whole construction/motif component trains; other whole components validate',
            'paper_disjoint':False,'source_notebook_expressions_used':False,
            'authorization':'User explicitly requested training on these original notebook-inspired constructions.',
            'original_admission_flags_modified':False,'usage':'engineering_only'}


class GuardedChecker:
    def __init__(self,source,guards,budget,*,point_count=32):
        if type(point_count) is not int or not 8<=point_count<=32:raise ValueError('guarded point count must be 8..32')
        self.budget=budget;self.points=[]
        variables=sorted({s for value in (source,*guards) for s in kernel.symbols(value)},key=lambda s:s.name)
        source_nodes=kernel.validate(source,budget);guard_nodes=[kernel.validate(g,budget) for g in guards]
        rng=random.Random(int(kernel.digest(source),16))
        for _ in range(256):
            point={s:Fraction(rng.randint(-127,127),rng.randint(1,7)) for s in variables}
            try:
                if any(evaluate_fraction(g,point,budget=budget,nodes=n)==0 for g,n in zip(guards,guard_nodes)):continue
                value=evaluate_fraction(source,point,budget=budget,nodes=source_nodes)
            except ZeroDivisionError:continue
            self.points.append((point,value))
            if len(self.points)==point_count:break
        if len(self.points)<8:raise ResourceLimit('not enough guarded source points')

    def check(self,value):
        nodes=kernel.validate(value,self.budget);count=0
        for point,expected in self.points:
            try:actual=evaluate_fraction(value,point,budget=self.budget,nodes=nodes)
            except ZeroDivisionError:continue
            if actual!=expected:raise VerificationError('guarded independent evaluation disagrees')
            count+=1
            if count==8:return
        raise ResourceLimit('independent endpoint inconclusive')


def erase_cycles(states,actions):
    kept=[states[0]];moves=[];indices={kernel.digest(states[0]):0};removed=0
    for action,value in zip(actions,states[1:]):
        key=kernel.digest(value)
        if key in indices:
            last=indices[key];removed+=len(moves)-last+1
            kept=kept[:last+1];moves=moves[:last]
            indices={kernel.digest(e):i for i,e in enumerate(kept)}
        else:
            moves.append(action);kept.append(value);indices[key]=len(kept)-1
    return kept,moves,removed


def _candidate_panel(actions,expert,seed,maximum):
    unique={a.id:a for a in actions};unique[expert.id]=expert
    others=sorted((a for a in unique.values() if a.id!=expert.id),key=lambda a:digest_json([seed,a.id]))
    # Include a matched-operation alternative and diverse operations when possible.
    chosen=[expert];seen_ops={expert.operation}
    for a in others:
        if a.operation==expert.operation:chosen.append(a);break
    for a in others:
        if len(chosen)>=maximum:break
        if a.operation not in seen_ops:chosen.append(a);seen_ops.add(a.operation)
    for a in others:
        if len(chosen)>=maximum:break
        if a not in chosen:chosen.append(a)
    return sorted(chosen,key=lambda a:a.id)


def _pad_samples(samples):
    n=max(s['node'].shape[0] for s in samples);result={}
    for key in samples[0]:
        arrays=[]
        for sample in samples:
            value=sample[key]
            if key in {'node','node_mask','level'}:value=np.pad(value,[(0,n-value.shape[0])]+[(0,0)]*(value.ndim-1))
            elif key=='adj':value=np.pad(value,[(0,n-value.shape[0]),(0,n-value.shape[1])])
            elif key=='subset':value=np.pad(value,[(0,0),(0,n-value.shape[1])])
            arrays.append(value)
        result[key]=np.stack(arrays)
    return result


def supervise(record,*,shape=None,negatives=4,seconds=120):
    shape=shape or Shape(nodes=512,actions=32);started=time.monotonic();budget=replace(LIMITS,max_terms=400000)
    def deadline():
        if time.monotonic()-started>=seconds:raise ResourceLimit('record job time limit')
    source=kernel.decode(record['expression_cbor']);conditions=tuple(record['conditions']['action_conditions'])
    guards=[kernel.decode(g['expression_cbor']) for g in record['conditions']['construction']]
    checker=GuardedChecker(source,guards,budget);checker.check(source)
    current=source;states=[source];actions=[];memo=StateCache(budget)
    for raw in record['trace']:
        deadline();action=Action.from_dict(raw['action'])
        if leaf_count(current,budget)!=raw['leaves_before']:raise VerificationError('trace source size mismatch')
        with kernel.ws.time_limit(max(1e-9,seconds-(time.monotonic()-started))):
            current=execute(current,action,budget=budget,memo=memo,conditions=conditions,deadline=deadline)
        if kernel.digest(current)!=raw['after'] or leaf_count(current,budget)!=raw['leaves_after']:
            raise VerificationError('trace endpoint mismatch')
        checker.check(current);states.append(current);actions.append(action)
    if kernel.digest(current)!=record['reference_digest'] or current!=kernel.decode(record['reference_cbor']):
        raise VerificationError('reference differs from replayed trace')
    verdict=kernel.equivalent(source,current)['value']
    if verdict is False:raise VerificationError('source/reference exact equality disagrees')
    if verdict is not True:raise ResourceLimit('source/reference exact equality inconclusive')
    original_steps=len(actions);states,actions,removed=erase_cycles(states,actions)
    counts=[leaf_count(s,budget) for s in states];by_digest={kernel.digest(e):i for i,e in enumerate(states)}
    samples=[];observations=[];excluded=[];counterfactuals=0
    for index,value in enumerate(states):
        deadline();terminal=index==len(actions)
        # Padding is an allocation bound, not a truncated mathematical graph.
        node_count=len(kernel.validate(value,budget))
        if node_count>shape.nodes or len(kernel.symbols(value))>shape.variables:
            excluded.append({'index':index,'nodes':node_count,'reason':'feature_bounds'});continue
        expert=actions[index] if not terminal else None
        catalogue,complete=enumerate_actions(value,budget=LIMITS,memo=StateCache(LIMITS),conditions=conditions) if not terminal else ((),True)
        panel=_candidate_panel(catalogue,expert,[record['id'],index],1+negatives) if expert else []
        local_shape=replace(shape,nodes=max(1,node_count))
        feature=encode(value,panel,shape=local_shape,budget=LIMITS,conditions=conditions)
        q=np.zeros(shape.actions,np.float32);valid=np.zeros_like(q)
        cost=np.zeros((shape.actions,2),np.float32);cost_mask=np.zeros_like(cost);censored=np.zeros_like(cost)
        attempts=[];scale=max(1,counts[index])
        def continuation(j):return min(counts[t]/scale+.01*(t-j) for t in range(j,len(states)))
        for ordinal,action in enumerate(panel):
            tick=time.monotonic();timeout=False
            try:
                deadline()
                if action.id==expert.id:child=states[index+1]
                else:
                    with kernel.ws.time_limit(min(LIMITS.seconds,max(1e-9,seconds-(time.monotonic()-started)))):
                        child=execute(value,action,budget=LIMITS,memo=StateCache(LIMITS),conditions=conditions)
                    if time.monotonic()-tick>LIMITS.seconds:raise ResourceLimit('operation wall time')
                    checker.check(child);counterfactuals+=1
                elapsed=time.monotonic()-tick
                key=kernel.digest(child);child_cost=leaf_count(child,budget)
                q[ordinal]=.01+(continuation(by_digest[key]) if key in by_digest else child_cost/scale);valid[ordinal]=1
                cost[ordinal]=[np.log2(max(elapsed,1e-6)),np.log2(int(kernel.node_stats(child)[0])+1)]
                # An expert edge was replayed earlier; its near-zero lookup
                # time is not an observation of the operation's runtime.
                cost_mask[ordinal]=[action.id!=expert.id,1]
                attempts.append({'action':action.to_dict(),'status':'checked','seconds':elapsed,
                                 'output_digest':key,'output_nodes':int(kernel.node_stats(child)[0]),'q':float(q[ordinal])})
            except VerificationError:raise
            except (ResourceLimit,*kernel.operation_error_types(),kernel.ws.errors.TimeBudgetExceeded) as error:
                elapsed=time.monotonic()-tick;timeout=isinstance(error,kernel.ws.errors.TimeBudgetExceeded) or 'time' in str(error)
                if timeout:cost[ordinal,0]=np.log2(max(elapsed,1e-6));cost_mask[ordinal,0]=1;censored[ordinal,0]=1
                attempts.append({'action':action.to_dict(),'status':type(error).__name__,'seconds':elapsed,'timeout':timeout})
        minimum=min(1.,float(q[valid>0].min())) if valid.any() else 1.
        weights=np.exp(-np.clip((q-minimum)/.05,-80,80))*valid
        feature.update(policy_target=weights/max(float(weights.sum()),1e-20),policy_mask=valid,
                       cost_target=cost,cost_mask=cost_mask,cost_censored=censored,
                       value_target=np.array(int(np.clip(round((np.log2(max(minimum,1e-8))+4)*2),0,16)),np.int32),
                       stop_target=np.array(terminal or minimum>=1,np.float32))
        samples.append(feature);observations.append({'index':index,'source':kernel.digest(value),'leaf_count':counts[index],
            'expert':expert.to_dict() if expert else None,'expert_uphill':not terminal and counts[index+1]>counts[index],
            'catalogue_complete':complete,'catalogue_actions':len(catalogue),'attempts':attempts})
    if not samples:raise ResourceLimit('no encodable states')
    return _pad_samples(samples),{'source_id':record['id'],'slot':record['slot'],'family':record['family'],
        'original_steps':original_steps,'pruned_steps':len(actions),'cycle_steps_removed':removed,
        'trace_check':'exact_local_replay_and_guarded_eight_point_checks','counterfactuals_checked':counterfactuals,
        'construction_conditions':record['conditions']['construction'],'action_conditions':conditions,
        'observations':observations,'excluded_states':excluded,'seconds':time.monotonic()-started}


def _worker(arguments):
    row,shape,negatives=arguments;kernel.ws.set_threads(1)
    try:
        with kernel.ws.time_limit(120):result=supervise(row,shape=Shape(**shape),negatives=negatives)
        return {'arrays':result,'id':row['id']}
    except (ResourceLimit,kernel.ws.errors.TimeBudgetExceeded) as error:return {'unresolved':str(error),'id':row['id']}
    except Exception as error:return {'quarantine':f'{type(error).__name__}: {error}','id':row['id']}


def prepare(directory,output,*,workers=8,seconds=3500,negatives=4,shape=None):
    if not 1<=workers<=8 or not 0<seconds<=3600 or not 1<=negatives<=15:raise ValueError('invalid bounded preparation job')
    started=time.monotonic();output=Path(output);output.mkdir(parents=True,exist_ok=True)
    rows,receipt=source_rows(directory);shape=shape or Shape(nodes=512,actions=32)
    roles=partition(rows);role_by_id={r['id']:r for r in roles['records']}
    dependencies=('learning/multistep.py','learning/features.py','learning/checkpoint.py','actions/__init__.py',
                  'kernel.py','check.py','contracts.py','measures.py','serialization.py')
    identity={'source':receipt,'partition':roles,'shape':asdict(shape),'catalogue':'v2','budget':asdict(LIMITS),
              'negatives':negatives,'kernel':kernel.provenance(),
              'sources':{name:sha(Path(__file__).resolve().parents[1]/name) for name in dependencies}}
    old=output/'identity.json'
    if old.exists() and json.loads(old.read_text())!=identity:raise ValueError('preparation resume identity differs')
    atomic(old,(json.dumps(identity,indent=2)+'\n').encode())
    if (output/'quarantine.json').exists():raise VerificationError('quarantine blocks training data')
    completed=output/'dataset.json'
    if completed.exists():
        manifest=json.loads(completed.read_text());body=dict(manifest);ident=body.pop('id')
        if digest_json(body)!=ident or manifest['identity']!=identity:
            raise ValueError('completed dataset identity/checksum differs')
        if {c['id'] for c in manifest['cases']}!={r['id'] for r in rows}:
            raise ValueError('completed dataset case coverage differs')
        for case in manifest['cases']:
            if not re.fullmatch(r'[a-f0-9]{64}',case['id']) or sha(output/'cases'/f'{case["id"]}.safetensors')!=case['tensor_sha256']:
                raise ValueError('completed dataset tensor checksum differs')
        return {'status':'complete','id':ident,'records':len(rows),
                'queries':{s:sum(c['shapes']['root'][0] for c in manifest['cases'] if c['split']==s) for s in ('train','validation')}}
    pending=[r for r in rows if not (output/'cases'/f'{r["id"]}.json').exists()]
    with multiprocessing.get_context('spawn').Pool(workers) as pool:
        results=pool.imap(_worker,[(r,asdict(shape),negatives) for r in pending])
        for _ in pending:
            remaining=seconds-(time.monotonic()-started)
            if remaining<=0:break
            try:result=results.next(timeout=remaining)
            except multiprocessing.TimeoutError:break
            if 'quarantine' in result:
                atomic(output/'quarantine.json',json.dumps(result).encode());raise VerificationError(result['quarantine'])
            if 'unresolved' in result:
                print(json.dumps(result),flush=True);continue
            arrays,metadata=result['arrays'];key=result['id'];target=output/'cases'/f'{key}.safetensors'
            write_tensors(target,arrays)
            case={'id':key,'split':role_by_id[key]['split'],'tensor_sha256':sha(target),
                  'shapes':{k:list(v.shape) for k,v in arrays.items()},'metadata':metadata}
            atomic(output/'cases'/f'{key}.json',(json.dumps(case)+'\n').encode())
            print(json.dumps({'prepared':metadata['slot'],'queries':len(arrays['root']),'steps':metadata['pruned_steps']}),flush=True)
    missing=[r['slot'] for r in rows if not (output/'cases'/f'{r["id"]}.json').exists()]
    if missing:return {'status':'checkpointed','missing':missing}
    cases=[json.loads((output/'cases'/f'{r["id"]}.json').read_text()) for r in rows]
    manifest={'schema':'neural-multistep/1','identity':identity,'cases':cases,
              'dataset_sha256':digest_json([(c['id'],c['tensor_sha256']) for c in cases]),
              'records':{s:[c['metadata'] for c in cases if c['split']==s] for s in ('train','validation')},
              'usage':'user_authorized_engineering_training','test_shard_opened':False,
              'promotion_blockers':['historical_cross_registry_ancestry_not_fully_admitted','renaming_audit_incomplete_for_56_records',
                                    'motif_and_construction_disjoint_but_not_paper_disjoint','full_phase_c_and_frozen_ablation_gates_open'],
              'seconds':time.monotonic()-started}
    manifest['id']=digest_json(manifest);atomic(output/'dataset.json',(json.dumps(manifest,indent=2)+'\n').encode())
    return {'status':'complete','id':manifest['id'],'records':len(cases),
            'queries':{s:sum(c['shapes']['root'][0] for c in cases if c['split']==s) for s in ('train','validation')}}


class Ragged:
    """Per-record node padding, collated only to the selected batch's maximum."""
    def __init__(self,values,key):self.values,self.key=values,key
    def __getitem__(self,index):
        if isinstance(index,(int,np.integer)):return self.values[index]
        selected=self.values[index] if isinstance(index,slice) else [self.values[i] for i in index]
        axis=1 if self.key=='subset' else 0;n=max(value.shape[axis] for value in selected)
        padded=[]
        for value in selected:
            widths=[(0,0)]*value.ndim
            widths[axis]=(0,n-value.shape[axis])
            if self.key=='adj':widths[1]=(0,n-value.shape[1])
            padded.append(np.pad(value,widths))
        return np.stack(padded)


def load_dataset(directory,manifest):
    directory=Path(directory);parts={s:defaultdict(list) for s in ('train','validation')}
    for case in manifest['cases']:
        if not re.fullmatch(r'[a-f0-9]{64}',case['id']) or case['split'] not in parts:
            raise ValueError('invalid multistep case identity/split')
        path=directory/'cases'/f'{case["id"]}.safetensors'
        if sha(path)!=case['tensor_sha256']:raise ValueError('multistep tensor checksum mismatch')
        arrays=read_tensors(path,case['shapes'])
        for key,values in arrays.items():
            if key in {'root','target','operation','action_variable','level','value_target'}:values=values.astype(np.int32)
            parts[case['split']][key].extend(values)
    return {split:{key:Ragged(values,key) if key in {'node','node_mask','level','adj','subset'} else np.stack(values)
                   for key,values in columns.items()} for split,columns in parts.items()},manifest


def main():
    parser=argparse.ArgumentParser(description=__doc__);parser.add_argument('directory',type=Path);parser.add_argument('output',type=Path)
    parser.add_argument('--workers',type=int,default=8);parser.add_argument('--seconds',type=float,default=3500)
    parser.add_argument('--negatives',type=int,default=4)
    args=parser.parse_args();print(json.dumps(prepare(**vars(args)),indent=2))


if __name__=='__main__':main()
