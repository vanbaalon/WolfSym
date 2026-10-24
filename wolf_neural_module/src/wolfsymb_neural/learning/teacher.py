"""One-step checked supervision from owned frozen train/validation shards only.

Engineering pilot, not ProofGarden scale/admission or an independent holdout.
No test shard is opened, and no authored/private/public collection is consumed.
"""
from collections import defaultdict
from dataclasses import asdict
import gzip
import hashlib
import json
from pathlib import Path
import time
import numpy as np

from .. import kernel
from ..actions import StateCache,enumerate_actions,execute
from ..check import verify
from ..contracts import Budget,Goal
from ..errors import ResourceLimit,VerificationError
from ..garden.checking import EndpointChecker,check_modular
from ..measures import leaf_count
from ..serialization import digest_json
from .features import Shape,encode,batch
from .checkpoint import atomic,sha,write_tensors,read_tensors

TEACHER=Budget(seconds=10,max_actions=32,max_candidates=8,max_nodes=20000,max_terms=20000,catalogue='v1')


def supervise(expr,*,shape=None):
    shape=shape or Shape();conditions=kernel.conditions(expr,TEACHER)
    actions,complete=enumerate_actions(expr,budget=TEACHER,conditions=conditions)
    features=encode(expr,actions,shape=shape,budget=TEACHER,conditions=conditions)
    checker=EndpointChecker(expr,TEACHER);checker.check(expr)
    scale=max(1,leaf_count(expr,TEACHER));memo=StateCache(TEACHER)
    q=np.zeros(shape.actions,np.float32);valid=np.zeros_like(q)
    cost=np.zeros((shape.actions,2),np.float32);cost_mask=np.zeros_like(cost)
    censored=np.zeros_like(cost);attempts=[]
    for i,action in enumerate(actions):
        started=time.monotonic();status='unresolved'
        try:
            with kernel.ws.time_limit(TEACHER.seconds):
                child=execute(expr,action,budget=TEACHER,memo=memo,conditions=conditions)
                elapsed=time.monotonic()-started
                check=verify(expr,child,budget=TEACHER)
                if not check.accepted:
                    if check.kernel_verdict=='false' or check.independent=='failed':raise VerificationError('teacher equality disagreement')
                    raise ResourceLimit('teacher equality inconclusive')
                endpoint=checker.check(child)
                modular=check_modular(expr,child,action.id,TEACHER)
                q[i]=leaf_count(child,TEACHER)/scale+.01;valid[i]=1
                cost[i]=[np.log2(max(elapsed,1e-6)),np.log2(int(kernel.node_stats(child)[0])+1)]
                cost_mask[i]=1;status='checked'
                attempts.append({'action':action.to_dict(),'seconds':elapsed,'status':status,
                                 'output_nodes':int(kernel.node_stats(child)[0]),'check':asdict(check),
                                 'endpoint':endpoint,'modular':modular,'output_digest':kernel.digest(child)})
        except VerificationError:
            raise
        except (ResourceLimit,TimeoutError,*kernel.operation_error_types(),kernel.ws.errors.TimeBudgetExceeded) as error:
            elapsed=time.monotonic()-started
            timeout=isinstance(error,(TimeoutError,kernel.ws.errors.TimeBudgetExceeded))
            if timeout:
                cost[i,0]=np.log2(max(elapsed,1e-6));cost_mask[i,0]=1;censored[i,0]=1
            attempts.append({'action':action.to_dict(),'seconds':elapsed,'status':type(error).__name__,
                             'output_nodes':-1,'timeout':timeout})
    if not valid.any():raise ResourceLimit('no feasible executed teacher actions')
    minimum=float(q[valid>0].min());weights=np.exp(-np.clip((q-minimum)/.05,-80,80))*valid
    features.update(policy_target=weights/weights.sum(),policy_mask=valid,
                    cost_target=cost,cost_mask=cost_mask,cost_censored=censored,
                    value_target=np.array(int(np.clip(round((np.log2(min(1,minimum))+4)*2),0,16)),np.int32),
                    stop_target=np.array(minimum>=1,np.float32))
    return features,{'source':kernel.digest(expr),'actions':len(actions),'enumeration_complete':complete,
                     'label':'one_step_terminal_cost_plus_0.01','attempts':attempts}


def prepare(corpus,output,*,train=96,validation=32,seconds=3500,shape=None,reservation_manifests=()):
    if not 0<seconds<=3600:raise ValueError('data jobs are bounded to one hour')
    corpus,output=Path(corpus),Path(output);shape=shape or Shape();output.mkdir(parents=True,exist_ok=True)
    manifest=json.loads((corpus/'manifest.json').read_text())
    if manifest['schema']!='benchmark-input-freeze/2':raise ValueError('owned coverage-v2 freeze required')
    from ..data.partition_manifest import ALIASES
    protected=set()
    reservation_receipts=[]
    for path in map(Path,reservation_manifests):
        registry=json.loads(path.read_text())
        reservation_receipts.append({'path':str(path.resolve()),'sha256':sha(path)})
        for item in registry['identity']['registry']['templates']:
            if item['split']=='test':protected.update((item['id'],item['relationship_group']))
    changed=True
    while changed:
        before=set(protected)
        for name,aliases in ALIASES.items():
            group={name,*aliases}
            if protected&group:protected.update(group)
        changed=before!=protected
    identity={'schema':'neural-teacher-pilot/1','corpus_id':manifest['corpus_id'],'manifest_sha256':sha(corpus/'manifest.json'),
              'kernel':kernel.provenance(),'shape':asdict(shape),'teacher':asdict(TEACHER),
              'limits':{'train':train,'validation':validation},'reservation_manifests':reservation_receipts,
              'protected_test_lineages':sorted(protected),
              'sources':{p.name:sha(p) for p in [Path(__file__),Path(__file__).with_name('features.py')]}}
    pin=output/'identity.json'
    if pin.exists() and json.loads(pin.read_text())!=identity:raise ValueError('teacher source/configuration changed; use a new output')
    atomic(pin,(json.dumps(identity,indent=2)+'\n').encode())
    started=time.monotonic();arrays={};receipt={};rejections=[]
    for split,count in (('train',train),('validation',validation)):
        shard=manifest['shards'][split];path=corpus/shard['path']
        if not path.resolve().is_relative_to(corpus.resolve()) or sha(path)!=shard['sha256']:raise ValueError('invalid source shard')
        by=defaultdict(list)
        with gzip.open(path,'rt') as stream:
            for line in stream:
                row=json.loads(line)
                if row['split']!=split or row['purpose']!='synthetic_research':raise ValueError('evaluation-only or mislabeled source')
                by[row['template']].append(row)
        ordered=[]
        for offset in range(max(map(len,by.values()))):
            ordered.extend(by[t][offset] for t in sorted(by) if offset<len(by[t]))
        samples=[];items=[]
        for row in ordered:
            if len(samples)>=count:break
            if row['template'] in protected or row['relationship_group'] in protected:
                rejections.append({'source_id':row['id'],'split':split,'reason':'protected_frozen_test_lineage'})
                continue
            if time.monotonic()-started>=seconds:raise TimeoutError('teacher job incomplete; resume with same output')
            cache=output/'cases'/f"{row['id']}.json"
            if cache.exists():
                saved=json.loads(cache.read_text());body=dict(saved);ident=body.pop('id')
                if digest_json(body)!=ident:raise ValueError('corrupt teacher case')
                if saved['status']=='rejected':rejections.append(saved);continue
                feature={k:np.array(v,dtype=np.int32 if k in ('root','target','operation','action_variable','level','value_target') else np.float32) for k,v in saved['features'].items()}
            else:
                expr=kernel.decode(row['expression_cbor'])
                try:
                    feature,observation=supervise(expr,shape=shape)
                    saved={'status':'checked','source_id':row['id'],'family_id':row['family_id'],
                           'split':split,'template':row['template'],'relationship_group':row['relationship_group'],
                           'features':{k:v.tolist() for k,v in feature.items()},'observation':observation}
                except (ResourceLimit,TimeoutError) as error:
                    saved={'status':'rejected','source_id':row['id'],'split':split,'reason':str(error)}
                    saved['id']=digest_json(saved);atomic(cache,(json.dumps(saved)+'\n').encode());rejections.append(saved);continue
                except VerificationError as error:
                    atomic(output/'quarantine.json',json.dumps({'source':row['id'],'reason':str(error)}).encode());raise
                saved['id']=digest_json(saved);atomic(cache,(json.dumps(saved)+'\n').encode())
            samples.append(feature);items.append({k:saved[k] for k in ('source_id','family_id','template','relationship_group')})
            print(f'TEACHER {split} {len(samples)}/{count} {row["template"]}',flush=True)
        if len(samples)<count:raise ValueError(f'{split} shortage: {len(samples)}/{count}; feature bounds unchanged')
        for key,value in batch(samples).items():arrays[split+'.'+key]=value
        receipt[split]=items
    if (output/'quarantine.json').exists():raise VerificationError('quarantine blocks pilot export')
    if {r['family_id'] for r in receipt['train']} & {r['family_id'] for r in receipt['validation']}:raise ValueError('train/validation key overlap')
    if {r['relationship_group'] for r in receipt['train']} & {r['relationship_group'] for r in receipt['validation']}:raise ValueError('train/validation ancestry overlap')
    write_tensors(output/'dataset.safetensors',arrays)
    description={'schema':'neural-teacher-pilot/1','identity':identity,'records':receipt,
                 'shapes':{k:list(v.shape) for k,v in arrays.items()},'dataset_sha256':sha(output/'dataset.safetensors'),
                 'rejections':rejections,'seconds':time.monotonic()-started,
                 'usage':'engineering_smoke_only','test_shard_opened':False,'authored_or_research_content_used':False,
                 'promotion_blockers':['historical_cross_registry_reservations_unresolved','one_step_teacher_only',
                                       'ProofGarden_factory_scale_gates_open','independent_performance_evidence_absent']}
    description['id']=digest_json(description)
    atomic(output/'dataset.json',(json.dumps(description,indent=2)+'\n').encode())
    return description


def load_dataset(directory):
    directory=Path(directory)
    if (directory/'quarantine.json').exists():raise VerificationError('quarantined teacher data')
    manifest=json.loads((directory/'dataset.json').read_text());body=dict(manifest);ident=body.pop('id')
    if ident!=digest_json(body):raise ValueError('corrupt dataset manifest')
    if manifest['schema']=='neural-multistep/1':
        from .multistep import load_dataset as load_trajectories
        return load_trajectories(directory,manifest)
    if manifest['schema']!='neural-teacher-pilot/1':raise ValueError('unsupported dataset manifest')
    if sha(directory/'dataset.safetensors')!=manifest['dataset_sha256']:raise ValueError('corrupt teacher tensors')
    arrays=read_tensors(directory/'dataset.safetensors',manifest['shapes'])
    result={}
    for split in ('train','validation'):
        result[split]={}
        for name,value in arrays.items():
            prefix,key=name.split('.',1)
            if prefix==split:result[split][key]=value.astype(np.int32) if key in ('root','target','operation','action_variable','level','value_target') else value
    return result,manifest
