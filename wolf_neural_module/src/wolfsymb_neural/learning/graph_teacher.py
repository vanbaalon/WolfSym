"""Multi-step engineering supervision from an audited synthetic garden.

Only executed, admitted edges receive policy labels. Missing actions remain
masked. Wall-time teacher observations are deliberately a separate table.
"""
from collections import defaultdict
from dataclasses import asdict
import argparse
import base64
import json
from pathlib import Path
import time
import numpy as np

from .. import kernel
from ..actions import enumerate_actions
from ..contracts import Budget, Goal
from ..data.benchmark_v2 import REGISTRY
from ..errors import ResourceLimit
from ..garden.audit import audit
from ..garden.labels import label_family
from ..garden.store import GardenStore
from ..serialization import digest_json
from .checkpoint import atomic, sha, write_tensors
from .features import Shape, encode, batch


def prepare(garden, output, *, train=128, validation=32, shape=None, seconds=3500):
    if not 0 < seconds <= 3600 or min(train, validation) < 1:
        raise ValueError('invalid bounded graph-teacher job')
    started=time.monotonic(); garden,output=Path(garden),Path(output)
    shape=shape or Shape(nodes=256,actions=128)
    output.mkdir(parents=True,exist_ok=True)
    if (output/'dataset.json').exists():raise FileExistsError('dataset already frozen; use a new output directory')
    with GardenStore(garden) as store:
        config=json.loads(store.db.execute("SELECT value FROM meta WHERE key='builder_config'").fetchone()[0])
        if config.get('seed_mode')!='coverage_v2':raise ValueError('owned larger synthetic seeds required')
        if store.db.execute("SELECT COUNT(*) FROM jobs WHERE status='running'").fetchone()[0]:
            raise ValueError('finish garden jobs before taking a training snapshot')
        def deadline():
            if time.monotonic()-started>=seconds:raise ResourceLimit('graph audit job time limit')
        with kernel.ws.time_limit(max(1e-9,seconds-(time.monotonic()-started))):
            checked=audit(store,deadline=deadline,progress=lambda row:print(json.dumps(row),flush=True))
        families=list(store.db.execute('SELECT id,template,split FROM families ORDER BY id'))
        if any(split not in {'train','validation'} or REGISTRY[template]['split']!=split for _,template,split in families):
            raise ValueError('template leakage in garden')
        goal_ids={}
        for family,_,_ in families:
            if time.monotonic()-started>=seconds:raise ResourceLimit('graph labeling job time limit')
            goal_ids[family]=label_family(store,family)["goal"]
        store.db.execute('PRAGMA wal_checkpoint(TRUNCATE)')
        database_sha=sha(garden/'garden.sqlite') if (garden/'garden.sqlite').stat().st_size<=128<<20 else None
        # Large graph databases are streamed; checkpoint artifact bounds do not
        # impose a mathematical or graph-size bound on the source database.
        if database_sha is None:
            import hashlib
            with (garden/'garden.sqlite').open('rb') as stream:
                database_sha=hashlib.file_digest(stream,'sha256').hexdigest()
        budget=Budget(**config['budget']); goal=Goal(); arrays={}; records={}; rejected=[]
        def expression(node):
            blob=store.db.execute('SELECT blob FROM nodes WHERE id=?',(node,)).fetchone()[0]
            return kernel.decode(base64.b64encode(store.read_blob(blob)).decode())
        for split,count in [('train',train),('validation',validation)]:
            candidates=[]
            for family,template,owner in families:
                if owner!=split:continue
                root=store.db.execute('SELECT root FROM seeds WHERE family=?',(family,)).fetchone()[0]
                nodes=[row[0] for row in store.db.execute('SELECT DISTINCT source FROM edges WHERE family=? ORDER BY source',(family,))]
                nodes.sort(key=lambda node:(node!=root,node))
                candidates.append([(family,template,node) for node in nodes])
            # Round robin across seed families, so one large graph cannot fill
            # the training or validation set by itself.
            candidates=[group[i] for i in range(max(map(len,candidates),default=0)) for group in candidates if i<len(group)]
            samples=[];rows=[]
            for family,template,source in candidates:
                if len(samples)>=count:break
                if time.monotonic()-started>=seconds:raise ResourceLimit('graph dataset job time limit')
                value=expression(source)
                conditions=tuple(json.loads(store.db.execute('SELECT domain FROM nodes WHERE id=?',(source,)).fetchone()[0]))
                # Actions are bound to the preserved seed domain, even when a
                # later state no longer displays one of its denominators.
                root=store.db.execute('SELECT root FROM seeds WHERE family=?',(family,)).fetchone()[0]
                initial_conditions=tuple(json.loads(store.db.execute('SELECT domain FROM nodes WHERE id=?',(root,)).fetchone()[0]))
                actions,complete=enumerate_actions(value,budget=budget,conditions=initial_conditions)
                try:feature=encode(value,actions,shape=shape,budget=budget,conditions=initial_conditions)
                except ResourceLimit as error:
                    rejected.append({'family':family,'state':source,'reason':str(error)});continue
                targets={}
                for action,q,p,coverage in store.db.execute(
                    'SELECT l.action,l.q,l.probability,l.coverage FROM labels l JOIN queries q ON q.id=l.query WHERE q.family=? AND q.source=? AND q.goal=?',
                    (family,source,goal_ids[family])):
                    targets[json.loads(action)['id']]=(q,p,coverage)
                q=np.zeros(shape.actions,np.float32);mask=np.zeros_like(q)
                cost=np.zeros((shape.actions,2),np.float32);cost_mask=np.zeros_like(cost);censored=np.zeros_like(cost)
                attempts={}
                for action,elapsed,size,timeout in store.db.execute(
                    'SELECT action,seconds,output_nodes,timeout FROM attempts WHERE family=? AND source=? ORDER BY ordinal',
                    (family,source)):
                    attempts.setdefault(json.loads(action)['id'],(elapsed,size,timeout))
                for i,action in enumerate(actions):
                    label=targets.get(action.id)
                    if label and label[0] is not None and label[2]=='best_known':q[i]=label[0];mask[i]=1
                    if action.id in attempts:
                        elapsed,size,timeout=attempts[action.id]
                        cost[i,0]=np.log2(max(elapsed,1e-6));cost_mask[i,0]=1;censored[i,0]=timeout
                        if size>=0:cost[i,1]=np.log2(size+1);cost_mask[i,1]=1
                if not mask.any():
                    rejected.append({'family':family,'state':source,'reason':'no admitted catalogue continuation'});continue
                minimum=float(q[mask>0].min())
                weights=np.exp(-np.clip((q-minimum)/.05,-80,80))*mask
                feature.update(policy_target=weights/weights.sum(),policy_mask=mask,
                               cost_target=cost,cost_mask=cost_mask,cost_censored=censored,
                               value_target=np.array(int(np.clip(round((np.log2(max(1e-8,min(1,minimum)))+4)*2),0,16)),np.int32),
                               stop_target=np.array(minimum>=1,np.float32))
                scale=store.db.execute('SELECT cost FROM nodes WHERE id=?',(source,)).fetchone()[0]
                deltas=[target_cost-scale for target_cost, in store.db.execute(
                    'SELECT n.cost FROM edges e JOIN nodes n ON n.id=e.target WHERE e.family=? AND e.source=?',(family,source))]
                rows.append({'family_id':family,'source_id':source,'template':template,
                             'relationship_group':REGISTRY[template]['relationship_group'],
                             'enumeration_complete':complete,'executed_policy_actions':int(mask.sum()),
                             'increasing_edges':sum(d>0 for d in deltas),'decreasing_edges':sum(d<0 for d in deltas),
                             'domain_digest':digest_json(conditions)})
                samples.append(feature)
            if len(samples)<count:raise ValueError(f'{split} shortage: {len(samples)}/{count}; bounds unchanged')
            arrays.update({split+'.'+key:values for key,values in batch(samples).items()});records[split]=rows
        if {r['family_id'] for r in records['train']}&{r['family_id'] for r in records['validation']}:raise ValueError('family overlap')
        if {r['relationship_group'] for r in records['train']}&{r['relationship_group'] for r in records['validation']}:raise ValueError('ancestry overlap')
        write_tensors(output/'dataset.safetensors',arrays)
        manifest={'schema':'neural-teacher-pilot/1',
                  'identity':{'shape':asdict(shape),'catalogue':'v2','budget':asdict(budget),
                              'garden_config':config,'garden_database_sha256':database_sha,
                              'label_source':'graph-q/1; terminal cost plus 0.01 per action; temperature 0.05'},
                  'records':records,'shapes':{k:list(v.shape) for k,v in arrays.items()},
                  'dataset_sha256':sha(output/'dataset.safetensors'),'audit':checked,'rejections':rejected,
                  'seconds':time.monotonic()-started,'usage':'engineering_smoke_only',
                  'test_shard_opened':False,'authored_or_research_content_used':False,
                  'promotion_blockers':['factory_review_and_scale_gates_open','historical_cross_registry_reservations_unresolved',
                                        'independent_performance_evidence_absent','inverse_scramble_control_pending']}
        manifest['id']=digest_json(manifest)
        atomic(output/'dataset.json',(json.dumps(manifest,indent=2)+'\n').encode())
        return manifest


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('garden',type=Path);parser.add_argument('output',type=Path)
    parser.add_argument('--train',type=int,default=128);parser.add_argument('--validation',type=int,default=32)
    parser.add_argument('--seconds',type=float,default=3500)
    args=parser.parse_args()
    result=prepare(args.garden,args.output,train=args.train,validation=args.validation,seconds=args.seconds)
    print(json.dumps({'id':result['id'],'seconds':result['seconds'],'audit':result['audit']},indent=2))


if __name__=='__main__':main()
