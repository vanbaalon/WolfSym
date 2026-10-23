"""Engineering-only learner and equal-wall-time checks. Never opens a test shard."""
from collections import Counter
from dataclasses import asdict
import gzip
import json
import os
from pathlib import Path
import time
import statistics
import numpy as np
os.environ['MLX_ENABLE_TF32']='0'
import mlx.core as mx
from wolfsymb_neural import kernel,simplify,Budget
from wolfsymb_neural.check import replay
from wolfsymb_neural.learning.checkpoint import load,sha
from wolfsymb_neural.learning.teacher import load_dataset
from wolfsymb_neural.learning.model import forward,softmax,ranking
from wolfsymb_neural.contracts import Action
from wolfsymb_neural.learning.training import metrics
from wolfsymb_neural.learning.inference import NeuralPolicy

root=Path(__file__).resolve().parents[1]
data,manifest=load_dataset(root/'local/neural-teacher-pilot-v2')
# Fit this operation-only predictor on train targets, never validation targets.
train=data['train'];validation=data['validation'];mass=np.zeros(10);counts=np.zeros(10)
for operation,target,mask in zip(train['operation'],train['policy_target'],train['policy_mask']):
    for op,t,m in zip(operation,target,mask):
        mass[op]+=t;counts[op]+=m
prior=(mass+1e-3)/(counts+1e-3)
prob=prior[validation['operation']]*validation['policy_mask'];prob/=prob.sum(axis=-1,keepdims=True)
prior_ce=float(np.mean(-np.sum(validation['policy_target']*np.log(np.maximum(prob,1e-20)),axis=-1)))
seeds=[]
for seed in (0,1,2):
    directory=root/f'local/neural-ns-s-pilot-v4/seed-{seed}'
    report=json.loads((directory/'report.json').read_text());p,m,shape=load(directory/'best')
    output=forward(p,validation);logits=np.where(validation['policy_mask']>0,output['policy'],-1e9)
    accelerated=forward({k:mx.array(v) for k,v in p.items()},{k:mx.array(v) for k,v in validation.items()},
                        xp=mx,max_depth=int(validation['level'].max()))
    parity={k:bool(np.allclose(output[k],np.asarray(accelerated[k]),atol=1e-5,rtol=1e-4)) for k in output}
    golden=[]
    for i,row in enumerate(manifest['records']['validation']):
        case=json.loads((root/'local/neural-teacher-pilot-v2/cases'/f"{row['source_id']}.json").read_text())
        actions=[Action.from_dict(a['action']) for a in case['observation']['attempts']]
        golden.append(ranking(output['policy'][i,:len(actions)],actions)==ranking(np.asarray(accelerated['policy'])[i,:len(actions)],actions))
    pred=softmax(logits,np);ce=float(np.mean(-np.sum(validation['policy_target']*np.log(np.maximum(pred,1e-20)),axis=-1)))
    seeds.append({'seed':seed,'epochs':len(report['history']),'parameters':report['parameters'],
                  'best_checkpoint_id':m['id'],'best_validation_policy_ce':ce,'operation_prior_ce':prior_ce,
                  'uniform_ce':float(np.mean(np.log(validation['policy_mask'].sum(axis=-1)))),
                  'beats_operation_prior':ce<prior_ce,'numpy_mlx_parity':report['numpy_mlx_parity'],
                  'best_checkpoint_full_validation_parity':parity,'golden_ranking_matches':sum(golden),'golden_rankings':len(golden),
                  'best_epoch':m['training']['epoch'],
                  'peak_memory_bytes':report['peak_memory_bytes'],'training_job_seconds':report['job_seconds']})
# Use seed 0's validation-selected epoch for this diagnostic; no seed promotion.
checkpoint=root/'local/neural-ns-s-pilot-v4/seed-0/best'
tick=time.monotonic();resident=NeuralPolicy(checkpoint);resident_loading=time.monotonic()-tick
source=root/'local/benchmark-coverage-v2-r2';corpus=json.loads((source/'manifest.json').read_text())
wanted={r['source_id'] for r in manifest['records']['validation'][:8]};problems=[]
with gzip.open(source/corpus['shards']['validation']['path'],'rt') as stream:
    for line in stream:
        row=json.loads(line)
        if row['id'] in wanted:problems.append(row)
observations=[]
for row in problems:
    expr=kernel.decode(row['expression_cbor'])
    for seconds in (.1,1.):
        budget=Budget(seconds=seconds,max_actions=128,max_states=16,max_candidates=8,max_nodes=20000,max_terms=20000)
        for strategy in ('b2','neural'):
            tick=time.monotonic()
            kwargs={'strategy':strategy,'budget':budget,'backend':'python'}
            if strategy=='neural':kwargs['model']=checkpoint
            result=simplify(expr,**kwargs);wall=time.monotonic()-tick
            assert result.check.accepted and replay(result.to_dict())==result.value
            observations.append({'source_id':row['id'],'template':row['template'],'seconds':seconds,
                                 'strategy':strategy,'before':result.complexity_before,'after':result.complexity_after,
                                 'wall_seconds':wall,'network_seconds':result.stats.network_seconds,
                                 'checkpoint_loading_seconds':getattr(result,'checkpoint_loading_seconds',0.),
                                 'overrun_seconds':max(0.,wall-seconds),'actions':result.stats.actions_attempted,
                                 'fallback':getattr(result,'fallback_reason',None),'replay':'passed'})
pairs=[]
for i in range(0,len(observations),2):
    b,n=observations[i:i+2];pairs.append({'seconds':b['seconds'],'delta_leaf_count':b['after']-n['after']})
resident_observations=[]
for row in problems:
    expr=kernel.decode(row['expression_cbor'])
    for seconds in (.1,1.):
        resident.clear()  # No solver-result reuse across evaluated problems.
        budget=Budget(seconds=seconds,max_actions=128,max_states=16,max_candidates=8,max_nodes=20000,max_terms=20000)
        tick=time.monotonic();result=simplify(expr,strategy='neural',model=resident,budget=budget,backend='python');wall=time.monotonic()-tick
        assert result.check.accepted and replay(result.to_dict())==result.value
        reference=next(o for o in observations if o['source_id']==row['id'] and o['seconds']==seconds and o['strategy']=='b2')
        resident_observations.append({'source_id':row['id'],'seconds':seconds,'after':result.complexity_after,
                                      'wall_seconds':wall,'network_seconds':result.stats.network_seconds,
                                      'fallback':result.fallback_reason,'delta_leaf_count':reference['after']-result.complexity_after,
                                      'replay':'passed'})
report={'schema':'neural-network-pilot/1','parameters':seeds[0]['parameters'],
        'data':{'id':manifest['id'],'train_queries':96,'validation_queries':32,
                'train_templates':sorted({r['template'] for r in manifest['records']['train']}),
                'validation_templates':sorted({r['template'] for r in manifest['records']['validation']}),
                'dataset_sha256':manifest['dataset_sha256'],'test_shard_opened':False,
                'purpose':'engineering_only','historical_reservation_conflicts':'unresolved; no production or independent holdout admission'},
        'training':seeds,'resume':json.loads((root/'local/neural-resume-parity-v4.json').read_text()),
        'search_observations':observations,'paired_deltas':pairs,
        'mlx_device':str(mx.default_device()),'mlx_device_info':mx.device_info(),'precision':'float32;MLX_ENABLE_TF32=0',
        'resident_model_loading_seconds':resident_loading,'resident_observations':resident_observations,
        'search_summary':{'pairs':len(pairs),'neural_better':sum(p['delta_leaf_count']>0 for p in pairs),
                          'equal':sum(p['delta_leaf_count']==0 for p in pairs),'neural_worse':sum(p['delta_leaf_count']<0 for p in pairs),
                          'resident_pairs':len(resident_observations),
                          'resident_neural_better':sum(o['delta_leaf_count']>0 for o in resident_observations),
                          'resident_equal':sum(o['delta_leaf_count']==0 for o in resident_observations),
                          'resident_neural_worse':sum(o['delta_leaf_count']<0 for o in resident_observations),
                          'median_cold_network_fraction':statistics.median(o['network_seconds']/o['wall_seconds'] for o in observations if o['strategy']=='neural'),
                          'median_resident_network_fraction':statistics.median(o['network_seconds']/o['wall_seconds'] for o in resident_observations)},
        'promotion_ready':False,'full_phase_d_gate_passed':False,
        'limitations':manifest['promotion_blockers']+['v1 actions and leaf-count only','full-DAG feature bounds; polynomial blocks pending',
                                                       'subtree embedding cache pending','value/cost/stop not used to control search yet',
                                                       'small validation diagnostic is not the frozen ablation'],
        'sources':{str(p.relative_to(root)):sha(p) for p in [*sorted((root/'src/wolfsymb_neural/learning').glob('*.py')),
                                                         root/'src/wolfsymb_neural/__init__.py',root/'src/wolfsymb_neural/search/baselines.py',
                                                         root/'src/wolfsymb_neural/cli.py',root/'src/wolfsymb_neural/diagnostics.py',
                                                         root/'tests/test_learning.py',Path(__file__)]}}
(root/'reports/neural_pilot.json').write_text(json.dumps(report,indent=2)+'\n')
print(json.dumps({'training':seeds,'search_summary':report['search_summary']},indent=2))
