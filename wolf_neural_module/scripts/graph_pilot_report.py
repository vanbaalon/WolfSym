"""Three-seed graph learner and serial equal-time development comparison."""
import argparse
from collections import defaultdict
from dataclasses import asdict
import base64
import hashlib
import json
import os
from pathlib import Path
import sqlite3
import statistics
import time
import numpy as np
os.environ['MLX_ENABLE_TF32']='0'
import mlx.core as mx

from wolfsymb_neural import Budget,kernel,simplify
from wolfsymb_neural.actions import enumerate_actions
from wolfsymb_neural.check import replay
from wolfsymb_neural.contracts import Goal
from wolfsymb_neural.learning.checkpoint import load,atomic,sha
from wolfsymb_neural.learning.features import trim_batch
from wolfsymb_neural.learning.inference import NeuralPolicy
from wolfsymb_neural.learning.model import forward,ranking,softmax
from wolfsymb_neural.learning.teacher import load_dataset


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('garden',type=Path);p.add_argument('dataset',type=Path)
    p.add_argument('models',type=Path);p.add_argument('output',type=Path)
    p.add_argument('--cases',type=int,default=8)
    p.add_argument('--limits',type=float,nargs='+',default=[.1,1,10])
    args=p.parse_args();kernel.ws.set_threads(1)
    data,description=load_dataset(args.dataset)
    with (args.garden/'garden.sqlite').open('rb') as stream:
        if hashlib.file_digest(stream,'sha256').hexdigest()!=description['identity']['garden_database_sha256']:
            raise ValueError('garden changed after the dataset snapshot')
    db=sqlite3.connect(f'file:{(args.garden/"garden.sqlite").resolve()}?mode=ro',uri=True)
    def expression(state):
        blob=db.execute('SELECT blob FROM nodes WHERE id=?',(state,)).fetchone()[0]
        import gzip
        with gzip.open(args.garden/'blobs'/f'{blob}.cbor.gz','rb') as stream:raw=stream.read()
        if hashlib.sha256(raw).hexdigest()!=blob:raise ValueError('corrupt garden source')
        return kernel.decode(base64.b64encode(raw).decode())
    training=data['train'];validation=data['validation'];mass=np.zeros(10);counts=np.zeros(10)
    for op,target,mask in zip(training['operation'],training['policy_target'],training['policy_mask']):
        np.add.at(mass,op,target);np.add.at(counts,op,mask)
    prior=(mass+1e-3)/(counts+1e-3)
    probabilities=prior[validation['operation']]*validation['policy_mask']
    probabilities/=probabilities.sum(axis=-1,keepdims=True)
    operation_ce=float(np.mean(-np.sum(validation['policy_target']*np.log(np.maximum(probabilities,1e-20)),axis=-1)))
    teacher_budget=Budget(**description['identity']['budget']);seeds=[];policies={};load_seconds={}
    for seed in (0,1,2):
        path=args.models/f'seed-{seed}';weights,manifest,_=load(path/'best')
        run=json.loads((path/'report.json').read_text());parity={k:True for k in ('policy','cost','value','stop')};golden=0;ces=[]
        for i,record in enumerate(description['records']['validation']):
            raw=trim_batch({k:v[i:i+1] for k,v in validation.items()})
            reference=forward(weights,raw)
            accelerated=forward({k:mx.array(v) for k,v in weights.items()},
                                {k:mx.array(v) for k,v in raw.items()},xp=mx,max_depth=int(raw['level'].max()))
            mx.eval(accelerated);accelerated={k:np.asarray(v) for k,v in accelerated.items()}
            for k in parity:parity[k]&=bool(np.allclose(reference[k],accelerated[k],atol=1e-5,rtol=1e-4))
            root=db.execute('SELECT root FROM seeds WHERE family=?',(record['family_id'],)).fetchone()[0]
            conditions=tuple(json.loads(db.execute('SELECT domain FROM nodes WHERE id=?',(root,)).fetchone()[0]))
            actions,_=enumerate_actions(expression(record['source_id']),budget=teacher_budget,conditions=conditions)
            golden+=ranking(reference['policy'][0,:len(actions)],actions)==ranking(accelerated['policy'][0,:len(actions)],actions)
            prob=softmax(np.where(raw['policy_mask']>0,reference['policy'],-1e9),np)
            ces.append(float(-np.sum(raw['policy_target']*np.log(np.maximum(prob,1e-20)))))
        tick=time.monotonic();policies[seed]=NeuralPolicy(path/'best');load_seconds[seed]=time.monotonic()-tick
        seeds.append({'seed':seed,'best_checkpoint_id':manifest['id'],'best_epoch':manifest['training']['epoch'],
                      'epochs':len(run['history']),'parameters':run['parameters'],'validation_ce':statistics.mean(ces),
                      'uniform_ce':float(np.mean(np.log(validation['policy_mask'].sum(axis=-1)))),
                      'operation_prior_ce':operation_ce,'numpy_mlx_parity':parity,
                      'golden_rankings':len(ces),'golden_ranking_matches':golden,
                      'training_seconds':run['job_seconds'],'peak_memory_bytes':run['peak_memory_bytes']})
    owners={r['family_id'] for r in description['records']['validation']}
    cases=[]
    for family,template,provenance,root in db.execute(
        "SELECT f.id,f.template,f.provenance,s.root FROM families f JOIN seeds s ON s.family=f.id WHERE f.split='validation' ORDER BY f.id"):
        if family in owners:cases.append({'family':family,'template':template,'root':root,'stratum':json.loads(provenance)['stratum']})
    # Alternate size strata, retaining deterministic family order within each.
    small=[r for r in cases if r['stratum']==0];large=[r for r in cases if r['stratum']==1]
    cases=[group[i] for i in range(max(len(small),len(large))) for group in (small,large) if i<len(group)][:args.cases]
    observations=[]
    for case in cases:
        expr=expression(case['root'])
        for seconds in args.limits:
            budget=Budget(seconds=seconds,catalogue='v2',max_candidates=2,max_subsets=8,
                          max_depth=12,max_states=64,max_actions=2048)
            methods=[('b2_python',None,'python'),('b2_native',None,'native')]
            methods += [(f'neural_seed_{seed}',policies[seed],'python') for seed in (0,1,2)]
            methods += [('neural_seed_0_load',args.models/'seed-0/best','python')]
            # Counterbalance order without overlapping jobs or restarting time.
            rotation=(len(observations)//len(methods))%len(methods)
            methods=methods[rotation:]+methods[:rotation]
            for name,policy,backend in methods:
                if isinstance(policy,NeuralPolicy):policy.clear()
                tick=time.monotonic()
                result=simplify(expr,budget=budget,backend=backend,
                                **({'strategy':'neural','model':policy} if policy is not None else {'strategy':'b2'}))
                wall=time.monotonic()-tick
                assert result.check.accepted and replay(result.to_dict())==result.value
                row={**case,'seconds':seconds,'method':name,'before':result.complexity_before,
                     'after':result.complexity_after,'wall_seconds':wall,'trace_depth':len(result.trace),
                     'network_seconds':result.stats.network_seconds,'actions':result.stats.actions_attempted,
                     'states':result.stats.states_expanded,'max_depth_reached':result.stats.max_depth_reached,
                     'loading_seconds':getattr(result,'checkpoint_loading_seconds',0.),
                     'fallback':getattr(result,'fallback_reason',None),'overrun_seconds':max(0.,wall-seconds),
                     'check':'passed','path_replay':'passed'}
                observations.append(row);print(json.dumps(row),flush=True)
    pairs=[]
    for case in cases:
        for seconds in args.limits:
            rows={r['method']:r for r in observations if r['family']==case['family'] and r['seconds']==seconds}
            for seed in (0,1,2):
                neural=rows[f'neural_seed_{seed}'];baseline=rows['b2_python'];native=rows['b2_native']
                pairs.append({'family':case['family'],'stratum':case['stratum'],'seconds':seconds,'seed':seed,
                              'delta_leaf_count':baseline['after']-neural['after'],
                              'native_delta_leaf_count':native['after']-neural['after'],
                              'normalized_delta':(baseline['after']-neural['after'])/max(1,baseline['before'])})
    clustered=defaultdict(list)
    for row in pairs:clustered[row['family']].append(row['normalized_delta'])
    means=np.array([np.mean(v) for v in clustered.values()]);rng=np.random.default_rng(0)
    boot=np.mean(rng.choice(means,size=(2000,len(means)),replace=True),axis=1)
    summary={'pairs':len(pairs),'neural_better':sum(r['delta_leaf_count']>0 for r in pairs),
             'equal':sum(r['delta_leaf_count']==0 for r in pairs),'neural_worse':sum(r['delta_leaf_count']<0 for r in pairs),
             'median_resident_network_fraction':statistics.median(r['network_seconds']/r['wall_seconds'] for r in observations if r['method'] in {f'neural_seed_{s}' for s in (0,1,2)}),
             'family_clustered_normalized_delta_95pct':np.quantile(boot,[.025,.975]).tolist(),
             'families':len(means),'fallbacks':sum(r['fallback'] is not None for r in observations)}
    report={'schema':'graph-neural-pilot/1','dataset_id':description['id'],'dataset_sha256':description['dataset_sha256'],
            'kernel':kernel.provenance(),'runtime':kernel.ws._core.neural.version(),'training':seeds,
            'resident_loading_seconds':load_seconds,'observations':observations,'pairs':pairs,'summary':summary,
            'protocol':'serial; fresh solver caches; resident model and fresh checkpoint loading reported separately; process/OS caches shared',
            'test_shards_opened':False,'usage':'validation_engineering_only','production_promoted':False,
            'neural_benefit_claimed':False,'limitations':description['promotion_blockers']+[
                'small development sample, not frozen ablation','bounded full-DAG features; unsupported shapes fall back',
                'Python learned action ranking; value/cost/stop frontier control pending','native baseline has different orchestration',
                'source kernel/OS caches are shared; not cold-cache performance evidence'],
            'sources':{str(path):sha(path) for path in [Path(__file__),*sorted((Path(__file__).resolve().parents[1]/'src/wolfsymb_neural/learning').glob('*.py'))]}}
    report['gates']={
        'validation_loss_below_trivial_predictors':all(s['validation_ce']<min(s['uniform_ce'],s['operation_prior_ce']) for s in seeds),
        'numpy_mlx_score_parity':all(all(s['numpy_mlx_parity'].values()) for s in seeds),
        'all_golden_rankings_match':all(s['golden_rankings']==s['golden_ranking_matches'] for s in seeds),
        'positive_family_clustered_interval':summary['family_clustered_normalized_delta_95pct'][0]>0,
        'observed_median_inference_share_below_25pct':summary['median_resident_network_fraction']<=.25,
        'frozen_ablation_completed':False,'inverse_scramble_ablation_completed':False,
        'headline_or_production_promotion':False}
    atomic(args.output,(json.dumps(report,indent=2)+'\n').encode());db.close()
    print(json.dumps({'training':seeds,'summary':summary},indent=2))


if __name__=='__main__':main()
