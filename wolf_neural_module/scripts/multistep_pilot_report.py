"""Serial held-family comparison of authored-trajectory fine-tunes and baselines."""
import argparse
from collections import defaultdict
from dataclasses import asdict
import json
import os
from pathlib import Path
import statistics
import time
import numpy as np
os.environ['MLX_ENABLE_TF32']='0'

from wolfsymb_neural import Budget,Goal,kernel,simplify
from wolfsymb_neural.check import replay
from wolfsymb_neural.learning.checkpoint import atomic,load,save,sha
from wolfsymb_neural.learning.features import trim_batch
from wolfsymb_neural.learning.inference import NeuralPolicy
from wolfsymb_neural.learning.model import forward,ranking,softmax
from wolfsymb_neural.learning.multistep import source_rows
from wolfsymb_neural.learning.teacher import load_dataset
from wolfsymb_neural.serialization import digest_json
from wolfsymb_neural.contracts import Action


def interval(pairs,key='family'):
    groups=defaultdict(list)
    for row in pairs:groups[row[key]].append(row['normalized_delta'])
    means=np.array([np.mean(v) for v in groups.values()]);rng=np.random.default_rng(0)
    values=np.mean(rng.choice(means,size=(4000,len(means)),replace=True),axis=1)
    return np.quantile(values,[.025,.975]).tolist()


def main():
    p=argparse.ArgumentParser(description=__doc__)
    for name in ('source','dataset','models','previous_models','plan','output'):p.add_argument(name,type=Path)
    p.add_argument('--max-actions',type=int,default=1000000)
    p.add_argument('--max-states',type=int,default=4096)
    p.add_argument('--action-only',action='store_true',help='derive checked manifests disabling value priorities; preserve weights and originals')
    args=p.parse_args();kernel.ws.set_threads(1)
    if not 1<=args.max_actions<=1000000 or not 1<=args.max_states<=4096:raise ValueError('invalid comparison resource caps')
    data,description=load_dataset(args.dataset);plan=json.loads(args.plan.read_text())
    if plan['dataset_id']!=description['id']:raise ValueError('comparison plan dataset differs')
    rows,receipt=source_rows(args.source);by_id={r['id']:r for r in rows}
    validation={r['id'] for r in description['identity']['partition']['records'] if r['split']=='validation'}
    components={r['id']:r['component'] for r in description['identity']['partition']['records']}
    if not set(plan['case_ids'])<=validation:raise ValueError('comparison must use held-out families')
    selected=[by_id[k] for k in plan['case_ids']]
    policies={};loading={};training=[];val=data['validation'];train=data['train']
    mass=np.full(10,1e-3);counts=np.full(10,1e-3)
    for op,target,mask in zip(train['operation'],train['policy_target'],train['policy_mask']):
        np.add.at(mass,op,target);np.add.at(counts,op,mask)
    probability=(mass/counts)[val['operation']]*val['policy_mask']
    probability/=np.maximum(probability.sum(axis=-1,keepdims=True),1e-20)
    active=val['policy_mask'].sum(axis=-1)>0
    prior_ce=float(np.mean(-np.sum(val['policy_target']*np.log(np.maximum(probability,1e-20)),axis=-1)[active]))
    import mlx.core as mx
    mx.set_memory_limit(24<<30)
    for seed in (0,1,2):
        name=f'neural_{seed}';path=args.models/f'seed-{seed}'
        weights,manifest,shape=load(path/'best');run=json.loads((path/'report.json').read_text())
        checkpoint=path/'best'
        if args.action_only:
            checkpoint=path/'action-only'
            manifest=save(checkpoint,weights,shape=shape,training={**manifest['training'],
                'search_control':'action_ranking/1','control_parent_checkpoint_id':manifest['id'],
                'control_selection':'validation ablation; weights unchanged; no production promotion'})
        parity={k:True for k in ('policy','cost','value','stop')};matches=0;goldens=0;ces=[]
        observations=[o for c in description['cases'] if c['split']=='validation' for o in c['metadata']['observations']
                      if o['index'] not in {e['index'] for e in c['metadata']['excluded_states']}]
        w={k:mx.array(v) for k,v in weights.items()}
        for offset in range(0,len(val['root']),8):
            raw=trim_batch({k:v[offset:offset+8] for k,v in val.items()})
            a=forward(weights,raw);b=forward(w,{k:mx.array(v) for k,v in raw.items()},xp=mx,max_depth=int(raw['level'].max()))
            mx.eval(b);b={k:np.asarray(v) for k,v in b.items()}
            for k in parity:parity[k]&=bool(np.allclose(a[k],b[k],atol=1e-5,rtol=1e-4))
            for i in range(len(raw['root'])):
                if not raw['policy_mask'][i].any():continue
                mask=raw['policy_mask'][i]>0
                actions=[Action.from_dict(t['action']) for t in observations[offset+i]['attempts']]
                actions=[act for j,act in enumerate(actions) if mask[j]]
                matches+=ranking(a['policy'][i,:len(mask)][mask],actions)==ranking(b['policy'][i,:len(mask)][mask],actions);goldens+=1
                logits=np.where(mask,a['policy'][i],-1e9);prob=softmax(logits,np)
                ces.append(float(-np.sum(raw['policy_target'][i]*np.log(np.maximum(prob,1e-20)))))
        tick=time.monotonic();policies[name]=NeuralPolicy(checkpoint);loading[name]=time.monotonic()-tick
        tick=time.monotonic();policies[f'previous_{seed}']=NeuralPolicy(args.previous_models/f'seed-{seed}/best');loading[f'previous_{seed}']=time.monotonic()-tick
        training.append({'seed':seed,'checkpoint_id':manifest['id'],'best_epoch':manifest['training']['epoch'],
                         'epochs':len(run['history']),'initial_validation':run['initial_validation'],
                         'validation_ce':float(np.mean(ces)),'uniform_ce':float(np.log(val['policy_mask'].sum(axis=-1)[active]).mean()),
                         'operation_prior_ce':prior_ce,'parity':parity,'golden_rankings':goldens,'golden_matches':matches,
                         'training_seconds':run['job_seconds'],'peak_memory_bytes':run['peak_memory_bytes']})
    # All training/parity work is finished before serial timing begins.
    identity={'dataset_id':description['id'],'plan':plan,'checkpoints':{k:v.manifest['id'] for k,v in policies.items()},
              'sources':{str(path):sha(path) for path in [Path(__file__),*sorted((Path(__file__).resolve().parents[1]/'src/wolfsymb_neural/learning').glob('*.py'))]},
              'kernel':kernel.provenance(),'runtime':kernel.ws._core.neural.version(),
              'new_model_action_only':args.action_only,
              'budget_profile':{'max_actions':args.max_actions,'max_states':args.max_states,'max_candidates':32,'max_subsets':32,'max_depth':16}}
    journal=args.output.with_suffix('.observations.json')
    if journal.exists():
        old=json.loads(journal.read_text())
        if old['identity']!=identity:raise ValueError('comparison resume identity differs')
        measurements=old['observations']
    else:measurements=[]
    for case in selected:
        expr=kernel.decode(case['expression_cbor'])
        for seconds in plan['budgets']:
            budget=Budget(seconds=seconds,catalogue='v2',max_candidates=32,max_subsets=32,max_states=args.max_states,
                          max_actions=args.max_actions,max_depth=16,max_nodes=400000,max_terms=400000,max_coefficient_bits=131072)
            methods=[('b2_python','b2','python',None),('b2_native','b2','native',None),('b3_native','b3','native',None)]
            methods += [(name,'neural','python',policy) for name,policy in policies.items()]
            rotation=(selected.index(case)+plan['budgets'].index(seconds))%len(methods)
            for name,strategy,backend,policy in methods[rotation:]+methods[:rotation]:
                if any(r['id']==case['id'] and r['seconds']==seconds and r['method']==name for r in measurements):continue
                if policy is not None:policy.clear()
                load_average=os.getloadavg()
                tick=time.monotonic();result=simplify(expr,budget=budget,strategy=strategy,backend=backend,
                                                    **({'model':policy} if policy else {}));wall=time.monotonic()-tick
                if not result.check.accepted or replay(result.to_dict())!=result.value:raise ValueError('selected path failed independent replay')
                item={'id':case['id'],'family':case['family'],'seconds':seconds,'method':name,
                      'before':result.complexity_before,'after':result.complexity_after,'reference':case['size']['reference_leaves'],
                      'wall_seconds':wall,'overrun_seconds':max(0,wall-seconds),'trace_depth':len(result.trace),
                      'host_load_average_before':load_average,'host_load_average_after':os.getloadavg(),
                      'states':result.stats.states_expanded,'actions':result.stats.actions_attempted,
                      'stop_reason':result.stop_reason,'budget_limit':result.stats.budget_limit,
                      'max_depth_reached':result.stats.max_depth_reached,'enumeration_complete':result.stats.enumeration_complete,
                      'network_seconds':result.stats.network_seconds,'loading_seconds':getattr(result,'checkpoint_loading_seconds',0.),
                      'fallback':getattr(result,'fallback_reason',None),'check':'passed','replay':'passed'}
                measurements.append(item);atomic(journal,(json.dumps({'identity':identity,'observations':measurements},indent=2)+'\n').encode())
                print(json.dumps(item),flush=True)
    comparisons={}
    for target in ('b2_python','b2_native','b3_native','previous_matched_seed'):
        pairs=[]
        for case in selected:
            for seconds in plan['budgets']:
                group={r['method']:r for r in measurements if r['id']==case['id'] and r['seconds']==seconds}
                for seed in (0,1,2):
                    base=group[f'previous_{seed}' if target=='previous_matched_seed' else target];new=group[f'neural_{seed}']
                    pairs.append({'id':case['id'],'family':case['family'],'seconds':seconds,'seed':seed,
                                  'component':components[case['id']],
                                  'delta':base['after']-new['after'],'normalized_delta':(base['after']-new['after'])/max(1,new['before'])})
        comparisons[target]={'wins':sum(r['delta']>0 for r in pairs),'ties':sum(r['delta']==0 for r in pairs),
                             'losses':sum(r['delta']<0 for r in pairs),'family_clustered_95pct':interval(pairs),
                             'construction_motif_component_95pct':interval(pairs,'component'),'pairs':pairs}
    fractions=[r['network_seconds']/max(r['wall_seconds'],1e-9) for r in measurements if r['method'].startswith('neural_')]
    report={'schema':'multistep-neural-pilot/1','identity':identity,'corpus_receipt':receipt,'training':training,
            'resident_loading_seconds':loading,'observations':measurements,'comparisons':comparisons,
            'median_network_fraction':statistics.median(fractions),'fallbacks':sum(r['fallback'] is not None for r in measurements),
            'protocol':'Serial, rotating order, fresh solver/model score caches per problem; resident model loading separately measured. Shared OS/kernel caches; not cold-cache performance evidence.',
            'test_shards_opened':False,'neural_benefit_claimed':False,'production_promoted':False,
            'limitations':description['promotion_blockers']+['five held construction families; not a frozen ablation',
                'Python learned frontier versus native deterministic orchestration','nine training states excluded by feature bounds',
                'old/new comparison changes weights and feature bounds; not a frozen data-only ablation',
                'other workspace jobs are not isolated from the timing host',
                'one-step difficulty is exhaustive only for the recorded catalogue; 186 truncated catalogues']}
    report['gates']={'numpy_mlx_scores':all(all(t['parity'].values()) for t in training),
        'golden_rankings':all(t['golden_matches']==t['golden_rankings'] for t in training),
        'validation_below_uniform_and_operation_prior':all(t['validation_ce']<min(t['uniform_ce'],t['operation_prior_ce']) for t in training),
        'positive_interval_vs_b2_python':comparisons['b2_python']['family_clustered_95pct'][0]>0,
        'frozen_ablation_complete':False,'production_promotion':False}
    atomic(args.output,(json.dumps(report,indent=2)+'\n').encode())
    print(json.dumps({k:{q:v for q,v in value.items() if q!='pairs'} for k,value in comparisons.items()},indent=2))


if __name__=='__main__':main()
