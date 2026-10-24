"""Engineering comparison on outcome-unfiltered held construction components."""
import argparse
from collections import defaultdict
import json
from pathlib import Path
import statistics
import time
import numpy as np

from wolfsymb_neural import Budget,kernel,simplify
from wolfsymb_neural.check import replay
from wolfsymb_neural.contracts import Action
from wolfsymb_neural.learning import model
from wolfsymb_neural.learning.checkpoint import atomic,load,sha
from wolfsymb_neural.learning.features import trim_batch
from wolfsymb_neural.learning.inference import NeuralPolicy
from wolfsymb_neural.learning.multistep import GuardedChecker
from wolfsymb_neural.learning.search_seed_teacher import read_export
from wolfsymb_neural.learning.teacher import load_dataset
from wolfsymb_neural.serialization import digest_json


def finalize(report,journal):
    """Keep full partition records local and pin them by hashes in the report."""
    identity=report['identity'];receipt=identity['source']
    report['evidence']={'journal_sha256':sha(journal),'evaluation_identity_sha256':digest_json(identity),
        'evaluator_snapshot':str(journal.with_name('evaluator.py')),'reporter_sha256':sha(Path(__file__))}
    report['identity']={**identity,'source':{k:receipt[k] for k in
        ('manifest_sha256','resume_identity','current_teacher_manifest_sha256')}}
    groups=defaultdict(list)
    for row in report['observations']:groups[row['method']].append(row)
    report['timing_audit']={'basis':'Complete simplify wall times; no allowance was restarted',
        'max_total_overrun_seconds':max(r['overrun_seconds'] for r in report['observations']),
        'max_native_call_overrun_seconds':max(r['native_call_overrun_seconds'] for r in report['observations']),
        'by_method':{k:{'max_overrun_seconds':max(r['overrun_seconds'] for r in rs),
            'runs_over_10ms_late':sum(r['overrun_seconds']>.01 for r in rs)} for k,rs in groups.items()},
        'strict_wall_time_ablation_passed':False,
        'comparison_interpretation':'Final checked output quality under requested allowances; substantial algebra-call overruns prevent a strict wall-ceiling performance claim.'}
    report['gates']={'numpy_mlx_scores':all(all(t['parity'].values()) for t in report['training']),
        'golden_rankings':report['golden_matches']==report['golden_rankings'],
        'validation_below_uniform_and_operation_prior':all(t['validation_ce']<min(t['uniform_ce'],t['operation_prior_ce']) for t in report['training']),
        'positive_component_interval_vs_b2_python':report['comparisons']['b2_python']['descriptive_clustered_95pct'][0]>0,
        'positive_component_interval_vs_b2_native':report['comparisons']['b2_native']['descriptive_clustered_95pct'][0]>0,
        'strict_wall_time_ablation':False,'production_promotion':False}
    return report


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    for name in ('source','teachers','dataset','models','output'):parser.add_argument(name,type=Path)
    args=parser.parse_args();kernel.ws.set_threads(1)
    rows,_,receipt=read_export(args.source,args.teachers);data,manifest=load_dataset(args.dataset)
    roles={r['id']:r for r in manifest['identity']['partition']['records']}
    groups=defaultdict(list)
    for row in rows:
        role=roles[row['id']]
        if role['split']=='validation':groups[role['component'],row['size']['stratum']].append(row)
    selected=[min(group,key=lambda r:digest_json(['pilot/1',r['seed_id']])) for _,group in sorted(groups.items())]
    # Selection uses ancestry/size only, including seeds without teacher paths.
    plan={'dataset_id':manifest['id'],'case_ids':[r['id'] for r in selected],
          'selection':'one stable-hash seed per held ancestry component and size stratum; teacher outcomes ignored',
          'budgets':[.1,1.],'actions':{'catalogue':'v2','max_states':200,'max_actions':20000,
              'max_depth':16,'max_candidates':32,'max_subsets':32}}
    local=args.models/'comparison';local.mkdir(parents=True,exist_ok=True)
    atomic(local/'plan.json',(json.dumps(plan,indent=2)+'\n').encode())
    import mlx.core as mx
    mx.set_memory_limit(24<<30)
    training=[];policies={};loading={};val=data['validation'];train=data['train']
    mass=np.full(10,1e-3);counts=np.full(10,1e-3)
    for op,target,mask in zip(train['operation'],train['policy_target'],train['policy_mask']):
        np.add.at(mass,op,target);np.add.at(counts,op,mask)
    prior=(mass/counts)[val['operation']]*val['policy_mask'];prior/=np.maximum(prior.sum(axis=-1,keepdims=True),1e-20)
    active=val['policy_mask'].sum(axis=-1)>0
    prior_ce=float(np.mean(-np.sum(val['policy_target']*np.log(np.maximum(prior,1e-20)),axis=-1)[active]))
    observations=[o for c in manifest['cases'] if c['split']=='validation'
                  for o in c['metadata']['observations'] if o['expert'] is not None]
    for seed in (0,1,2):
        path=args.models/f'seed-{seed}';weights,checkpoint,_=load(path/'best')
        run=json.loads((path/'report.json').read_text());accelerated={k:mx.array(v) for k,v in weights.items()}
        parity={key:True for key in ('policy','value','cost','stop')};goldens=0;matches=0;ce=[]
        for start in range(0,len(val['root']),8):
            raw=trim_batch({k:v[start:start+8] for k,v in val.items()})
            reference=model.forward(weights,raw)
            actual=model.forward(accelerated,{k:mx.array(v) for k,v in raw.items()},xp=mx,max_depth=int(raw['level'].max()))
            mx.eval(actual);actual={k:np.asarray(v) for k,v in actual.items()}
            for key in parity:parity[key]&=bool(np.allclose(reference[key],actual[key],atol=1e-5,rtol=1e-4))
            for i in range(len(raw['root'])):
                acts=[Action.from_dict(t['action']) for t in observations[start+i]['attempts']]
                matches+=model.ranking(reference['policy'][i,:len(acts)],acts)==model.ranking(actual['policy'][i,:len(acts)],acts)
                goldens+=1;mask=raw['policy_mask'][i]>0
                probability=model.softmax(np.where(mask,reference['policy'][i],-1e9),np)
                ce.append(float(-np.sum(raw['policy_target'][i]*np.log(np.maximum(probability,1e-20)))))
        if not all(parity.values()):raise ValueError('NumPy/MLX score parity failed')
        name=f'neural_{seed}';tick=time.monotonic();policies[name]=NeuralPolicy(path/'best');loading[name]=time.monotonic()-tick
        training.append({'seed':seed,'checkpoint_id':checkpoint['id'],'epochs':len(run['history']),
            'best_epoch':checkpoint['training']['epoch'],'validation_ce':float(np.mean(ce)),
            'uniform_ce':float(np.log(val['policy_mask'].sum(axis=-1)[active]).mean()),'operation_prior_ce':prior_ce,
            'parity':parity,'golden_rankings':goldens,'golden_matches':matches,
            'job_seconds':run['job_seconds'],'peak_memory_bytes':run['peak_memory_bytes']})
    identity={'dataset_id':manifest['id'],'source':receipt,'plan':plan,'kernel':kernel.provenance(),
              'runtime':kernel.ws._core.neural.version(),'checkpoints':{k:p.manifest['id'] for k,p in policies.items()},
              'script_sha256':sha(Path(__file__))}
    journal=local/'observations.json';measurements=[]
    if journal.exists():
        previous=json.loads(journal.read_text())
        if previous['identity']!=identity:raise ValueError('comparison resume identity differs')
        measurements=previous['observations']
    else:atomic(journal.with_name('evaluator.py'),Path(__file__).read_bytes())
    for index,row in enumerate(selected):
        source=kernel.decode(row['expression_cbor']);guards=[kernel.decode(g['expression_cbor']) for g in row['domain']['construction_divisors']]
        for seconds in plan['budgets']:
            budget=Budget(seconds=seconds,**plan['actions'],max_nodes=400000,max_terms=400000,max_coefficient_bits=131072,max_power=256)
            methods=[('b2_python','b2','python',None),('b2_native','b2','native',None)]
            methods += [(name,'neural','python',policy) for name,policy in policies.items()]
            shift=index%len(methods)
            for name,strategy,backend,policy in methods[shift:]+methods[:shift]:
                if any(r['id']==row['id'] and r['seconds']==seconds and r['method']==name for r in measurements):continue
                if policy:policy.clear()
                tick=time.monotonic();result=simplify(source,budget=budget,strategy=strategy,backend=backend,
                    **({'model':policy} if policy else {}));elapsed=time.monotonic()-tick
                if not result.check.accepted or replay(result.to_dict())!=result.value:raise ValueError('selected path failed replay')
                GuardedChecker(source,guards,budget).check(result.value)
                atomic(local/f'trace-{digest_json([row["id"],seconds,name])}.json',json.dumps(result.to_dict()).encode())
                record={'id':row['id'],'family':row['family'],'component':roles[row['id']]['component'],
                    'stratum':row['size']['stratum'],'seconds':seconds,'method':name,'before':result.complexity_before,
                    'after':result.complexity_after,'trace_depth':len(result.trace),'wall_seconds':elapsed,
                    'overrun_seconds':max(0,elapsed-seconds),'network_seconds':result.stats.network_seconds,
                    'native_call_overrun_seconds':result.stats.native_call_overrun_seconds,
                    'states':result.stats.states_expanded,'actions':result.stats.actions_attempted,
                    'fallback':getattr(result,'fallback_reason',None),'check':'passed','replay':'passed','guarded_points':8}
                measurements.append(record);atomic(journal,json.dumps({'identity':identity,'observations':measurements}).encode())
                print(json.dumps({'case':index+1,'method':name,'seconds':seconds,'after':record['after']}),flush=True)
    comparisons={}
    for target in ('b2_python','b2_native'):
        pairs=[]
        for row in selected:
            for seconds in plan['budgets']:
                group={r['method']:r for r in measurements if r['id']==row['id'] and r['seconds']==seconds}
                for seed in (0,1,2):
                    delta=group[target]['after']-group[f'neural_{seed}']['after']
                    pairs.append({'id':row['id'],'component':roles[row['id']]['component'],
                                  'delta':delta,'normalized_delta':delta/max(1,group[target]['before'])})
        clustered=defaultdict(list)
        for p in pairs:clustered[p['component']].append(p['normalized_delta'])
        means=np.array([np.mean(v) for v in clustered.values()]);rng=np.random.default_rng(0)
        interval=np.quantile(np.mean(rng.choice(means,size=(4000,len(means)),replace=True),axis=1),[.025,.975]).tolist()
        comparisons[target]={'wins':sum(p['delta']>0 for p in pairs),'ties':sum(p['delta']==0 for p in pairs),
            'losses':sum(p['delta']<0 for p in pairs),'ancestry_components':len(clustered),'descriptive_clustered_95pct':interval}
    report={'schema':'search-seed-neural-pilot/1','identity':identity,'training':training,'resident_loading_seconds':loading,
        'comparisons':comparisons,'observations':measurements,'selected_cases':len(selected),
        'golden_matches':sum(t['golden_matches'] for t in training),'golden_rankings':sum(t['golden_rankings'] for t in training),
        'median_network_fraction':statistics.median(r['network_seconds']/max(r['wall_seconds'],1e-9) for r in measurements if r['method'].startswith('neural')),
        'fallbacks':sum(bool(r['fallback']) for r in measurements),'test_shards_opened':False,
        'neural_benefit_claimed':False,'production_promoted':False,
        'protocol':'Serial rotating order; fresh solver/model caches; resident loading separately measured. OS/kernel caches and other host jobs shared; not cold-cache performance evidence.',
        'limitations':manifest['promotion_blockers']+['only three held ancestry components; descriptive pilot interval',
            '0.1 and 1 second diagnostics only; frozen equal-time ablations and 10 second profile pending']}
    report=finalize(report,journal)
    atomic(args.output,(json.dumps(report,indent=2)+'\n').encode());print(json.dumps(comparisons,indent=2))


if __name__=='__main__':main()
