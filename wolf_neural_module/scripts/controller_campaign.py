"""Reproduce the arithmetic-controller pilot; local data/checkpoints stay local."""
import argparse
from dataclasses import replace
import json
from pathlib import Path
import numpy as np
from wolfsymb_neural import kernel,Budget,simplify
from wolfsymb_neural.learning import controller_data as D,controller as M,recipes as R
from wolfsymb_neural.learning.controller_training import train
from wolfsymb_neural.learning.checkpoint import atomic,sha
from wolfsymb_neural.check import replay
from wolfsymb_neural.serialization import load_json,digest_json

ROOT=Path(__file__).resolve().parents[1]
LOCAL=ROOT/'local'
SOURCE=LOCAL/'search-seeds-500-v1';OLD=LOCAL/'search-seed-teacher-current-v2';TEACHERS=LOCAL/'search-seed-current-teachers-v1'


def inputs(catalogue="v2",per_family=12):
    from wolfsymb_neural.learning.reversible import seeds
    if catalogue=='v3':return [*seeds(per_family),*D.contrast_seeds(200)]
    return [*D.contrast_seeds(200),
        *D.existing_trajectory_seeds(SOURCE,OLD,TEACHERS,maximum=48),
        *D.existing_trajectory_seeds(SOURCE,OLD,TEACHERS,split='validation',maximum=12)]


def compare(dataset,models,output,*,budgets=(.1,1.,10.),profile="legacy",amortized=True):
    m=D._manifest(Path(dataset)/'dataset.json');cases=[r for r in m['cases'] if r['split']=='validation' and 'tensors' in r]
    catalogue=m['identity']['budget']['catalogue'];dimension=M.contract(catalogue)[1]
    observations=[];parity=[];loading=[]
    for seed in (0,1,2):
        from time import monotonic
        started=monotonic();policy=M.ControllerPolicy(Path(models)/f'seed-{seed}'/'best',amortized=amortized);p=policy.parameters
        policy.install(kernel.ws._core.neural.Session());loading.append(monotonic()-started)
        x=np.random.default_rng(0).normal(size=(64,dimension)).astype(np.float32)
        args=[policy.manifest['width'],p['input.w'].ravel().tolist(),p['input.b'].tolist(),p.get('output.w',np.array([])).ravel().tolist(),p.get('output.b',np.array([])).tolist()]
        native=kernel.ws._core.neural.controller_predict_typed(*args,dimension,*[p.get('policy.'+n,np.array([])).ravel().tolist() for n in ('op','inner','coeff')],x.tolist())
        parity.append(bool(np.allclose(M.forward(p,x),native,atol=1e-5,rtol=1e-4)))
        for row in cases:
            import base64
            from wolfsymb_neural.garden.store import GardenStore
            with GardenStore(m.get('garden_directory',Path(dataset)/'garden')) as store:
                blob=store.db.execute('SELECT blob FROM nodes WHERE id=?',(row['root'],)).fetchone()[0]
                expr=kernel.decode(base64.b64encode(store.read_blob(blob)).decode())
            for seconds in budgets:
                b=Budget(seconds=seconds,catalogue=catalogue,max_states=128,max_actions=512,max_depth=8,max_candidates=8,max_subsets=8,max_terms=20000)
                methods=[('b2',{}),('neural',{'strategy':'neural','model':policy})]
                if (seed+cases.index(row))%2:methods.reverse()
                for name,kwargs in methods:
                    # Identical lazy catalogue/scheduling machinery for both arms.
                    from wolfsymb_neural.search.native import search as native_search
                    session=kernel.ws._core.neural.Session();session.search_profile(profile,512)
                    if name=='neural':policy.install(session)
                    result=native_search(expr,budget=b,strategy=name,session=session)
                    if replay(result.to_dict())!=result.value:raise ValueError('comparison replay failed')
                    observations.append({'seed':seed,'case':row['id'],'component':row['component'],'seconds':seconds,'method':name,
                        'before':result.complexity_before,'after':result.complexity_after,'elapsed':result.stats.elapsed_seconds,
                        'overrun':result.stats.budget_overrun_seconds,'network_seconds':result.stats.network_seconds,
                        'actions':result.stats.actions_attempted,'fallback':next((f for f in result.stats.failures if f['stage']=='controller_fallback'),None),
                        'controller_calls':result.stats.controller_calls,'controller_skips':result.stats.controller_skips,
                        'controller_abstentions':result.stats.controller_abstentions,'improvements':result.stats.improvements,
                        'verification_failures':[f for f in result.stats.failures if f['stage']=='endpoint_verification']})
    pairs=[]
    for row in observations:
        if row['method']!='neural':continue
        base=next(b for b in observations if b['case']==row['case'] and b['seed']==row['seed'] and b['seconds']==row['seconds'] and b['method']=='b2')
        pairs.append({'component':row['component'],'delta':(base['after']-row['after'])/max(1,row['before'])})
    groups={k:np.mean([p['delta'] for p in pairs if p['component']==k]) for k in sorted({p['component'] for p in pairs})}
    means=np.array(list(groups.values()));rng=np.random.default_rng(0)
    ci=np.quantile(rng.choice(means,(4000,len(means)),replace=True).mean(axis=1),[.025,.975]).tolist()
    report={'schema':'arithmetic-controller-pilot/2','dataset_id':m['id'],'kernel':kernel.provenance(),'numpy_native_parity':parity,
        'resident_model_loading_seconds':loading,'consultation':'amortized/2' if amortized else 'every-panel','profile':profile,'catalogue':catalogue,'observations':observations,'wins':sum(p['delta']>0 for p in pairs),'ties':sum(p['delta']==0 for p in pairs),'losses':sum(p['delta']<0 for p in pairs),
        'component_interval':ci,'components':len(groups),'production_promoted':False,'neural_benefit_claimed':False,
        'frozen_test_shards_opened':False,'strict_wall_time_claim':False,'script_sha256':sha(Path(__file__)),
        'limitations':['small pilot, rotating method order; resident weights and fresh search caches; not strict isolated-deadline comparison','new contrast ancestry review pending']}
    atomic(output,(json.dumps(report,indent=2)+'\n').encode());return report


def main():
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('command',choices=['prepare','train','compare','recipes','student'])
    p.add_argument('--dataset',type=Path,default=None);p.add_argument('--models',type=Path,default=None)
    p.add_argument('--catalogue',choices=('v2','v3'),default='v2');p.add_argument('--per-family',type=int,default=12);p.add_argument('--epochs',type=int,default=20);p.add_argument('--budgets',type=float,nargs='+',default=[.1,1.]);p.add_argument('--profile',choices=['legacy','audit-eager','audit-lazy'],default='audit-lazy');p.add_argument('--every-panel',action='store_true')
    p.add_argument('--garden',type=Path);p.add_argument('--seconds',type=float,default=3500);p.add_argument('--workers',type=int,default=8);p.add_argument('--output',type=Path)
    a=p.parse_args();kernel.ws.set_threads(1)
    a.dataset=a.dataset or (LOCAL/'controller-next-data-v7' if a.command=='prepare' else LOCAL/'controller-features-v5')
    a.models=a.models or (LOCAL/'controller-next-models-v7' if a.command=='train' else LOCAL/'controller-final-v6/full')
    if a.command=='prepare':
        rows,receipt=D.reserve(inputs(a.catalogue,a.per_family),corpora=[LOCAL/'benchmark-candidate-v3',LOCAL/'benchmark-coverage-v2-r2'])
        a.dataset.mkdir(parents=True,exist_ok=True);atomic(a.dataset/'reservations.json',(json.dumps(receipt,indent=2)+'\n').encode())
        result=D.prepare(rows,a.dataset,seconds=a.seconds,workers=a.workers,budget=replace(D.DEFAULT,catalogue=a.catalogue,max_actions=64,max_depth=8,max_candidates=8,max_subsets=8,seconds=5),panel_size=12,maximum=128,garden_directory=a.garden)
    elif a.command=='train':
        result={str(seed):train(a.dataset,a.models/f'seed-{seed}',seed=seed,epochs=a.epochs,batch_size=16,seconds=min(a.seconds,1100),conditional=a.catalogue=='v3',mode='near_best',objective='ns2',semantic_weight=0,selection_metric='mean_best_known_regret') for seed in (0,1,2)}
    elif a.command=='compare':result=compare(a.dataset,a.models,a.output or ROOT/'reports/controller_pilot.json',budgets=a.budgets,profile=a.profile,amortized=not a.every_panel)
    elif a.command=='student':
        m=load_json(a.dataset/'dataset.json');eligible={r['id'] for r in m['cases'] if r['split']=='train' and 'tensors' in r}
        base=list(D.rows_from_view(a.dataset,fallback_rows=inputs()));policy=M.ControllerPolicy(a.models/'seed-0'/'best')
        # Keep the base mixture; at most ~30% of seed jobs are new student states.
        # Prioritize actual ranking errors on TRAIN, then mine visited states.
        _,manifest=D.load(a.dataset);by_id={r['id']:r for r in base};ranked=[]
        from wolfsymb_neural.learning.checkpoint import read_tensors
        for case in manifest['cases']:
            if case['id'] not in by_id or 'tensors' not in case:continue
            tensor=Path(case.get('artifact_directory',a.dataset))/'cases'/f'{case['id']}.safetensors'
            arrays=read_tensors(tensor,case['tensors']['shapes']);mask=arrays['mask']>0
            scores=M.forward(policy.parameters,arrays['x'])[:,0]
            chosen=int(np.where(mask,scores,-1e9).argmax());regret=float(np.max(arrays['benefit'][mask])-arrays['benefit'][chosen]) if mask.any() else 0
            ranked.append((regret,case['id']))
        ordered=[by_id[key] for _,key in sorted(ranked,key=lambda p:(-p[0],p[1]))]
        # Spend ~30% of the combined configured action work on failures.
        original_actions=manifest['identity']['budget']['max_actions'];student_actions=max(128,2*original_actions)
        count=max(1,round(len(base)*.3/.7*original_actions/student_actions))
        additional=list(D.student_seeds(ordered,policy,maximum=count))
        result=D.augment(a.dataset,additional,a.output or LOCAL/'controller-student-v2',seconds=a.seconds,workers=a.workers,
                         budget=replace(D.DEFAULT,max_actions=student_actions,max_depth=12),panel_size=6)
    else:
        from wolfsymb_neural.learning.recipe_experiment import run
        result=run(a.dataset,a.models/'recipe-experiment',seconds=a.seconds,output=a.output)
    print(json.dumps({k:v for k,v in result.items() if k in ('status','id','garden','wins','ties','losses','components','component_interval')},indent=2))


if __name__=='__main__':main()
