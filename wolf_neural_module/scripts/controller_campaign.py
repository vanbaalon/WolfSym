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


def compare(dataset,models,output,*,budgets=(.1,1.,10.),profile="legacy",amortized=True,isolated=False,job_seconds=3500,reserve_every=0):
    from contextlib import ExitStack
    from time import monotonic
    from wolfsymb_neural.search.native import search as native_search
    from wolfsymb_neural.learning.deadline import DeadlineSolver
    from wolfsymb_neural.garden.store import GardenStore
    import base64
    if not 0<job_seconds<=3600 or not budgets or min(budgets)<=0 or max(budgets)>=job_seconds:raise ValueError('comparison job/time bounds')
    if type(reserve_every) is not int or not 0<=reserve_every<=1024 or reserve_every and profile!='audit-lazy':raise ValueError('invalid baseline reserve')
    job_started=monotonic()
    m=D._manifest(Path(dataset)/'dataset.json')
    cases=[r for r in m['cases'] if r['split']=='validation' and 'tensors' in r]
    if not cases:raise ValueError('validation inputs required')
    catalogue=m['identity']['budget']['catalogue'];dimension=M.contract(catalogue)[1]
    identity={'dataset':m['id'],'models':[sha(Path(models)/f'seed-{s}'/'best/checkpoint.json') for s in (0,1,2)],
        'budgets':list(budgets),'profile':profile,'amortized':amortized,'isolated':isolated,'kernel':kernel.provenance(),
        'resident_protocol':'prewarm-each-request/2' if isolated else None,'baseline_reserve_every':reserve_every,
        'script_sha256':sha(Path(__file__))}
    run_id=digest_json(identity);artifacts=LOCAL/'controller-comparison-paths'/run_id;artifacts.mkdir(parents=True,exist_ok=True)
    observations=[];parity=[];loading=[];last=monotonic()
    with ExitStack() as stack:
        for seed in (0,1,2):
            started=monotonic();policy=M.ControllerPolicy(Path(models)/f'seed-{seed}'/'best',amortized=amortized);p=policy.parameters
            policy.install(kernel.ws._core.neural.Session());loading.append(monotonic()-started)
            x=np.random.default_rng(0).normal(size=(64,dimension)).astype(np.float32)
            args=[policy.manifest['width'],p['input.w'].ravel().tolist(),p['input.b'].tolist(),p.get('output.w',np.array([])).ravel().tolist(),p.get('output.b',np.array([])).tolist()]
            native=kernel.ws._core.neural.controller_predict_typed(*args,dimension,*[p.get('policy.'+n,np.array([])).ravel().tolist() for n in ('op','inner','coeff')],x.tolist())
            parity.append(bool(np.allclose(M.forward(p,x),native,atol=1e-5,rtol=1e-4)))
            if not parity[-1]:raise ValueError('NumPy/native parity failed')
            solvers={}
            if isolated:
                for name,checkpoint in (('b2',None),('neural',Path(models)/f'seed-{seed}'/'best')):
                    solver=stack.enter_context(DeadlineSolver(checkpoint,profile=profile,max_children=512,amortized=amortized,reserve_every=reserve_every if name=='neural' else 0))
                    solver.warm();solvers[name]=solver
            for ordinal,row in enumerate(cases):
                with GardenStore(m.get('garden_directory',Path(dataset)/'garden')) as store:
                    blob=store.db.execute('SELECT blob FROM nodes WHERE id=?',(row['root'],)).fetchone()[0]
                    expr=kernel.decode(base64.b64encode(store.read_blob(blob)).decode())
                for seconds in budgets:
                    b=Budget(seconds=seconds,catalogue=catalogue,max_states=128,max_actions=512,max_depth=8,max_candidates=8,max_subsets=8,max_terms=20000)
                    methods=['b2','neural']
                    if (seed+ordinal)%2:methods.reverse()
                    for name in methods:
                        if monotonic()-job_started+seconds+1>=job_seconds:
                            checkpoint={'status':'checkpointed','id':run_id,'completed':len(observations)}
                            atomic(Path(output).with_suffix('.partial.json'),(json.dumps(checkpoint)+'\n').encode());return checkpoint
                        key=f'{seed}-{row["id"]}-{seconds:g}-{name}';path=artifacts/(key+'.json')
                        if path.exists():
                            saved=D._manifest(path);document=saved['document'];observation=saved['observation']
                        else:
                            envelope={}
                            if isolated:
                                envelope=solvers[name].solve_resident(expr,budget=b);document=envelope['result']
                                if envelope['resident_worker'] is not True:raise ValueError('resident observation started without a warm worker')
                            else:
                                session=kernel.ws._core.neural.Session();session.search_profile(profile,512)
                                if name=='neural':policy.install(session)
                                if name=='neural' and reserve_every:session.baseline_reserve(reserve_every)
                                document=native_search(expr,budget=b,strategy=name,session=session).to_dict()
                            stats=document['stats']
                            timeline=envelope.get('incumbents',stats['verified_improvements'])
                            observation={'seed':seed,'case':row['id'],'component':row['component'],'seconds':seconds,'method':name,
                                'before':document['complexity_before'],'after':document['complexity_after'],'elapsed':stats['elapsed_seconds'],
                                'overrun':stats['budget_overrun_seconds'],'network_seconds':stats['network_seconds'],'actions':stats['actions_attempted'],
                                'fallback':next((f for f in stats['failures'] if f['stage']=='controller_fallback'),None),
                                'controller_calls':stats['controller_calls'],'controller_skips':stats['controller_skips'],
                                'controller_abstentions':stats['controller_abstentions'],'verified_improvements':timeline,
                                'baseline_reserved_actions':stats.get('baseline_reserved_actions',0),
                                'worker_completed':envelope.get('worker_completed'),'snapshots_admitted':envelope.get('snapshots_admitted'),
                                'checkpoint_loading_seconds':envelope.get('checkpoint_loading_seconds'),
                                'startup_seconds':envelope.get('startup_seconds'),'resident_worker':envelope.get('resident_worker'),
                                'resident_prewarm_seconds':envelope.get('resident_prewarm_seconds'),
                                'verification_failures':[f for f in stats['failures'] if f['stage']=='endpoint_verification']}
                            atomic(path,(json.dumps({'document':document,'observation':observation})+'\n').encode())
                        if replay(document)!=kernel.decode(document['output_cbor']):raise ValueError('comparison replay failed')
                        observations.append({**observation,'path_artifact':str(path.relative_to(ROOT)),'path_sha256':sha(path)})
                        if monotonic()-last>=240:
                            atomic(Path(output).with_suffix('.partial.json'),(json.dumps({'id':run_id,'completed':len(observations)})+'\n').encode());last=monotonic()
            for solver in solvers.values():solver.close()
    def time_to(row,cost):
        return next((e['seconds'] for e in row['verified_improvements'] if e['cost']<=cost and e['seconds']<=row['seconds']),None)
    def area(row):
        previous=0.;cost=row['before'];total=0.
        for event in row['verified_improvements']:
            at=min(row['seconds'],event['seconds']);total+=max(0.,at-previous)*cost
            previous=at;cost=min(cost,event['cost'])
        return (total+max(0.,row['seconds']-previous)*cost)/max(1e-9,row['seconds']*row['before'])
    pairs=[]
    for row in observations:
        if row['method']!='neural':continue
        base=next(b for b in observations if b['case']==row['case'] and b['seed']==row['seed'] and b['seconds']==row['seconds'] and b['method']=='b2')
        pairs.append({'seed':row['seed'],'case':row['case'],'seconds':row['seconds'],'component':row['component'],
            'delta':(base['after']-row['after'])/max(1,row['before']),
            'baseline_time_to_final':time_to(base,base['after']),'neural_time_to_baseline_quality':time_to(row,base['after']),
            'baseline_anytime_cost_area':area(base),'neural_anytime_cost_area':area(row)})
    groups={k:np.mean([p['delta'] for p in pairs if p['component']==k]) for k in sorted({p['component'] for p in pairs})}
    means=np.array(list(groups.values()));rng=np.random.default_rng(0)
    ci=np.quantile(rng.choice(means,(4000,len(means)),replace=True).mean(axis=1),[.025,.975]).tolist()
    report={'schema':'arithmetic-controller-pilot/3','run_id':run_id,'identity':identity,'dataset_id':m['id'],'kernel':kernel.provenance(),
        'numpy_native_parity':parity,'resident_model_loading_seconds':loading,'consultation':('amortized/3' if catalogue=='v3' else 'amortized/2') if amortized else 'every-panel',
        'profile':profile,'catalogue':catalogue,'observations':observations,'pairs':pairs,
        'wins':sum(p['delta']>0 for p in pairs),'ties':sum(p['delta']==0 for p in pairs),'losses':sum(p['delta']<0 for p in pairs),
        'component_interval':ci,'components':len(groups),'production_promoted':False,'neural_benefit_claimed':False,
        'frozen_test_shards_opened':False,'isolated_deadline_supervision':isolated,'strict_wall_time_claim':False,
        'script_sha256':sha(Path(__file__)),
        'limitations':[f'engineering pilot; descriptive interval from {len(groups)} held ancestry components',
            'bounded teachers supply best-known endpoints; no optimality claim',
            'supervisor accounts IPC and admission time but is not a hard real-time guarantee' if isolated else 'single process; non-interruptible native calls may overrun']}
    atomic(output,(json.dumps(report,indent=2)+'\n').encode());return report


def main():
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('command',choices=['prepare','train','compare','recipes','student','trace','failure','queues','cpu-teachers','fit-pilot','compare-pilot','cost-fit','cost-compare'])
    p.add_argument('--dataset',type=Path,default=None);p.add_argument('--models',type=Path,default=None)
    p.add_argument('--catalogue',choices=('v2','v3'),default='v2');p.add_argument('--per-family',type=int,default=12);p.add_argument('--epochs',type=int,default=20);p.add_argument('--width',type=int,choices=[0,32,64],default=32);p.add_argument('--budgets',type=float,nargs='+',default=[.1,1.]);p.add_argument('--profile',choices=['legacy','audit-eager','audit-lazy'],default='audit-lazy');p.add_argument('--every-panel',action='store_true');p.add_argument('--isolated',action='store_true')
    p.add_argument('--garden',type=Path);p.add_argument('--seconds',type=float,default=3500);p.add_argument('--workers',type=int,default=8);p.add_argument('--output',type=Path)
    p.add_argument('--training-mode',choices=('near_best','imitation'),default='near_best')
    p.add_argument('--capture',type=Path);p.add_argument('--maximum',type=int,default=32);p.add_argument('--blocks',type=int,default=2)
    p.add_argument('--additional',type=Path)
    p.add_argument('--constructor-version',help='Restrict TRAIN capture to a registered constructor version')
    p.add_argument('--reuse-admission',action='store_true',help='Opt into bound checked-incumbent evidence reuse during capture')
    p.add_argument('--replacement-scope',choices=('root','ancestry'),default='root')
    p.add_argument('--replacement-limit',type=int)
    p.add_argument('--cpu-seconds',type=float,default=120)
    a=p.parse_args();kernel.ws.set_threads(1)
    a.dataset=a.dataset or (LOCAL/'controller-next-data-v7' if a.command=='prepare' else LOCAL/'controller-features-v5')
    a.models=a.models or (LOCAL/'controller-next-models-v7' if a.command=='train' else LOCAL/'controller-final-v6/full')
    if a.command=='cost-fit':
        from wolfsymb_neural.learning.cost_calibration import prepare
        if a.output is None:raise ValueError('cost-fit requires --output')
        result=prepare(a.dataset,a.models,a.output,seconds=a.seconds)
    elif a.command=='cost-compare':
        from wolfsymb_neural.learning.performance import compare_training_views
        if a.output is None:raise ValueError('cost-compare requires --output')
        report=load_json(a.models/'report.json')
        if report.get('schema')!='selected-action-cost/1' or report.get('status')!='complete':raise ValueError('qualified cost controls required')
        result=compare_training_views(a.models,a.output,seconds=a.seconds,blocks=a.blocks,budgets=a.budgets,include_global_cost=True)
    elif a.command=='queues':
        from wolfsymb_neural.learning.failure_coverage import queues
        if a.capture is None or a.output is None:raise ValueError('queues requires --capture and --output')
        result=queues(a.dataset,a.capture,a.output,seconds=a.seconds,maximum=a.maximum)
    elif a.command=='cpu-teachers':
        from wolfsymb_neural.learning.teacher_budget import prepare
        if a.capture is None or a.output is None:raise ValueError('cpu-teachers requires a queues --capture and --output')
        result=prepare(a.dataset,a.capture,a.output,seconds=a.seconds,workers=a.workers,cpu_seconds=a.cpu_seconds,maximum=a.maximum,
            budget=replace(D.DEFAULT,catalogue='v3',seconds=2,max_actions=64,max_depth=8,max_candidates=8,max_subsets=8))
    elif a.command=='compare-pilot':
        from wolfsymb_neural.learning.performance import compare_training_views
        if a.output is None:raise ValueError('compare-pilot requires --output')
        result=compare_training_views(a.models,a.output,seconds=a.seconds,blocks=a.blocks,budgets=a.budgets)
    elif a.command=='fit-pilot':
        from wolfsymb_neural.learning.failure_coverage import fit_views
        if a.output is None or a.additional is None:raise ValueError('fit-pilot requires --additional and --output')
        result=fit_views(a.dataset,a.additional,a.output,seconds=a.seconds,scope=a.replacement_scope,maximum=a.replacement_limit)
    elif a.command=='trace':
        from wolfsymb_neural.learning.failure_coverage import collect
        if a.output is None:raise ValueError('trace requires explicit --output')
        result=collect(a.dataset,a.models,a.output,maximum=a.maximum,seconds=a.seconds,blocks=a.blocks,budgets=a.budgets,
            constructor_version=a.constructor_version,reuse_admission=a.reuse_admission)
    elif a.command=='failure':
        from wolfsymb_neural.learning.failure_coverage import prepare
        if a.output is None or a.capture is None:raise ValueError('failure requires --capture and --output')
        result=prepare(a.dataset,a.capture,a.output,seconds=a.seconds,workers=a.workers,maximum=a.maximum)
    elif a.command=='prepare':
        rows,receipt=D.reserve(inputs(a.catalogue,a.per_family),corpora=[LOCAL/'benchmark-candidate-v3',LOCAL/'benchmark-coverage-v2-r2'])
        a.dataset.mkdir(parents=True,exist_ok=True);atomic(a.dataset/'reservations.json',(json.dumps(receipt,indent=2)+'\n').encode())
        result=D.prepare(rows,a.dataset,seconds=a.seconds,workers=a.workers,budget=replace(D.DEFAULT,catalogue=a.catalogue,max_actions=64,max_depth=8,max_candidates=8,max_subsets=8,seconds=5),panel_size=12,maximum=128,garden_directory=a.garden)
    elif a.command=='train':
        result={str(seed):train(a.dataset,a.models/f'seed-{seed}',seed=seed,width=a.width,epochs=a.epochs,batch_size=16,seconds=min(a.seconds,1100),conditional=a.catalogue=='v3',mode=a.training_mode,objective='ns2',semantic_weight=0,selection_metric='objective_mean_best_known_regret') for seed in (0,1,2)}
    elif a.command=='compare':result=compare(a.dataset,a.models,a.output or ROOT/'reports/controller_pilot.json',budgets=a.budgets,profile=a.profile,amortized=not a.every_panel,isolated=a.isolated,job_seconds=min(a.seconds,3500))
    elif a.command=='student':
        m=D._manifest(a.dataset/'dataset.json');eligible={r['id'] for r in m['cases'] if r['split']=='train' and 'tensors' in r}
        base=list(D.rows_from_view(a.dataset,fallback_rows=inputs(a.catalogue,a.per_family)));policy=M.ControllerPolicy(a.models/'seed-0'/'best',amortized=not a.every_panel)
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
                         budget=replace(D.DEFAULT,catalogue=a.catalogue,max_actions=student_actions,max_depth=12,max_candidates=8,max_subsets=8,seconds=5),panel_size=12 if a.catalogue=='v3' else 6,maximum=128)
    else:
        from wolfsymb_neural.learning.recipe_experiment import run
        result=run(a.dataset,a.models/'recipe-experiment',seconds=a.seconds,output=a.output)
    print(json.dumps({k:v for k,v in result.items() if k in ('status','id','garden','wins','ties','losses','components','component_interval')},indent=2))


if __name__=='__main__':main()
