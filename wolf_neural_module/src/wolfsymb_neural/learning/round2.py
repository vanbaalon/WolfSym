"""Pinned informative fitting studies over existing immutable tensor views."""
from dataclasses import asdict
import json
from pathlib import Path
import numpy as np

from .. import kernel
from ..contracts import Budget
from ..serialization import digest_json, load_json
from . import controller as M, controller_data as D, controller_training as T
from .checkpoint import atomic, sha

VERSION='simplifier-round2/1'


def save(path,value):
    atomic(path,(json.dumps(value,indent=2)+'\n').encode())


def pin(path,value):
    if path.exists() and load_json(path)!=value:raise ValueError('round2 configuration changed; use a new job version')
    save(path,value)


def informative(batch):
    return np.array([np.ptp(y[m>0])>.001 if (m>0).sum()>1 else False
        for y,m in zip(batch['benefit'],batch['mask'])])


def select_cases(cases,flags,maximum=64):
    """Train-only ancestry round robin, then hashed ordering; no model outcomes."""
    if len(cases)!=len(flags):raise ValueError('informative/case correspondence')
    groups={}
    for row,keep in zip(cases,flags):
        if row['split']!='train':raise ValueError('fitting selection accepts TRAIN only')
        if keep:groups.setdefault(row['component'],[]).append(row)
    for group in groups.values():group.sort(key=lambda r:digest_json([VERSION,r['id']]))
    return [group[i]['id'] for i in range(max(map(len,groups.values()),default=0))
        for _,group in sorted(groups.items()) if i<len(group)][:maximum]


def diagnose(dataset,models,configs,output,*,conditional=False):
    data,manifest=D.load(dataset)
    if manifest['identity']['kernel']!=kernel.provenance():raise ValueError('round2 staged kernel differs from dataset')
    cases={s:[r for r in manifest['cases'] if r['split']==s and 'tensors' in r] for s in data}
    ids=select_cases(cases['train'],informative(data['train']))
    sources={p.name:sha(p) for p in (Path(__file__),Path(M.__file__),Path(T.__file__),Path(D.__file__))}
    common={'schema':VERSION,'dataset_id':manifest['id'],'dataset_directory':str(Path(dataset).resolve()),
        'kernel':kernel.provenance(),'sources':sources,'seeds':[0,1,2],'frozen_test_opened':False}
    fit={**common,'case_ids':ids,'micro_case_ids':ids[:16],'selection':'train only; informative spread >.001; ancestry round robin then hashed id',
        'widths':[0,32],'modes':['pairwise','near_best'],'conditional_controls':[False,True] if conditional else [False],
        'epochs':20,'batch_size':4,
        'components':'policy_only','selection_metric':'mean_best_known_regret','sampler':'uniform',
        'lr':3e-4,'weight_decay':.01,'tolerance':.001,'accuracy_gate':.95,'regret_gate':.01}
    configs=Path(configs)
    pin(configs/'fit.json',fit)
    pin(configs/'search.json',{**common,'stage':'R2 pending implementation',
        'budget':asdict(Budget(seconds=1.,catalogue='v2',max_actions=512,max_states=64,max_depth=12,max_candidates=4,max_subsets=4,max_terms=20000)),
        'pending_limit':16384,'beam_width':3,'arms':['b2','action_order','deterministic_lazy','learned_lazy','deterministic_beam','learned_beam'],
        'headroom_report_sha256':sha(Path(dataset).resolve().parents[1]/'reports/strong_teacher.json')})
    pin(configs/'data.json',{**common,'stage':'R3 gated on R1/R2','factory_mechanisms':4,
        'proposed_train_groups':16,'proposed_validation_groups':8,'pilot_seeds':96,'proposal_ceiling':768,
        'states_per_seed':64,'horizons':[1,2,4,8,12],'temperature':.05,'action_penalty':.01})
    pin(configs/'train.json',{**common,'stage':'R4 gated on R1/R2/R3','epochs':20,'patience':3,
        'selection':'held informative regret; retain legacy CE control','memory_bytes':24<<30,'max_workers':8,'flint_threads':1})
    pin(configs/'eval.json',{**common,'stage':'R5 gated','historical_validation_ids':[r['id'] for r in cases['validation']],
        'seconds':[.1,1.,10.],'method_order_rotations':3,'primary':'one-second normalized checked anytime cost',
        'cluster':'audited ancestry, seed resampled within cluster','confidence':.95,
        'checkpoint_loading':'separate','strict_supervisor':True,'frozen_test':'closed'})
    splits={}
    for s,b in data.items():
        conflicts=0;comparisons=0
        for x,mask,y in zip(b['x'],b['mask'],b['benefit']):
            known=np.flatnonzero(mask>0)
            bad=[(a,c) for a in known for c in known if a<c and np.array_equal(x[a],x[c]) and abs(y[a]-y[c])>.001]
            conflicts+=bool(bad);comparisons+=len(bad)
        splits[s]={'frames':len(b['x']),'informative':int(informative(b).sum()),
            'feature_conflicting_panels':conflicts,'feature_conflicting_pairs':comparisons,
            'components':len({r['component'] for r in cases[s]})}
    previous=[]
    for seed in common['seeds']:
        root=Path(models)/f'seed-{seed}'
        p,m=M.load(root/'best');last=load_json(root/'checkpoint.json')
        previous.append({'seed':seed,'checkpoint':m['id'],'executed_steps':last['training']['step'],
            'selected_step':m['training']['step'],'selected_epoch':m['training']['epoch'],
            'metrics':{s:T.ranking_metrics(p,b,[[a['id'] for a in r['actions']] for r in cases[s]]) for s,b in data.items()}})
    comparison_path=Path(dataset).resolve().parents[1]/'reports/controller_strong_teacher.json'
    comparison=load_json(comparison_path)
    observed=comparison['observations']
    neural=[r for r in observed if r['method']=='neural']
    report={**common,'splits':splits,'fit_cases':len(ids),'fit_config_sha256':sha(configs/'fit.json'),
        'previous_models':previous,'consultation':{'runs':len(neural),
            'runs_with_measured_network_time':sum(r['network_seconds']>0 for r in neural),
            'fallbacks':sum(bool(r.get('fallback')) for r in neural),
            'per_state_call_counts':None,'limitation':'legacy native statistics do not count calls/skips; network time is only per-run evidence; instrument at R2'},
        'diagnostic_only':True,'production_promoted':False,'configs':{p.name:sha(p) for p in sorted(configs.glob('*.json'))}}
    save(output,report)
    return report


def fit(dataset,directory,config_path,output,*,micro=False,seconds=3500):
    from time import monotonic
    if not 0<seconds<=3600:raise ValueError('one-hour fitting job required')
    started=monotonic();config=load_json(config_path)
    _,manifest=D.load(dataset)
    if manifest['id']!=config['dataset_id'] or kernel.provenance()!=config['kernel']:raise ValueError('fitting source/kernel changed')
    for p in (Path(__file__),Path(M.__file__),Path(T.__file__),Path(D.__file__)):
        if sha(p)!=config['sources'][p.name]:raise ValueError('fitting source changed; refreeze in a new job version')
    selected=config['micro_case_ids'] if micro else config['case_ids']
    pin(Path(directory)/'identity.json',{'config_sha256':sha(config_path),'micro':micro,'cases':selected})
    data,manifest=D.load(dataset);cases=[r for r in manifest['cases'] if r['split']=='train' and 'tensors' in r]
    indices=[next(i for i,r in enumerate(cases) if r['id']==ident) for ident in selected]
    batch={k:v[indices] for k,v in data['train'].items()};actions=[[a['id'] for a in cases[i]['actions']] for i in indices]
    runs=[]
    for width,mode,conditional in ((w,m,c) for w in config['widths'] for m in config['modes'] for c in config.get('conditional_controls',[False])):
            for seed in config['seeds']:
                if monotonic()-started>seconds-2:return {'status':'checkpointed','runs':len(runs)}
                path=Path(directory)/f'conditional-{int(conditional)}'/f'width-{width}'/mode/f'seed-{seed}'
                if not (path/'report.json').exists():
                    result=T.train(dataset,path,seed=seed,width=width,epochs=config['epochs'],batch_size=config['batch_size'],
                        seconds=min(300.,seconds-(monotonic()-started)),mode=mode,components='policy_only',semantic_weight=0,
                        sampler='uniform',selection_metric='mean_best_known_regret',fit_case_ids=selected,diagnostic=True,conditional=conditional)
                    if result.get('status')=='checkpointed':return {'status':'checkpointed','runs':len(runs)}
                report=load_json(path/'report.json');p,m=M.load(path/'best')
                result=T.ranking_metrics(p,batch,actions)
                runs.append({'width':width,'mode':mode,'conditional':conditional,'seed':seed,'metrics':result,'selected_steps':m['training']['step'],
                    'executed_steps':report['executed_steps'],'parameter_delta_l2':report['parameter_delta_l2'],
                    'numpy_mlx_parity':report['numpy_mlx_parity'],'checkpoint':m['id'],
                    'passed':result['tie_aware_accuracy']>=config['accuracy_gate'] and result['mean_best_known_regret']<=config['regret_gate']})
                print(json.dumps(runs[-1]),flush=True)
    qualifying=[{'width':w,'mode':mode,'conditional':c} for w in config['widths'] for mode in config['modes'] for c in config.get('conditional_controls',[False])
        if all(r['passed'] for r in runs if r['width']==w and r['mode']==mode and r['conditional']==c)]
    report={'schema':VERSION,'dataset_id':config['dataset_id'],'config_sha256':sha(config_path),'cases':selected,
        'runs':runs,'qualifying_controls':qualifying,'gate_passed':bool(qualifying),'micro_diagnostic':micro,
        'scope':'training fitting only; no held generalization or search benefit established',
        'validation_used_for_selection':False,'production_promoted':False,'seconds':monotonic()-started}
    save(output,report)
    return report
