"""Matched scratch-learning diagnostic on deterministic prefix supervision.

Root holdouts are inside fit ancestry. They never select checkpoints; final
weights are diagnostic-only and cannot guide search. No solver-benefit claim.
"""
from pathlib import Path
import time
import numpy as np

from ..serialization import digest_json,load_json
from . import controller_data as D,controller as M,controller_training as T,controller_metrics as CM
from . import root_holdout as H
from .checkpoint import sha
from .failure_coverage import _pin
from .performance import save

VERSION='clean-prefix-fit-diagnostic/1'


def evaluate(parameters, batch, cases):
    ids=[[a['id'] for a in c['actions']] for c in cases]
    scores=M.forward(parameters,batch['x'])[:,:,0]
    result=CM.evaluate_scores(scores,batch,ids,objective='ns2')
    floor=batch['witness_floor_mask']*(batch['witness_ns2_benefit']>0)
    gap=np.maximum(batch['witness_ns2_benefit']-scores,0)
    result['positive_floor_constraints']=int(floor.sum())
    result['mean_floor_shortfall']=float((gap*floor).sum()/max(1,floor.sum()))
    result['floor_mse']=float((gap*gap*floor).sum()/max(1,floor.sum()))
    return result


def trivial_scores(batch, cases, operation_means=None):
    scores=np.zeros_like(batch['mask'])
    if operation_means is not None:
        for i,case in enumerate(cases):
            for j,action in enumerate(case['actions']):
                scores[i,j]=operation_means.get(action['operation'],operation_means['fallback'])
    return scores


def run(module, directory, config_path, *, seconds=900, prepare=False):
    module,directory=Path(module),Path(directory);config=load_json(config_path);started=time.monotonic()
    for ref in config['inputs'].values():
        if sha(module/ref['path'])!=ref['sha256']:raise ValueError('clean fit input changed: '+ref['path'])
    sources=[(module/config['inputs'][k]['path']).parent for k in ('bounds','anchors')]
    cases=[]
    for source in sources:
        manifest=D._manifest(source/'dataset.json')
        cases.extend({**case,'artifact_directory':str(source.resolve())} for case in manifest['cases'])
    partition=load_json(module/config['inputs']['partition']['path']);fold=H.freeze(cases,partition)
    identity={'schema':VERSION,'config':config,'sources':{p.name:sha(p) for p in (
        Path(__file__),Path(H.__file__),Path(T.__file__),Path(M.__file__),Path(D.__file__),Path(CM.__file__))}}
    _pin(directory/'identity.json',identity);_pin(directory/'root-partition.json',fold)
    view={'schema':D.VERSION,'identity':{'features':'arithmetic-relations/5','budget':{'catalogue':'v3'}},
        'cases':cases,'root_holdout':fold,'global_splits_preserved':True,'frozen_test_opened':False,
        'usage':'diagnostic root folds inside frozen fit ancestry; final-epoch comparison only'}
    view['id']=digest_json(view);_pin(directory/'view/dataset.json',view)
    if prepare:
        print({'roots':len(fold['roots']),'held_roots':sum(r=='validation' for r in fold['roots'].values()),
            'panels':len(cases)},flush=True);return
    if (directory/'report.json').exists():
        frozen=load_json(directory/'report.json')
        if frozen['identity']!=identity:raise ValueError('frozen diagnostic report identity differs')
        for fit in frozen['fits']:
            if sha(directory/fit['checkpoint_path']/'checkpoint.json')!=fit['checkpoint_sha256']:
                raise ValueError('frozen diagnostic checkpoint changed')
        print({'status':'complete','fits':len(frozen['fits']),'reused_report':True},flush=True);return
    data,source=D.load(directory/'view',require_clean_teacher=True);data,by_role=H.apply(data,source)
    if any(not np.any(part['mask']) for part in data.values()):raise ValueError('fit-root holdout has no resolved anchors')
    action_ids={s:[[a['id'] for a in c['actions']] for c in rows] for s,rows in by_role.items()}
    values={};all_values=[]
    for i,case in enumerate(by_role['train']):
        for j,action in enumerate(case['actions']):
            if data['train']['mask'][i,j]:
                value=float(data['train']['ns2_benefit'][i,j]);all_values.append(value)
                values.setdefault(action['operation'],[]).append(value)
    operation_means={k:float(np.mean(v)) for k,v in values.items()};operation_means['fallback']=float(np.mean(all_values))
    baselines={s:{name:CM.evaluate_scores(trivial_scores(b,by_role[s],op),b,action_ids[s],objective='ns2')
        for name,op in (('constant',None),('fit_operation_mean',operation_means))} for s,b in data.items()}
    results=[]
    for seed in config['seeds']:
        initial=M.initialize(seed,0,conditional=True,catalogue='v3')
        initial_metrics={s:evaluate(initial,b,by_role[s]) for s,b in data.items()}
        for weight in config['floor_weights']:
            output=directory/'fits'/f'seed-{seed}'/f'floor-{weight}'
            remaining=seconds-(time.monotonic()-started)
            if remaining<35:save(directory/'progress.json',{'status':'checkpointed','fits':len(results)});return
            trained=T.train(directory/'view',output,seed=seed,width=0,epochs=config['epochs'],
                batch_size=config['batch_size'],seconds=remaining,mode='pairwise',objective='ns2',semantic_weight=0,
                components='full',conditional=True,diagnostic=True,root_holdout=True,require_clean_teacher=True,
                benefit_only=True,witness_floor_weight=weight)
            if trained.get('status')=='checkpointed':return
            parameters,checkpoint=M.load(output)
            for key,value in parameters.items():
                frozen=np.ones_like(value,dtype=bool)
                if key in ('input.w','input.b'):frozen[...,0]=False
                if key.startswith('policy.'):frozen.fill(False)
                if not np.array_equal(value[frozen],initial[key][frozen]):raise ValueError('frozen diagnostic head changed')
            try:M.ControllerPolicy(output)
            except ValueError as error:
                if 'diagnostic fitting' not in str(error):raise
            else:raise ValueError('diagnostic checkpoint unexpectedly eligible for search')
            results.append({'seed':seed,'floor_weight':weight,'checkpoint':checkpoint['id'],
                'checkpoint_path':str(output.relative_to(directory)),'checkpoint_sha256':sha(output/'checkpoint.json'),
                'steps':trained['executed_steps'],'selected':'final epoch; holdout unused by optimizer or selection',
                'initial':initial_metrics,'final':{s:evaluate(parameters,b,by_role[s]) for s,b in data.items()},
                'frozen_heads_unchanged':True,'search_use_rejected':True,'parity':trained['numpy_mlx_parity']})
            print({'seed':seed,'floor_weight':weight,'steps':trained['executed_steps'],
                'holdout_regret':results[-1]['final']['validation']['mean_best_known_regret']},flush=True)
    save(directory/'report.json',{'schema':VERSION,'identity':identity,'root_partition':fold['id'],
        'panel_counts':{s:len(v) for s,v in by_role.items()},'resolved_actions':{s:int(v['mask'].sum()) for s,v in data.items()},
        'baselines':baselines,'operation_means_fit_only':operation_means,'fits':results,
        'production_promoted':False,'inner_transfer_expression_access':False,'original_curriculum_gate_passed':False,
        'scope':'diagnostic learning on fit-root instances; not a solver comparison or template transfer'})
