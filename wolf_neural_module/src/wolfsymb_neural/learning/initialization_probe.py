"""Matched fitting-only initialization test; no new data or held evaluation."""
from pathlib import Path
import argparse,time
import numpy as np
from ..serialization import load_json
from . import controller_data as D,controller as M,controller_training as T,clean_fit as F,inner_partition as P
from .checkpoint import sha
from .failure_coverage import _pin
from .performance import save

VERSION='benefit-initialization-probe/1'


def gate(fits,seeds,maximum_regret,retention_allowance,reference_arm='random',candidate_arm='zero'):
    expected={(arm,seed) for arm in (reference_arm,candidate_arm) for seed in seeds}
    if len(fits)!=len(expected) or {(f['arm'],f['seed']) for f in fits}!=expected:
        raise ValueError('incomplete or duplicate paired initialization fits')
    pairs={seed:{arm:next(f for f in fits if f['arm']==arm and f['seed']==seed) for arm in (reference_arm,candidate_arm)} for seed in seeds}
    accuracy=all(p[candidate_arm]['final_new']['mean_best_known_regret']<=maximum_regret for p in pairs.values())
    retention=all(p[candidate_arm]['final_old']['mean_best_known_regret']<=p[reference_arm]['final_old']['mean_best_known_regret']+retention_allowance for p in pairs.values())
    reproduction=all(p[reference_arm].get('prior_reference_weights_identical',p[reference_arm].get('prior_random_weights_identical')) for p in pairs.values())
    return {'all_seed_new_fitting_regret':accuracy,'old_fitting_retention':retention,
        'prior_reference_weights_reproduced':reproduction,'passed':accuracy and retention and reproduction}


def run(module,directory,config_path,seconds=900,prepare=False):
    module,directory=Path(module).resolve(),Path(directory).resolve();config=load_json(config_path);started=time.monotonic()
    for item in config['inputs'].values():
        if sha(module/item['path'])!=item['sha256']:raise ValueError('initialization input changed: '+item['path'])
    partition=load_json(module/config['inputs']['partition']['path'])
    sources={key:(module/config['inputs'][key]['path']).parent for key in ('view','old_view','new_panels')}
    metadata={key:D._manifest(path/'dataset.json') for key,path in sources.items()}
    old_fold=metadata['old_view']['root_holdout']
    for manifest in metadata.values():
        for case in manifest['cases']:
            if P.role(case,partition)!='fit' or old_fold['roots'].get(case['provenance']['source_root_id'])=='validation':
                raise ValueError('initialization diagnostic imported reserved or old held data')
    identity={'schema':VERSION,'config':config,'source_sha256':sha(__file__),'trainer_sha256':sha(T.__file__),
        'loader_sha256':sha(D.__file__),'model_sha256':sha(M.__file__)}
    _pin(directory/'identity.json',identity)
    if prepare:print({'arms':config['arms'],'seeds':config['seeds'],
        'fitting_panels':sum('tensors' in c for c in metadata['view']['cases']),'new_data_generated':False},flush=True);return
    if (directory/'report.json').exists():
        report=load_json(directory/'report.json')
        if report['identity']!=identity:raise ValueError('completed initialization identity differs')
        for fit in report['fits']:
            if sha(directory/fit['path']/'checkpoint.json')!=fit['checkpoint_sha256']:raise ValueError('completed initialization model changed')
        print({'reused_report':True},flush=True);return
    batches={};cases={}
    for key,path in sources.items():
        data,manifest=D.load(path,require_clean_teacher=True)
        if set(data)!={'train'}:raise ValueError('initialization probe requires fitting-only data')
        batches[key]=data['train'];cases[key]=[c for c in manifest['cases'] if 'tensors' in c]
    fits=[]
    for arm in config['arms']:
        recipe=config.get('recipes',{}).get(arm,{'initialization':arm,'sampler':'mechanism_uniform'})
        for seed in config['seeds']:
            remaining=seconds-(time.monotonic()-started)
            if remaining<35:return
            path=directory/arm/f'seed-{seed}';initial=T.initial_parameters(seed,0,True,'v3',recipe['initialization'])
            trained=T.train(sources['view'],path,seed=seed,width=0,epochs=20,batch_size=8,seconds=remaining,
                sampler=recipe['sampler'],mode='pairwise',objective='ns2',semantic_weight=0,
                conditional=True,diagnostic=True,require_clean_teacher=True,benefit_only=True,
                witness_floor_weight=1,benefit_initialization=recipe['initialization'])
            if trained.get('status')=='checkpointed':return
            parameters,checkpoint=M.load(path)
            for key,value in parameters.items():
                frozen=np.ones_like(value,dtype=bool)
                if key in ('input.w','input.b'):frozen[...,0]=False
                if key.startswith('policy.'):frozen.fill(False)
                np.testing.assert_array_equal(value[frozen],initial[key][frozen])
            identical=None
            if arm==config.get('reference_arm','random'):
                prior=(module/config['inputs']['prior_seed_'+str(seed)]['path']).parent
                reference,_=M.load(prior)
                identical=all(np.array_equal(value,reference[key]) for key,value in parameters.items())
                if not identical:raise ValueError('reference control did not reproduce prior weights; paired comparison blocked')
            try:M.ControllerPolicy(path)
            except ValueError as error:
                if 'diagnostic fitting' not in str(error):raise
            else:raise ValueError('diagnostic initialization model admitted to search')
            updates=checkpoint['training']['updates']
            fits.append({'arm':arm,'seed':seed,'path':str(path.relative_to(directory)),
                'checkpoint_sha256':sha(path/'checkpoint.json'),'steps':checkpoint['training']['step'],
                'prior_reference_weights_identical':identical,'initialization':recipe['initialization'],'sampler':recipe['sampler'],
                'frozen_heads_unchanged':True,'search_use_rejected':True,
                'initial_new':F.evaluate(initial,batches['new_panels'],cases['new_panels']),
                'final_new':F.evaluate(parameters,batches['new_panels'],cases['new_panels']),
                'final_old':F.evaluate(parameters,batches['old_view'],cases['old_view']),
                'gradient_clip_fraction':float(np.mean([u['gradient_norm']>1 for u in updates])),
                'median_gradient_norm':float(np.median([u['gradient_norm'] for u in updates]))})
            print({'arm':arm,'seed':seed,'steps':fits[-1]['steps'],
                'new_fitting_regret':fits[-1]['final_new']['mean_best_known_regret']},flush=True)
    decision=gate(fits,config['seeds'],config['maximum_probe_regret'],config['maximum_retention_regret_increase'],
        config.get('reference_arm','random'),config.get('candidate_arm','zero'))
    save(directory/'report.json',{'identity':identity,'fits':fits,'gate':decision,
        'fitting_panels':len(batches['view']['x']),'new_data_generated':False,
        'evaluation_expressions_opened':False,'production_promoted':False,
        'scope':'fitting-only training recipe ablation; final epochs and all seeds, not a solver or generalization comparison'})
    print({'completed':True,'gate':decision},flush=True)


if __name__=='__main__':
    parser=argparse.ArgumentParser();parser.add_argument('--output',type=Path,required=True)
    parser.add_argument('--config',type=Path,required=True);parser.add_argument('--seconds',type=float,default=900)
    parser.add_argument('--preflight',action='store_true');args=parser.parse_args()
    if not 0<args.seconds<=3600:parser.error('one-hour job cap')
    run(Path(__file__).resolve().parents[3],args.output,args.config,args.seconds,args.preflight)
