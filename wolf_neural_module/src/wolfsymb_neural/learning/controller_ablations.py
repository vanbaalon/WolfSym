"""Separated cheap-model ablations on identical derived data and seed schedules."""
import json
from pathlib import Path
from .controller_training import train
from .controller import load
from .checkpoint import atomic

VARIANTS={
    'full':{},'b2_advantage':{'objective':'b2_advantage'},'linear':{'width':0},'soft_ce':{'mode':'soft_ce'},'ns2_objective':{'objective':'ns2'},
    'no_semantic':{'semantic_weight':0},'no_coefficient_values':{'representation':'without_numbers'},
    'no_relations':{'representation':'without_relations'},
}


def run(dataset,directory,*,output=None,seconds=3500):
    if not 0<seconds<=3600:raise ValueError('one-hour ablation envelope')
    import time
    started=time.monotonic();directory=Path(directory);rows=[]
    for variant,kwargs in VARIANTS.items():
        for seed in (0,1,2):
            if time.monotonic()-started>seconds-1:return {'status':'checkpointed','runs':rows}
            target=directory/variant/f'seed-{seed}'
            report=train(dataset,target,seed=seed,epochs=20,batch_size=32,seconds=max(1,min(300,seconds-(time.monotonic()-started))),**kwargs)
            if report.get('status')=='checkpointed':return report
            _,best=load(target/'best');epoch=best['training']['epoch']
            rows.append({'variant':variant,'seed':seed,'parameters':report['parameters'],'epochs':len(report['history']),
                'best_epoch':epoch,'validation':report['history'][epoch-1]['validation'],'initial_validation':report['initial_validation'],
                'numpy_mlx_parity':report['numpy_mlx_parity'],'peak_memory_bytes':report['peak_memory_bytes'],'seconds':report['seconds'],
                'checkpoint_id':best['id'],'dataset_id':report['configuration']['dataset_id']})
    result={'schema':'controller-ablations/2','runs':rows,'same_inputs_and_seed_schedule':True,'production_promoted':False,
            'limitations':['small validation sample; early stopping gives different realized update counts, recorded per run',
                           'linear capacity intentionally differs; this is a capacity control, not an equal-parameter claim',
                           'these are validation diagnostics, not frozen search-quality ablations']}
    atomic(output or directory/'report.json',(json.dumps(result,indent=2)+'\n').encode());return result
