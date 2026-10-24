"""Read-only representation probes and supervision statistics; no data admission."""
import argparse
from dataclasses import asdict
from fractions import Fraction
import json
from pathlib import Path
import numpy as np

from wolfsymb_neural import Budget,kernel
from wolfsymb_neural.actions import enumerate_actions,execute
from wolfsymb_neural.check import evaluate_fraction,verify
from wolfsymb_neural.learning import checkpoint,features,model
from wolfsymb_neural.learning.teacher import load_dataset

ROOT=Path(__file__).resolve().parents[1]
PAIRS=[
    ('coefficient_values','4*x^2+12*x*y+9*y^2','5*x^2+12*x*y+9*y^2',{'x':1,'y':0}),
    ('variable_incidence',
     'a*d+a*e+a*f+b*d+b*e+b*f+c*d+c*e+c*f',
     'a*b+b*c+c*a+d*e+e*f+f*d+a*d+b*e+c*f',
     {'a':1,'b':1,'c':0,'d':0,'e':0,'f':0}),
]


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--models',type=Path,default=ROOT/'local/neural-search-seeds-current-v2')
    parser.add_argument('--dataset',type=Path,default=ROOT/'local/search-seed-teacher-current-v2')
    parser.add_argument('--output',type=Path,default=ROOT/'reports/concept_diagnostics.json')
    args=parser.parse_args();kernel.ws.set_threads(1)
    budget=Budget(seconds=5,catalogue='v2',max_candidates=32,max_nodes=10000,max_terms=20000)
    weights=[('random_seed_0',model.initialize(0),None)]
    for seed in (0,1,2):
        p,manifest,_=checkpoint.load(args.models/f'seed-{seed}/best')
        weights.append((f'trained_seed_{seed}',p,manifest['id']))
    probes=[]
    for name,left,right,witness in PAIRS:
        inputs=[];examples=[];values=[]
        for written in (left,right):
            expression=kernel.parse(written);conditions=kernel.conditions(expression,budget)
            action=next(a for a in enumerate_actions(expression,budget=budget,conditions=conditions)[0]
                        if a.operation=='factor' and a.target==kernel.digest(expression))
            endpoint=execute(expression,action,budget=budget,conditions=conditions)
            check=verify(expression,endpoint,budget=budget)
            if not check.accepted:raise ValueError('probe factor check failed')
            substitutions={s:Fraction(witness[s.name]) for s in kernel.symbols(expression)}
            values.append(str(evaluate_fraction(expression,substitutions,budget=budget)))
            inputs.append(features.trim_batch(features.batch([features.encode(expression,[action],
                shape=features.Shape(nodes=512),budget=budget,conditions=conditions)])))
            examples.append({'written':written,'input_digest':kernel.digest(expression),
                'leaves_before':kernel.ws.leaf_count(expression),'factor_result':kernel.text(endpoint),
                'leaves_after_factor':kernel.ws.leaf_count(endpoint),'check':asdict(check)})
        if values[0]==values[1]:raise ValueError('probe witness does not separate functions')
        differences={k:not np.array_equal(inputs[0][k],inputs[1][k]) for k in inputs[0]}
        outputs=[]
        for label,p,identity in weights:
            a,b=[model.forward(p,row) for row in inputs]
            outputs.append({'model':label,'checkpoint_id':identity,
                'root_factor_policy_difference':float(abs(a['policy'][0,0]-b['policy'][0,0])),
                'value_max_difference':float(np.max(abs(a['value']-b['value']))),
                'cost_max_difference':float(np.max(abs(a['cost']-b['cost'])))})
        probes.append({'name':name,'examples':examples,'witness':witness,'witness_values':values,
            'all_network_inputs_identical':not any(differences.values()),
            'differing_input_arrays':[k for k,different in differences.items() if different],
            'predictions':outputs,'score_quantization':model.QUANTIZATION})
    data,manifest=load_dataset(args.dataset);statistics={}
    for split,rows in data.items():
        mask,target=rows['policy_mask'],rows['policy_target']
        entropy=-np.sum(target*np.log(np.maximum(target,1e-20)),axis=-1)
        gap=np.log(np.maximum(mask.sum(-1),1))-entropy
        statistics[split]={'decisions':len(gap),'uniform_target_gap_below_1e_6':int((gap<1e-6).sum()),
            'near_uniform_gap_below_0_01':int((gap<.01).sum()),'mean_target_entropy':float(entropy.mean()),
            'mean_uniform_minus_target_entropy':float(gap.mean()),'median_uniform_minus_target_entropy':float(np.median(gap))}
    observations=[o for c in manifest['cases'] if c['split']=='train'
                  for o in c['metadata']['observations'] if o['expert'] is not None]
    statistics['training_uphill_decisions']=sum(o['expert_uphill'] for o in observations)
    statistics['recorded_feature_budget']=manifest['identity']['budget']
    report={'schema':'neural-concept-diagnostics/1','date':'2026-10-24','kernel':kernel.provenance(),
        'encoder':features.VERSION,'model':model.VERSION,'dataset_id':manifest['id'],
        'source_sha256':{str(p.relative_to(ROOT)):checkpoint.sha(p) for p in
            [Path(__file__),Path(features.__file__),Path(model.__file__)]},
        'probes':probes,'supervision':statistics,
        'dense_max_pool_float32_intermediate':{'batch':8,'nodes':512,'width':64,
            'bytes_per_depth_level':8*512*512*64*4,
            'kind':'tensor-shape estimate, not a peak-memory measurement'},
        'training_admitted':False,'frozen_test_shards_opened':False,
        'interpretation':'Coefficient pair has identical features; regular incidence graphs remain indistinguishable up to roundoff in the tested networks. These are diagnostic counterexamples, not a new corpus or neural-benefit test.'}
    checkpoint.atomic(args.output,(json.dumps(report,indent=2)+'\n').encode())
    print(json.dumps({'report':str(args.output),'probes':len(probes),'labels':statistics},indent=2))


if __name__=='__main__':main()
