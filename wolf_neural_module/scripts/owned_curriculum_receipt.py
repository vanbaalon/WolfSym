"""Collect immutable round-four evidence without promoting an experimental model."""
from datetime import datetime,timezone
from collections import Counter
import json
from pathlib import Path
import shutil
import sqlite3

import numpy as np

from wolfsymb_neural import kernel
from wolfsymb_neural.learning import controller_data as D
from wolfsymb_neural.learning.checkpoint import atomic,sha

ROOT=Path(__file__).resolve().parents[1];LOCAL=ROOT/'local'
CMP='comparison-resident-v2.json'


def reference(path):
    path=Path(path);return {'path':str(path.relative_to(ROOT)),'sha256':sha(path)}


def comparison(path):
    doc=D._manifest(path);observations=doc['observations'];neural=[r for r in observations if r['method']=='neural']
    if doc['identity'].get('resident_protocol')!='prewarm-each-request/2' or not all(r['resident_worker'] for r in observations):
        raise ValueError('resident comparison protocol not qualified')
    return {'source':reference(path),'wins':doc['wins'],'ties':doc['ties'],'losses':doc['losses'],
        'paired_observations':len(doc['pairs']),'held_ancestry_components':doc['components'],'component_interval':doc['component_interval'],
        'budgets':doc['identity']['budgets'],'numpy_native_parity':doc['numpy_native_parity'],
        'guidance_fraction_of_observed_wall':sum(r['network_seconds'] for r in neural)/max(1e-9,sum(r['elapsed'] for r in neural)),
        'controller_fallbacks':sum(bool(r['fallback']) for r in neural),
        'supervisor_unfinished_workers':sum(r['worker_completed'] is False for r in observations),
        'maximum_observed_overrun_seconds':max(r['overrun'] for r in observations),
        'verification_failures':sum(len(r['verification_failures']) for r in observations),
        'resident_protocol':'prewarm-each-request/2',
        'prewarm_seconds_outside_allowances':sum(r['resident_prewarm_seconds'] for r in observations),
        'censored_time_to_baseline':sum(p['neural_time_to_baseline_quality'] is None for p in doc['pairs']),
        'production_promoted':False}


def paired(first,second,seconds=None):
    a=D._manifest(first);b=D._manifest(second)
    def rows(d):return {(r['seed'],r['case'],r['seconds']):r for r in d['observations'] if r['method']=='neural' and (seconds is None or r['seconds']==seconds)}
    left,right=rows(a),rows(b)
    if set(left)!=set(right):raise ValueError('unmatched comparison cases/budgets')
    if any(left[k]['before']!=right[k]['before'] or left[k]['component']!=right[k]['component'] for k in left):raise ValueError('paired source metadata differ')
    deltas=[{'component':left[k]['component'],'delta':(right[k]['after']-left[k]['after'])/max(1,left[k]['before'])} for k in sorted(left)]
    values=np.array([np.mean([r['delta'] for r in deltas if r['component']==c]) for c in sorted({r['component'] for r in deltas})])
    rng=np.random.default_rng(0);ci=np.quantile(rng.choice(values,(4000,len(values)),replace=True).mean(axis=1),[.025,.975]).tolist()
    return {'first':reference(first),'second':reference(second),'first_wins':sum(r['delta']>0 for r in deltas),
        'ties':sum(r['delta']==0 for r in deltas),'first_losses':sum(r['delta']<0 for r in deltas),
        'component_interval':ci,'positive_interval':ci[0]>0,'selected_budget':seconds,'scope':'paired descriptive development result; no frozen-test claim'}


def training(directory):
    result=[]
    for seed in (0,1,2):
        path=Path(directory)/f'seed-{seed}/report.json';r=D._manifest(path)
        result.append({'seed':seed,'report':reference(path),'checkpoint':reference(path.parent/'best/checkpoint.json'),
            'executed_steps':r['executed_steps'],'numpy_mlx_parity':r['numpy_mlx_parity'],
            'best_validation_regret':min(h['validation']['mean_best_known_regret'] for h in r['history']),
            'peak_memory_bytes':r['peak_memory_bytes'],'seconds':r['seconds']})
    return result


def teacher_diagnostics(manifest):
    from wolfsymb_neural.learning.search_diagnostics import best_path
    result={}
    with sqlite3.connect(f'file:{Path(manifest["garden_directory"])/"garden.sqlite"}?mode=ro',uri=True) as db:
        costs=dict(db.execute('SELECT id,cost FROM nodes'))
        for split in ('train','validation'):
            rows=[r for r in manifest['cases'] if r['split']==split and 'tensors' in r];sizes=[];depths=Counter();growth=0;ops=Counter()
            for row in rows:
                edges=[{'id':i,'source':s,'target':t,'raw':a} for i,s,t,a in db.execute('SELECT id,source,target,action FROM edges WHERE family=?',(row['family'],))]
                selected=best_path(row['root'],edges,costs,manifest['identity']['budget']['max_depth'])
                sizes.append(costs[row['root']]);depths[len(selected['path'])]+=1
                growth+=any(costs[e['target']]>costs[e['source']] for e in selected['path'])
                ops.update(json.loads(e['raw'])['operation'] for e in selected['path'])
            result[split]={'seeds':len(rows),'leaf_count_min_median_max':[min(sizes),float(np.median(sizes)),max(sizes)],
                'selected_path_depths':dict(sorted(depths.items())),'paths_with_temporary_growth':growth,'selected_operations':dict(ops)}
    return {'scope':'minimum observed leaf cost then shortest path within depth 8; offline graph diagnostic, no global optimum',**result}


def main():
    staging=D._manifest(LOCAL/'round4-owned-staging-v2/report.json')
    teacher=D._manifest(LOCAL/'round4-owned-teachers-v1/dataset.json');graph=D._manifest(LOCAL/'round4-owned-graph-v1/dataset.json')
    expanded=D._manifest(LOCAL/'round4-owned-controls-v1/audit.json')
    inverse=D._manifest(LOCAL/'round4-inverse-control-v2/report.json')
    converted=D._manifest(LOCAL/'round4-converted-discovery-v2/report.json')
    models=LOCAL/'round4-owned-models-v1';old=models/'prior-model-comparison-resident-v2.json'
    garden=LOCAL/'round4-control-garden-models-v2';control=LOCAL/'round4-control-inverse-models-v2'
    untrained=LOCAL/'round4-untrained-models-v1'
    tests={};qualification=LOCAL/'round4-qualification-v1';qualification.mkdir(exist_ok=True)
    for mode,marker in [('on','576 passed'),('off','477 passed, 99 skipped')]:
        source=Path('/tmp')/f'wolfsymb-round4-tests-{mode}-qualified.log';target=qualification/source.name
        if marker not in source.read_text():raise ValueError('qualification result missing')
        shutil.copyfile(source,target);tests[mode]={'result':marker,**reference(target)}
    natural_inverse=D._manifest(LOCAL/'round4-inverse-control-v1/report.json')
    garden_training=training(garden);inverse_training=training(control)
    if [r['executed_steps'] for r in garden_training]!=[r['executed_steps'] for r in inverse_training]:raise ValueError('control training updates differ')
    result={'schema':'neural-round4/1','created_utc':datetime.now(timezone.utc).isoformat(),'kernel':kernel.provenance(),
        'module_implementation_commits':['10ff61b','fa0d6d6','3fb7017','829275d'],'parent_build_snapshot':'04c1f1d plus previously qualified adapter; moving parent not rebuilt',
        'resident_protocol_audit':reference(ROOT/'reports/round4_resident_protocol_audit.json'),
        'production_promoted':False,'neural_advantage_established':False,'frozen_expression_shards_opened':False,
        'owned_screening':{'source':reference(LOCAL/'round4-owned-staging-v2/report.json'),'proposals':staging['completed'],
            'selected':staging['by_split'],'shortages':staging['selection']['shortages'],
            'train_recipe_shortage':max(0,60-staging['by_split']['train']['named_recipes']),
            'held_group_shortage':max(0,30-staging['by_split']['validation']['ancestry_components'])},
        'teacher':{'source':reference(LOCAL/'round4-owned-teachers-v1/dataset.json'),'garden_at_teacher_freeze':teacher['garden'],
            'seconds':teacher['seconds'],'source_inputs':reference(LOCAL/'round4-owned-teachers-v1/inputs.json'),
            'diagnostics':teacher_diagnostics(teacher)},
        'intermediate_view':{'source':reference(LOCAL/'round4-owned-graph-v1/dataset.json'),'train_panels':sum(r['split']=='train' and 'tensors' in r for r in graph['cases']),
            'validation_panels':sum(r['split']=='validation' and 'tensors' in r for r in graph['cases']),'added_train_decisions':graph['derived_train_decisions'],
            'observed_graph_values_only':True,'validation_unchanged':True,
            'label_index':reference(LOCAL/'round4-owned-graph-v1/label-index.json')},
        'audit':{'source':reference(LOCAL/'round4-owned-controls-v1/audit.json'),'expanded_garden':expanded['garden'],
            'new_controls':50,'semantic':expanded['semantic']},
        'representation_probe':reference(ROOT/'reports/round4_feature_probe.json'),'encoder_changed':False,
        'loss_analysis':reference(ROOT/'reports/round4_loss_analysis.json'),
        'training':training(models),'comparison':comparison(models/CMP),
        'prior_model_on_same_development_inputs':comparison(old),'new_data_model_versus_prior_model':paired(models/CMP,old),
        'inverse_ablation':{'eligibility':reference(LOCAL/'round4-inverse-control-v2/report.json'),
            'natural_train_eligible':natural_inverse['eligible_train_seeds'],'easy_train_eligible':inverse['eligible_train_seeds'],
            'train_ancestry_components':inverse['eligible_train_components'],'same_seeds_both_arms':True,'optimizer_updates_equal':True,
            'garden_training':garden_training,'inverse_training':inverse_training,
            'garden_vs_b2':comparison(garden/CMP),'inverse_vs_b2':comparison(control/CMP),
            'garden_versus_inverse':paired(garden/CMP,control/CMP),
            'natural_computation_advantage_established':False},
        'untrained_control':{'comparison':comparison(untrained/CMP),
            'checkpoints':[reference(untrained/f'seed-{seed}'/'best/checkpoint.json') for seed in (0,1,2)],
            'fitting_performed':False,'inverse_training_versus_untrained':paired(control/CMP,untrained/CMP),
            'broad_training_versus_untrained_at_01':paired(models/CMP,untrained/CMP,seconds=.1),
            'interpretation':'initial randomized ranking is a required control; B2 gains alone do not establish learning benefit'},
        'converted_discovery':{'source':reference(LOCAL/'round4-converted-discovery-v2/report.json'),'files':len(converted['files']),
            'eligible':converted['selected'],'shortage':converted['shortage'],'paper_groups':converted['paper_groups'],
            'scripts_executed':False,'training_admitted':False,'unseen_holdout':False},
        'tests':tests,'native_code_changed':False,
        'archived_pilots':reference(LOCAL/'archive/round4-diagnostics/manifest.json'),
        'open_gates':['424 owned TRAIN inputs, eight named TRAIN recipes and 23 held ancestry groups short of proposed targets',
            'global cross-registry ancestry review; seven development groups do not satisfy broader generalization gate',
            '100 eligible external inputs and 20 workflows still missing; converter requires resolved bounded capture',
            'natural-seed inverse construction paths absent; easy-control ablation cannot justify natural-garden complexity',
            'random/operation-prior baselines and objective/scheduler attribution before any neural-benefit claim',
            'teacher CPU-allocation mixture not established; this tranche prioritizes owned calculation coverage',
            'learned pending-frontier parent convergence, moving-parent regression and wheel qualification',
            'NS-2 scale, benefit, frozen ablations and production integration remain gated'],
        'source_sha256':sha(Path(__file__))}
    destination=ROOT/'reports/latest/round4.json';atomic(destination,(json.dumps(result,indent=2)+'\n').encode())
    print(json.dumps({'comparison':result['comparison'],'new_vs_prior':result['new_data_model_versus_prior_model'],
        'garden_vs_inverse':result['inverse_ablation']['garden_versus_inverse']},indent=2))

if __name__=='__main__':main()
