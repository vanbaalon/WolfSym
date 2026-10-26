"""Admit unused owned constructor instances and probe paired factoring on TRAIN.

The original ancestry partition and root holdout are immutable. New roots have
explicit same-constructor ancestry anchors, not fictitious algebraic parents.
No old evaluation expression or teacher answer is used for admission or fitting.
"""
from collections import Counter
from pathlib import Path
import argparse,json,time
import numpy as np
from .. import kernel
from ..contracts import Budget
from ..errors import VerificationError
from ..serialization import digest_json,load_json
from ..data import owned_staging as S
from . import controller_data as D,controller as M,controller_training as T,clean_fit as F
from . import inner_partition as P,teacher_lineage as L,path_context as X,factoring_probe as Q
from . import fresh_confirmation as E,mechanism_coverage as MC
from .checkpoint import sha,read_tensors,write_tensors
from .failure_coverage import _pin
from .performance import save

VERSION='owned-mechanism-admission/1'
ISOLATION=('canonical','renaming','digest')


def mechanism_class(descriptor):
    info=MC.mechanism(descriptor)
    if descriptor['family']=='linear_elimination' and ['nested','True'] in info['structural_flags']:return 'nested_elimination'
    if descriptor['family']=='coordinate_pullback/1':return 'coordinate_pullback'
    raise ValueError('candidate is outside the two frozen mechanisms')


def check_candidates(candidates,index,partition,protected,used_roots):
    """Metadata-only checks and original registered same-recipe anchors."""
    P.validate(partition)
    if len({c['id'] for c in candidates})!=len(candidates):raise ValueError('duplicate planned root')
    groups={c:g for g in partition['groups'] for c in g['members']};seen={k:set(v) for k,v in protected.items()};selected=[]
    for case in candidates:
        d=case['descriptor'];group=groups.get(d['component']);old=index.get(digest_json(d))
        if (group is None or group['inner_split']!='fit' or d['split']!='train' or old is None
                or old['status']!='screened' or old['id']!=case['id'] or case['id'] in used_roots):
            raise ValueError('new root is not an unused screened fitting instance')
        if any(old[k]!=case[k] for k in (*ISOLATION,'leaves','stratum')):raise ValueError('planned isolation metadata changed')
        if mechanism_class(d)!=case['mechanism_class']:raise ValueError('planned mechanism differs')
        if any(case[k] in seen[k] for k in ISOLATION):raise ValueError('candidate overlaps protected or earlier instance')
        # An ancestry relation joins declared recipes, never mathematical states.
        anchors=[r for r in index.values() if r['status']=='screened' and r['id'] in group['record_ids']
            and r['descriptor']['component']==d['component'] and all(r['descriptor'].get(k)==d.get(k) for k in ('schema','kind','family'))]
        if not anchors:raise ValueError('no registered same-constructor ancestry anchor')
        selected.append({**case,'registered_anchor':min(r['id'] for r in anchors),
            'ancestry_relation':'same declared constructor family within frozen fitting ancestry; distinct mathematical root, not an algebraic derivation'})
        for k in ISOLATION:seen[k].add(case[k])
    return selected


def verify_admission(case,admission,partition):
    body=dict(admission);ident=body.pop('id')
    if digest_json(body)!=ident or body.get('schema')!=VERSION+'/receipt' or body['inner_partition']!=partition['id']:
        raise ValueError('admission receipt identity differs')
    p=case['provenance'];root=p['source_root_id']
    matches=[c for c in admission['cases'] if c['id']==root and c['status']=='admitted']
    if (len(matches)!=1 or matches[0].get('training_admitted') is not True or p['ancestry_admission']!=ident or p['candidate_context_parent']!=matches[0]['registered_anchor']
            or p['descriptor']!=matches[0]['descriptor'] or p.get('training_admitted') is not True
            or p.get('ancestry_anchor_relation')!=matches[0]['ancestry_relation'] or case.get('evaluation_only') or p.get('evaluation_only')):
        raise ValueError('case differs from explicit fitting admission')
    if P.role(case,partition)!='fit':raise ValueError('admitted root crossed frozen ancestry')
    L.validate_case(case,require_clean=True)


def fitting_extension(base,new,output,partition,admission,hidden):
    cases=[];sources=[]
    for directory,is_new in ((base,False),(new,True)):
        manifest=D._manifest(directory/'dataset.json');sources.append(manifest['id'])
        for original in manifest['cases']:
            if not is_new and manifest['root_holdout']['case_roles'][original['id']]!='train':
                raise ValueError('old held case in fitting-only source')
            if is_new:verify_admission(original,admission,partition)
            elif P.role(original,partition)!='fit':raise ValueError('old source crossed ancestry')
            case={**original,'artifact_directory':str(Path(original.get('artifact_directory',directory)).resolve())}
            if is_new and hidden and 'tensors' in case:
                path=Path(case['artifact_directory'])/'cases'/(case['id']+'.safetensors')
                if sha(path)!=case['tensors']['sha256']:raise ValueError('admitted tensor changed')
                arrays=read_tensors(path,case['tensors']['shapes'])
                for key in ('mask','benefit','steps','ns2_benefit'):arrays[key].fill(0)
                case['masked_source_case']=case['id'];case['id']=digest_json([VERSION,'hidden',case['id']])
                case['artifact_directory']=str(output.resolve());target=output/'cases'/(case['id']+'.safetensors');write_tensors(target,arrays)
                case['tensors']={'sha256':sha(target),'shapes':{k:list(v.shape) for k,v in arrays.items()}}
            cases.append(case)
    manifest={'schema':D.VERSION,'identity':{'features':'arithmetic-relations/5','budget':{'catalogue':'v3'},
        'sources':sources,'hide_new_returns':hidden,'admission':admission['id']},'cases':cases,
        'usage':'diagnostic fitting only; original held cases excluded, no evaluation partition',
        'original_root_fold_unchanged':D._manifest(base/'dataset.json')['root_holdout']['id'],
        'inner_partition':partition['id'],'new_roots_admission':admission['id']}
    manifest['id']=digest_json(manifest);_pin(output/'dataset.json',manifest)
    D.load(output,require_clean_teacher=True);return manifest


def benefit_design(x):
    """Exact linear benefit-head features for a fitting-capacity diagnostic."""
    context=np.concatenate((x[...,:384],x[...,403:412]),axis=-1)
    op=np.concatenate((x[...,384:394],x[...,412:413]),axis=-1)
    return np.concatenate((x,np.ones((*x.shape[:-1],1),np.float32),
        *((context[...,None]*typed[...,None,:]).reshape(*x.shape[:-1],-1) for typed in (op,x[...,394:400],x[...,400:403]))),axis=-1)


def capacity_probe(batch):
    """Least-squares fitting capacity, never a search-eligible checkpoint."""
    known=(batch['mask'][:,0]>0)&(batch['mask'][:,1]>0)
    x=benefit_design(batch['x'][known,:2]);a=(x[:,0]-x[:,1]).astype(np.float64)
    y=(batch['ns2_benefit'][known,0]-batch['ns2_benefit'][known,1]).astype(np.float64)
    if not len(y):return {'resolved_pairs':0,'not_for_search':True}
    weights,_,rank,_=np.linalg.lstsq(a,y,rcond=1e-8);predicted=a@weights
    return {'schema':'linear-benefit-capacity/1','resolved_pairs':len(y),'feature_columns':a.shape[1],
        'rank':int(rank),'max_pair_return_residual':float(np.max(np.abs(predicted-y))),
        'scope':'all observed fitting pairs used; diagnostic linear capacity only; no optimizer or generalization evidence',
        'not_for_search':True}


def target_panels(row,budget,roles,per_role=1):
    """Bind every comparison to a deterministic root or proper target."""
    if roles==['root']:return [Q.panel(row,'new_owned_mechanism_root')]
    expr=kernel.decode(row['expression_cbor']);nodes={kernel.digest(n):n for n in kernel.validate(expr,budget)}
    from .contrast_coverage import operand_roles
    kinds=operand_roles(expr,budget);live=row['path_context']['actions'];root=Q.root_actions(row['path_context'])
    if not root:return []
    panels=[]
    for role in roles:
        candidates=[]
        for action in live:
            if action['operation']!='num' or action['arguments']['inner_op']!='factor':continue
            node=nodes[action['target']]
            if kinds[action['target']]!=role or node.kind not in ('add','mul') or kernel.ws.leaf_count(node)<10:continue
            factor=next((a for a in live if a['target']==action['target'] and a['operation']=='factor'),None)
            den=next((a for a in live if a['target']==action['target'] and a['operation']=='den' and a['arguments']['inner_op']=='factor'),None)
            if factor and den:candidates.append((action,factor,den))
        if not candidates:continue
        for num,factor,den in sorted(candidates,key=lambda p:(-kernel.ws.leaf_count(nodes[p[0]['target']]),p[0]['id']))[:per_role]:
            ident=digest_json([VERSION,'target-panel',row['id'],role,num['target']])
            panels.append({**row,'id':ident,'required_panel_actions':[root[0],num,factor,den],'panel_action_limit':4,
                'provenance':{**row['provenance'],'factoring_origin':'admitted_proper_target',
                    'factoring_source_case':row['id'],'probe_target_role':role,'probe_target_digest':num['target'],
                    'nomination_rule':'size-ordered proper add/mul operand in declared role; matched local factor and denominator controls; no return filtering'}})
    return panels


def run(module,directory,config_path,seconds=900,prepare=False):
    module,directory=Path(module).resolve(),Path(directory).resolve();config=load_json(config_path);started=time.monotonic()
    kernel.ws.set_threads(1)
    for item in config['inputs'].values():
        if sha(module/item['path'])!=item['sha256']:raise ValueError('mechanism admission input changed: '+item['path'])
    partition=load_json(module/config['inputs']['partition']['path']);index=E.staging_index(module/config['inputs']['staging']['path'])
    base=(module/config['inputs']['view']['path']).parent;old_manifest=D._manifest(base/'dataset.json')
    if any(old_manifest['root_holdout']['case_roles'][c['id']]!='train' for c in old_manifest['cases']):raise ValueError('base includes old held cases')
    planned=load_json(module/config['inputs']['candidates']['path'])['cases']
    fit_components={c for g in partition['groups'] if g['inner_split']=='fit' for c in g['members']}
    protected={k:set() for k in ISOLATION};used={c['provenance']['source_root_id'] for c in old_manifest['cases']}
    for key in config['evaluation_cohort_inputs']:
        for c in load_json(module/config['inputs'][key]['path'])['cases']:
            used.add(c['id'])
            for k in ISOLATION:protected[k].add(c[k])
    for c in index.values():
        if c['status']=='screened' and (c['id'] in used or c['descriptor']['split']!='train' or c['descriptor']['component'] not in fit_components):
            for k in ISOLATION:protected[k].add(c[k])
    keys,digests,key_receipts=S.held_keys([module/p for p in config['protected_corpora']])
    protected['renaming'].update(keys);protected['digest'].update(digests)
    selected=check_candidates(planned,index,partition,protected,used)
    identity={'schema':VERSION,'config':config,'source_sha256':sha(__file__),'screen_sha256':sha(S.__file__),
        'loader_sha256':sha(D.__file__),'trainer_sha256':sha(T.__file__),'kernel':kernel.provenance(),
        'protected_key_receipts':key_receipts}
    _pin(directory/'identity.json',identity);_pin(directory/'selection.json',selected)
    if (directory/'QUARANTINED.json').exists():raise VerificationError('admission quarantine blocks shard')
    if prepare:print({'planned_roots':len(selected),'mechanisms':dict(Counter(c['mechanism_class'] for c in selected)),
        'source_records_added_to_frozen_partition':False},flush=True);return
    if (directory/'report.json').exists():
        report=load_json(directory/'report.json')
        if report['identity']!=identity:raise ValueError('completed admission report differs')
        for f in report['fits']:
            if sha(directory/f['path']/'checkpoint.json')!=f['checkpoint_sha256']:raise ValueError('completed admission model changed')
        print({'reused_report':True},flush=True);return
    def remaining():return min(3600,seconds-(time.monotonic()-started))
    screened=[];statuses=[];seen={k:set(v) for k,v in protected.items()}
    for case in selected:
        path=directory/'screens'/(case['id']+'.json')
        if path.exists():record=D._manifest(path)
        else:
            if remaining()<45:return
            record=S._worker({'descriptor':case['descriptor'],'timeout':40});_pin(path,record)
        if record['status']!='screened':
            if 'VerificationError' in record.get('reason',''):
                save(directory/'QUARANTINED.json',{'case':case['id'],'reason':record['reason']});raise VerificationError(record['reason'])
            statuses.append({**case,'status':'unadmitted','reason':record.get('reason','inconclusive')});continue
        if (record['row']['id']!=case['id'] or record['row']['provenance']['descriptor']!=case['descriptor']
                or any(record[k]!=case[k] for k in (*ISOLATION,'leaves','stratum'))):
            save(directory/'QUARANTINED.json',{'case':case['id'],'reason':'current source or isolation keys differ'});raise VerificationError('source rescreen changed')
        if any(record[k] in seen[k] for k in ISOLATION):raise ValueError('rescreen overlaps protected or prior admitted instance')
        if record['row']['split']!='train' or record['row']['provenance']['external_expression_used'] is not False:raise ValueError('unowned source')
        for k in ISOLATION:seen[k].add(record[k])
        statuses.append({**case,'status':'admitted','training_admitted':True,'pending':None,
            'screen_sha256':sha(path)});screened.append((case,record['row']))
    admission={'schema':VERSION+'/receipt','identity':digest_json(identity),'inner_partition':partition['id'],
        'cases':statuses,'frozen_partition_changed':False,'relation':'declared constructor ancestry only; roots remain mathematically distinct'}
    admission['id']=digest_json(admission);_pin(directory/'admission.json',admission)
    counts=Counter(c['mechanism_class'] for c in statuses if c['status']=='admitted')
    if any(counts[k]<config['minimum_roots_per_mechanism'] for k in config['mechanisms']):
        save(directory/'report.json',{'identity':identity,'admission':admission['id'],'admitted_roots':dict(counts),'fits':[],
            'gate':{'passed':False,'reason':'insufficient rescreened roots'},'production_promoted':False});return
    budget=Budget(**config['teacher_budget']);rows=[]
    lineage=L.make(partition['id'],[{'kind':'deterministic_b2','checkpoint':None,
        'path':str((directory/'admission.json').relative_to(module)),'sha256':sha(directory/'admission.json')}])
    for case,original in screened:
        row={**original,'proposal_profile':'audit-lazy','provenance':{**original['provenance'],
            'source_root_id':original['id'],'candidate_context_parent':case['registered_anchor'],
            'ancestry_admission':admission['id'],'ancestry_anchor_relation':case['ancestry_relation'],
            'teacher_lineage':lineage,'mechanism_class':case['mechanism_class'],'prefix_index':0,'training_admitted':True}}
        verify_admission(row,admission,partition)
        expr=kernel.decode(row['expression_cbor']);row['path_context']=X.capture(expr,None,row['conditions'],budget,{'admission':admission['id']})
        rows.extend(p for p in target_panels(row,budget,config.get('target_roles',['root']),config.get('targets_per_role',1)) if p is not None)
    _pin(directory/'teacher-rows.json',rows)
    if remaining()<35:return
    result=D.prepare(rows,directory/'teachers',budget=budget,panel_size=12,maximum=192,workers=1,seconds=remaining())
    if result.get('status')=='checkpointed':return
    new,manifest=D.load(directory/'teachers',require_clean_teacher=True);batch=new['train'];cases=[c for c in manifest['cases'] if 'tensors' in c]
    directions,details=Q.directions(manifest,batch,config['direction_margin']);_pin(directory/'directions.json',{'counts':directions,'cases':details})
    _pin(directory/'capacity.json',capacity_probe(batch))
    coverage=all(directions.get(k,0)>=config['minimum_direction_panels'] for k in ('root_factor','numerator_factor'))
    fits=[]
    if coverage:
        old,_=D.load(base,require_clean_teacher=True);old_cases=[c for c in old_manifest['cases'] if 'tensors' in c];arms={}
        for arm,hidden in (('control',True),('labels',False)):
            fitting_extension(base,directory/'teachers',directory/arm/'view',partition,admission,hidden)
            arms[arm],_=D.load(directory/arm/'view',require_clean_teacher=True)
            for seed in config['seeds']:
                if remaining()<35:return
                path=directory/arm/'fits'/f'seed-{seed}'
                trained=T.train(directory/arm/'view',path,seed=seed,width=0,epochs=20,batch_size=8,seconds=remaining(),
                    mode='pairwise',objective='ns2',semantic_weight=0,conditional=True,diagnostic=True,
                    require_clean_teacher=True,benefit_only=True,witness_floor_weight=1,sampler=config.get('sampler','ancestry_uniform'))
                if trained.get('status')=='checkpointed':return
                parameters,checkpoint=M.load(path)
                fits.append({'arm':arm,'seed':seed,'path':str(path.relative_to(directory)),'steps':checkpoint['training']['step'],
                    'checkpoint_sha256':sha(path/'checkpoint.json'),'new_metrics':F.evaluate(parameters,batch,cases),
                    'old_metrics':F.evaluate(parameters,old['train'],old_cases)})
            print({'fitted':arm,'panels':len(arms[arm]['train']['x'])},flush=True)
        np.testing.assert_array_equal(arms['control']['train']['x'],arms['labels']['train']['x'])
    accuracy=coverage and all(f['new_metrics']['mean_best_known_regret']<=config['maximum_probe_regret'] for f in fits if f['arm']=='labels')
    retention=coverage and all(next(f for f in fits if f['arm']=='labels' and f['seed']==seed)['old_metrics']['mean_best_known_regret']<=
        next(f for f in fits if f['arm']=='control' and f['seed']==seed)['old_metrics']['mean_best_known_regret']+config['maximum_retention_regret_increase'] for seed in config['seeds'])
    save(directory/'report.json',{'identity':identity,'admission':admission['id'],'admitted_roots':dict(counts),
        'nominated_panels':len(rows),'tensor_panels':len(cases),'resolved_actions':int(batch['mask'].sum()),'direction_counts':directions,'fits':fits,
        'gate':{'direction_coverage':coverage,'all_seed_probe_regret':accuracy,'old_fit_retention':retention,'passed':coverage and accuracy and retention},
        'evaluation_expressions_opened':False,'original_partition_changed':False,'production_promoted':False,
        'scope':'new owned fitting roots, fitting adequacy only; no generalization or solver comparison'})
    print({'completed':True,'directions':directions,'gate_passed':coverage and accuracy and retention},flush=True)


if __name__=='__main__':
    parser=argparse.ArgumentParser();parser.add_argument('--output',type=Path,required=True)
    parser.add_argument('--config',type=Path,required=True);parser.add_argument('--seconds',type=float,default=900)
    parser.add_argument('--preflight',action='store_true');args=parser.parse_args()
    if not 0<args.seconds<=3600:parser.error('one-hour job cap')
    run(Path(__file__).resolve().parents[3],args.output,args.config,args.seconds,args.preflight)
