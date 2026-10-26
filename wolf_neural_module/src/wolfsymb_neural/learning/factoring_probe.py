"""Fitting-only paired factoring decisions and checked automatic fanout.

No evaluation corpus is imported. Fanout preserves original mathematical roots
and records exact replay plus independent checks, including non-improving moves.
"""
from collections import Counter
from pathlib import Path
from dataclasses import replace,asdict
import argparse,json,time
import numpy as np
from .. import kernel
from ..actions import execute
from ..contracts import Action,Budget
from ..errors import ResourceLimit,VerificationError
from ..garden.checking import check_modular
from ..serialization import digest_json,load_json
from . import controller_data as D,controller as M,controller_training as T,root_holdout as H
from . import contrast_coverage as C,teacher_lineage as L,inner_partition as P,path_context as X,clean_fit as F
from .checkpoint import sha
from .decision_pilot import read_checked
from .failure_coverage import _pin
from .multistep import GuardedChecker
from .performance import save

VERSION='paired-factoring-probe/1'


def root_actions(context):
    actions=context['actions'];source=context['source']
    def match(op,inner=''):
        return next((a for a in actions if a['source']==source and a['target']==source
            and a['operation']==op and a['arguments']['inner_op']==inner),None)
    selected=[match('factor'),match('num','factor'),match('den','factor')]
    return selected if all(selected) else None


def sources(registry,fold,component):
    selected=[]
    for item in registry:
        row=item['row'];root=row['provenance']['source_root_id']
        if row['component']!=component or fold['roots'].get(root)!='train':continue
        L.validate_case(row,require_clean=True)
        if row['path_context']['remaining_depth']>=3 and root_actions(row['path_context']):selected.append(row)
    return sorted(selected,key=lambda r:r['id'])


def panel(row,origin):
    required=root_actions(row['path_context'])
    if not required:return None
    return {**row,'id':digest_json([VERSION,'panel',row['id'],origin]),'required_panel_actions':required,
        'panel_action_limit':3,'provenance':{**row['provenance'],'factoring_origin':origin,
            'factoring_source_case':row['id'],'nomination_rule':'all three root factor/num(factor)/den(factor); no return filtering'}}


def fanout_actions(context,operations=None):
    if operations is None:return root_actions(context)
    selected=[]
    for name in operations:
        op,inner=('num','expand') if name=='num_expand' else ('den','expand') if name=='den_expand' else (name,'')
        matches=[a for a in context['actions'] if a['source']==a['target'] and a['operation']==op and a['arguments']['inner_op']==inner]
        selected.extend(sorted(matches,key=lambda a:(a['arguments']['variable'],a['id']))[:2 if op=='apart' else 1])
    return selected


def make_fanout(row,budget,evidence,operations=None):
    """Nominate every supported checked child, without using its LeafCount."""
    expr=kernel.decode(row['expression_cbor']);guards=row['conditions'];outputs=[];attempts=[]
    local=replace(budget,max_depth=min(budget.max_depth,row['path_context']['remaining_depth']),
        max_actions=min(budget.max_actions,row['path_context']['remaining_actions']))
    X.enumerate_panel(row,local)
    for raw in fanout_actions(row['path_context'],operations):
        action=Action.from_dict(raw);started=time.monotonic()
        try:
            with kernel.ws.time_limit(30):
                child=execute(expr,action,budget=local,conditions=guards)
                GuardedChecker(expr,[kernel.decode(c['expression_cbor']) for c in guards],local,point_count=8).check(child)
                modular=check_modular(expr,child,digest_json([VERSION,row['id'],action.id]),local)
            if child==expr:
                attempts.append({'action':raw,'status':'checked_identity','seconds':time.monotonic()-started,'modular':modular});continue
            conditions={c['digest']:c for c in (*guards,*kernel.conditions(child,local))}
            conditions=[conditions[k] for k in sorted(conditions)]
            after=replace(local,max_depth=local.max_depth-1,max_actions=local.max_actions-1)
            context=X.capture(child,expr,conditions,after,{'fanout_parent':row['id'],'action':action.id,
                'checks':'exact subtree operation and rebuilding; eight independent guarded evaluations'})
            lineage=L.make(row['provenance']['teacher_lineage']['inner_partition'],
                [*row['provenance']['teacher_lineage']['sources'],evidence])
            segment={'source_digest':kernel.digest(expr),'conditions':guards,'budget':asdict(local),
                'trace':[{'action':raw,'after':kernel.digest(child)}]}
            derived={**row,'id':digest_json([VERSION,row['id'],action.id,kernel.digest(child)]),
                'expression_cbor':kernel.encode(child),'conditions':conditions,'path_context':context,
                'provenance':{**row['provenance'],'teacher_lineage':lineage,
                    'student_segments':[*row['provenance'].get('student_segments',()),segment],
                    'prefix_index':row['provenance']['prefix_index']+1,'automatic_fanout_parent':row['id'],
                    'fanout_creation_action':raw,'new_independent_ancestry':False}}
            outputs.append(derived);attempts.append({'action':raw,'status':'checked','seconds':time.monotonic()-started,
                'child':kernel.digest(child),'independent_points':8,'modular':modular})
        except VerificationError as error:
            if 'inconclusive' not in str(error):raise
            attempts.append({'action':raw,'status':'censored','reason':str(error),'seconds':time.monotonic()-started})
        except (ResourceLimit,kernel.ws.errors.TimeBudgetExceeded,*kernel.operation_error_types()) as error:
            attempts.append({'action':raw,'status':'censored','reason':str(error),'seconds':time.monotonic()-started})
    return {'rows':outputs,'attempts':attempts}


def directions(manifest,batch,margin):
    counts=Counter();details=[];ordinal=0
    for case in manifest['cases']:
        if 'tensors' not in case:continue
        i=ordinal;ordinal+=1
        if not (batch['mask'][i,0] and batch['mask'][i,1]):continue
        delta=float(batch['ns2_benefit'][i,0]-batch['ns2_benefit'][i,1])
        # Use the runtime's versioned score grid; F32 noise around .01 is not
        # evidence of exceeding the declared .01 direction margin.
        ticks=int(np.rint(delta/M.QUANTIZATION));threshold=int(np.rint(margin/M.QUANTIZATION))
        label='root_factor' if ticks>threshold else 'numerator_factor' if ticks< -threshold else 'near_tie'
        counts[label]+=1;details.append({'case':case['id'],'direction':label,'root_minus_num_return':delta,
            'original_root':case['provenance']['source_root_id'],'origin':case['provenance']['factoring_origin']})
    return dict(counts),details


def run(module,directory,config_path,seconds=900,prepare=False):
    module,directory=Path(module).resolve(),Path(directory).resolve();config=load_json(config_path);started=time.monotonic()
    kernel.ws.set_threads(1)
    for ref in config['inputs'].values():
        if sha(module/ref['path'])!=ref['sha256']:raise ValueError('factoring probe input changed: '+ref['path'])
    view=D._manifest(module/config['inputs']['view']['path']);fold=view['root_holdout']
    registry=read_checked(module/config['inputs']['registry']['path'])['views']['deterministic']
    partition=load_json(module/config['inputs']['partition']['path']);budget=Budget(**config['teacher_budget'])
    rows=sources(registry,fold,config['component'])
    if [r['id'] for r in rows]!=config['source_cases']:raise ValueError('factoring source nomination changed')
    for row in rows:
        if P.role(row,partition)!='fit':raise ValueError('factoring source is not fitting')
    identity={'schema':VERSION,'config':config,'source_sha256':sha(__file__),'loader_sha256':sha(D.__file__),
        'trainer_sha256':sha(T.__file__),'composition_sha256':sha(C.__file__),'kernel':kernel.provenance()}
    _pin(directory/'identity.json',identity)
    if (directory/'QUARANTINED.json').exists():raise VerificationError('fanout quarantine blocks probe')
    if prepare:print({'source_states':len(rows),'original_roots':len({r['provenance']['source_root_id'] for r in rows}),
        'fanout_operations':config.get('fanout_operations',['factor','num_factor','den_factor']),
        'nomination':'all base states and checked children; no cost filtering'},flush=True);return
    if (directory/'report.json').exists():
        report=load_json(directory/'report.json')
        if report['identity']!=identity:raise ValueError('factoring report identity changed')
        for fit in report['fits']:
            if sha(directory/fit['path']/'checkpoint.json')!=fit['checkpoint_sha256']:raise ValueError('probe model changed')
        print({'reused_report':True},flush=True);return
    def remaining():return min(3600,seconds-(time.monotonic()-started))
    evidence={'kind':'deterministic_b2','checkpoint':None,'path':'paired-factoring-fanout-protocol','sha256':digest_json(identity)}
    candidates=[];attempts=[]
    for row in rows:
        base=panel(row,'existing_prefix')
        if base:candidates.append(base)
        path=directory/'fanout'/(row['id']+'.json')
        if path.exists():record=D._manifest(path)
        else:
            if remaining()<125:return
            try:record=make_fanout(row,budget,evidence,config.get('fanout_operations'))
            except VerificationError as error:
                save(directory/'QUARANTINED.json',{'source':row['id'],'original_root':row['provenance']['source_root_id'],'reason':str(error)})
                raise
            record=json.loads(json.dumps(record,allow_nan=False));_pin(path,record)
        attempts.extend(record['attempts'])
        for child in record['rows']:
            nominated=panel(child,'checked_one_step_fanout')
            if nominated:candidates.append(nominated)
    unique={}
    for row in candidates:
        # Same mathematical state, guards and local catalogue is one decision.
        key=digest_json({k:v for k,v in row['path_context'].items() if k not in ('id','evidence')})
        unique.setdefault(key,row)
    selected=list(unique.values())[:config['maximum_panels']]
    _pin(directory/'teacher-rows.json',selected);_pin(directory/'fanout-attempts.json',attempts)
    if remaining()<35:return
    teachers=D.prepare(selected,directory/'teachers',budget=budget,panel_size=12,maximum=192,workers=1,seconds=remaining())
    if teachers.get('status')=='checkpointed':return
    new,tm=D.load(directory/'teachers',require_clean_teacher=True);new_batch=new['train'];new_cases=[c for c in tm['cases'] if 'tensors' in c]
    counts,details=directions(tm,new_batch,config['direction_margin']);_pin(directory/'directions.json',{'counts':counts,'cases':details})
    coverage=all(counts.get(k,0)>=config['minimum_direction_panels'] for k in ('root_factor','numerator_factor'))
    if config.get('require_direction_coverage_before_training') and not coverage:
        save(directory/'report.json',{'identity':identity,'nominated_panels':len(selected),'tensor_panels':len(new_cases),
            'direction_counts':counts,'fits':[],'fitting_gate':{'direction_coverage':False,'all_seed_probe_regret':None,
                'old_fit_retention':None,'passed':False},'training_skipped':'opposite direction coverage absent',
            'evaluation_expressions_opened':False,'old_held_expressions_opened':False,'production_promoted':False,
            'scope':'fitting-only data adequacy; no model update or evaluation'})
        print({'completed':True,'directions':counts,'training_skipped':True},flush=True);return
    base=(module/config['inputs']['view']['path']).parent;fits=[];parts={};by_arm={}
    old_batch,old_manifest=D.load(base,require_clean_teacher=True);old_data,old_cases=H.apply(old_batch,old_manifest)
    for arm,hidden in (('control',True),('labels',False)):
        C.fit_view(base,directory/'teachers',directory/arm,fold,hidden)
        batch,manifest=D.load(directory/arm/'fit-view',require_clean_teacher=True);parts[arm],by_arm[arm]=H.apply(batch,manifest)
        for seed in config['seeds']:
            if remaining()<35:return
            path=directory/arm/'fits'/f'seed-{seed}'
            trained=T.train(directory/arm/'fit-view',path,seed=seed,width=0,epochs=20,batch_size=8,seconds=remaining(),
                mode='pairwise',objective='ns2',semantic_weight=0,conditional=True,diagnostic=True,root_holdout=True,
                require_clean_teacher=True,benefit_only=True,witness_floor_weight=1)
            if trained.get('status')=='checkpointed':return
            parameters,checkpoint=M.load(path)
            fits.append({'arm':arm,'seed':seed,'path':str(path.relative_to(directory)),
                'checkpoint_sha256':sha(path/'checkpoint.json'),'steps':checkpoint['training']['step'],
                'new_panel_metrics':F.evaluate(parameters,new_batch,new_cases),
                'old_fit_metrics':F.evaluate(parameters,old_data['train'],old_cases['train'])})
        print({'fitted':arm,'panels':len(parts[arm]['train']['x'])},flush=True)
    np.testing.assert_array_equal(parts['control']['train']['x'],parts['labels']['train']['x'])
    regret=all(f['new_panel_metrics']['mean_best_known_regret']<=config['maximum_probe_regret'] for f in fits if f['arm']=='labels')
    retention=all(next(f for f in fits if f['arm']=='labels' and f['seed']==seed)['old_fit_metrics']['mean_best_known_regret']<=
        next(f for f in fits if f['arm']=='control' and f['seed']==seed)['old_fit_metrics']['mean_best_known_regret']+config['maximum_retention_regret_increase'] for seed in config['seeds'])
    save(directory/'report.json',{'identity':identity,'nominated_panels':len(selected),'tensor_panels':len(new_cases),
        'direction_counts':counts,'fits':fits,'fitting_features_identical':True,'old_held_expressions_opened':False,
        'evaluation_expressions_opened':False,'fitting_gate':{'direction_coverage':coverage,'all_seed_probe_regret':regret,
            'old_fit_retention':retention,'passed':coverage and regret and retention},
        'production_promoted':False,'scope':'fitting adequacy and data generation only; no held generalization or solver claim'})
    print({'completed':True,'directions':counts,'fitting_gate_passed':coverage and regret and retention},flush=True)


if __name__=='__main__':
    parser=argparse.ArgumentParser();parser.add_argument('--output',type=Path,required=True)
    parser.add_argument('--config',type=Path,required=True);parser.add_argument('--seconds',type=float,default=900)
    parser.add_argument('--preflight',action='store_true');args=parser.parse_args()
    if not 0<args.seconds<=3600:parser.error('one-hour job cap')
    run(Path(__file__).resolve().parents[3],args.output,args.config,args.seconds,args.preflight)
