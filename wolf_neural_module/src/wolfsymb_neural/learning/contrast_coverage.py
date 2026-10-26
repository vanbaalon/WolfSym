"""Systematic fit-only contrasts, then one frozen fresh-instance ranking check.

The old inspected root holdout is never loaded into the optimizer or evaluated.
Fresh inputs are marked evaluation-only through storage and default loaders.
"""
from collections import Counter,defaultdict
from pathlib import Path
from dataclasses import replace
import argparse,json,sqlite3,time
import numpy as np
from .. import kernel
from ..contracts import Budget
from ..serialization import digest_json,load_json
from . import controller_data as D,controller as M,controller_training as T,clean_fit as F
from . import inner_partition as P,teacher_lineage as L,path_context as C,root_holdout as H
from . import fresh_confirmation as E
from .checkpoint import sha,read_tensors,write_tensors
from .decision_pilot import read_checked
from .failure_coverage import _pin
from .performance import save

VERSION='systematic-fit-contrasts/1'


def signature(action,role):
    args=action['arguments']
    return (action['operation'],args['inner_op'],args['coeff_op'],role)


def operand_roles(expr,budget):
    """Syntactic operand classes, with no algebra or return inspection."""
    roles={}
    for node in kernel.validate(expr,budget):
        rational=any(n.kind=='pow' and kernel.rational_value(n.args[1])<0 for n in kernel.validate(node,budget))
        roles[kernel.digest(node)]=('root_' if node==expr else 'proper_')+('rational' if rational else 'polynomial')
    return roles


def fitting_queries(view,registry,budget,maximum,per_component):
    fold=view['root_holdout'];counts=Counter();observed=set();pool=defaultdict(list)
    # Filter before accessing any tensor, expression or catalogue on old held roots.
    rows=[item['row'] for item in registry if fold['roots'].get(item['row']['provenance']['source_root_id'])=='train']
    roles={}
    for row in rows:
        L.validate_case(row,require_clean=True)
        roles[row['path_context']['source']]=operand_roles(kernel.decode(row['expression_cbor']),budget)
    for case in view['cases']:
        if fold['case_roles'][case['id']]!='train' or 'tensors' not in case or 'route_bounds_schema' in case:continue
        path=Path(case['artifact_directory'])/'cases'/(case['id']+'.safetensors')
        if sha(path)!=case['tensors']['sha256']:raise ValueError('contrast input changed')
        arrays=read_tensors(path,case['tensors']['shapes'])
        for j,a in enumerate(case['actions']):
            if arrays['mask'][j]:
                observed.add((a['source'],a['id']))
                if a['source'] in roles:counts[signature(a,roles[a['source']][a['target']])]+=1
    original_counts=dict(counts)
    for row in rows:
        actions=row['path_context']['actions']
        if not actions or row['path_context']['remaining_depth']<3:continue
        reference=next((a for a in actions if a['operation']=='factor' and a['source']==a['target']),actions[0])
        candidates={}
        for a in actions:
            role=roles[a['source']][a['target']];typed=signature(a,role)
            if a['id']==reference['id'] or (a['source'],a['id']) in observed:continue
            # Denominator operations on a polynomial are known identities. The
            # earlier repair covers that control; prioritize genuine operands.
            if a['operation'] in ('num','den') and role.endswith('polynomial'):continue
            key=(typed,row['id']);rank=digest_json([VERSION,row['id'],a['id']])
            if key not in candidates or rank<candidates[key][0]:candidates[key]=(rank,a,typed)
        for _,a,typed in candidates.values():
            ident=digest_json([VERSION,row['id'],a['id']])
            pool[row['component']].append({'row':{**row,'id':ident,'required_panel_actions':[reference,a],
                'panel_action_limit':3,'provenance':{**row['provenance'],'coverage_source_case':row['id'],
                'coverage_signature':list(typed),'nomination_rule':'underrepresented typed operation and operand role; no teacher return used'}},
                'signature':typed,'source_root':row['provenance']['source_root_id'],'source_case':row['id'],
                'action':a['id'],'component':row['component']})
    selected=[];root_counts=Counter();group_counts=Counter();used_states=set()
    # Round robin over components; re-count nominated types, not their outcomes.
    while len(selected)<maximum:
        changed=False
        for component in sorted(pool):
            if group_counts[component]>=per_component:continue
            choices=[r for r in pool[component] if root_counts[r['source_root']]<3 and r['source_case'] not in used_states]
            if not choices:continue
            item=min(choices,key=lambda r:(counts[r['signature']],digest_json([VERSION,r['row']['id']])))
            selected.append(item);pool[component].remove(item);used_states.add(item['source_case'])
            root_counts[item['source_root']]+=1;group_counts[component]+=1;counts[item['signature']]+=1;changed=True
            if len(selected)==maximum:break
        if not changed:break
    # Context capture uses tuples in memory; disk registries contain JSON lists.
    # Normalize the whole plan so both paths have identical immutable pins.
    return json.loads(json.dumps(selected,allow_nan=False)),[{'signature':list(k),'resolved':v} for k,v in sorted(original_counts.items())]


def fresh_cohort(module,config,partition,registry):
    """Select metadata only, excluding old roots and every previous confirmation."""
    from ..data import owned_staging as S
    staging=module/config['inputs']['staging']['path'];index=E.staging_index(staging)
    with sqlite3.connect(f'{staging.resolve().as_uri()}?mode=ro',uri=True) as db:
        records=db.execute("SELECT json_extract(result,'$.row.id'),json_extract(result,'$.row.component'),json_extract(result,'$.row.split'),json_extract(result,'$.row.provenance') FROM cases WHERE json_extract(result,'$.status')='screened'").fetchall()
    rows=[{'id':ident,'component':component,'split':split,'provenance':json.loads(p)} for ident,component,split,p in records]
    base=D._manifest(module/config['inputs']['historical_dataset']['path'])
    with sqlite3.connect(f'{(module/config["historical_garden"]).resolve().as_uri()}?mode=ro',uri=True) as db:
        raw=db.execute('SELECT id,provenance,status FROM families ORDER BY id').fetchall()
    if digest_json(raw)!=config['historical_garden_metadata_sha256']:raise ValueError('historical garden metadata changed')
    families={ident:{'provenance':json.loads(p),'status':status} for ident,p,status in raw}
    keys,digests,receipts=S.held_keys([module/p for p in config['protected_corpora']])
    known_ids={i for g in partition['groups'] for i in g['record_ids']}
    known_ids.update(item['row']['provenance']['source_root_id'] for item in registry)
    previous=load_json(module/config['inputs']['previous_confirmation']['path'])
    known_ids.update(c['id'] for c in previous['cases'])
    for c in index.values():
        if c['id'] in known_ids and c['status']=='screened':
            keys.add(c['renaming']);digests.add(c['digest'])
    cohort=E.select(rows,index,base['cases'],families,partition,identity={'protocol':VERSION,'held_key_receipts':receipts},
        protected_keys=keys,protected_digests=digests,allow_shortages=True)
    if len(cohort['cases'])<config['minimum_fresh_inputs'] or len({c['component'] for c in cohort['cases']})<config['minimum_fresh_components']:
        raise ValueError('insufficient fresh coverage; eligibility is not relaxed')
    # Existing selector freezes small and large inputs in each of twelve fit groups.
    return cohort


def fit_view(base,new,output,old_fold,hidden):
    """Build only fitting cases; retain the immutable old root role registry."""
    cases=[];manifests=[]
    for source,is_new in ((base,False),(new,True)):
        manifest=D._manifest(source/'dataset.json');manifests.append(manifest['id'])
        for original in manifest['cases']:
            if old_fold['roots'][original['provenance']['source_root_id']]!='train':continue
            case={**original,'artifact_directory':str(Path(original.get('artifact_directory',source)).resolve())}
            L.validate_case(case,require_clean=True)
            if is_new and hidden and 'tensors' in case:
                path=Path(case['artifact_directory'])/'cases'/(case['id']+'.safetensors')
                if sha(path)!=case['tensors']['sha256']:raise ValueError('new fitting tensor changed')
                arrays=read_tensors(path,case['tensors']['shapes'])
                for field in ('mask','benefit','steps','ns2_benefit'):arrays[field].fill(0)
                case['masked_source_case']=case['id'];case['id']=digest_json([VERSION,'hidden',case['id']])
                case['artifact_directory']=str(output.resolve());target=output/'cases'/(case['id']+'.safetensors')
                write_tensors(target,arrays);case['tensors']={'sha256':sha(target),'shapes':{k:list(v.shape) for k,v in arrays.items()}}
            cases.append(case)
    fold={k:v for k,v in old_fold.items() if k not in ('id','source_cases','case_roles')}
    fold['case_roles']={c['id']:'train' for c in cases};fold['source_cases']=digest_json(sorted(fold['case_roles']));fold['id']=digest_json(fold)
    final={'schema':D.VERSION,'identity':{'features':'arithmetic-relations/5','budget':{'catalogue':'v3'},
        'sources':manifests,'new_labels_hidden':hidden},'cases':cases,'root_holdout':fold,
        'old_held_cases_excluded':True,'global_splits_preserved':True}
    final['id']=digest_json(final);_pin(output/'fit-view/dataset.json',final)
    data,meta=D.load(output/'fit-view',require_clean_teacher=True);parts,_=H.apply(data,meta)
    if len(parts['validation']['x']):raise ValueError('old held expressions entered fitting')
    return final


def fresh_rows(module,cohort,partition,budget,identity,directory,remaining):
    """Retrieve CBOR only for frozen evaluation IDs; check original isolation keys."""
    from ..data import owned_staging as S
    staging=module/identity['config']['inputs']['staging']['path'];rows=[]
    lineage=L.make(partition['id'],[{'kind':'deterministic_b2','checkpoint':None,
        'path':'systematic-contrast-protocol','sha256':digest_json(identity)}])
    with sqlite3.connect(f'{staging.resolve().as_uri()}?mode=ro',uri=True) as db:
        for selected in cohort['cases']:
            checkpoint=directory/'screens'/(selected['id']+'.json')
            if checkpoint.exists():rows.append(load_json(checkpoint));continue
            if remaining()<35:return None
            raw=db.execute("SELECT result FROM cases WHERE json_extract(result,'$.row.id')=?",(selected['id'],)).fetchall()
            if len(raw)!=1:raise ValueError('fresh ID differs')
            screen=S.screen(selected['descriptor'],seconds=30)
            if screen['row']['id']!=selected['id'] or any(screen[k]!=selected[k] for k in ('canonical','renaming','digest','leaves','stratum')):
                raise ValueError('fresh isolation key changed; no replacement permitted')
            row=screen['row']
            row={**row,'evaluation_only':True,'usage':'evaluation','proposal_profile':'audit-lazy',
                'provenance':{**row['provenance'],'source_root_id':row['id'],'evaluation_only':True,
                    'training_admitted':False,'teacher_lineage':lineage}}
            expr=kernel.decode(row['expression_cbor']);context=C.capture(expr,None,row['conditions'],budget,{'fresh_cohort':cohort['id']})
            row['path_context']=context;actions=context['actions']
            reference=next((a for a in actions if a['operation']=='factor' and a['source']==a['target']),actions[0])
            ordered=sorted(actions,key=lambda a:digest_json([VERSION,'evaluation',row['id'],a['id']]))
            chosen=[reference];types={signature(reference,'')}
            for a in ordered:
                key=signature(a,'')
                if key not in types:chosen.append(a);types.add(key)
                if len(chosen)==4:break
            row.update(required_panel_actions=chosen,panel_action_limit=4);_pin(checkpoint,row);rows.append(row)
    return rows


def run(module,directory,config_path,seconds=900,prepare=False):
    module,directory=Path(module).resolve(),Path(directory).resolve();config=load_json(config_path);started=time.monotonic()
    kernel.ws.set_threads(1)
    for ref in config['inputs'].values():
        if sha(module/ref['path'])!=ref['sha256']:raise ValueError('contrast input changed: '+ref['path'])
    budget=Budget(**config['teacher_budget']);partition=load_json(module/config['inputs']['partition']['path'])
    view=D._manifest(module/config['inputs']['view']['path'])
    registry=read_checked(module/config['inputs']['registry']['path'])['views']['deterministic']
    selected,coverage=fitting_queries(view,registry,budget,config['maximum_panels'],config['per_component'])
    for item in selected:
        if P.role(item['row'],partition)!='fit':raise ValueError('contrast crossed ancestry')
        b=replace(budget,max_depth=min(budget.max_depth,item['row']['path_context']['remaining_depth']),
            max_actions=min(budget.max_actions,item['row']['path_context']['remaining_actions']))
        C.enumerate_panel(item['row'],b)
    cohort=fresh_cohort(module,config,partition,registry)
    identity={'schema':VERSION,'config':config,'source_sha256':sha(__file__),'loader_sha256':sha(D.__file__),
        'trainer_sha256':sha(T.__file__),'fresh_selector_sha256':sha(E.__file__),
        'root_roles_sha256':sha(H.__file__),'context_sha256':sha(C.__file__),'kernel':kernel.provenance()}
    _pin(directory/'identity.json',identity);_pin(directory/'plan.json',{'selected':selected,'old_fit_coverage':coverage})
    _pin(directory/'fresh-cohort.json',cohort)
    if prepare:
        print({'fit_contrasts':len(selected),'fit_components':len({r['component'] for r in selected}),
            'fresh_evaluation':len(cohort['cases']),'fresh_strata':dict(Counter(r['stratum'] for r in cohort['cases'])),
            'shortages':cohort['shortages']},flush=True);return
    if (directory/'report.json').exists():
        report=load_json(directory/'report.json')
        if report['identity']!=identity:raise ValueError('frozen contrast report differs')
        for f in report['fits']:
            if sha(directory/f['path']/'checkpoint.json')!=f['sha256']:raise ValueError('completed model changed')
        print({'reused_report':True},flush=True);return
    def remaining():return min(3600,seconds-(time.monotonic()-started))
    generated=D.prepare([r['row'] for r in selected],directory/'teachers',budget=budget,panel_size=12,maximum=192,
        workers=1,seconds=remaining())
    if generated.get('status')=='checkpointed':return
    # Existing bounds and point anchors, including the previous three-panel repair.
    base=(module/config['inputs']['view']['path']).parent
    data={};cases={};fits=[]
    for arm,hidden in (('control',True),('labels',False)):
        output=directory/arm
        fit_view(base,directory/'teachers',output,view['root_holdout'],hidden)
        batch,manifest=D.load(output/'fit-view',require_clean_teacher=True);data[arm],cases[arm]=H.apply(batch,manifest)
        for seed in config['seeds']:
            if remaining()<35:return
            path=output/'fits'/f'seed-{seed}'
            trained=T.train(output/'fit-view',path,seed=seed,width=0,epochs=20,batch_size=8,seconds=remaining(),
                mode='pairwise',objective='ns2',semantic_weight=0,conditional=True,diagnostic=True,root_holdout=True,
                require_clean_teacher=True,benefit_only=True,witness_floor_weight=1)
            if trained.get('status')=='checkpointed':return
            _,checkpoint=M.load(path)
            fits.append({'arm':arm,'seed':seed,'path':str(path.relative_to(directory)),'sha256':sha(path/'checkpoint.json'),
                'steps':checkpoint['training']['step'],'checkpoint':checkpoint['id']})
        print({'fitted':arm,'panels':len(data[arm]['train']['x'])},flush=True)
    np.testing.assert_array_equal(data['control']['train']['x'],data['labels']['train']['x'])
    # Commit to final models before opening any fresh expression or outcome.
    _pin(directory/'final-models.json',fits)
    if remaining()<35:return
    if not (directory/'evaluation-rows.json').exists():
        rows=fresh_rows(module,cohort,partition,budget,identity,directory,remaining)
        if rows is None:return
        _pin(directory/'evaluation-rows.json',rows)
    evaluation=D.prepare(D._manifest(directory/'evaluation-rows.json'),directory/'evaluation',budget=budget,panel_size=12,
        maximum=192,workers=1,seconds=remaining())
    if evaluation.get('status')=='checkpointed':return
    batch,manifest=D.load(directory/'evaluation',require_clean_teacher=True,allow_evaluation=True)
    held=batch['train'];held_cases=[c for c in manifest['cases'] if 'tensors' in c]
    if not held['mask'].any():raise ValueError('no resolved fresh decisions')
    scores={};details=[]
    from . import controller_metrics as CM
    ids=[[a['id'] for a in c['actions']] for c in held_cases]
    for f in fits:
        parameters,_=M.load(directory/f['path']);key=f[ 'arm']+'-'+str(f['seed'])
        prediction=M.forward(parameters,held['x'])[:,:,0];scores[key]=F.evaluate(parameters,held,held_cases)
        for i,c in enumerate(held_cases):
            known=np.flatnonzero(held['mask'][i])
            if not len(known):continue
            j=min(known,key=lambda j:(-int(np.rint(float(prediction[i,j])/.001)),c['actions'][j]['id']))
            details.append({'model':key,'component':c['component'],'case':c['id'],'known_actions':len(known),
                'selected_action':c['actions'][j]['id'],'regret':float(held['ns2_benefit'][i,known].max()-held['ns2_benefit'][i,j])})
    baselines={'constant':CM.evaluate_scores(np.zeros_like(held['mask']),held,ids,objective='ns2')}
    for arm in ('control','labels'):
        means=defaultdict(list)
        for i,c in enumerate(cases[arm]['train']):
            for j,a in enumerate(c['actions']):
                if data[arm]['train']['mask'][i,j]:means[a['operation']].append(float(data[arm]['train']['ns2_benefit'][i,j]))
        values={k:float(np.mean(v)) for k,v in means.items()};values['fallback']=float(np.mean([v for rows in means.values() for v in rows]))
        baselines[arm+'_operation_mean']=CM.evaluate_scores(F.trivial_scores(held,held_cases,values),held,ids,objective='ns2')
    save(directory/'decisions.json',details)
    save(directory/'report.json',{'identity':identity,'fits':fits,'fresh_scores':scores,'baselines':baselines,
        'fit_panels':len(data['labels']['train']['x']),'fit_resolved_actions':{a:int(b['train']['mask'].sum()) for a,b in data.items()},
        'new_contrasts':len(selected),'fresh_input_count':len(cohort['cases']),'fresh_tensor_panels':len(held_cases),
        'fresh_resolved_panels':int(held['mask'].any(axis=1).sum()),'fresh_resolved_actions':int(held['mask'].sum()),
        'old_held_tensors_opened':False,'inner_transfer_expression_access':False,'frozen_test_expression_access':False,
        'fitting_features_identical':True,'evaluation_only':True,'production_promoted':False,
        'scope':'prospective fresh-instance ranking within familiar fitting ancestry; not a solver or template-transfer comparison'})
    print({'completed':True,'fresh_scores':{k:v['mean_best_known_regret'] for k,v in scores.items()}},flush=True)


if __name__=='__main__':
    parser=argparse.ArgumentParser();parser.add_argument('--output',type=Path,required=True)
    parser.add_argument('--config',type=Path,required=True);parser.add_argument('--seconds',type=float,default=900)
    parser.add_argument('--preflight',action='store_true');args=parser.parse_args()
    if not 0<args.seconds<=3600:parser.error('job must be bounded by one hour')
    run(Path(__file__).resolve().parents[3],args.output,args.config,args.seconds,args.preflight)
