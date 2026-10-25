"""Reuse checked teacher paths as bounded, context-bearing local decisions.

Deterministic and legacy-model-derived registries are compiled independently.
Neither prefix counts nor new local budgets describe independent seed families
or a resumed historical frontier.
"""
from collections import defaultdict, Counter
from dataclasses import asdict, replace
from pathlib import Path
import time

from .. import kernel
from ..actions import execute, domain_digest
from ..contracts import Action, Budget
from ..errors import ResourceLimit, VerificationError
from ..serialization import digest_json, load_json
from . import controller_data as D, inner_partition as P, route_bounds as R
from . import path_context as C, teacher_lineage as L
from .checkpoint import sha, write_tensors
from .decision_pilot import read_checked, write_checked
from .failure_coverage import _pin
from .fresh_confirmation import qualify_result
from .performance import save

VERSION='checked-prefix-supervision/1'


def lineage_source(document, path, checksum, checkpoint):
    if document['strategy']=='b2' and document.get('model_digest') is None:
        kind='deterministic_b2';model=None
    elif document['strategy']=='neural' and document.get('model_digest')==checkpoint:
        kind='legacy_r7';model=checkpoint
    else:raise ValueError('unresolved raw teacher ancestry')
    return {'kind':kind,'checkpoint':model,'path':str(path),'sha256':checksum}


def prefixes(root, document, evidence, partition, study_budget):
    """Yield improving suffixes cropped to the recorded path's remaining depth."""
    if P.role(root,partition)!='fit':raise ValueError('prefix source must be fit')
    qualify_result(document)
    original=kernel.decode(root['expression_cbor']);recorded=Budget(**document['budget'])
    if document['source_digest']!=kernel.digest(original):raise VerificationError('prefix root differs')
    replay_budget=replace(recorded,seconds=30);initial=kernel.conditions(original,replay_budget)
    states=[original]
    for step in document['trace']:
        child=execute(states[-1],Action.from_dict(step['action']),budget=replay_budget,conditions=initial)
        if kernel.digest(child)!=step['after']:raise VerificationError('prefix creation replay differs')
        states.append(child)
    guards={c['digest']:c for c in root['conditions']}
    for i,current in enumerate(states[:-1]):
        guards.update((c['digest'],c) for c in kernel.conditions(current,replay_budget))
        conditions=tuple(guards[k] for k in sorted(guards))
        depth=min(study_budget.max_depth,recorded.max_depth-i)
        actions=min(study_budget.max_actions,recorded.max_actions-i)
        if min(depth,actions)<1:continue
        budget=replace(study_budget,max_depth=depth,max_actions=actions)
        start=kernel.ws.leaf_count(current);candidates=[];trace=[]
        for offset,step in enumerate(document['trace'][i:i+min(depth,actions)]):
            before=states[i+offset]
            rebound=replace(Action.from_dict(step['action']),domain_digest=domain_digest(before,conditions,budget))
            trace.append({'action':rebound.to_dict(),'after':step['after']})
            cost=kernel.ws.leaf_count(states[i+offset+1])
            if cost<start:
                candidates.append({'id':digest_json([VERSION,evidence,i,trace]),'origin_kind':'stored_witness',
                    'source':kernel.digest(current),'before':start,'after':cost,'trace':list(trace),
                    'evidence':{'raw_teacher':evidence,'prefix_index':i}})
        if not candidates:continue
        context=C.capture(current,states[i-1] if i else None,conditions,budget,
            {'raw_teacher':evidence,'prefix_index':i,'path_creation_actions':i,
             'recorded_path_max_depth':recorded.max_depth,'historical_frontier_resumed':False})
        # Evidence provenance does not make two otherwise equal local catalogues
        # different decisions. All contributing teachers are retained below.
        context_key=digest_json({k:v for k,v in context.items() if k not in ('id','evidence')})
        ident=digest_json([VERSION,root['id'],context_key])
        row={**root,'id':ident,'expression_cbor':kernel.encode(current),'conditions':conditions,
            'proposal_profile':'audit-lazy','path_context':context,
            'provenance':{**root['provenance'],'source_root_id':root['id'],
                'student_segments':[{'source_digest':document['source_digest'],'conditions':initial,
                    'budget':document['budget'],'trace':document['trace'][:i]}],
                'prefix_index':i,'inner_partition':partition['id'],'new_independent_ancestry':False}}
        yield {'row':row,'budget':asdict(budget),'candidates':candidates,'sources':[evidence],
            'growth_first':kernel.ws.leaf_count(states[i+1])>start,'prefix_index':i}


def registry(records, partition, maximum):
    """Merge nominations before selecting witnesses; learned provenance sticks."""
    merged={}
    for item in records:
        ident=item['row']['id']
        if ident not in merged:merged[ident]=item
        else:
            old=merged[ident]
            if old['budget']!=item['budget']:raise ValueError('prefix local budgets differ')
            old['candidates'].extend(item['candidates']);old['sources'].extend(item['sources'])
            old['growth_first'] |= item['growth_first']
    groups=defaultdict(list)
    for item in merged.values():
        lineage=L.make(partition['id'],item['sources'])
        item['row']['provenance']['teacher_lineage']=lineage
        for candidate in item['candidates']:candidate['evidence']['teacher_lineage']=lineage
        groups[item['row']['component']].append(item)
    for group in groups.values():
        group.sort(key=lambda r:(not r['growth_first'],r['prefix_index']==0,
            -len({R.descriptor(c['trace'][0]['action']) for c in r['candidates']}),digest_json([VERSION,r['row']['id']])))
    selected=[group[i] for i in range(max(map(len,groups.values()),default=0))
        for _,group in sorted(groups.items()) if i<len(group)][:maximum]
    return selected


def compile_view(directory, items, partition, config, deadline):
    cases=[];records=[];anchor_rows=[]
    for item in items:
        if time.monotonic()+32>deadline:return None
        row=item['row'];budget=Budget(**item['budget']);checkpoint=directory/'admissions'/(row['id']+'.json.gz')
        if checkpoint.exists():record=read_checked(checkpoint)['record']
        else:
            proofs=[];statuses=[];case=None
            try:
                with kernel.ws.time_limit(30):
                    for chosen in R.select_routes(item['candidates']):
                        result=R.admit(row,chosen['route'],partition,budget,{})
                        statuses.append({k:v for k,v in result.items() if k!='proof'})
                        if result['status']=='checked':proofs.append(result['proof'])
                    if proofs:
                        arrays,case=R.pack_panel(row,proofs,partition,budget,panel_size=12);case['route_proofs']=[]
                        for proof in proofs:
                            path=directory/'routes'/(proof['id']+'.json.gz');write_checked(path,{'proof':proof})
                            case['route_proofs'].append({'id':proof['id'],'sha256':sha(path)})
                        R.validate_case(case,directory,arrays)
                        path=directory/'cases'/(case['id']+'.safetensors');write_tensors(path,arrays)
                        case['tensors']={'sha256':sha(path),'shapes':{k:list(v.shape) for k,v in arrays.items()}}
                record={'source':row['id'],'component':row['component'],'case':case,'proofs':proofs,
                    'status':'checked','route_statuses':statuses}
            except (ResourceLimit,kernel.ws.errors.TimeBudgetExceeded,*kernel.operation_error_types()) as error:
                record={'source':row['id'],'component':row['component'],'case':None,'proofs':[],
                    'status':'censored','reason':str(error)}
            except VerificationError as error:
                if 'inconclusive' in str(error):
                    record={'source':row['id'],'component':row['component'],'case':None,'proofs':[],
                        'status':'inconclusive','reason':str(error)}
                else:
                    save(directory/'QUARANTINED.json',{'source':row['id'],'reason':str(error)});raise
            write_checked(checkpoint,{'record':record})
        if record['case'] is not None:cases.append(record['case'])
        records.append({k:v for k,v in record.items() if k not in ('case','proofs')})
        if record['proofs'] and item['prefix_index']>0:
            required={p['first_action']:p['trace'][0]['action'] for p in record['proofs']}
            if len(required)<=3:
                anchor_rows.append({**row,'id':digest_json([VERSION,'anchor',row['id'],sorted(required)]),
                    'required_panel_actions':[required[k] for k in sorted(required)],'panel_action_limit':3})
        if len(records)%8==0:print({'view':directory.name,'prefixes':len(records),'panels':len(cases)},flush=True)
    manifest={'schema':D.VERSION,'identity':{'features':'arithmetic-relations/5','config':config},
        'cases':cases,'new_independent_ancestry':False,'model_updates':False,'frozen_test_opened':False}
    manifest['id']=digest_json(manifest);_pin(directory/'dataset.json',manifest)
    selected=[];counts=Counter();parents=set()
    for row in anchor_rows:
        parent=row['provenance']['source_root_id']
        if counts[row['component']]>=2 or parent in parents:continue
        selected.append(row);counts[row['component']]+=1;parents.add(parent)
        if len(selected)>=config['anchor_panels_max']:break
    _pin(directory/'anchor-rows.json',selected)
    clean=directory.name=='deterministic'
    D.load(directory,require_clean_teacher=clean)
    if time.monotonic()+125>deadline:return None
    anchors=D.prepare(selected,directory/'anchors',budget=Budget(**config['anchor_budget']),
        panel_size=12,maximum=192,workers=1,seconds=min(3600,deadline-time.monotonic()))
    if anchors.get('status')=='checkpointed':return None
    data,_=D.load(directory/'anchors',require_clean_teacher=clean)
    batch=data.get('train')
    report={'status':'complete','prefixes_selected':len(items),'bound_panels':len(cases),
        'records':records,'anchor_panels':len(selected),'resolved_anchors':int(batch['mask'].sum()) if batch else 0,
        'resolved_multistep_anchors':int(((batch['steps']>1)*batch['mask']).sum()) if batch else 0,
        'clean_teacher_required':clean,'model_updates':False}
    save(directory/'report.json',report)
    return report


def run(module, directory, config_path, *, seconds=900, prepare=False):
    module,directory=Path(module),Path(directory);config=load_json(config_path);started=time.monotonic()
    for ref in config['inputs'].values():
        if sha(module/ref['path'])!=ref['sha256']:raise ValueError('prefix input changed: '+ref['path'])
    if kernel.ws._core.neural.version()!=config['native_version']:raise ValueError('prefix runtime differs')
    identity={'schema':VERSION,'config':config,'kernel':kernel.provenance(),
        'sources':{p.name:sha(p) for p in (Path(__file__),Path(C.__file__),Path(L.__file__),Path(R.__file__),Path(D.__file__))}}
    _pin(directory/'identity.json',identity);kernel.ws.set_threads(1)
    partition=load_json(module/config['inputs']['partition']['path']);P.validate(partition)
    source_dir=(module/config['inputs']['source_report']['path']).parent
    source_report=load_json(source_dir/'report.json');checkpoint=load_json(module/config['inputs']['checkpoint']['path'])['id']
    inventory=directory/'registry.json.gz'
    if inventory.exists():views=read_checked(inventory)['views']
    else:
        all_records=[]
        for source in source_report['records']:
            root=load_json(source_dir/'sources'/(source['source']+'.json'))
            for observed in source['evidence']:
                if 'path' not in observed:continue
                path=source_dir/observed['path']
                if sha(path)!=observed['sha256']:raise ValueError('raw teacher artifact changed')
                document=read_checked(path)['envelope']['result']
                evidence=lineage_source(document,str(path.relative_to(module)),sha(path),checkpoint)
                all_records.extend(prefixes(root,document,evidence,partition,Budget(**config['budget'])))
        # Copy records before grouping: grouping mutates the nomination lists.
        import copy
        deterministic=copy.deepcopy([r for r in all_records if r['sources'][0]['kind']=='deterministic_b2'])
        views={'deterministic':registry(deterministic,partition,config['prefix_panels_max']),
            'engineering':registry(all_records,partition,config['prefix_panels_max'])}
        write_checked(inventory,{'views':views})
    if prepare:
        print({name:len(items) for name,items in views.items()},flush=True);return
    for name,items in views.items():
        output=directory/name
        if (output/'QUARANTINED.json').exists():raise VerificationError('quarantine blocks prefix shard')
        if compile_view(output,items,partition,config,started+seconds) is None:
            save(directory/'progress.json',{'status':'checkpointed','view':name});return
    save(directory/'report.json',{'identity':identity,'views':{name:load_json(directory/name/'report.json') for name in views},
        'new_root_collection':False,'original_curriculum_gate_passed':False,'training_updates':0,
        'production_promoted':False,'inner_transfer_expression_access':False})
