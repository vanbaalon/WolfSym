"""Resumable owned-TRAIN B2 plateau collection and checked teacher export."""
import argparse
import json
from dataclasses import asdict
from pathlib import Path
import time
import numpy as np

from wolfsymb_neural import Budget, kernel
from wolfsymb_neural.check import replay
from wolfsymb_neural.errors import ResourceLimit, VerificationError
from wolfsymb_neural.learning import plateau_bridges as B
from wolfsymb_neural.learning.controller_data import _manifest
from wolfsymb_neural.learning import controller as M
from wolfsymb_neural.learning.checkpoint import sha
from wolfsymb_neural.learning.deadline import DeadlineSolver
from wolfsymb_neural.learning.decision_pilot import read_checked, write_checked
from wolfsymb_neural.learning.failure_coverage import _pin
from wolfsymb_neural.learning.performance import save
from wolfsymb_neural.learning.search_diagnostics import GraphArchive
from wolfsymb_neural.serialization import digest_json, load_json
from wolfsymb_neural.actions import execute
from wolfsymb_neural.contracts import Action
from wolfsymb_neural.learning.arithmetic import Encoder
from wolfsymb_neural.learning.oracle import pack
from wolfsymb_neural.search.native import from_raw_action, native_limits

MODULE=Path(__file__).resolve().parents[1]


def fresh_confirmation(directory,job_seconds=900,prepare=False,reuse_from=None,config_path=None):
    """Prospectively frozen unused fit instances; no training or transfer access."""
    import sqlite3
    from contextlib import ExitStack
    from dataclasses import replace
    from wolfsymb_neural.learning import fresh_confirmation as F
    from wolfsymb_neural.data import owned_staging as S
    config=load_json(config_path or MODULE/'configs/round19_fresh_confirmation.json')
    for item in config['inputs'].values():
        if sha(MODULE/item['path'])!=item['sha256']:raise ValueError('fresh confirmation input changed: '+item['path'])
    if kernel.ws._core.neural.version()!=config['native_version']:raise ValueError('fresh confirmation runtime differs')
    kernel.ws.set_threads(1);started=time.monotonic()
    identity={'config':config,'script_sha256':sha(__file__),'selection_sha256':sha(F.__file__),
        'screen_sha256':sha(S.__file__),'kernel':kernel.provenance()}
    _pin(directory/'identity.json',identity)
    staging=MODULE/config['inputs']['staging']['path'];partition=load_json(MODULE/config['inputs']['partition']['path'])
    rows=_manifest(MODULE/config['inputs']['rows']['path']);base=_manifest(MODULE/config['inputs']['dataset']['path'])
    keys,digests,key_receipts=S.held_keys([MODULE/p for p in config['protected_corpora']])
    with sqlite3.connect(f'{(MODULE/config["garden"]).resolve().as_uri()}?mode=ro',uri=True) as db:
        metadata=db.execute('SELECT id,provenance,status FROM families ORDER BY id').fetchall()
    if digest_json(metadata)!=config['garden_metadata_sha256']:raise ValueError('garden metadata changed')
    families={ident:{'provenance':json.loads(p),'status':status} for ident,p,status in metadata}
    cohort=F.select(rows,F.staging_index(staging),base['cases'],families,partition,
        identity={**identity,'held_key_receipts':key_receipts},protected_keys=keys,protected_digests=digests)
    _pin(directory/'cohort.json',cohort)
    requests=F.schedule(cohort,config['seeds'],config['seconds'],config['order_seed'])
    _pin(directory/'schedule.json',requests)
    if reuse_from is not None:
        import os
        previous=load_json(reuse_from/'identity.json');old=load_json(reuse_from/'cohort.json')
        if (previous['config']!=config or previous['kernel']!=identity['kernel']
                or old['cases']!=cohort['cases'] or load_json(reuse_from/'schedule.json')!=requests):
            raise ValueError('fresh confirmation reuse must preserve inputs, model, runtime and complete request order')
        for subdir in ('screens','observations','attempts'):
            for source in (reuse_from/subdir).glob('*.json.gz'):
                read_checked(source)
                target=directory/subdir/source.name;target.parent.mkdir(parents=True,exist_ok=True)
                if not target.exists():os.link(source,target)
                elif sha(target)!=sha(source):raise ValueError('fresh reuse artifact differs')
        _pin(directory/'reuse.json',{'source':str(reuse_from),'identity_sha256':sha(reuse_from/'identity.json'),
            'cohort_sha256':sha(reuse_from/'cohort.json'),'timed_requests_restarted':False})
    if prepare:
        print({'cohort':cohort['id'],'cases':len(cohort['cases']),'requests':len(requests)},flush=True);return
    # The same input-only selection is recomputed and pinned above. An unresolved
    # re-screen blocks the entire comparison; it never triggers replacement.
    by_id={r['id']:r for r in rows}
    for case in cohort['cases']:
        path=directory/'screens'/(case['id']+'.json.gz')
        if not path.exists():
            if time.monotonic()-started+27>=job_seconds:return
            result=S._worker({'descriptor':case['descriptor'],'timeout':25})
            write_checked(path,{'case':case['id'],'screen':result})
        result=read_checked(path)['screen']
        if (result['status']!='screened' or result['row']!=by_id[case['id']]
                or any(result[k]!=case[k] for k in ('leaves','stratum','canonical','renaming','digest'))):
            save(directory/'progress.json',{'status':'blocked_input_qualification','case':case['id']});return
    observations=[];censored=[]
    with ExitStack() as stack:
        solvers={}
        for request in requests:
            path=directory/'observations'/(digest_json(request)+'.json.gz')
            attempt=directory/'attempts'/(digest_json(request)+'.json.gz')
            if time.monotonic()-started+request['seconds']+2>=job_seconds:
                save(directory/'progress.json',{'status':'checkpointed','observations':len(observations)});return
            if path.exists():payload=read_checked(path)
            elif attempt.exists():
                if read_checked(attempt)['request']!=request:raise ValueError('attempt request differs')
                censored.append({**request,'reason':'interrupted_request_result_not_retained'});continue
            else:
                key=(request['seed'],request['arm'])
                if key not in solvers:
                    checkpoint=MODULE/config['checkpoints'][str(request['seed'])] if request['arm']=='policy' else None
                    solvers[key]=stack.enter_context(DeadlineSolver(checkpoint,profile='audit-lazy',max_children=512,
                        reserve_every=4 if checkpoint else 0,reuse_admission=True))
                value=kernel.decode(by_id[request['case']]['expression_cbor'])
                write_checked(attempt,{'request':request,'status':'allowance_consumed_if_result_missing'})
                envelope=solvers[key].solve_resident(value,budget=replace(Budget(**config['budget']),seconds=request['seconds']))
                doc=envelope['result']
                # Persist the timed result before untimed audit/reporting work.
                payload={'request':request,'envelope':envelope}
                write_checked(path,payload)
            if payload['request']!=request:raise ValueError('fresh observation request differs')
            envelope=payload['envelope'];doc=envelope['result']
            F.qualify_result(doc)
            observations.append({**request,'before':doc['complexity_before'],'after':doc['complexity_after'],
                'path_replayed':True,'worker_completed':envelope['worker_completed'],
                'fallback_reason':doc.get('fallback_reason'),'wall_seconds':envelope['wall_seconds'],
                'overrun_seconds':envelope['overrun_seconds'],'loading_seconds':envelope['checkpoint_loading_seconds'],
                'actions':doc['stats']['actions_attempted'],'states':doc['stats']['states_expanded'],
                'path':str(path.relative_to(directory)),'sha256':sha(path)})
            if len(observations)%24==0:
                save(directory/'progress.json',{'status':'running','observations':len(observations)})
                print({'observations':len(observations),'requests':len(requests)},flush=True)
    report=F.summarize(cohort,observations,requests,censored=censored)
    one=report['comparisons']['1.0'];short=report['comparisons']['0.1']
    quality_gate=not censored and one['component_clustered_95_ci'][0]>0 and short['mean_root_normalized_gain']>=0
    report.update({'identity':identity,'cohort_sha256':sha(directory/'cohort.json'),
        'schedule_sha256':sha(directory/'schedule.json'),'observations':observations,
        'quality_gate_passed':quality_gate,
        'confirmation_gate_passed':quality_gate and not config.get('post_outcome_sensitivity',False),
        'gate':'positive component-clustered one-second interval and non-negative 0.1-second mean',
        'original_curriculum_gate_passed':False,'transfer_established':False,'scope':cohort['scope']})
    save(directory/'report.json',report);print(report['comparisons'],flush=True)


def refresh_route_bounds(directory,job_seconds=900):
    """Compile first-action bounds from existing checked fit observations."""
    from collections import defaultdict,Counter
    from wolfsymb_neural.learning import route_bounds as R,controller_data as D,inner_partition as P
    from wolfsymb_neural.learning.checkpoint import write_tensors
    from wolfsymb_neural.learning.arithmetic import contract
    config=load_json(MODULE/'configs/round19_route_bounds.json')
    for item in config['inputs'].values():
        if sha(MODULE/item['path'])!=item['sha256']:raise ValueError('route refresh input changed')
    if kernel.ws._core.neural.version()!=config['native_version']:raise ValueError('route refresh runtime differs')
    partition=load_json(MODULE/config['inputs']['partition']['path']);P.validate(partition)
    rows=load_json(MODULE/config['inputs']['teachers']['path']);source_report=load_json(MODULE/config['inputs']['source_report']['path'])
    source_directory=(MODULE/config['inputs']['source_report']['path']).parent
    if any(P.role(r,partition)!='fit' for r in rows):raise ValueError('refresh source registry is not fit-only')
    by_id={r['id']:r for r in rows};pools=defaultdict(dict);raw_count=0;old_costs={}

    def add(row,trace,before,after,kind,evidence):
        nonlocal raw_count
        if not trace:return
        raw_count+=1
        source=kernel.digest(kernel.decode(row['expression_cbor']))
        normalized=[{'action':s['action'],'after':s['after']} for s in trace]
        ident=digest_json([R.VERSION,row['id'],[(R.descriptor(s['action']),s['after']) for s in normalized]])
        value={'id':ident,'source':source,'before':before,'after':after,'origin_kind':kind,'trace':normalized,'evidence':evidence}
        old=pools[row['id']].get(ident)
        rank=lambda v:(v['origin_kind']!='live_search',v['evidence']['path'])
        if old is None or rank(value)<rank(old):pools[row['id']][ident]=value

    for record in source_report['records']:
        path=source_directory/record['path']
        if sha(path)!=record['sha256']:raise ValueError('barrier witness source changed')
        value=read_checked(path)['record']
        if value['status']!='checked':continue
        row=by_id[value['teacher_row']['id']]
        old_costs[row['id']]=value['costs']
        add(row,row['teacher_continuation'],value['costs'][0],value['costs'][-1],'stored_witness',
            {'path':str(path.relative_to(MODULE)),'sha256':sha(path),'kind':'checked_graph_barrier'})
    for name in ('baseline','oracle'):
        path=MODULE/config['inputs'][name]['path'];report=load_json(path)
        for observation in report['observations']:
            artifact=path.parent/observation['path']
            if sha(artifact)!=observation['sha256']:raise ValueError('live route observation changed')
            document=read_checked(artifact)['envelope']['result'];row=by_id[observation['id']]
            if (document['source_cbor']!=row['expression_cbor'] or not document['check']['accepted']
                    or document['strategy'] not in ('b2','neural')):raise ValueError('live route source/check differs')
            add(row,document['trace'],document['complexity_before'],document['complexity_after'],'live_search',
                {'path':str(artifact.relative_to(MODULE)),'sha256':sha(artifact),
                 'kind':observation.get('arm','b2'),'observed_budget':document['budget']})
    identity={'schema':R.VERSION+'/refresh','config':config,'config_sha256':sha(MODULE/'configs/round19_route_bounds.json'),
        'kernel':kernel.provenance(),'source_sha256':{str(p.relative_to(MODULE)):sha(p) for p in (MODULE/'src').rglob('*.py')},
        'script_sha256':sha(__file__),'features':contract('v3')[0],'raw_nonidentity_routes':raw_count}
    _pin(directory/'identity.json',identity)
    for path in (Path(__file__),Path(R.__file__)):
        snapshot=directory/'sources'/(sha(path)+'.py')
        if not snapshot.exists():snapshot.parent.mkdir(parents=True,exist_ok=True);snapshot.write_bytes(path.read_bytes())
        elif sha(snapshot)!=sha(path):raise ValueError('route refresh source snapshot changed')
    started=time.monotonic();cases=[];records=[];budget=Budget(**config['budget']);kernel.ws.set_threads(1)
    for row in rows:
        if P.role(row,partition)!='fit':raise ValueError('route refresh accepts frozen fit rows only')
        selected=R.select_routes(list(pools[row['id']].values()),penalty=.01)
        checkpoint=directory/'admissions'/(row['id']+'.json.gz')
        if checkpoint.exists():result=read_checked(checkpoint)['result']
        else:
            if job_seconds-(time.monotonic()-started)<32:
                save(directory/'progress.json',{'status':'checkpointed','sources':len(records)});return
            proofs=[];statuses=[];cache={}
            try:
                with kernel.ws.time_limit(30):
                    for item in selected:
                        admitted=R.admit(row,item['route'],partition,budget,cache)
                        statuses.append({k:v for k,v in admitted.items() if k!='proof'})
                        if admitted['status']=='checked':proofs.append(admitted['proof'])
                    if proofs:
                        arrays,case=R.pack_panel(row,proofs,partition,budget,panel_size=config['panel_size'])
                        references=[]
                        for proof in proofs:
                            path=directory/'routes'/(proof['id']+'.json.gz')
                            if path.exists():
                                if read_checked(path)['proof']!=proof:raise ValueError('route proof collision')
                            else:write_checked(path,{'proof':proof})
                            references.append({'id':proof['id'],'sha256':sha(path)})
                        case['route_proofs']=references
                        R.validate_case(case,directory,arrays)
                        tensor=directory/'cases'/(case['id']+'.safetensors');write_tensors(tensor,arrays)
                        case['tensors']={'sha256':sha(tensor),'shapes':{k:list(v.shape) for k,v in arrays.items()}}
                    else:case=None
                result={'source_case':row['id'],'component':row['component'],'status':'checked' if case else 'no_feasible_routes',
                        'selected_routes':len(selected),'route_statuses':statuses,'case':case,
                        'pool_routes':len(pools[row['id']])}
            except (ResourceLimit,kernel.ws.errors.TimeBudgetExceeded,*kernel.operation_error_types()) as error:
                result={'source_case':row['id'],'component':row['component'],'status':'censored','reason':str(error),'case':None}
            except VerificationError as error:
                if any(s in str(error) for s in ('inconclusive','not enough defined','insufficient defined')):
                    result={'source_case':row['id'],'component':row['component'],'status':'inconclusive','reason':str(error),'case':None}
                else:
                    save(directory/'QUARANTINED.json',{'source_case':row['id'],'component':row['component'],'reason':str(error)});raise
            write_checked(checkpoint,{'result':result})
        if result['case'] is not None:cases.append(result['case'])
        records.append({k:v for k,v in result.items() if k!='case'})
        print({'sources':len(records),'status':result['status'],'panels':len(cases)},flush=True)
    manifest={'schema':D.VERSION,'identity':identity,'cases':cases,'usage':'fit-only bound view; requires resolved anchors and gated validation for training',
              'promotion_ready':False,'frozen_test_opened':False,'new_search_runs':0,'model_updates':False}
    manifest['id']=digest_json(manifest);_pin(directory/'dataset.json',manifest)
    data,_=D.load(directory);batch=data['train'];known=int(batch['witness_floor_mask'].sum())
    upgrades=[]
    for case in cases:
        row=by_id[case['source_case']];old=Action.from_dict(row['teacher_continuation'][0]['action'])
        bound=next((b for b in case['route_bounds'] if b is not None and b['action_id']==old.id),None)
        if bound is not None:
            costs=old_costs[row['id']];before=costs[0];old_benefit=1-costs[-1]/before
            upgrades.append({'source_case':row['id'],'old_benefit':old_benefit,'refreshed_benefit':bound['benefit'],
                             'improved':bound['benefit']>old_benefit+1e-7})
    report={'schema':identity['schema'],'status':'complete','identity':identity,'dataset_id':manifest['id'],
        'dataset_sha256':sha(directory/'dataset.json'),'raw_nonidentity_routes':raw_count,
        'unique_route_candidates':sum(len(v) for v in pools.values()),'panels':len(cases),'records':records,
        'admitted_routes':sum(len(c['route_proofs']) for c in cases),'action_conditioned_bounds':known,
        'point_targets':int(batch['mask'].sum()),'operation_cost_targets':int(batch['cost_mask'].sum()),
        'unknown_or_padding_slots':int(batch['witness_floor_mask'].size-known),
        'old_first_action_upgrades':upgrades,'old_first_actions_strengthened':sum(r['improved'] for r in upgrades),
        'model_updates':False,'new_search_runs':0,'inner_transfer_access':False,'production_promoted':False,
        'limits':['only feasible lower bounds, not optimum or negative action labels','no wall-time completion guarantee',
                  'familiar fit states; original curriculum and independent transfer gates remain open']}
    save(directory/'report.json',report)
    print({k:v for k,v in report.items() if k not in ('identity','records','old_first_action_upgrades','limits')},flush=True)


def barrier_oracle(directory,job_seconds=900):
    """Matched live ordering controls on all admitted fit barrier decisions."""
    from contextlib import ExitStack
    from collections import Counter
    from dataclasses import replace
    from wolfsymb_neural.learning import inner_partition as P
    config=load_json(MODULE/'configs/round19_barrier_oracle.json')
    for item in config['inputs'].values():
        if sha(MODULE/item['path'])!=item['sha256']:raise ValueError('oracle input changed: '+item['path'])
    partition=load_json(MODULE/config['inputs']['partition']['path']);P.validate(partition)
    rows=load_json(MODULE/config['inputs']['teachers']['path'])
    _,checkpoint=M.load(MODULE/config['checkpoint'])
    output=directory/'oracle-v1';identity={'schema':'checked-graph-barriers/1/oracle-control','config':config,
        'script_sha256':sha(__file__),'kernel':kernel.provenance(),'checkpoint_id':checkpoint['id']}
    _pin(output/'identity.json',identity);observations=[];rng=np.random.default_rng(config['order_seed']);started=time.monotonic()
    with ExitStack() as stack:
        solvers={}
        for arm in config['arms']:
            solvers[arm]=stack.enter_context(DeadlineSolver(None if arm=='b2' else MODULE/config['checkpoint'],
                profile='audit-lazy',max_children=512,reserve_every=0 if arm=='b2' else 4,reuse_admission=True,
                oracle_mode='decode_only' if arm=='decode' else 'priority' if arm=='oracle' else 'off'))
        for row in rows:
            if P.role(row,partition)!='fit':raise ValueError('oracle probes accept fit only')
            source=kernel.decode(row['expression_cbor']);current=source;hints=[]
            for step in row['teacher_continuation']:
                action=Action.from_dict(step['action']);args=action.arguments
                nodes={kernel.digest(n):n for n in kernel.validate(current,Budget(**config['budget']))}
                hints.append({'source':kernel.encode(current),'target':kernel.encode(nodes[action.target]),
                    'variable':kernel.encode(nodes[args.variable]) if args.variable else None,'operation':action.operation,
                    'subset':list(args.subset),'inner_op':args.inner_op,'coeff_op':args.coeff_op})
                current=execute(current,action,budget=Budget(**config['budget']),conditions=row['conditions'])
                if kernel.digest(current)!=step['after']:raise VerificationError('oracle route replay differs')
            for seconds in config['seconds']:
                budget=replace(Budget(**config['budget']),seconds=seconds);hint=pack(source,budget,hints)
                for i in rng.permutation(len(config['arms'])):
                    arm=config['arms'][i];path=output/'observations'/(digest_json([row['id'],seconds,arm])+'.json.gz')
                    if job_seconds-(time.monotonic()-started)<seconds+2:
                        save(output/'progress.json',{'status':'checkpointed','observations':len(observations)});return
                    if path.exists():envelope=read_checked(path)['envelope']
                    else:
                        options={'_oracle_hint':hint} if arm in ('decode','oracle') else {}
                        envelope=solvers[arm].solve_resident(source,budget=budget,**options)
                        if replay(envelope['result'])!=kernel.decode(envelope['result']['output_cbor']):raise VerificationError('oracle result replay differs')
                        write_checked(path,{'envelope':envelope})
                    doc=envelope['result']
                    observations.append({'id':row['id'],'component':row['component'],'seconds':seconds,'arm':arm,
                        'before':doc['complexity_before'],'after':doc['complexity_after'],
                        'oracle_hits':doc['stats'].get('oracle_hits',0),'fallback_reason':doc.get('fallback_reason'),
                        'worker_completed':envelope['worker_completed'],'path_replayed':True,
                        'path':str(path.relative_to(output)),'sha256':sha(path)})
    by={(r['id'],r['seconds'],r['arm']):r for r in observations};comparisons={}
    for better,control in config['pairs']:
        entry={}
        for seconds in config['seconds']:
            group=[r for r in observations if r['seconds']==seconds and r['arm']==better]
            gains=[(by[r['id'],seconds,control]['after']-r['after'])/r['before'] for r in group]
            entry[str(seconds)]={'wins':sum(g>0 for g in gains),'ties':sum(g==0 for g in gains),
                'losses':sum(g<0 for g in gains),'mean_root_normalized_gain':float(np.mean(gains))}
        comparisons[better+'_vs_'+control]=entry
    save(output/'report.json',{'identity':identity,'observations':observations,'comparisons':comparisons,
        'paths_replayed':len(observations),'model_updates':False,'production_promoted':False,
        'scope':'one randomized block on inspected familiar fit states; not independent transfer',
        'oracle_scope':'offline route hints only reorder already proposed actions; discovery excluded'})
    print(comparisons,flush=True)


def barrier_sources(directory,job_seconds=900,baseline=False):
    """Source reservation audit plus checked views over existing fit graphs."""
    from collections import Counter,defaultdict
    from wolfsymb_neural.learning import corpus_screen as S, barrier_data as G, inner_partition as P
    config=load_json(MODULE/'configs/round19_barrier_sources.json')
    if kernel.ws._core.neural.version()!=config['native_version']:raise ValueError('barrier runtime differs')
    for item in config['inputs'].values():
        if sha(MODULE/item['path'])!=item['sha256']:raise ValueError('barrier source input changed: '+item['path'])
    partition=load_json(MODULE/config['inputs']['partition']['path']);P.validate(partition)
    dataset=_manifest(MODULE/config['inputs']['dataset']['path'])
    base=dataset['cases'];roles={c:g['inner_split'] for g in partition['groups'] for c in g['members']}
    if baseline:
        return barrier_baseline(directory,config,partition,job_seconds)
    admission=load_json(MODULE/config['inputs']['admission']['path'])
    old_identity=load_json(MODULE/config['inputs']['old_teacher_identity']['path'])
    rows,old_roles=S.archived_rows(MODULE/config['historical_source'],MODULE/config['historical_snapshot'],admission,old_identity)
    family_owners=defaultdict(set)
    for row in base:family_owners[row['family']].add((row['component'],row['split']))
    canonical=defaultdict(set);structural=defaultdict(set);graphs={};parents={};graph_hashes={};candidates=[]
    with GraphArchive(dataset['garden_directory']) as archive:
        # Key-only outer metadata checks. No held expression blob is decoded.
        for family,owners in sorted(family_owners.items()):
            key,status=archive.db.execute('SELECT canonical,status FROM families WHERE id=?',(family,)).fetchone()
            if status!='admitted':raise ValueError('source family is unadmitted')
            canonical[key].update(owners)
            for (blob,) in archive.db.execute('SELECT blob FROM nodes WHERE id IN (SELECT root FROM seeds WHERE family=? UNION SELECT source FROM edges WHERE family=? UNION SELECT target FROM edges WHERE family=?)',(family,family,family)):
                structural[blob].update(owners)
        screen=S.screen(rows,old_roles,base,canonical_owners=canonical,structural_owners=structural,
                        mechanism_links=config['mechanism_links'])
        for row in sorted(base,key=lambda r:r['id']):
            if row['split']=='train' and roles[row['component']]=='fit':parents.setdefault(row['family'],row)
        for family,parent in sorted(parents.items()):
            if P.role(parent,partition)!='fit':raise ValueError('barrier family is not fit-only')
            graph=archive.graph(family);graphs[family]=graph
            graph_hashes[family]=digest_json({'root':graph['root'],'edges':[e['id'] for e in graph['edges']],'costs':graph['costs']})
            for candidate in G.candidates(graph,**config['mining']):
                candidate['component']=parent['component'];candidates.append(candidate)
        counts=Counter();per_family=Counter();selected=[];seen=set()
        for candidate in sorted(candidates,key=lambda c:(-c['before'],c['id'])):
            component=candidate['component'];family=candidate['family']
            blob=archive.db.execute('SELECT blob FROM nodes WHERE id=?',(candidate['source'],)).fetchone()[0]
            if (blob in seen or counts[component]>=config['max_per_component']
                    or per_family[family]>=config['max_per_family']):continue
            selected.append(candidate);seen.add(blob);counts[component]+=1;per_family[family]+=1
            if len(selected)>=config['maximum']:break
        identity={'schema':G.VERSION+'/pilot','config':config,'config_sha256':sha(MODULE/'configs/round19_barrier_sources.json'),
            'partition_id':partition['id'],'graph_hashes':graph_hashes,'kernel':kernel.provenance(),
            'key_registry_sha256':digest_json({'canonical':{k:sorted(v) for k,v in canonical.items()},'structural':{k:sorted(v) for k,v in structural.items()}}),
            'source_sha256':{str(p.relative_to(MODULE)):sha(p) for p in (MODULE/'src').rglob('*.py')},'script_sha256':sha(__file__)}
        _pin(directory/'identity.json',identity)
        _pin(directory/'source-screen.json',{**screen,'identity':identity['config_sha256'],
            'base_canonical_keys':len(canonical),'base_full_state_keys':len(structural),
            'original_source_and_prior_global_roles_preserved':True})
        inventory={'schema':G.VERSION+'/inventory','raw_barriers':len(candidates),'fit_graphs':len(graphs),
            'raw_by_component':dict(Counter(c['component'] for c in candidates)),
            'selected':[{k:c[k] for k in ('id','family','source','component','before','after','steps','monotone_best')} for c in selected],
            'structural_sources_deduplicated':True,'outer_expression_blobs_opened':False}
        _pin(directory/'inventory.json',inventory)
        for path in (Path(__file__),Path(G.__file__),Path(S.__file__)):
            snapshot=directory/'sources'/(sha(path)+'.py')
            if not snapshot.exists():snapshot.parent.mkdir(parents=True,exist_ok=True);snapshot.write_bytes(path.read_bytes())
            elif sha(snapshot)!=sha(path):raise ValueError('barrier source snapshot changed')
        started=time.monotonic();records=[];teachers=[];kernel.ws.set_threads(1)
        for candidate in selected:
            if job_seconds-(time.monotonic()-started)<32:
                save(directory/'progress.json',{'status':'checkpointed','candidates':len(records)});return
            path=directory/'cases'/(candidate['id']+'.json.gz')
            if path.exists():record=read_checked(path)['record']
            else:
                try:
                    with kernel.ws.time_limit(30):
                        record=G.admit(candidate,graphs[candidate['family']],parents[candidate['family']],partition,archive,
                                       budget=Budget(**config['replay_budget']))
                except (ResourceLimit,kernel.ws.errors.TimeBudgetExceeded,*kernel.operation_error_types()) as error:
                    record={'status':'censored','candidate':candidate['id'],'reason':str(error)}
                except VerificationError as error:
                    if any(s in str(error) for s in ('inconclusive','not enough defined','insufficient defined')):
                        record={'status':'inconclusive','candidate':candidate['id'],'reason':str(error)}
                    else:
                        save(directory/'QUARANTINED.json',{'candidate':candidate['id'],'reason':str(error)});raise
                write_checked(path,{'record':record})
            if record['status']=='checked':teachers.append(record['teacher_row'])
            records.append({'id':candidate['id'],'component':candidate['component'],'status':record['status'],
                'reason':record.get('reason'),'costs':record.get('costs'),'path':str(path.relative_to(directory)),'sha256':sha(path)})
            print({'barriers':len(records),'checked':len(teachers),'status':record['status']},flush=True)
    save(directory/'teacher-rows.json',teachers)
    report={'schema':G.VERSION+'/pilot','status':'complete','identity':identity,'source_screen_sha256':sha(directory/'source-screen.json'),
        'inventory_sha256':sha(directory/'inventory.json'),'raw_barriers':len(candidates),'selected':len(selected),
        'checked_routes':len(teachers),'checked_components':len({r['component'] for r in teachers}),
        'statuses':dict(Counter(r['status'] for r in records)),'records':records,
        'teacher_rows_sha256':sha(directory/'teacher-rows.json'),'model_updates':False,'production_promoted':False,
        'frozen_test_access':False,'inner_transfer_expression_blobs_opened':False,
        'original_plateau_curriculum_gate':'unchanged; failed first batch',
        'limits':['strict growth barriers refer only to the observed finite graph',
                  'no fresh search run during mining; live B2 difficulty is not established',
                  'all annotations retain their old fit ancestry; component counts do not increase']}
    save(directory/'report.json',report)
    print({k:v for k,v in report.items() if k not in ('identity','records','limits')},flush=True)


def barrier_baseline(directory,config,partition,job_seconds):
    """Checked B2 controls on fitting-state barrier witnesses; no training."""
    from wolfsymb_neural.learning import inner_partition as P
    report=load_json(directory/'report.json');rows=load_json(directory/'teacher-rows.json')
    if sha(directory/'teacher-rows.json')!=report['teacher_rows_sha256']:raise ValueError('barrier teachers changed')
    output=directory/'baseline-v1';identity={'schema':'checked-graph-barriers/1/b2-control',
        'source_report_sha256':sha(directory/'report.json'),'source_sha256':sha(__file__),
        'kernel':kernel.provenance(),'budgets':[.1,1.0],'discovery_in_allowance':False}
    _pin(output/'identity.json',identity);started=time.monotonic();observations=[]
    targets={}
    for record in report['records']:
        if sha(directory/record['path'])!=record['sha256']:raise ValueError('barrier source record changed')
        checked=read_checked(directory/record['path'])['record']
        if checked['status']=='checked':targets[checked['teacher_row']['id']]=checked['costs'][-1]
    with DeadlineSolver(profile='audit-lazy',max_children=512,reuse_admission=True) as solver:
        for row in rows:
            if P.role(row,partition)!='fit':raise ValueError('barrier baseline accepts fit only')
            value=kernel.decode(row['expression_cbor'])
            for seconds in (.1,1.0):
                if job_seconds-(time.monotonic()-started)<seconds+2:return
                path=output/'observations'/(digest_json([row['id'],seconds])+'.json.gz')
                if path.exists():envelope=read_checked(path)['envelope']
                else:
                    budget=Budget(**{**config['replay_budget'],'seconds':seconds,'max_actions':512,'max_states':128})
                    envelope=solver.solve_resident(value,budget=budget)
                    if replay(envelope['result'])!=kernel.decode(envelope['result']['output_cbor']):raise VerificationError('barrier B2 replay differs')
                    write_checked(path,{'envelope':envelope})
                target=targets[row['id']]
                observations.append({'id':row['id'],'component':row['component'],'seconds':seconds,'before':envelope['result']['complexity_before'],
                    'after':envelope['result']['complexity_after'],'witness_after':target,
                    'witness_beats_b2':target<envelope['result']['complexity_after'],
                    'worker_completed':envelope['worker_completed'],'path_replayed':True,
                    'path':str(path.relative_to(output)),'sha256':sha(path)})
    save(output/'report.json',{'identity':identity,'observations':observations,
        'witness_beats_b2':{str(s):sum(r['witness_beats_b2'] for r in observations if r['seconds']==s) for s in (.1,1.0)},
        'model_updates':False,'production_promoted':False,'scope':'fit-only conditional witness headroom; discovery excluded'})


def collect_longer(directory,job_seconds=900,reuse_from=None):
    """Bounded P1 first batch: fit roots only, preserving the frozen partition."""
    from collections import Counter
    from wolfsymb_neural.learning import inner_partition as P
    config=load_json(MODULE/'configs/round19_bridge_preflight.json')
    for reference in config['inputs'].values():
        if sha(MODULE/reference['path'])!=reference['sha256']:raise ValueError('longer bridge input changed')
    if kernel.ws._core.neural.version()!=config['native_version']:raise ValueError('longer bridge runtime differs')
    partition=load_json(MODULE/config['inputs']['partition']['path']);P.validate(partition)
    if not partition['coverage_gate_passed']:raise ValueError('inner partition coverage gate failed')
    dataset=_manifest(MODULE/config['inputs']['dataset']['path']);sources={r['id']:r for r in dataset['cases']}
    prepared=load_json(MODULE/config['inputs']['prepared']['path'])
    by_id={r['id']:r for r in prepared['cases']};cases=[by_id[k] for k in config['roots']]
    for case in cases:
        row=sources[case['id']]
        if (P.role(row,partition)!='fit' or row['provenance']['source']!='original_constructor'
                or row['root']!=case['root']):raise ValueError('collection root is not registered owned fit ancestry')
    identity={'schema':'checked-plateau-bridges/2/preflight','config':config,
        'config_sha256':sha(MODULE/'configs/round19_bridge_preflight.json'),'kernel':kernel.provenance(),
        'source_sha256':{str(p.relative_to(MODULE)):sha(p) for p in (MODULE/'src').rglob('*.py')},
        'script_sha256':sha(__file__),'native_source':load_json(MODULE.parent/'.build/round19-source.json')}
    if reuse_from is not None:
        reuse_from=Path(reuse_from);previous=load_json(reuse_from/'identity.json')
        if reuse_from.resolve()==directory.resolve():raise ValueError('reuse needs a separate reporting revision')
        for key in ('schema','config','config_sha256','kernel','source_sha256','native_source'):
            if previous[key]!=identity[key]:raise ValueError('observation reuse inputs differ: '+key)
        reused={}
        for case in cases:
            ident=case['id'];source=reuse_from/'observations'/(ident+'.json.gz')
            if not source.exists():continue
            payload=read_checked(source);document=payload['envelope']['result']
            if document['budget']!=asdict(Budget(**config['budget'])):raise ValueError('reused teacher budget differs')
            reused[ident]={'observation_sha256':sha(source)}
            mined=reuse_from/'mined'/(ident+'.json.gz')
            if mined.exists():
                if read_checked(mined)['raw_sha256']!=sha(source):raise ValueError('reused audit input differs')
                reused[ident]['mined_sha256']=sha(mined)
        identity['observation_reuse']={'source':str(reuse_from.resolve()),'identity_sha256':sha(reuse_from/'identity.json'),'artifacts':reused}
    _pin(directory/'identity.json',identity)
    if reuse_from is not None:
        import os
        for ident,checks in identity['observation_reuse']['artifacts'].items():
            for folder,key in (('observations','observation_sha256'),('mined','mined_sha256')):
                if key not in checks:continue
                source=reuse_from/folder/(ident+'.json.gz');target=directory/folder/source.name
                if target.exists():
                    if sha(target)!=checks[key]:raise ValueError('reused output artifact changed')
                else:
                    target.parent.mkdir(parents=True,exist_ok=True);os.link(source,target)
    for path in (Path(__file__),Path(B.__file__)):
        snapshot=directory/'sources'/(sha(path)+'.py')
        if not snapshot.exists():snapshot.parent.mkdir(parents=True,exist_ok=True);snapshot.write_bytes(path.read_bytes())
        elif sha(snapshot)!=sha(path):raise ValueError('collection source snapshot changed')
    budget=Budget(**config['budget']);started=time.monotonic();records=[];teachers={};bridges=[]
    kernel.ws.set_threads(1)
    with GraphArchive(prepared['garden_directory']) as archive, DeadlineSolver(profile='audit-lazy',max_children=512,
            trace_events=30000,trace_bytes=16<<20,reuse_admission=True) as solver:
        for case in cases:
            if time.monotonic()-started+budget.seconds+32>=job_seconds:
                save(directory/'progress.json',{'status':'checkpointed','roots':len(records),'teacher_rows':len(teachers)})
                print({'status':'checkpointed','roots':len(records)},flush=True);return
            ident=case['id'];raw_path=directory/'observations'/(ident+'.json.gz')
            value,conditions,_=archive.node(case['root'])
            source=sources[ident]
            row={k:source[k] for k in ('id','component','split','provenance')}
            row.update(expression_cbor=kernel.encode(value),conditions=conditions,
                       inner_partition=partition['id'],inner_split='fit')
            if raw_path.exists():envelope=read_checked(raw_path)['envelope']
            else:
                envelope=solver.solve_resident(value,budget=budget)
                if replay(envelope['result'])!=kernel.decode(envelope['result']['output_cbor']):
                    raise VerificationError('long teacher selected path differs')
                write_checked(raw_path,{'envelope':envelope,'selected_path_replayed':True})
            if (envelope['result']['source_digest']!=kernel.digest(value)
                    or envelope['result']['budget']!=asdict(budget)):
                raise ValueError('teacher source or request budget differs')
            path=directory/'mined'/(ident+'.json.gz')
            if path.exists():record=read_checked(path)['record']
            else:
                try:
                    if not envelope['result']['stats'].get('decision_trace'):
                        record={'case':ident,'component':row['component'],'bridges':[],'episodes':0,'audit_status':'no_final_trace'}
                    else:
                        with kernel.ws.time_limit(min(30,job_seconds-(time.monotonic()-started))):
                            record=B.longer(row,envelope,maximum_per_plateau=3,**config['plateau'])
                        record['audit_status']='checked'
                except (ResourceLimit,kernel.ws.errors.TimeBudgetExceeded,*kernel.operation_error_types()) as error:
                    record={'case':ident,'component':row['component'],'bridges':[],'episodes':0,'audit_status':'censored','reason':str(error)}
                except VerificationError as error:
                    if any(s in str(error) for s in ('inconclusive','not enough defined','insufficient defined')):
                        record={'case':ident,'component':row['component'],'bridges':[],'episodes':0,'audit_status':'inconclusive','reason':str(error)}
                    else:
                        save(directory/'QUARANTINED.json',{'case':ident,'reason':str(error)})
                        raise
                write_checked(path,{'record':record,'raw_sha256':sha(raw_path)})
            if read_checked(path)['raw_sha256']!=sha(raw_path):raise ValueError('long bridge resume input differs')
            for bridge in record['bridges']:
                teacher=bridge['teacher_row']
                if P.role(teacher,partition)!='fit':raise ValueError('derived teacher crossed inner partition')
                teachers.setdefault(teacher['id'],teacher);bridges.append(bridge)
            records.append({'case':ident,'component':row['component'],'before':case['before'],
                'after':envelope['result']['complexity_after'],'worker_completed':envelope['worker_completed'],
                'episodes':record['episodes'],'routes':len(record['bridges']),'audit_status':record['audit_status'],
                'reason':record.get('reason'),'trace_omitted':(envelope['result']['stats'].get('decision_trace') or {}).get('omitted_events'),
                'observation':str(raw_path.relative_to(directory)),'observation_sha256':sha(raw_path),
                'mined':str(path.relative_to(directory)),'mined_sha256':sha(path)})
            print({'roots':len(records),'routes':len(teachers),'audit_status':record['audit_status'],'case':ident[:12]},flush=True)
    save(directory/'teacher-rows.json',list(teachers.values()))
    counts={'accepted_routes':len(teachers),'ancestry_components':len({r['component'] for r in teachers.values()}),
        'multi_step_routes':sum(b['bridge_steps']>1 for b in bridges),
        'temporary_growth_routes':sum(b['teacher_row']['provenance']['temporary_growth'] for b in bridges)}
    gates={k:counts[k]>=v for k,v in config['curriculum_targets'].items()}
    report={'schema':identity['schema'],'status':'complete','identity':identity,'counts':counts,'gates':gates,
        'curriculum_gate_passed':all(gates.values()),'root_count':len(records),'records':records,
        'audit_status_counts':dict(Counter(r['audit_status'] for r in records)),
        'route_kinds':dict(Counter(b['route_selection'] for b in bridges)),
        'paths_replayed':len(records),'teacher_rows_sha256':sha(directory/'teacher-rows.json'),
        'inner_transfer_roots_opened':0,'model_updates':False,'production_promoted':False,'frozen_test_access':False,
        'limits':['fit-only timing-selected observations, not transfer or independent families',
                  'shortest routes are confined to the observed checked graph; discovery excluded',
                  'unknown and timed-out alternatives are not negative labels; shortages are explicit']}
    save(directory/'report.json',report)
    print({k:v for k,v in report.items() if k not in ('identity','records','limits')},flush=True)


def freeze_partition(directory):
    """Freeze a closed inner TRAIN registry using metadata, without new labels."""
    from collections import Counter
    from wolfsymb_neural.learning import inner_partition as P
    config=load_json(MODULE/'configs/performance_round19.json')
    for name,expected in config['source_sha256'].items():
        if sha(MODULE/name)!=expected:raise ValueError('partition source changed: '+name)
    dataset_path=MODULE/'local/round7-data-controls-v1/views/failure/dataset.json'
    dataset=_manifest(dataset_path)
    context_path=MODULE/'local/round19-bridge-transfer-v1/frontier-context-v1'
    context=load_json(context_path/'report.json')
    if not context['all_covered'] or sha(context_path/'teacher-rows.json')!=context['teacher_rows_sha256']:
        raise ValueError('qualified context rows required')
    teachers=load_json(context_path/'teacher-rows.json')
    rows=[*dataset['cases'],*teachers]
    family_ids={r['family'] for r in rows if r.get('family')}
    family_ids.update(r['provenance']['source_family'] for r in rows if r['provenance'].get('source_family'))
    families={}
    with GraphArchive(dataset['garden_directory']) as archive:
        for ident in sorted(family_ids):
            result=archive.db.execute('SELECT canonical,split,status,provenance FROM families WHERE id=?',(ident,)).fetchone()
            if result is None:raise ValueError('referenced partition family missing')
            meta=json.loads(result[3])
            families[ident]={'canonical':result[0],'split':result[1],'status':result[2],
                'provenance':{k:meta[k] for k in ('component','seed_id','root_digest') if k in meta}}
    identity={'schema':P.VERSION+'/freeze','sources':{
        'dataset':{'path':str(dataset_path.relative_to(MODULE)),'sha256':sha(dataset_path)},
        'contexts':{'path':str((context_path/'teacher-rows.json').relative_to(MODULE)),'sha256':sha(context_path/'teacher-rows.json')},
        'prepared':{'path':'local/round12-decision-pilot-v1/prepared/prepared.json','sha256':sha(MODULE/'local/round12-decision-pilot-v1/prepared/prepared.json')},
        'witness_inventory':{'path':'local/round18-plateau-bridges-v1/legacy-witness-inventory.json','sha256':sha(MODULE/'local/round18-plateau-bridges-v1/legacy-witness-inventory.json')}},
        'family_metadata_sha256':digest_json(families),'script_sha256':sha(__file__),'partition_source_sha256':sha(P.__file__),
        'scope':'base TRAIN plus nine annotated existing bridges; outer partition metadata for exclusion only',
        'additional_collections':'unadmitted pending separate overlap audit; never reshuffle frozen roles'}
    result=P.freeze(rows,families,identity=identity);P.validate(result)
    _pin(directory/'identity.json',identity);_pin(directory/'partition.json',result)
    # Snapshot the implementation so later campaign work cannot silently repin it.
    for path in (Path(__file__),Path(P.__file__)):
        target=directory/'sources'/(sha(path)+'.py')
        if target.exists() and sha(target)!=sha(path):raise ValueError('partition source snapshot changed')
        if not target.exists():target.parent.mkdir(parents=True,exist_ok=True);target.write_bytes(path.read_bytes())
    by_id={r['id']:r for r in rows}
    prepared=load_json(MODULE/'local/round12-decision-pilot-v1/prepared/prepared.json')
    root_roles={r['id']:P.role(by_id[r['id']],result) for r in prepared['cases']}
    inventory=load_json(MODULE/'local/round18-plateau-bridges-v1/legacy-witness-inventory.json')
    bounds=Counter()
    for r in inventory['panels']:
        if by_id[r['id']]['component']!=r['component']:raise ValueError('witness ancestry changed')
        bounds[P.role(by_id[r['id']],result)]+=r['positive_constraints']
    report={'schema':P.VERSION+'/report','partition_id':result['id'],'status':'frozen',
        'partition_sha256':sha(directory/'partition.json'),'identity':identity,
        'eligible_components':result['eligible_components'],'fit_components':result['fit_components'],
        'transfer_components':result['transfer_components'],'coverage_gate_passed':result['coverage_gate_passed'],
        'registered_records':len(rows),'referenced_garden_families':len(families),
        'prepared_root_roles':dict(Counter(root_roles.values())),'prepared_roots':root_roles,
        'existing_witness_bounds_by_inner_role':dict(bounds),
        'existing_bridge_roles':dict(Counter(P.role(r,result) for r in teachers)),
        'outer_expression_blobs_opened':False,'outer_labels_or_tensors_opened':False,
        'new_labels':False,'model_updates':False,'frozen_test_access':False}
    _pin(directory/'report.json',report)
    print({k:v for k,v in report.items() if k not in ('identity','prepared_roots')},flush=True)


def frontier_audit(directory, job_seconds=900):
    """Revisit existing TRAIN bridges; no new labels, search or model fitting."""
    from wolfsymb_neural.learning import frontier_context as F
    config=load_json(MODULE/'configs/performance_round19.json')
    for name, expected in config['source_sha256'].items():
        if sha(MODULE/name)!=expected:raise ValueError('staged frontier evidence changed: '+name)
    if kernel.ws._core.neural.capabilities().get('candidate_context')!='native-candidate-context/1':
        raise ValueError('frontier audit needs native contextual enumeration')
    source=MODULE/'local/round18-plateau-bridges-v1';previous=load_json(source/'report.json')
    identity={'schema':F.VERSION+'/audit','source_report_sha256':sha(source/'report.json'),
        'plan_sha256':sha(MODULE/'configs/performance_round19.json'),
        'sources':{'script':sha(__file__),'adapter':sha(F.__file__)},'kernel':kernel.provenance(),
        'native_source':load_json(MODULE.parent/'.build/round19-source.json'),
        'no_new_search':True,'model_updates':False,'frozen_test_access':False}
    for name, path in (('script',Path(__file__)),('adapter',Path(F.__file__))):
        snapshot=directory/'sources'/(identity['sources'][name]+'.py')
        if snapshot.exists():
            if sha(snapshot)!=identity['sources'][name]:raise ValueError('frontier source snapshot changed')
        else:
            snapshot.parent.mkdir(parents=True,exist_ok=True);snapshot.write_bytes(path.read_bytes())
    _pin(directory/'identity.json',identity);started=time.monotonic();records=[];teachers=[]
    kernel.ws.set_threads(1)
    for row in previous['records']:
        if not row['bridges']:continue
        raw_path=source/row['observation'];mined_path=source/row['mined']
        if sha(raw_path)!=row['observation_sha256'] or sha(mined_path)!=row['mined_sha256']:
            raise ValueError('historical bridge observation changed')
        document=read_checked(raw_path)['envelope']['result']
        for bridge in read_checked(mined_path)['record']['bridges']:
            path=directory/'cases'/(bridge['id']+'.json.gz')
            if path.exists():audit=read_checked(path)['audit']
            else:
                remaining=job_seconds-(time.monotonic()-started)
                if remaining<31:
                    print({'status':'checkpointed','bridges':len(records)},flush=True);return
                with kernel.ws.time_limit(min(30,remaining)):
                    audit=F.audit_bridge(bridge,document)
                write_checked(path,{'audit':audit,'observation_sha256':sha(raw_path),'mined_sha256':sha(mined_path)})
            artifact=read_checked(path)
            if artifact['observation_sha256']!=sha(raw_path) or artifact['mined_sha256']!=sha(mined_path):
                raise ValueError('frontier audit resume input differs')
            records.append({k:v for k,v in audit.items() if k not in ('pending','prefix_checks','context','live_actions','native_conditions')})
            records[-1].update(artifact=str(path.relative_to(directory)),sha256=sha(path))
            teachers.append(F.attach_panel(bridge,audit,Budget(**document['budget'])))
            print({'bridges':len(records),'covered':audit['covered'],'bridge':bridge['id'][:12]},flush=True)
    count=len(records);save(directory/'teacher-rows.json',teachers)
    report={'schema':identity['schema'],'identity':identity,'status':'complete','bridges':count,
        'covered':sum(r['covered'] for r in records),
        'legacy_available':sum(r['legacy_expert_available'] for r in records),
        'audited_fresh_available':sum(r['audited_fresh_expert_available'] for r in records),
        'contextual_available':sum(r['contextual_expert_available'] for r in records),
        'prefix_steps_replayed':sum(r['prefix_steps_replayed'] for r in records),
        'observed_actions_matched':sum(r['observed_panel_size']-len(r['missing_observed_actions']) for r in records),
        'all_covered':count==previous['verified_bridges'] and all(r['covered'] for r in records),
        'teacher_rows_sha256':sha(directory/'teacher-rows.json'),
        'records':records,'model_updates':False,'production_promoted':False,'new_search_runs':0,
        'limits':['historical inspected TRAIN observations; not transfer evidence',
                  'legacy contexts derived from independently checked creation prefixes',
                  'full frontier source expressions are not all reconstructed; not a resume API',
                  'no end-to-end quality or speedup claim; no partition freeze or P1 labels yet']}
    save(directory/'report.json',report)
    print({k:v for k,v in report.items() if k not in ('identity','records','limits')},flush=True)


def inventory(directory):
    """Recover additional TRAIN witness bounds without executing any algebra."""
    from wolfsymb_neural.learning import controller_data as D, witness_floors as W
    from wolfsymb_neural.learning.checkpoint import read_tensors
    config=load_json(MODULE/'configs/performance_round18.json');base=MODULE/config['dataset'];manifest=D._manifest(base/'dataset.json')
    panels=[];read=0
    for row in manifest['cases']:
        if row['split']!='train' or 'tensors' not in row or not any(o.get('status')=='timing_censored' for o in row.get('observations',())):continue
        path=Path(row.get('artifact_directory',base))/'cases'/(row['id']+'.safetensors')
        if sha(path)!=row['tensors']['sha256']:raise ValueError('inventory tensor changed')
        arrays=read_tensors(path,row['tensors']['shapes']);bounds=W.from_case(row,arrays);count=int(bounds['witness_floor_mask'].sum());read+=1
        if count:panels.append({'id':row['id'],'component':row['component'],'positive_constraints':count,'tensors_sha256':row['tensors']['sha256']})
    save(directory/'legacy-witness-inventory.json',{'schema':W.VERSION+'/inventory','source_sha256':sha(__file__),
        'source_dataset':manifest['id'],'dataset_sha256':sha(base/'dataset.json'),'train_tensors_read':read,'panels':panels,
        'positive_floor_panels':len(panels),'positive_constraints':sum(p['positive_constraints'] for p in panels),
        'components':len({p['component'] for p in panels}),'validation_tensors_read':False,'new_algebra_calls':0})


def probe(directory,job_seconds=900):
    """Conditional offline-hint headroom on admitted TRAIN decisions; no fit."""
    report=load_json(directory/'report.json');config=report['identity']['config']
    rows=load_json(directory/'teacher-rows.json')
    if sha(directory/'teacher-rows.json')!=report['teacher_rows_sha256']:raise ValueError('bridge teachers changed')
    parameters,checkpoint=M.load(MODULE/config['checkpoint'])
    output=directory/'probe-v2';identity={'schema':B.VERSION+'/probe','source_sha256':sha(__file__),
        'bridge_report_sha256':sha(directory/'report.json'),'policy':checkpoint['id'],'kernel':kernel.provenance(),
        'budgets':[.1,1.0],'discovery_in_allowance':False,'frozen_test_access':False}
    _pin(output/'identity.json',identity);observations=[];ranks=[]
    kernel.ws.set_threads(1);started=time.monotonic()
    with DeadlineSolver(profile='audit-lazy',max_children=512,reuse_admission=True) as baseline, \
         DeadlineSolver(MODULE/config['checkpoint'],profile='audit-lazy',max_children=512,reserve_every=4,reuse_admission=True) as policy, \
         DeadlineSolver(MODULE/config['checkpoint'],profile='audit-lazy',max_children=512,reserve_every=4,reuse_admission=True,oracle_mode='priority') as oracle:
        for row in rows:
            if time.monotonic()-started+8>=job_seconds:
                print({'status':'checkpointed','observations':len(observations)},flush=True);return
            B.require_train(row);source=kernel.decode(row['expression_cbor']);budget=Budget(seconds=1,**config['budget'])
            raw,_=kernel.ws._core.neural.Session().enumerate(source,native_limits(budget))
            actions=[from_raw_action(a,budget,row['conditions']) for a in raw]
            expert=Action.from_dict(row['teacher_continuation'][0]['action'])
            if expert not in actions:
                ranks.append({'id':row['id'],'status':'expert_outside_fresh_root_catalogue'});continue
            values=M.forward(parameters,Encoder().prepare(source,budget=budget).actions(actions,budget=budget,conditions=row['conditions']))[:,0]
            order=sorted(range(len(actions)),key=lambda i:(-int(np.rint(values[i]/.001)),actions[i].id))
            ranks.append({'id':row['id'],'component':row['component'],'rank':order.index(actions.index(expert))+1,'candidates':len(actions)})
            current=source;hints=[]
            for step in row['teacher_continuation']:
                action=Action.from_dict(step['action']);nodes={kernel.digest(n):n for n in kernel.validate(current,budget)};a=action.arguments
                hints.append({'source':kernel.encode(current),'target':kernel.encode(nodes[action.target]),
                    'variable':kernel.encode(nodes[a.variable]) if a.variable else None,'operation':action.operation,
                    'subset':list(a.subset),'inner_op':a.inner_op,'coeff_op':a.coeff_op})
                current=execute(current,action,budget=budget,conditions=row['conditions'])
                if kernel.digest(current)!=step['after']:raise VerificationError('probe teacher replay differs')
            hint=pack(source,budget,hints)
            for seconds in (.1,1.0):
                b=Budget(seconds=seconds,**config['budget'])
                # Alternate orders deterministically; this remains one post-hoc block.
                arms=[('b2',baseline),('policy',policy),('oracle',oracle)]
                if int(row['id'][:2],16)%2:arms.reverse()
                for method,solver in arms:
                    path=output/'observations'/(digest_json([row['id'],seconds,method])+'.json.gz')
                    if path.exists():envelope=read_checked(path)['envelope']
                    else:
                        options={'_oracle_hint':hint} if method=='oracle' else {}
                        envelope=solver.solve_resident(source,budget=b,**options)
                        if replay(envelope['result'])!=kernel.decode(envelope['result']['output_cbor']):raise VerificationError('bridge probe replay differs')
                        write_checked(path,{'envelope':envelope})
                    observations.append({'id':row['id'],'component':row['component'],'seconds':seconds,'method':method,
                        'before':envelope['result']['complexity_before'],'after':envelope['result']['complexity_after'],
                        'worker_completed':envelope['worker_completed'],'path_replayed':True,
                        'artifact':str(path.relative_to(output)),'sha256':sha(path)})
    by={(r['id'],r['seconds'],r['method']):r for r in observations};comparisons={}
    for comparator in ('b2','policy'):
        comparisons[comparator]={}
        for seconds in (.1,1.0):
            group=[r for r in observations if r['method']=='oracle' and r['seconds']==seconds]
            differences=[(by[r['id'],seconds,comparator]['after']-r['after'])/r['before'] for r in group]
            comparisons[comparator][str(seconds)]={'wins':sum(d>0 for d in differences),'ties':sum(d==0 for d in differences),
                'losses':sum(d<0 for d in differences),'mean_root_normalized_gain':float(np.mean(differences)) if differences else None}
    save(output/'report.json',{'identity':identity,'ranks':ranks,'observations':observations,'comparisons':comparisons,
        'paths_replayed':len(observations),'model_updates':False,'production_promoted':False,
        'limits':['post-hoc TRAIN decision states, not independent inputs','offline hints exclude discovery; conditional headroom only',
                  'fresh-root target selection differs from the original non-root frontier catalogue']})


def prepare_teachers(directory,job_seconds=900):
    """Use the existing matched sibling engine and its single shared garden."""
    from wolfsymb_neural.learning import controller_data as D
    from wolfsymb_neural.learning.checkpoint import read_tensors
    source=load_json(directory/'report.json');diagnostic=load_json(directory/'probe-v2/report.json')
    rows=load_json(directory/'teacher-rows.json')
    if sha(directory/'teacher-rows.json')!=source['teacher_rows_sha256']:raise ValueError('bridge teachers changed')
    eligible={r['id'] for r in diagnostic['ranks'] if 'rank' in r}
    rows=[r for r in rows if r['id'] in eligible]
    output=directory/'matched-teachers-v1';prepared=load_json(MODULE/source['identity']['config']['prepared']/'prepared.json')
    budget=Budget(seconds=3,catalogue='v3',max_actions=32,max_states=64,max_depth=6,max_candidates=8,max_subsets=8,max_terms=20000)
    identity={'schema':B.VERSION+'/matched','script_sha256':sha(__file__),'source_sha256':sha(directory/'report.json'),
        'probe_sha256':sha(directory/'probe-v2/report.json'),'rows':digest_json(rows),'budget':asdict(budget),
        'panel_size':8,'maximum_states':96,'workers':4,'inner_train_only':True}
    _pin(output/'bridge-identity.json',identity)
    manifest=D.prepare(rows,output,budget=budget,panel_size=8,maximum=96,seconds=job_seconds,workers=4,garden_directory=prepared['garden_directory'])
    if manifest.get('status')=='checkpointed':print(manifest,flush=True);return
    panels=[]
    for case in manifest['cases']:
        if 'tensors' not in case:
            panels.append({'id':case['id'],'component':case['component'],'status':'unadmitted','reason':case.get('unresolved','duplicate or unreachable source')});continue
        values=read_tensors(output/'cases'/(case['id']+'.safetensors'),case['tensors']['shapes'])
        mask=values['mask']>0;known=values['ns2_benefit'][mask]
        panels.append({'id':case['id'],'component':case['component'],'status':'admitted','known_actions':int(mask.sum()),
            'informative':bool(len(known)>=2 and np.ptp(known)>.01),'censored_actions':int(values['censored'].sum()),
            'expert_executed':any(o.get('offline_teacher_proposed') and o['status']=='checked' for o in case['observations'])})
    save(output/'bridge-report.json',{'identity':identity,'dataset_id':manifest['id'],'panels':panels,
        'admitted':sum(p['status']=='admitted' for p in panels),'informative':sum(p.get('informative',False) for p in panels),
        'shared_expression_store':True,'model_updates':False,'frozen_test_access':False,'production_promoted':False})


def floor_probe(directory,job_seconds=900):
    """Matched small warm-start loss probe; fitting/evaluation are both TRAIN."""
    import mlx.core as mx
    from wolfsymb_neural.learning import controller_data as D, witness_floors as W
    source=load_json(directory/'report.json');config=source['identity']['config']
    data,manifest=D.load(directory/'matched-teachers-v1');batch=data['train']
    parent,policy=M.load(MODULE/config['checkpoint'])
    if policy['width']!=0:raise ValueError('floor probe requires the selected conditional linear policy')
    output=directory/'floor-probe-v1'
    identity={'schema':W.VERSION+'/probe','source_sha256':sha(__file__),'dataset_id':manifest['id'],
        'parent_checkpoint':policy['id'],'loss_sha256':sha(M.__file__),'floors_sha256':sha(W.__file__),
        'steps':64,'lr':.0003,'weight_decay':.01,'anchor_weight':.01,'floor_weights':[0,1],
        'scope':'post-hoc TRAIN loss mechanism and memorization only; no independent validation'}
    _pin(output/'identity.json',identity);mx.set_memory_limit(24<<30);started=time.monotonic()
    converted={k:mx.array(v) for k,v in batch.items()};parent_scores=mx.array(M.forward(parent,batch['x'])[:,:,0])
    fits={}
    for weight in (0,1):
        destination=output/('floor' if weight else 'control')
        if not (destination/'checkpoint.json').exists():
            p={k:mx.array(v) for k,v in parent.items()};mom={k:mx.zeros_like(v) for k,v in p.items()};var={k:mx.zeros_like(v) for k,v in p.items()};history=[]
            def objective(w):
                scores=M.forward(w,converted['x'],xp=mx)
                return M.loss(w,converted,xp=mx,objective='ns2',mode='near_best',semantic_weight=0,
                    components='policy_only',predictions=scores,witness_floor_weight=weight)+.01*mx.mean((scores[:,:,0]-parent_scores)**2)
            for step in range(1,65):
                if time.monotonic()-started>job_seconds-30:raise TimeoutError('floor-probe job boundary')
                value,grad=mx.value_and_grad(objective)(p);norm=mx.sqrt(sum(mx.sum(g*g) for g in grad.values()));mx.eval(value,norm)
                if not np.isfinite(float(value)) or not np.isfinite(float(norm)):raise ValueError('non-finite floor probe')
                clip=mx.minimum(1.,1./mx.maximum(norm,1e-12))
                for k in p:
                    g=grad[k]*clip;mom[k]=mx.contiguous(.9*mom[k]+.1*g);var[k]=mx.contiguous(.999*var[k]+.001*g*g)
                    p[k]=mx.contiguous(p[k]*(1-.0003*.01)-.0003*(mom[k]/(1-.9**step))/(mx.sqrt(var[k]/(1-.999**step))+1e-6))
                mx.eval(p,mom,var);history.append({'step':step,'loss':float(value),'gradient_norm':float(norm)})
            fitted={k:np.asarray(v).copy() for k,v in p.items()}
            # This probe changes the benefit scorer only; retain cost/stop exactly.
            fitted['input.w'][:,1:]=parent['input.w'][:,1:];fitted['input.b'][1:]=parent['input.b'][1:]
            fitted['semantic.w']=parent['semantic.w'].copy()
            if not np.allclose(M.forward(fitted,batch['x']),np.asarray(M.forward({k:mx.array(v) for k,v in fitted.items()},converted['x'],xp=mx)),atol=1e-5,rtol=1e-4):raise ValueError('floor checkpoint parity')
            M.save(destination,fitted,width=0,training={'configuration':identity,'witness_floor_weight':weight,'parent':policy['id'],
                'step':64,'updates':history,'rng':'deterministic full batch; no random sampling','diagnostic_only':True},
                optimizer={**{'m.'+k:np.asarray(v) for k,v in mom.items()},**{'v.'+k:np.asarray(v) for k,v in var.items()}})
        fitted,checkpoint=M.load(destination)
        fits['floor' if weight else 'control']={'id':checkpoint['id'],'floor_shortfall':float(W.loss(M.forward(fitted,batch['x'])[:,:,0],batch,objective='ns2'))}
    # All six states are reused fitting decisions, so this is a mechanism probe.
    rows=load_json(directory/'teacher-rows.json');ids={r['id'] for r in manifest['cases'] if 'tensors' in r}
    observations=[];ranks=[]
    with DeadlineSolver(output/'control',profile='audit-lazy',max_children=512,reserve_every=4,reuse_admission=True) as control, \
         DeadlineSolver(output/'floor',profile='audit-lazy',max_children=512,reserve_every=4,reuse_admission=True) as floor:
        for row in rows:
            if row['id'] not in ids:continue
            expr=kernel.decode(row['expression_cbor']);budget=Budget(seconds=1,**config['budget'])
            raw,_=kernel.ws._core.neural.Session().enumerate(expr,native_limits(budget));actions=[from_raw_action(a,budget,row['conditions']) for a in raw]
            expert=Action.from_dict(row['teacher_continuation'][0]['action'])
            if expert not in actions:continue
            features=Encoder().prepare(expr,budget=budget).actions(actions,budget=budget,conditions=row['conditions'])
            for name in ('control','floor'):
                weights,_=M.load(output/name);scores=M.forward(weights,features)[:,0]
                order=sorted(range(len(actions)),key=lambda i:(-int(np.rint(scores[i]/.001)),actions[i].id))
                ranks.append({'id':row['id'],'method':name,'rank':order.index(actions.index(expert))+1,'candidates':len(actions)})
            for seconds in (.1,1.0):
                for name,solver in ([('control',control),('floor',floor)] if int(row['id'][:2],16)%2 else [('floor',floor),('control',control)]):
                    path=output/'observations'/(digest_json([row['id'],seconds,name])+'.json.gz')
                    if path.exists():envelope=read_checked(path)['envelope']
                    else:
                        envelope=solver.solve_resident(expr,budget=Budget(seconds=seconds,**config['budget']))
                        if replay(envelope['result'])!=kernel.decode(envelope['result']['output_cbor']):raise VerificationError('floor search replay')
                        write_checked(path,{'envelope':envelope})
                    observations.append({'id':row['id'],'method':name,'seconds':seconds,'before':envelope['result']['complexity_before'],
                        'after':envelope['result']['complexity_after'],'path_replayed':True,'artifact':str(path.relative_to(output)),'sha256':sha(path)})
    save(output/'report.json',{'identity':identity,'fits':fits,'ranks':ranks,'observations':observations,
        'witness_constraints':int(batch['witness_floor_mask'].sum()),'resolved_actions':int(batch['mask'].sum()),
        'paths_replayed':len(observations),'new_checkpoints_experimental':True,'selected_policy_unchanged':True,
        'frozen_test_access':False,'production_promoted':False,'limits':['all decisions reused from fitting; no transfer evidence','positive witness bounds ignore wall feasibility; latency is measured separately']})


def confirm_floor(directory,job_seconds=900):
    """Fresh matched block includes the selected parent; no new fitting."""
    from contextlib import ExitStack
    source=load_json(directory/'report.json');config=source['identity']['config']
    fit=load_json(directory/'floor-probe-v1/report.json');output=directory/'floor-confirmation-v1'
    paths={'parent':MODULE/config['checkpoint'],'control':directory/'floor-probe-v1/control','floor':directory/'floor-probe-v1/floor'}
    identity={'schema':'checked-witness-floors/1/confirmation','source_sha256':sha(__file__),
        'fit_report_sha256':sha(directory/'floor-probe-v1/report.json'),'kernel':kernel.provenance(),
        'checkpoints':{k:M.load(v)[1]['id'] for k,v in paths.items()},'order_seed':1,
        'scope':'post-hoc repeat on six fitting decisions; no independent validation'}
    _pin(output/'identity.json',identity);rng=np.random.default_rng(1);observations=[];started=time.monotonic()
    rows=load_json(directory/'teacher-rows.json');eligible={r['id'] for r in fit['observations']}
    kernel.ws.set_threads(1)
    with ExitStack() as stack:
        solvers={k:stack.enter_context(DeadlineSolver(v,profile='audit-lazy',max_children=512,reserve_every=4,reuse_admission=True)) for k,v in paths.items()}
        for row in rows:
            if row['id'] not in eligible:continue
            expr=kernel.decode(row['expression_cbor'])
            for seconds in (.1,1.0):
                for method in rng.permutation(list(paths)):
                    method=str(method);path=output/'observations'/(digest_json([row['id'],seconds,method])+'.json.gz')
                    if path.exists():envelope=read_checked(path)['envelope']
                    else:
                        if time.monotonic()-started+3>=job_seconds:return
                        envelope=solvers[method].solve_resident(expr,budget=Budget(seconds=seconds,**config['budget']))
                        if replay(envelope['result'])!=kernel.decode(envelope['result']['output_cbor']):raise VerificationError('floor repeat replay differs')
                        write_checked(path,{'envelope':envelope})
                    observations.append({'id':row['id'],'method':method,'seconds':seconds,'before':envelope['result']['complexity_before'],
                        'after':envelope['result']['complexity_after'],'path_replayed':True,'artifact':str(path.relative_to(output)),'sha256':sha(path)})
    by={(r['id'],r['seconds'],r['method']):r for r in observations};comparisons={}
    for comparator in ('parent','control'):
        comparisons[comparator]={}
        for seconds in (.1,1.0):
            group=[r for r in observations if r['method']=='floor' and r['seconds']==seconds]
            delta=[(by[r['id'],seconds,comparator]['after']-r['after'])/r['before'] for r in group]
            comparisons[comparator][str(seconds)]={'wins':sum(d>0 for d in delta),'ties':sum(d==0 for d in delta),'losses':sum(d<0 for d in delta),'mean_root_normalized_gain':float(np.mean(delta))}
    save(output/'report.json',{'identity':identity,'observations':observations,'comparisons':comparisons,'paths_replayed':len(observations),
        'model_updates':False,'frozen_test_access':False,'production_promoted':False})


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--output',type=Path,required=True)
    parser.add_argument('--seconds',type=float,default=900)
    parser.add_argument('--reuse-from',type=Path,help='Reuse checked observations in a new reporting revision; config/native/miner must match')
    parser.add_argument('--config',type=Path,help='Explicit frozen configuration for fresh-instance confirmation modes')
    modes=parser.add_mutually_exclusive_group()
    modes.add_argument('--probe',action='store_true')
    modes.add_argument('--teachers',action='store_true')
    modes.add_argument('--floor-probe',action='store_true')
    modes.add_argument('--inventory',action='store_true')
    modes.add_argument('--confirm-floor',action='store_true')
    modes.add_argument('--frontier-audit',action='store_true')
    modes.add_argument('--freeze-partition',action='store_true')
    modes.add_argument('--longer',action='store_true')
    modes.add_argument('--barrier-sources',action='store_true')
    modes.add_argument('--barrier-baseline',action='store_true')
    modes.add_argument('--barrier-oracle',action='store_true')
    modes.add_argument('--refresh-route-bounds',action='store_true')
    modes.add_argument('--fresh-cohort',action='store_true')
    modes.add_argument('--fresh-confirmation',action='store_true')
    modes.add_argument('--targeted-data',action='store_true')
    modes.add_argument('--targeted-preflight',action='store_true')
    modes.add_argument('--prefix-data',action='store_true')
    modes.add_argument('--prefix-preflight',action='store_true')
    modes.add_argument('--clean-fit',action='store_true')
    modes.add_argument('--clean-fit-preflight',action='store_true')
    modes.add_argument('--typed-coverage',action='store_true')
    modes.add_argument('--typed-coverage-preflight',action='store_true')
    args=parser.parse_args()
    if not 0<args.seconds<=3600:raise ValueError('one-hour job bound')
    if args.reuse_from is not None and not (args.longer or args.fresh_confirmation):raise ValueError('--reuse-from requires --longer or --fresh-confirmation')
    if args.config is not None and not (args.fresh_cohort or args.fresh_confirmation or args.targeted_data or args.targeted_preflight or args.prefix_data or args.prefix_preflight or args.clean_fit or args.clean_fit_preflight or args.typed_coverage or args.typed_coverage_preflight):raise ValueError('--config requires a configurable pilot mode')
    if args.typed_coverage or args.typed_coverage_preflight:
        from wolfsymb_neural.learning.typed_coverage import run
        return run(MODULE,args.output,args.config or MODULE/'configs/round20_typed_coverage.json',seconds=args.seconds,prepare=args.typed_coverage_preflight)
    if args.clean_fit or args.clean_fit_preflight:
        from wolfsymb_neural.learning.clean_fit import run
        return run(MODULE,args.output,args.config or MODULE/'configs/round20_clean_fit.json',seconds=args.seconds,prepare=args.clean_fit_preflight)
    if args.prefix_data or args.prefix_preflight:
        from wolfsymb_neural.learning.prefix_supervision import run
        return run(MODULE,args.output,args.config or MODULE/'configs/round20_prefix_supervision.json',seconds=args.seconds,prepare=args.prefix_preflight)
    if args.targeted_data or args.targeted_preflight:
        from wolfsymb_neural.learning.targeted_routes import run
        return run(MODULE,args.output,args.config or MODULE/'configs/round19_targeted_routes.json',seconds=args.seconds,prepare=args.targeted_preflight)
    if args.probe:return probe(args.output,args.seconds)
    if args.teachers:return prepare_teachers(args.output,args.seconds)
    if args.floor_probe:return floor_probe(args.output,args.seconds)
    if args.inventory:return inventory(args.output)
    if args.confirm_floor:return confirm_floor(args.output,args.seconds)
    if args.frontier_audit:return frontier_audit(args.output,args.seconds)
    if args.freeze_partition:return freeze_partition(args.output)
    if args.longer:return collect_longer(args.output,args.seconds,args.reuse_from)
    if args.barrier_sources or args.barrier_baseline:return barrier_sources(args.output,args.seconds,args.barrier_baseline)
    if args.barrier_oracle:return barrier_oracle(args.output,args.seconds)
    if args.refresh_route_bounds:return refresh_route_bounds(args.output,args.seconds)
    if args.fresh_cohort or args.fresh_confirmation:return fresh_confirmation(args.output,args.seconds,args.fresh_cohort,args.reuse_from,args.config)
    config=load_json(MODULE/'configs/performance_round18.json')
    if kernel.ws._core.neural.version()!=config['native_version']:raise ValueError('bridge native runtime differs')
    prepared=load_json(MODULE/config['prepared']/'prepared.json')
    dataset=_manifest(MODULE/config['dataset']/'dataset.json')
    if dataset['id']!=prepared['identity']['dataset']:raise ValueError('bridge dataset differs')
    sources={r['id']:r for r in dataset['cases']}
    cases=[r for r in prepared['cases'] if r['id'] in config['screen_roots']]
    if len(cases)!=len(config['screen_roots']):raise ValueError('bridge roots missing')
    for case in cases:
        row=sources[case['id']]
        B.require_train(row)
        if row['provenance'].get('source')!='original_constructor' or row['root']!=case['root']:
            raise ValueError('bridge root provenance differs')
    identity={'schema':B.VERSION+'/pilot','config':config,'kernel':kernel.provenance(),
        'dataset_sha256':sha(MODULE/config['dataset']/'dataset.json'),
        'prepared_sha256':sha(MODULE/config['prepared']/'prepared.json'),
        'sources':{'script':sha(__file__),'miner':sha(B.__file__)},
        'native_source':load_json(MODULE.parent/'.build/round18-source.json')}
    _pin(args.output/'identity.json',identity)
    budget=Budget(**{**config['budget'],**config['bridge_teacher']})
    started=time.monotonic();records=[];teachers={}
    kernel.ws.set_threads(1)
    with GraphArchive(prepared['garden_directory']) as archive, DeadlineSolver(profile='audit-lazy',max_children=512,
            trace_events=config['trace']['events'],trace_bytes=config['trace']['bytes'],reuse_admission=True) as solver:
        for case in cases:
            ident=case['id'];raw_path=args.output/'observations'/(ident+'.json.gz')
            if time.monotonic()-started+budget.seconds+2>=args.seconds:
                print({'status':'checkpointed','roots':len(records)},flush=True);return
            expr,conditions,_=archive.node(case['root'])
            row={k:sources[ident][k] for k in ('id','component','split','provenance')}
            row.update(expression_cbor=kernel.encode(expr),conditions=conditions)
            if raw_path.exists():envelope=read_checked(raw_path)['envelope']
            else:
                envelope=solver.solve_resident(expr,budget=budget)
                if replay(envelope['result'])!=kernel.decode(envelope['result']['output_cbor']):raise VerificationError('B2 selected path replay differs')
                write_checked(raw_path,{'envelope':envelope,'case':ident,'selected_path_replayed':True})
            mined_path=args.output/'mined'/(ident+'.json.gz')
            if mined_path.exists():record=read_checked(mined_path)['record']
            else:
                try:
                    with kernel.ws.time_limit(min(30,max(.001,args.seconds-(time.monotonic()-started)))):
                        record=B.mine(row,envelope,**config['plateau'])
                    record['audit_status']='checked'
                except (ResourceLimit,kernel.ws.errors.TimeBudgetExceeded,*kernel.operation_error_types()) as error:
                    record={'case':ident,'component':row['component'],'bridges':[],'episodes':0,'audit_status':'censored','reason':str(error)}
                except VerificationError as error:
                    save(args.output/'QUARANTINED.json',{'case':ident,'reason':str(error)})
                    raise
                write_checked(mined_path,{'record':record,'raw_sha256':sha(raw_path)})
            if read_checked(mined_path)['raw_sha256']!=sha(raw_path):raise ValueError('bridge observation changed')
            for bridge in record['bridges']:teachers.setdefault(bridge['id'],bridge['teacher_row'])
            records.append({'case':ident,'component':row['component'],'before':case['before'],
                'after':envelope['result']['complexity_after'],'worker_completed':envelope['worker_completed'],
                'episodes':record['episodes'],'bridges':len(record['bridges']),'audit_status':record['audit_status'],
                'observation':str(raw_path.relative_to(args.output)),'observation_sha256':sha(raw_path),
                'mined':str(mined_path.relative_to(args.output)),'mined_sha256':sha(mined_path)})
            print({'roots':len(records),'bridges':len(teachers),'case':ident[:12]},flush=True)
    rows=list(teachers.values());save(args.output/'teacher-rows.json',rows)
    bridges=[b for r in records for b in read_checked(args.output/r['mined'])['record']['bridges']]
    report={'schema':identity['schema'],'status':'complete','identity':identity,'roots':len(records),
        'components':len({r['component'] for r in records}),'episodes':sum(r['episodes'] for r in records),
        'verified_bridges':len(rows),'bridge_components':len({r['component'] for r in rows}),
        'multi_step_bridges':sum(b['bridge_steps']>=2 for b in bridges),
        'temporary_growth_bridges':sum(b['teacher_row']['provenance']['temporary_growth'] for b in bridges),
        'frontier_branch_bridges':sum(not b['decision_is_incumbent'] for b in bridges),
        'observed_attempts_avoided':[b['episode']['breakthrough_attempts']-b['episode']['cut_attempts']-b['bridge_steps'] for b in bridges],
        'teacher_rows_sha256':sha(args.output/'teacher-rows.json'),'records':records,
        'frozen_test_access':False,'model_updates':False,'production_promoted':False,
        'limits':['timing-selected TRAIN teachers, not independent roots','offline route replay excludes discovery; not a speedup claim',
                  'unexecuted alternatives stay unknown; new rows need matched sibling teachers before ranking fits']}
    save(args.output/'report.json',report)
    print({k:v for k,v in report.items() if k not in ('identity','records','observed_attempts_avoided')},flush=True)


if __name__=='__main__':main()
