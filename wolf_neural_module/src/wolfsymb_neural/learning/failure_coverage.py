"""Bounded TRAIN-only decision capture and views over the existing garden."""
from collections import Counter, defaultdict, deque
from contextlib import ExitStack
from dataclasses import asdict, replace
import gzip
import json
from pathlib import Path
import time

import numpy as np

from .. import kernel
from ..actions import domain_digest, execute, StateCache
from ..check import replay, verify
from ..contracts import Action, ActionArguments, ACTION_V3, Budget
from ..errors import VerificationError, ResourceLimit
from ..serialization import digest_json, load_json
from . import controller as M, controller_data as D
from .checkpoint import atomic, sha, read_tensors
from .deadline import DeadlineSolver
from .graph_views import horizon_targets
from .performance import save
from .search_diagnostics import GraphArchive

VERSION = 'train-failure-coverage/1'


def require_train(row):
    if (row['split'] != 'train' or row.get('evaluation_only')
            or row['provenance'].get('external_expression_used') is not False):
        raise ValueError('owned TRAIN-only failure collection')


def read_observation(path):
    with gzip.open(path, 'rb') as stream:
        raw = stream.read((32 << 20) + 1)
    if len(raw) > 32 << 20:
        raise ValueError('observation size bound')
    return json.loads(raw)


def _pin(path, identity):
    # Experiment views include bounded context/catalogue metadata and can exceed
    # the small interchange-message limit. Keep strict JSON validation intact.
    if path.exists() and load_json(path,max_bytes=128<<20) != identity:
        raise ValueError('coverage sources/configuration changed; choose a new run')
    save(path, identity)


def _roots(dataset, maximum, constructor_version=None):
    # Whole historical origins, not the derived intermediate-panel rows.
    rows = [r for r in D.rows_from_view(dataset) if r['provenance'].get('source') == 'original_constructor'
            and not r['provenance'].get('student_segments')
            and (constructor_version is None or r['provenance'].get('constructor_version') == constructor_version)]
    buckets = defaultdict(list)
    for row in rows:
        require_train(row)
        leaves = kernel.ws.leaf_count(kernel.decode(row['expression_cbor']))
        buckets[(row['component'], 0 if leaves < 300 else 1 if leaves < 1000 else 2)].append(row)
    result = []
    queues = [deque(sorted(v, key=lambda r: digest_json([VERSION, r['id']]))) for _, v in sorted(buckets.items())]
    while len(result) < maximum and any(queues):
        for queue in queues:
            if queue and len(result) < maximum:
                result.append(queue.popleft())
    return result


def collect(dataset, model, directory, *, maximum=32, seconds=3500, blocks=2, budgets=(.1, 1.),constructor_version=None,reuse_admission=False):
    """Randomized repeated traced/untraced blocks, with replay outside timing."""
    if not 1 <= maximum <= 128 or not 0 < seconds <= 3600 or not 1 <= blocks <= 4:
        raise ValueError('coverage pilot bound')
    if not budgets or any(not np.isfinite(t) or not 0 < t <= 10 for t in budgets):
        raise ValueError('coverage timing budget')
    started = time.monotonic(); dataset, model, directory = map(Path, (dataset, model, directory))
    _, base = D.load(dataset); policy = M.ControllerPolicy(model)
    if policy.manifest['trained_catalogue'] != 'v3':
        raise ValueError('coverage pilot requires v3 checkpoint')
    if type(reuse_admission) is not bool:raise ValueError('checked admission reuse flag')
    roots = _roots(dataset, maximum, constructor_version)
    if not roots:raise ValueError('no eligible TRAIN roots for this capture')
    sources = (__file__, D.__file__, M.__file__, Path(__file__).with_name('deadline.py'),
               Path(__file__).parents[1]/'search/native.py',Path(__file__).parents[1]/'search/_admission.py')
    identity = {'schema': VERSION, 'dataset_id': base['id'], 'dataset_sha256': sha(dataset/'dataset.json'),
                'model_id': policy.manifest['id'], 'model_sha256': sha(model/'checkpoint.json'),
                'kernel': kernel.provenance(), 'roots': [r['id'] for r in roots], 'blocks': blocks,
                'budgets': list(budgets), 'profile': 'audit-lazy', 'reserve_every': 4,
                'constructor_version':constructor_version,'reuse_admission':reuse_admission,
                'trace': {'events': 4096, 'bytes': 1<<20, 'capture_states': True},
                'sources': {Path(p).name: sha(p) for p in sources}}
    _pin(directory/'identity.json', identity); save(directory/'roots.json', roots)
    for source in sources:
        path=directory/'sources'/(sha(source)+'.py');content=Path(source).read_bytes()
        if path.exists() and path.read_bytes()!=content:raise ValueError('capture source archive corrupted')
        atomic(path,content)
    records = []; rng = np.random.default_rng(0)
    with ExitStack() as stack:
        solvers = {}
        for method in ('b2', 'neural'):
            for traced in (False, True):
                options = {'trace_events': 4096, 'trace_bytes': 1<<20, 'capture_states': True} if traced else {}
                solvers[method, traced] = stack.enter_context(DeadlineSolver(model if method=='neural' else None,
                    profile='audit-lazy', max_children=512, reserve_every=4 if method=='neural' else 0,
                    reuse_admission=reuse_admission, **options))
        for block in range(blocks):
            for row in roots:
                expr = kernel.decode(row['expression_cbor'])
                for allowance in budgets:
                    arms = [(m, t) for m in ('b2', 'neural') for t in (False, True)]
                    for at in rng.permutation(len(arms)):
                        method, traced = arms[at]
                        key = digest_json([row['id'], block, allowance, method, traced]); path = directory/'observations'/(key+'.json.gz')
                        if path.exists():
                            document = read_observation(path); record = document['observation']
                        else:
                            if time.monotonic()-started+allowance+2 >= seconds:
                                save(directory/'progress.json', {'status':'checkpointed', 'observations':len(records)})
                                return {'status':'checkpointed', 'observations':len(records)}
                            budget = Budget(seconds=allowance, catalogue='v3', max_states=128, max_actions=512,
                                            max_depth=8, max_candidates=8, max_subsets=8, max_terms=20000)
                            result = solvers[method, traced].solve_resident(expr, budget=budget)
                            if replay(result['result']) != kernel.decode(result['result']['output_cbor']):
                                save(directory/'QUARANTINED.json', {'case':row['id'], 'reason':'selected path replay'})
                                raise VerificationError('coverage selected path replay')
                            stats = result['result']['stats']; trace = stats.get('decision_trace')
                            record = {'key':key, 'case':row['id'], 'component':row['component'], 'block':block,
                                'seconds':allowance, 'method':method, 'traced':traced,
                                'before':result['result']['complexity_before'], 'after':result['result']['complexity_after'],
                                'worker_completed':result['worker_completed'], 'elapsed':stats['elapsed_seconds'],
                                'overrun':stats['budget_overrun_seconds'], 'path_replayed':True,
                                'trace_events':len(trace['events']) if trace else 0,
                                'trace_omitted':trace['omitted_events'] if trace else None,
                                **{k:stats.get(k, 0) for k in ('actions_attempted','distinct_children','independent_check_calls',
                                    'independent_check_seconds','callback_check_calls','callback_check_seconds')}}
                            atomic(path, gzip.compress(json.dumps({'observation':record, 'envelope':result}, allow_nan=False).encode(), mtime=0))
                        records.append({**record, 'artifact':str(path.relative_to(directory)), 'sha256':sha(path)})
    pairs = []
    for row in records:
        if row['traced']: continue
        traced = next(r for r in records if r['case']==row['case'] and r['block']==row['block']
                      and r['seconds']==row['seconds'] and r['method']==row['method'] and r['traced'])
        pairs.append({'case':row['case'], 'method':row['method'], 'seconds':row['seconds'], 'block':row['block'],
                      'trace_elapsed_difference':traced['elapsed']-row['elapsed'],
                      'trace_attempt_difference':traced['actions_attempted']-row['actions_attempted'],
                      'trace_cost_difference':traced['after']-row['after']})
    report = {'schema':VERSION, 'status':'complete', 'identity':identity, 'observations':records, 'trace_pairs':pairs,
              'root_count':len(roots), 'components':len({r['component'] for r in roots}),
              'callback_check_seconds':sum(r['callback_check_seconds'] for r in records),
              'independent_check_seconds':sum(r['independent_check_seconds'] for r in records),
              'trace_overhead_is_in_allowance':True, 'timings_are_diagnostic':True,
              'missing_trace_is_not_a_noop':True, 'frozen_test_opened':False, 'production_promoted':False}
    save(directory/'report.json', report)
    return report


def visited_rows(row, envelope, *, maximum=16):
    """Reconstruct replayable non-incumbent detours from bounded native events."""
    require_train(row)
    if type(maximum) is not int or not 1<=maximum<=128:raise ValueError('visited-state bound')
    document = envelope['result']; log = document['stats'].get('decision_trace')
    if not log or log.get('state_encoding') != 'base64-cbor': return []
    budget = Budget(**document['budget']); source = kernel.decode(row['expression_cbor']); origin = kernel.digest(source)
    if document['source_digest'] != origin: raise VerificationError('trace origin differs')
    initial = kernel.conditions(source, budget); expressions = {origin:source}; attempts = {}; links = defaultdict(list)
    for e in log['events']:
        if 'state_cbor' in e:
            expr = kernel.decode(e['state_cbor'])
            if kernel.digest(expr) != e['source']: raise VerificationError('trace state digest differs')
            expressions[e['source']] = expr
        if e['kind']=='attempt' and e['source'] in expressions and 'target' in e:
            action = Action(e['source'], e['target'], e['operation'], ACTION_V3,
                ActionArguments(tuple(e['subset']), e['variable'], e['inner_op'], e['coeff_op']),
                domain_digest(expressions[e['source']], initial, budget))
            if action.id != e['action_id']: raise VerificationError('trace action identity differs')
            attempts[e['source'], e['action_id']] = action
        if e['kind']=='result' and e['outcome']=='checked_child':
            action = attempts.get((e['source'], e['action_id']))
            if action: links[e['source']].append((action, e['child']))
    paths = {origin:[]}; pending = deque([origin])
    while pending:
        at = pending.popleft()
        for action, child in links[at]:
            if child not in paths:
                paths[child] = [*paths[at], {'action':action.to_dict(), 'after':child}]; pending.append(child)
    rows = []; limits = replace(budget, seconds=10)
    candidates=sorted(set(expressions) & set(paths) - {origin},
        key=lambda ident:(kernel.ws.leaf_count(expressions[ident])<=kernel.ws.leaf_count(source),-len(paths[ident]),ident))
    for ident in candidates[:maximum]:
        state = source; memo = StateCache(limits); guards = {g['digest']:g for g in (*row.get('conditions', ()),*initial)}
        for step in paths[ident]:
            state = execute(state, Action.from_dict(step['action']), budget=limits, memo=memo, conditions=initial)
            if kernel.digest(state) != step['after']: raise VerificationError('visited detour replay differs')
            guards.update((g['digest'],g) for g in kernel.conditions(state, limits))
        if state != expressions[ident] or not verify(source, state, budget=limits).accepted:
            raise VerificationError('visited detour independent check differs')
        segment = {'source_digest':origin, 'conditions':initial, 'budget':asdict(budget), 'trace':paths[ident]}
        rows.append({**row, 'id':digest_json([VERSION, row['id'], ident, list(sorted(guards))]),
            'expression_cbor':kernel.encode(state), 'conditions':tuple(guards[k] for k in sorted(guards)),
            'provenance':{**row['provenance'], 'student_segments':[segment], 'student_root_id':row['id'],
                          'student_state_digest':ident, 'student_checkpoint':document.get('model_digest'),
                          'trace_scope':'bounded_observed_student_states', 'temporary_growth':any(
                              kernel.ws.leaf_count(expressions[s['after']])>kernel.ws.leaf_count(source)
                              for s in paths[ident] if s['after'] in expressions)}})
    return rows


def queues(dataset,capture,output,*,seconds=900,maximum=8):
    """Checked candidate supply, separate from timing-dependent CPU acquisition.

    Failure membership is a TRAIN timing observation. Detours require observed
    growth or at least two replayed actions. Neither queue claims new ancestry.
    Each root checkpoints independently before any teacher work is dispatched.
    """
    if not 0<seconds<=3600 or type(maximum) is not int or not 1<=maximum<=32:raise ValueError('queue extraction bound')
    dataset,capture,output=map(Path,(dataset,capture,output));started=time.monotonic()
    _,base=D.load(dataset);report=load_json(capture/'report.json');roots=load_json(capture/'roots.json')
    if (report.get('status')!='complete' or report['identity']['dataset_id']!=base['id']
            or report['identity']['kernel']!=kernel.provenance()):raise ValueError('capture dataset/kernel mismatch')
    current={r['id']:r for r in D.rows_from_view(dataset)}
    if any(r['id'] not in current or digest_json(r)!=digest_json(current[r['id']]) for r in roots):
        raise ValueError('capture roots differ from owned TRAIN dataset')
    for row in roots:require_train(row)
    from .. import actions
    sources=(__file__,D.__file__,actions.__file__,Path(__file__).parents[1]/'check.py')
    identity={'schema':VERSION+'/queues','dataset_sha256':sha(dataset/'dataset.json'),
              'capture_sha256':sha(capture/'report.json'),'roots_sha256':sha(capture/'roots.json'),
              'maximum_states_per_root':maximum,'kernel':kernel.provenance(),
              'sources':{Path(p).name:sha(p) for p in sources}}
    _pin(output/'identity.json',identity)
    for source in sources:atomic(output/'sources'/(sha(source)+'.py'),Path(source).read_bytes())
    observations=report['observations'];by={(r['case'],r['block'],r['seconds'],r['method'],r['traced']):r for r in observations}
    groups={k:{} for k in ('failure','uniform','detour')};diagnostics=[]
    def add(row,category):
        ident=digest_json([VERSION,'cpu-queue',category,row['id']])
        groups[category][ident]={**row,'id':ident,'provenance':{**row['provenance'],'teacher_allocation':category,
            'student_root_id':row['provenance'].get('student_root_id',row['id'])}}
    for root in roots:
        key=root['id'];saved=output/'roots'/(key+'.json')
        losses=[(r['after']-by[key,r['block'],r['seconds'],'b2',False]['after'])/max(1,r['before'])
                for r in observations if r['case']==key and r['method']=='neural' and not r['traced']]
        if not losses:raise ValueError('missing TRAIN comparator')
        is_failure=float(np.mean(losses))>0
        add(root,'uniform')
        if is_failure:add(root,'failure')
        if saved.exists():
            checkpoint=load_json(saved);record=checkpoint['record']
            if digest_json(record)!=checkpoint['sha256']:raise ValueError('queue root checkpoint corrupted')
        else:
            if time.monotonic()-started>=seconds:return {'status':'checkpointed','completed_roots':len(diagnostics)}
            candidates=[r for r in observations if r['case']==key and r['method']=='neural' and r['traced']]
            if not candidates:raise ValueError('missing student trace observation')
            selected=max(candidates,key=lambda r:(r['seconds'],r['worker_completed'],r['trace_events'],-(r['trace_omitted'] or 0),r['key']))
            path=(capture/selected['artifact']).resolve()
            if not path.is_relative_to(capture.resolve()) or sha(path)!=selected['sha256']:raise ValueError('student trace artifact differs')
            with kernel.ws.time_limit(min(30,max(.001,seconds-(time.monotonic()-started)))):
                states=visited_rows(root,read_observation(path)['envelope'],maximum=maximum)
            record={'root':key,'states':states,'artifact_sha256':selected['sha256'],
                    'failure':is_failure,'mean_normalized_loss':float(np.mean(losses))}
            save(saved,{'record':record,'sha256':digest_json(record)})
        if record['root']!=key or record['failure']!=is_failure:raise ValueError('queue root checkpoint differs')
        for row in record['states']:
            prefix=row['provenance']['student_segments'][-1]['trace']
            if is_failure:add(row,'failure')
            elif row['provenance']['temporary_growth'] or len(prefix)>=2:add(row,'detour')
        diagnostics.append({'root':key,'failure':is_failure,'visited_states':len(record['states']),
                            'growth_states':sum(r['provenance']['temporary_growth'] for r in record['states'])})
    result={'schema':identity['schema'],'status':'complete','dataset_id':base['id'],'identity':identity,
            'queues':{k:sorted(v.values(),key=lambda r:digest_json([VERSION,r['id']])) for k,v in groups.items()},
            'diagnostics':diagnostics,'independent_ancestry_added':0,'frozen_test_opened':False}
    save(output/'queues.json',result)
    summary={'status':'complete','roots':len(roots),'failure_roots':sum(r['failure'] for r in diagnostics),
             'queue_sizes':{k:len(v) for k,v in groups.items()},'growth_states':sum(r['growth_states'] for r in diagnostics),
             'new_independent_ancestry_claimed':False,'queues_sha256':sha(output/'queues.json')}
    save(output/'queue-report.json',summary);return summary


def prepare(dataset, capture, output, *, seconds=3500, workers=8, maximum=128):
    """Add guarded student decisions, retaining all original tensor references."""
    if not 1<=maximum<=128 or not 0<seconds<=3600 or not 1<=workers<=8: raise ValueError('failure teacher bound')
    capture, output, dataset = map(Path,(capture,output,dataset)); report=load_json(capture/'report.json')
    roots={r['id']:r for r in load_json(capture/'roots.json')}; records=report['observations']
    # Rank on TRAIN untraced comparisons only. Timing repeats do not create roots.
    losses=defaultdict(list)
    for r in records:
        if r['method']=='neural' and not r['traced']:
            b=next(b for b in records if b['case']==r['case'] and b['block']==r['block'] and b['seconds']==r['seconds'] and b['method']=='b2' and not b['traced'])
            losses[r['case']].append((r['after']-b['after'])/max(1,r['before']))
    selected={}; categories={}
    best_traces={}
    for r in records:
        if r['method']=='neural' and r['traced']:
            key=(r['seconds'],r['worker_completed'],r['trace_events'],-(r['trace_omitted'] or 0),r['key'])
            if r['case'] not in best_traces or key>best_traces[r['case']][0]:best_traces[r['case']]=(key,r)
    for _,r in best_traces.values():
        path=capture/r['artifact']
        if sha(path)!=r['sha256']:raise ValueError('trace observation changed')
        for row in visited_rows(roots[r['case']],read_observation(path)['envelope'],maximum=4):
            selected.setdefault(row['id'],row)
            categories[row['id']]='failure' if np.mean(losses[r['case']])>0 else 'under_covered'
    # Uniform roots remain a separate teacher allocation, with no new ancestry claim.
    for root in roots.values():
        row={**root,'id':digest_json([VERSION,'uniform',root['id']]),
             'provenance':{**root['provenance'],'student_root_id':root['id']}}
        selected[row['id']]=row;categories[row['id']]='uniform'
    groups={name:sorted((r for r in selected.values() if categories[r['id']]==name),key=lambda r:digest_json([VERSION,r['id']]))
            for name in ('failure','uniform','under_covered')}
    # Proposed work allocation; report actual CPU and shortages, never rename
    # root-count fractions as achieved CPU shares.
    rows=[]
    for name, share in (('failure',.5),('uniform',.25),('under_covered',.25)):
        rows += [{**r,'provenance':{**r['provenance'],'teacher_allocation':name}}
                 for r in groups[name][:max(1,int(maximum*share))]]
    identity={'schema':VERSION+'/teachers','capture_sha256':sha(capture/'report.json'),
              'dataset_sha256':sha(dataset/'dataset.json'),'source_sha256':sha(__file__),
              'rows':digest_json(rows),'maximum':maximum,'kernel':kernel.provenance()}
    _pin(output/'coverage-identity.json',identity);save(output/'teacher-rows.json',rows)
    atomic(output/'sources'/(sha(__file__)+'.py'),Path(__file__).read_bytes())
    result=D.augment(dataset,rows,output,seconds=seconds,workers=workers,
        budget=replace(D.DEFAULT,catalogue='v3',seconds=2,max_actions=64,max_depth=8,max_candidates=8,max_subsets=8,max_terms=20000),
        panel_size=12,maximum=128)
    if result.get('status')=='checkpointed':return result
    original={r['id'] for r in D._manifest(dataset/'dataset.json')['cases']};cpu=Counter();informative=Counter();labels=[]
    with GraphArchive(result['garden_directory']) as archive:
        for row in result['cases']:
            if row['id'] in original:continue
            category=row.get('provenance',{}).get('teacher_allocation','unresolved')
            cpu[category]+=row.get('teacher_cpu_seconds',0)
            if 'tensors' not in row:continue
            arrays=read_tensors(output/'cases'/(row['id']+'.safetensors'),row['tensors']['shapes']);known=arrays['mask']>0
            if known.sum()>=2 and np.ptp(arrays['ns2_benefit'][known])>.001:informative[category]+=1
            graph=archive.graph(row['family']);values=horizon_targets(row['root'],graph['edges'],graph['costs'])
            labels.append({'case':row['id'],'component':row['component'],'split':'train','root':row['root'],
                           'domain':list(archive.node(row['root'])[1]),'graph_complete':False,
                           'unexecuted_actions':'unknown','horizons':values})
    atomic(output/'horizon-labels.jsonl.gz',gzip.compress(('\n'.join(json.dumps(r) for r in labels)+'\n').encode(),mtime=0))
    receipt={'schema':VERSION+'/teachers','status':'complete','new_rows_requested':len(rows),
             'available_by_category':{k:len(v) for k,v in groups.items()},'informative_panels':dict(informative),
             'teacher_cpu_seconds':dict(cpu),'proposed_cpu_shares':{'failure':.5,'uniform':.25,'under_covered':.25},
             'actual_cpu_shares':{k:v/max(1e-9,sum(cpu.values())) for k,v in cpu.items()},
             'horizon_panels':len(labels),'horizon_labels_sha256':sha(output/'horizon-labels.jsonl.gz'),
             'horizons_are_auxiliary_not_independent_training_rows':True,'dataset_id':result['id'],
             'new_ancestry_claimed':False,'frozen_test_opened':False,'production_promoted':False}
    save(output/'coverage-report.json',receipt);return receipt


def _coverage_roots(extra, candidates):
    """Registered new mechanisms may replace panels inside an existing ancestry.

    This broader control is explicit; the original student-root experiment keeps
    its stricter same-root contract. Bind intermediate panels to a checked graph
    with a regenerable owned origin, rather than trusting a provenance flag.
    """
    from ..data import owned_extensions as X
    roots={}
    with GraphArchive(extra['garden_directory']) as archive:
        for row in candidates:
            require_train(row)
            graph=archive.graph(row['family']);p=graph['provenance']
            if (p.get('constructor_version')!=X.VERSION or graph['split']!='train'
                    or p.get('external_expression_used') is not False or p.get('student_segments')):
                raise ValueError('coverage replacement requires a registered original extension graph')
            regenerated=X.regenerate(p)
            if (row['component']!=regenerated['component'] or row['root'] not in graph['costs']
                    or kernel.decode(regenerated['expression_cbor'])!=archive.node(graph['root'])[0]):
                raise ValueError('coverage replacement origin or ancestry differs')
            roots[row['id']]={'id':p['seed_id'],'component':row['component'],'split':'train'}
    return roots


def matched_views(dataset, additional, output, *, scope='root',maximum=None):
    """Replace panels within the same root ancestry; preserve sampler positions.

    Both arms have the same number/order of ancestry owners and the exact same
    held roots. Tensors and graph blobs remain references to their source stores.
    """
    if scope not in ('root','ancestry') or maximum is not None and (type(maximum) is not int or not 1<=maximum<=512):
        raise ValueError('replacement scope/limit')
    dataset,additional,output=map(Path,(dataset,additional,output))
    _,base=D.load(dataset);_,extra=D.load(additional)
    if extra.get('base_dataset_id')!=base['id']:raise ValueError('failure view has a different base')
    old={r['id']:r for r in base['cases']};base_rows=[{**r,'artifact_directory':str(Path(r.get('artifact_directory',dataset)).resolve())} for r in base['cases']]
    replacement=list(base_rows);used=set();pairs=[]
    candidates=[r for r in extra['cases'] if r['id'] not in old and 'tensors' in r]
    candidates.sort(key=lambda r:(r['provenance'].get('source')=='checked_garden_intermediate',r['provenance'].get('teacher_allocation')!='failure',r['id']))
    coverage=_coverage_roots(extra,candidates) if scope=='ancestry' else {}
    for row in candidates:
        if maximum is not None and len(pairs)>=maximum:break
        require_train(row)
        root=coverage[row['id']] if scope=='ancestry' else old.get(row['provenance'].get('student_root_id'))
        if root is None or root['split']!='train' or row['component']!=root['component']:
            raise ValueError('failure panel root ancestry differs')
        path=Path(row.get('artifact_directory',additional))/'cases'/(row['id']+'.safetensors')
        arrays=read_tensors(path,row['tensors']['shapes']);known=arrays['mask']>0
        if known.sum()<2 or np.ptp(arrays['ns2_benefit'][known])<=.001:continue
        slots=[i for i,r in enumerate(base_rows) if i not in used and r['split']=='train' and 'tensors' in r
               and (r['component']==root['component'] if scope=='ancestry' else
                    r['id']==root['id'] or r.get('provenance',{}).get('source_family')==root['family'])]
        if not slots:continue
        at=min(slots,key=lambda i:((base_rows[i]['provenance'].get('source')!='checked_garden_intermediate') if scope=='ancestry'
                                  else base_rows[i]['id']==root['id'],base_rows[i]['id']))
        if base_rows[at]['component']!=row['component']:raise ValueError('replacement ancestry differs')
        used.add(at);replacement[at]={**row,'artifact_directory':str(Path(row.get('artifact_directory',additional)).resolve())}
        pairs.append({'position':at,'control_case':base_rows[at]['id'],'failure_case':row['id'],
                      'root_case':root['id'],'component':root['component']})
    if not pairs:raise ValueError('no informative paired failure panels')
    identity={'schema':VERSION+'/paired-views','source_sha256':sha(__file__),'base_dataset':base['id'],
              'additional_dataset':extra['id'],'replacement_scope':scope,'maximum_replacements':maximum,'pairs':pairs}
    _pin(output/'identity.json',identity)
    atomic(output/'sources'/(sha(__file__)+'.py'),Path(__file__).read_bytes())
    for name,rows in (('control',base_rows),('failure',replacement)):
        manifest={**base,'cases':rows,'identity':{**base['identity'],'paired_view':identity,'arm':name},
                  'promotion_ready':False,'validation_unchanged':True}
        manifest.pop('id',None);manifest['id']=digest_json(manifest)
        save(output/name/'dataset.json',manifest);D.load(output/name)
    report={**identity,'status':'complete','training_panels':sum(r['split']=='train' and 'tensors' in r for r in base_rows),
            'replaced_panels':len(pairs),'root_cases':len({p['root_case'] for p in pairs}),
            'components':len({p['component'] for p in pairs}),'sampler_owner_positions_identical':True,
            'tensors_copied':False,'new_ancestry_claimed':False,'frozen_test_opened':False}
    save(output/'report.json',report);return report


def fit_views(dataset, additional, output, *, seconds=3500,scope='root',maximum=None):
    from . import objective_round
    if not 0<seconds<=3600:raise ValueError('fit job bound')
    started=time.monotonic();output=Path(output)
    views=matched_views(dataset,additional,output/'views',scope=scope,maximum=maximum);reports={}
    config={'training':{'epochs':4,'batch_size':16,'width':0,'conditional':True,'seeds':[0,1,2],
                       'mode':'near_best','semantic_weight':0,'sampler':'ancestry_uniform',
                       'export':'final_matched_updates','common_inference_log_seconds':-30},
            'variants':{'fit':{'objective':'ns2','components':'full'}}}
    for name in ('control','failure'):
        remaining=seconds-(time.monotonic()-started)
        if remaining<2:return {'status':'checkpointed','completed':list(reports)}
        reports[name]=objective_round.train(output/'views'/name,output/name,config,seconds=remaining)
        if reports[name]['status']!='complete':return {'status':'checkpointed','completed':list(reports)}
    result={'schema':VERSION+'/matched-fits','status':'complete','views':views,'arms':reports,
            'same_updates_and_sampler_positions':True,'runtime_score_changed':False,'production_promoted':False}
    save(output/'report.json',result);return result
