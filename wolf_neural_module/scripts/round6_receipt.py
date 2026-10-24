"""Collect matched-training, protected-search and native qualification evidence."""
from collections import defaultdict
from datetime import datetime, timezone
import json
from pathlib import Path

from wolfsymb_neural import kernel
from wolfsymb_neural.learning import controller as M
from wolfsymb_neural.learning.checkpoint import sha
from wolfsymb_neural.learning.performance import save
from wolfsymb_neural.serialization import digest_json, load_json
from owned_curriculum_receipt import comparison, paired
from round6_campaign import preflight, MODULE, LOCAL, DIRECTORY


def reference(path):
    return {'path': str(path.relative_to(MODULE)), 'sha256': sha(path)}


def round10():
    """Freeze a cost-only control: no policy fit or native runtime changes."""
    import re
    import gzip
    import numpy as np
    from wolfsymb_neural.learning import controller_data as D
    destination=MODULE/'reports/round10_costs.json'
    if destination.exists():raise FileExistsError('round-ten receipt already frozen')
    config=load_json(MODULE/'configs/performance_round10.json')
    directory=LOCAL/'round10-cost-controls-v1';timed=LOCAL/'round10-cost-comparison-v1'
    fit=load_json(directory/'report.json');comparison=load_json(timed/'report.json')
    estimate=load_json(directory/'train-estimate.json')
    if fit['status']!='complete' or comparison['status']!='complete':raise ValueError('cost experiment incomplete')
    if kernel.provenance()!=config['runtime']['kernel']:raise ValueError('cost runtime differs')
    if sha(directory/'train-estimate.json')!=fit['estimate_sha256']:raise ValueError('TRAIN estimator changed')
    for field in ('report','estimate'):
        ref=config['calibration'][field]
        if sha(MODULE/ref['path'])!=ref['sha256']:raise ValueError('calibration configuration artifact differs')
    _,a=D.load(directory/'views/control');_,b=D.load(directory/'views/failure')
    if a!=b:raise ValueError('cost arms use different data')
    archives=[]
    for key in fit['identity']['sources'].values():
        path=directory/'sources'/(key+'.py')
        if sha(path)!=key:raise ValueError('cost source archive changed')
        archives.append(reference(path))
    for item in load_json(LOCAL/'round10-qualification-v1/timed-sources.json'):
        if sha(MODULE/item['path'])!=item['sha256']:raise ValueError('timed runtime source archive changed')
        archives.append(item)
    models=[]
    parents=LOCAL/'round7-data-controls-v1/failure/models/fit'
    for name in ('control','global_cost','failure'):
        for seed in (0,1,2):
            path=directory/name/'models/fit'/f'seed-{seed}'/'best'
            p,m=M.load(path);old,base=M.load(parents/f'seed-{seed}'/'best')
            if m['training']['parent_checkpoint_id']!=base['id']:raise ValueError('cost control parent differs')
            for key in old:
                if key=='input.w':np.testing.assert_array_equal(p[key][:,[0,2]],old[key][:,[0,2]])
                elif key=='input.b':np.testing.assert_array_equal(p[key][[0,2]],old[key][[0,2]])
                else:np.testing.assert_array_equal(p[key],old[key])
            if name=='control' and m['weights']['sha256']!=base['weights']['sha256']:raise ValueError('floor control weights changed')
            if sha(path/'checkpoint.json')!=comparison['identity']['models'][name][seed]:raise ValueError('timed checkpoint differs')
            models.append({'arm':name,'seed':seed,'checkpoint':reference(path/'checkpoint.json'),
                           'policy_stop_semantic_parameters_equal':True})
    failure_stages=defaultdict(int);identity_placeholders=0
    for observation in comparison['observations']:
        if not observation['path_replayed'] or sha(timed/observation['artifact'])!=observation['sha256']:
            raise ValueError('cost selected path artifact changed')
        identity_placeholders+=observation['controller_fallback']=='no_model_requested'
        with gzip.open(timed/observation['artifact'],'rt') as stream:document=json.load(stream)['envelope']['result']
        for failure in document['stats']['failures']:failure_stages[failure['stage']]+=1
    if comparison['paths_replayed']!=2400 or comparison['timing_blocks']!=1:raise ValueError('cost cohort/blocks differ')
    if comparison['identity']!=config['evaluation']['identity']:raise ValueError('timed configuration differs')
    tests={}
    for mode in ('on','off'):
        path=LOCAL/f'round10-tests-{mode}-v1.log';log=path.read_text();match=re.search(r'(\d+) passed(?:, (\d+) skipped)? in ',log)
        if not match or 'FAILED ' in log:raise ValueError('cost module qualification incomplete/failed')
        tests[mode]={'passed':int(match[1]),'skipped':int(match[2] or 0),'log':reference(path)}
    summaries={name:{t:{k:v for k,v in value.items() if k!='pairs'} for t,value in values.items()}
               for name,values in comparison['comparisons'].items()}
    artifacts=[MODULE/'configs/performance_round10.json',directory/'identity.json',directory/'train-estimate.json',
               directory/'report.json',directory/'views/control/dataset.json',directory/'views/failure/dataset.json',
               timed/'identity.json',timed/'report.json']
    result={'schema':'neural-round10-costs/1','created_utc':datetime.now(timezone.utc).isoformat(),
            'configuration':reference(artifacts[0]),'kernel':kernel.provenance(),'artifacts':[reference(p) for p in artifacts],
            'source_archives':archives,'models':models,'arm_aliases':config['evaluation']['arm_aliases'],
            'calibration':{'train_rows':fit['train_rows'],'validation_rows':fit['validation_rows'],
                'target':fit['target'],'train_censored_observations':sum(r['censored'] for r in estimate['operations'].values()),
                'global_median':estimate['global'],'operation_estimates':estimate['operations'],
                'held':fit['validation_calibration'],'numpy_native_parity':fit['numpy_native_parity']},
            'comparisons':summaries,'paths_replayed':comparison['paths_replayed'],
            'reported_failure_stages':dict(failure_stages),'legacy_no_worker_identity_placeholders':identity_placeholders,
            'maximum_observed_overrun_seconds':max(r['overrun'] for r in comparison['observations']),
            'reused_development_components':comparison['independent_held_components'],'module_tests':tests,
            'new_policy_fits':0,'native_cpp_changed':False,'native_builds_sanitizers_wheels_rerun':False,
            'production_promoted':False,'neural_advantage_established':False,'frozen_expression_shards_opened':False,
            'decisions':{'reference':'keep selected floor-cost reference until a separately reviewed promotion decision',
                'cost':'calibration and equal-time outcomes are separate gates; retain all predeclared comparisons',
                'objective':'do not reinterpret the combined NS-2 benefit as a terminal ratio; consistent queue work requires separate same-witness terminal/step targets'},
            'limitations':['seven repeatedly used development groups, three policy seeds and one timing block; not independent confirmation',
                'fresh native session timings do not establish cold shared-kernel caches or end-to-end admission costs',
                'no held censored observations in this cohort; held tail calibration remains unmeasured',
                'operation/size/ancestry slices reported; coefficient-bit/cache-state and conditional learned-cost comparisons remain open',
                'the cost statistic is fit once; repeated policy seeds do not make it three independent cost fits',
                'legacy queue normalization and proposal-time stale cost priorities remain unchanged',
                'three legacy no-worker identity snapshots say no_model_requested; these are not observed controller failures; future metadata distinguishes them',
                'previously qualified fixed-parent runtime; moving-parent and new-wheel gates remain open'],
            'implementation_commits':['73aa8e4'],'source_sha256':sha(__file__)}
    save(destination,result)
    with (MODULE/'reports/history.jsonl').open('a') as stream:
        stream.write(json.dumps({'date':'2026-10-24','report':destination.name,'sha256':sha(destination),
            'implementation_commits':result['implementation_commits'],
            'decision':'Frozen-policy selected-action cost control completed; calibration and timed comparisons retained separately. No production promotion.'},separators=(',',':'))+'\n')
    print(json.dumps({'report':reference(destination),'comparisons':summaries},indent=2))


def round9():
    """Freeze acquisition evidence; this round makes no new learning comparison."""
    import re
    from wolfsymb_neural.learning import controller_data as D
    from wolfsymb_neural.learning.data_yield import _database_keys
    from wolfsymb_neural.learning.search_diagnostics import GraphArchive
    destination=MODULE/'reports/round9_acquisition.json'
    if destination.exists():raise FileExistsError('round-nine receipt already frozen')
    config=load_json(MODULE/'configs/performance_round9.json')
    if kernel.provenance()['binary_sha256']!=config['runtime']['binary_sha256']:raise ValueError('round-nine binary differs')
    queue_dir=LOCAL/'round9-detour-queues-v1';directory=LOCAL/'round9-cpu-teachers-v1'
    queues=load_json(queue_dir/'queues.json');supply=load_json(queue_dir/'queue-report.json')
    acquired=load_json(directory/'allocation-report.json');checked=load_json(LOCAL/'round9-audit-v1.json')
    if any(r['status']!='complete' for r in (queues,acquired,checked)):raise ValueError('incomplete acquisition')
    _,manifest=D.load(directory);_,base=D.load(LOCAL/'round8-owned-teachers-v1')
    if queues['dataset_id']!=base['id'] or acquired['identity']['base_dataset']!=base['id']:raise ValueError('acquisition base differs')
    if acquired['identity']['queues_sha256']!=sha(queue_dir/'queues.json'):raise ValueError('queues checksum differs')
    if len({r['id'] for r in manifest['cases']})!=len(manifest['cases']):raise ValueError('duplicate panel identities')
    held=lambda m:[r for r in m['cases'] if r['split']=='validation']
    normalize=lambda r,p:{**r,'artifact_directory':str(Path(r.get('artifact_directory',p)).resolve())}
    if [normalize(r,directory) for r in held(manifest)]!=[normalize(r,LOCAL/'round8-owned-teachers-v1') for r in held(base)]:
        raise ValueError('held development inputs changed')
    with GraphArchive(manifest['garden_directory']) as archive:
        expected=checked['identity']['scoped_database_keys']
        if _database_keys(archive,sorted(expected))!=expected:raise ValueError('audited acquisition graph changed')
    if any(sha(p)!=key for p,key in checked['identity']['artifacts'].items()):raise ValueError('audited acquisition blob changed')
    archives=[]
    for output,identity in ((queue_dir,queues['identity']),(directory,acquired['identity'])):
        for key in identity['sources'].values():
            path=output/'sources'/(key+'.py')
            if sha(path)!=key:raise ValueError('acquisition source archive changed')
            archives.append(reference(path))
    metric=load_json(LOCAL/'round9-qualification-v1/metric-source.json')
    if not metric['panel_metrics_ast_equal_to_current'] or sha(MODULE/metric['archived_helper'])!=metric['sha256']:
        raise ValueError('historical metric helper archive differs')
    archives.append(reference(MODULE/metric['archived_helper']))
    jobs={r['id']:r for rows in queues['queues'].values() for r in rows}
    capture=LOCAL/'round8-trace-pilot-v1'
    roots={r['id']:r for r in load_json(capture/'roots.json')}
    old=set(manifest['base_case_ids']);cases=[r for r in manifest['cases'] if r['id'] not in old]
    origins=set();states=set();growth=0;better=0;known=0;prefix=0;duplicates=0;unresolved=0
    for row in cases:
        job=jobs[row['id']];origin=roots[row['provenance']['student_root_id']]
        origins.add(origin['id']);states.add(digest_json([job['expression_cbor'],job['conditions']]))
        segments=row['provenance'].get('student_segments') or [{'trace':[]}]
        prefix=max(prefix,sum(len(s['trace']) for s in segments))
        if 'tensors' not in row:
            duplicates+=bool(row.get('duplicate'));unresolved+='unresolved' in row;continue
        growth+=bool(row['provenance'].get('temporary_growth'))
        observed=[o['best_leaves'] for o in row['observations'] if o['status']=='checked']
        if observed:
            known+=1;better+=min(observed)<kernel.ws.leaf_count(kernel.decode(origin['expression_cbor']))
    for entry in acquired['history']:
        if sha(entry['case'])!=entry['sha256']:raise ValueError('measured teacher case changed')
        case=load_json(entry['case'])
        if case['teacher_cpu_seconds']!=entry['cpu_seconds']:raise ValueError('CPU charge differs')
    tests={}
    for mode in ('on','off'):
        path=LOCAL/f'round9-tests-{mode}-final-v1.log';log=path.read_text()
        match=re.search(r'(\d+) passed(?:, (\d+) skipped)? in ',log)
        if not match or 'FAILED ' in log:raise ValueError('module qualification failed/incomplete')
        tests[mode]={'passed':int(match[1]),'skipped':int(match[2] or 0),'log':reference(path)}
    artifacts=[MODULE/'configs/performance_round9.json',queue_dir/'identity.json',queue_dir/'queues.json',
               queue_dir/'queue-report.json',directory/'identity.json',directory/'allocation-report.json',
               directory/'dataset.json',LOCAL/'round9-audit-v1.json',LOCAL/'round9-qualification-v1/metric-source.json']
    result={'schema':'neural-round9-acquisition/1','created_utc':datetime.now(timezone.utc).isoformat(),
            'configuration':reference(artifacts[0]),'kernel':kernel.provenance(),'artifacts':[reference(p) for p in artifacts],
            'source_archives':archives,'supply':supply,
            'allocation':{k:v for k,v in acquired.items() if k not in ('history','identity')},
            'diversity':{'unique_origin_roots':len(origins),'unique_structural_domain_states':len(states),
                'admitted_growth_panels':growth,'maximum_student_prefix_actions':prefix,
                'admitted_panels_with_known_endpoints':known,'endpoints_smaller_than_original_student_input':better,
                'duplicate_jobs':duplicates,'unresolved_jobs':unresolved,'new_independent_ancestry':0},
            'audit':{'regenerated_touched_families':checked['regenerated_families'],'replayed_edges':checked['replayed_edges'],
                     'scope':'touched families including their historical edges; not a new-edge count or full garden audit'},
            'module_tests':tests,'native_cpp_changed':False,'native_builds_or_sanitizers_rerun':False,
            'new_model_fits':0,'new_timed_learning_comparisons':0,'reference':'round-seven enriched research checkpoint',
            'production_promoted':False,'neural_advantage_established':False,'frozen_expression_shards_opened':False,
            'decisions':{'acquisition':'opt-in measured CPU feedback works; the small pilot misses the exact target shares and remains a soft-threshold observation',
                'data':'retain checked failure/growth panels and their ancestry; use an independently specified mixture control before any model replacement',
                'next':'separate high-yield continuation data from expensive censored states, then isolate consistent search scoring and calibrated cost'},
            'limitations':['CPU threshold excludes setup/admission and can overshoot by a dispatched wave',
                'CPU selection and failure membership are timing-dependent observations, not mathematical bad-action labels',
                'the third queue contains other visited detours, not newly independent under-covered mechanisms',
                'correlated states in existing TRAIN ancestry; no new held-group confirmation or model-benefit result',
                'the pilot predates the additional cached-root hash and transitive source-pin hardening; its exact archived sources remain retained',
                'uses the qualified round-seven fixed-parent runtime; current-parent and fresh-wheel gates remain open'],
            'implementation_commits':['1ac17ed','d6a48bb'],'source_sha256':sha(__file__)}
    save(destination,result)
    with (MODULE/'reports/history.jsonl').open('a') as stream:
        stream.write(json.dumps({'date':'2026-10-24','report':destination.name,'sha256':sha(destination),
            'implementation_commits':result['implementation_commits'],
            'decision':'Checked detour supply and CPU-feedback pilot: 20 jobs, 17 admitted / 16 informative; retain the round-seven reference. No new learning comparison.'},separators=(',',':'))+'\n')
    print(json.dumps({'report':reference(destination),'allocation':result['allocation'],'diversity':result['diversity']},indent=2))


def round8():
    """Freeze the source-yield/data-only experiment without implying a C++ rebuild."""
    import re
    import numpy as np
    from wolfsymb_neural.learning import controller_data as D
    from wolfsymb_neural.learning.checkpoint import read_tensors
    from wolfsymb_neural.learning.data_yield import panel_metrics
    from wolfsymb_neural.learning.data_yield import _database_keys
    from wolfsymb_neural.learning.search_diagnostics import GraphArchive
    destination=MODULE/'reports/round8_performance.json'
    if destination.exists():raise FileExistsError('round-eight receipt already frozen')
    config=load_json(MODULE/'configs/performance_round8.json')
    if kernel.provenance()['binary_sha256']!=config['runtime']['binary_sha256']:raise ValueError('round-eight binary differs')
    staging=LOCAL/'round8-owned-staging-v1';teacher=LOCAL/'round8-owned-teachers-v1'
    graph=LOCAL/'round8-owned-graph-v1';capture=LOCAL/'round8-trace-pilot-v1'
    fits=LOCAL/'round8-data-controls-v1';timed=LOCAL/'round8-data-comparison-v1'
    screened=load_json(staging/'report.json');yielded=load_json(LOCAL/'round8-yield-v1.json')
    audited=load_json(LOCAL/'round8-audit-v1.json');traced=load_json(capture/'report.json')
    trained=load_json(fits/'report.json');compared=load_json(timed/'report.json')
    if any(r['status']!='complete' for r in (screened,audited,traced,trained,compared)):raise ValueError('incomplete experiment')
    _,base=D.load(LOCAL/'round7-data-controls-v1/views/failure');_,expanded=D.load(graph)
    with GraphArchive(expanded['garden_directory']) as archive:
        expected=audited['identity']['scoped_database_keys']
        if _database_keys(archive,sorted(expected))!=expected:raise ValueError('audited graphs changed')
    if any(sha(path)!=key for path,key in audited['identity']['artifacts'].items()):raise ValueError('audited blobs changed')
    if len({r['id'] for r in expanded['cases']})!=len(expanded['cases']):raise ValueError('duplicated training rows')
    held=lambda m:[r for r in m['cases'] if r['split']=='validation']
    # Reference paths can become absolute in derived views; compare every held
    # row after resolving its existing tensor location, not just root IDs.
    def held_key(row,directory):
        return {**row,'artifact_directory':str(Path(row.get('artifact_directory',directory)).resolve())}
    if [held_key(r,graph) for r in held(expanded)]!=[held_key(r,LOCAL/'round7-data-controls-v1/views/failure') for r in held(base)]:
        raise ValueError('held development rows changed')
    source_archives=[]
    def archive(path,key):
        if sha(path)!=key:raise ValueError('source archive corrupted')
        source_archives.append(reference(path))
    identity=load_json(staging/'identity.json')
    for name,key in identity['sources'].items():archive(staging/'sources'/name,key)
    for key in traced['identity']['sources'].values():archive(capture/'sources'/(key+'.py'),key)
    for directory in (teacher,graph):
        key=load_json(directory/'identity.json')['source_sha256'];archive(directory/'sources'/(key+'.py'),key)
    key=load_json(fits/'views/identity.json')['source_sha256'];archive(fits/'views/sources'/(key+'.py'),key)
    for directory,report in ((capture,traced),(timed,compared)):
        for observation in report['observations']:
            if sha(directory/observation['artifact'])!=observation['sha256'] or not observation['path_replayed']:
                raise ValueError('replayed observation changed')
    parity=[];rngs=defaultdict(set);control_equal=True
    for name,arm in trained['arms'].items():
        for run in arm['runs']:
            if run['steps']!=288 or not run['numpy_mlx_parity']:raise ValueError('training step/parity gate')
            for key in ('training_report','export'):
                if sha(fits/name/run[key]['path'])!=run[key]['sha256']:raise ValueError('fit artifact changed')
            p,m=M.load(fits/name/'models/fit'/f'seed-{run["seed"]}'/'best')
            _,final=M.load(fits/name/'fits/fit'/f'seed-{run["seed"]}')
            rngs[run['seed']].add(digest_json(final['training']['rng']))
            x=np.random.default_rng(0).normal(size=(64,m['dimension'])).astype(np.float32)
            args=[m['width'],p['input.w'].ravel().tolist(),p['input.b'].tolist(),p.get('output.w',np.array([])).ravel().tolist(),p.get('output.b',np.array([])).tolist()]
            native=np.asarray(kernel.ws._core.neural.controller_predict_typed(*args,m['dimension'],
                *[p.get('policy.'+n,np.array([])).ravel().tolist() for n in ('op','inner','coeff')],x.tolist()),np.float32)
            expected=M.forward(p,x);np.testing.assert_allclose(native,expected,atol=1e-5,rtol=1e-4)
            rankings=lambda values:np.argsort(-np.rint(values[:,0]/m['quantization']),kind='stable')
            np.testing.assert_array_equal(rankings(native),rankings(expected))
            parity.append({'arm':name,'seed':run['seed'],'max_abs':float(np.max(np.abs(native-expected))),
                           'quantized_probe_rankings_equal':True})
            if name=='control':
                _,old=M.load(LOCAL/'round7-data-controls-v1/failure/models/fit'/f'seed-{run["seed"]}'/'best')
                control_equal &= old['weights']['sha256']==m['weights']['sha256']
    if not control_equal or any(len(s)!=1 for s in rngs.values()):raise ValueError('matched control/sampler gate')
    new=[r for r in expanded['cases'] if r['id'] not in {b['id'] for b in base['cases']} and 'tensors' in r]
    informative=sum(panel_metrics(read_tensors(Path(r.get('artifact_directory',graph))/'cases'/(r['id']+'.safetensors'),r['tensors']['shapes']))['informative_panels'] for r in new)
    tests={}
    for mode,file in [('on','round8-tests-on-final-v1.log'),('off','round8-tests-off-v1.log')]:
        path=LOCAL/file;log=path.read_text();match=re.search(r'(\d+) passed(?:, (\d+) skipped)? in ',log)
        if not match or 'FAILED ' in log:raise ValueError('module test log incomplete/failed')
        tests[mode]={'passed':int(match[1]),'skipped':int(match[2] or 0),'log':reference(path)}
    summaries={name:{t:{k:v for k,v in values.items() if k!='pairs'} for t,values in arms.items()}
               for name,arms in compared['comparisons'].items()}
    artifacts=[MODULE/'configs/performance_round8.json',staging/'report.json',staging/'identity.json',
        teacher/'dataset.json',teacher/'inputs.json',graph/'dataset.json',LOCAL/'round8-yield-v1.json',
        LOCAL/'round8-audit-v1.json',capture/'report.json',fits/'report.json',fits/'views/report.json',timed/'report.json']
    result={'schema':'neural-round8/1','configuration':reference(artifacts[0]),'kernel':kernel.provenance(),
        'created_utc':datetime.now(timezone.utc).isoformat(),'artifacts':[reference(p) for p in artifacts],
        'source_archives':source_archives,'screening':{k:screened[k] for k in ('completed','selection','by_split')},
        'teacher_yield':{'total':yielded['total'],'by_recipe':yielded['by_recipe']},
        'graphs':{'regenerated_families':audited['regenerated_families'],'replayed_edges':audited['replayed_edges'],
                  'derived_panels':expanded['derived_train_decisions'],'all_new_informative_panels':informative,
                  'available_train_panels':sum(r['split']=='train' and 'tensors' in r for r in expanded['cases']),
                  'validation_unchanged':True,'independent_ancestry_added':0},
        'capture':{'requests':len(traced['observations']),'roots':traced['root_count'],'components':traced['components'],
                   'repeated_callback_check_seconds':traced['callback_check_seconds'],
                   'truncated_requests':sum((r['trace_omitted'] or 0)>0 for r in traced['observations']),
                   'reuse_admission':traced['identity']['reuse_admission']},
        'training':{'seeds':[0,1,2],'steps_per_fit':288,'panels_per_arm':trained['views']['training_panels'],
                    'replaced_panels':trained['views']['replaced_panels'],'root_cases':trained['views']['root_cases'],
                    'components':trained['views']['components'],'same_sampler_rng':True,'control_weights_equal_round7':True,
                    'replacement_scope':'registered mechanisms within same ancestry; original student same-root mode retained',
                    'objective_regret_by_seed':{name:[r['final_validation']['objective_mean_best_known_regret'] for r in arm['runs']] for name,arm in trained['arms'].items()}},
        'model_parity':parity,'comparisons':summaries,'paths_replayed':compared['paths_replayed'],
        'timing_blocks':compared['timing_blocks'],'reused_development_components':compared['independent_held_components'],
        'maximum_observed_overrun_seconds':max(r['overrun'] for r in compared['observations']),
        'module_tests':tests,'native_cpp_changed':False,'native_builds_or_sanitizers_rerun':False,
        'qualification_scope':'Python/data changes on the previously qualified fixed-parent round-seven package; no moving-parent or fresh-wheel qualification',
        'production_promoted':False,'neural_advantage_established':False,'frozen_expression_shards_opened':False,
        'decisions':{'reference':'keep round-seven research reference; this is a source-mixture development control',
                     'data':'favor measured informative-label yield while retaining mechanism coverage; review expensive censored recipes before scaling',
                     'next':'build adequate checked detour queues and schedule actual consumed teacher CPU; isolate the queue/cost experiment'},
        'limitations':['four existing TRAIN ancestry components; no new independent family claim',
            'most new roots are below 300 leaves; only four of 120 selected staging inputs exceed 1000 leaves',
            'new root best paths reach three actions and show no temporary growth',
            'CPU-hour yield excludes staging, graph mining and auditing; row quotas are not a CPU-share scheduler',
            'one timing block, three fitted seeds and seven reused development groups; not independent confirmation',
            'bounded student event streams truncate; their absence never labels an action bad',
            'no larger model, coherent queue/cost change, learned parent promotion, moving-parent gate or new wheels'],
        'implementation_commits':['a08e88f','9c5ee56','fdf796d'],'source_sha256':sha(__file__)}
    save(destination,result)
    with (MODULE/'reports/history.jsonl').open('a') as stream:
        stream.write(json.dumps({'date':'2026-10-24','report':destination.name,'sha256':sha(destination),
            'implementation_commits':result['implementation_commits'],
            'decision':'Bounded original TRAIN source-yield and matched data control completed; retain research reference pending independent confirmation.'},separators=(',',':'))+'\n')
    print(json.dumps({'report':reference(destination),'comparisons':summaries},indent=2))


def round7():
    """Keep the next round's active evidence in this existing receipt writer."""
    config=load_json(MODULE/'configs/performance_round7.json')
    if kernel.provenance()['binary_sha256']!=config['runtime']['binary_sha256']:
        raise ValueError('round-seven native package differs')
    capture_dir=LOCAL/'round7-trace-pilot-v1';teacher_dir=LOCAL/'round7-failure-data-v1'
    fit_dir=LOCAL/'round7-data-controls-v1';comparison_dir=LOCAL/'round7-data-comparison-v1'
    qualification_dir=LOCAL/'round7-qualification-v1'
    capture=load_json(capture_dir/'report.json');teachers=load_json(teacher_dir/'coverage-report.json')
    fits=load_json(fit_dir/'report.json');comparison=load_json(comparison_dir/'report.json')
    qualification=load_json(qualification_dir/'report.json');garden=load_json(qualification_dir/'garden-audit.json')
    parity=load_json(qualification_dir/'model-parity.json');matched=load_json(qualification_dir/'matched-fit-parity.json')
    archives=load_json(qualification_dir/'source-archives.json')
    if any(r.get('status')!='complete' for r in (capture,teachers,fits,comparison)):
        raise ValueError('incomplete pilot artifacts')
    if not all(r['passed'] for r in (qualification,garden,parity,matched,archives)):
        raise ValueError('qualification/replay/parity gate failed')
    for source in archives['archives']:
        if sha(MODULE/source['path'])!=source['sha256']:raise ValueError('archived source differs')
    for directory,report in ((capture_dir,capture),(comparison_dir,comparison)):
        for observation in report['observations']:
            if sha(directory/observation['artifact'])!=observation['sha256'] or not observation['path_replayed']:
                raise ValueError('replayed observation changed')
    for name,arm in fits['arms'].items():
        for run in arm['runs']:
            if run['steps']!=288 or not run['numpy_mlx_parity']:raise ValueError('fit update/parity gate')
            for key in ('training_report','export'):
                if sha(fit_dir/name/run[key]['path'])!=run[key]['sha256']:raise ValueError('fit artifact changed')
            M.load(fit_dir/name/'models/fit'/f'seed-{run["seed"]}'/'best')
    for check in qualification['checks'].values():
        if check['returncode'] or sha(qualification_dir/check['log'])!=check['sha256']:
            raise ValueError('qualification log differs')
    sources=[MODULE/'configs/performance_round7.json',capture_dir/'report.json',capture_dir/'identity.json',
             teacher_dir/'coverage-report.json',teacher_dir/'coverage-identity.json',teacher_dir/'dataset.json',
             teacher_dir/'horizon-labels.jsonl.gz',fit_dir/'report.json',fit_dir/'views/report.json',
             comparison_dir/'report.json',qualification_dir/'report.json',qualification_dir/'garden-audit.json',
             qualification_dir/'model-parity.json',qualification_dir/'matched-fit-parity.json',qualification_dir/'source-archives.json']
    summaries={name:{t:{k:v for k,v in values.items() if k!='pairs'} for t,values in arms.items()}
               for name,arms in comparison['comparisons'].items()}
    result={'schema':'neural-round7/1','created_utc':datetime.now(timezone.utc).isoformat(),
            'configuration':reference(MODULE/'configs/performance_round7.json'),'kernel':kernel.provenance(),
            'native_version':kernel.ws._core.neural.version(),'artifacts':[reference(p) for p in sources],
            'measurement':{'metrics':'controller-metrics/3','legacy_fields':'historical terminal diagnostics; new objective-prefixed fields drive new selection',
                'capture_requests':len(capture['observations']),'train_roots':capture['root_count'],
                'train_components':capture['components'],'trace_storage_compressed_bytes':sum((capture_dir/r['artifact']).stat().st_size for r in capture['observations']),
                'callback_repeated_check_seconds':capture['callback_check_seconds'],
                'total_observed_elapsed_seconds':sum(r['elapsed'] for r in capture['observations']),
                'truncated_trace_requests':sum((r['trace_omitted'] or 0)>0 for r in capture['observations']),
                'checked_handoff':'bound process-local record; opt-in; one successful independent endpoint admission; default unchanged'},
            'teachers':teachers,'fits':{'replaced_panels':fits['views']['replaced_panels'],
                'root_cases':fits['views']['root_cases'],'components':fits['views']['components'],
                'training_panels_per_arm':fits['views']['training_panels'],'seeds':[0,1,2],'updates_per_fit':288,
                'same_sampler_rng_and_control_weights_equal_round6':matched['passed'],
                'objective_regret_by_seed':{name:[r['final_validation']['objective_mean_best_known_regret'] for r in arm['runs']] for name,arm in fits['arms'].items()}},
            'comparisons':summaries,'paths_replayed':comparison['paths_replayed'],
            'timing_blocks':comparison['timing_blocks'],'independent_held_components':comparison['independent_held_components'],
            'maximum_observed_supervisor_overrun_seconds':max(r['overrun'] for r in comparison['observations']),
            'qualification':qualification,'garden':garden,'model_parity':parity,
            'production_promoted':False,'neural_advantage_established':False,'frozen_expression_shards_opened':False,
            'decisions':{'data':'positive short-budget development effect; expand original TRAIN mechanisms and student coverage in a measured next tranche; one-second result remains inconclusive',
                'selection':'offline objective regret worsened in every seed while timed short-budget quality improved; require end-to-end selection evidence',
                'scale':'pilot only: 36 informative panels, 34 matched replacements, no new independent ancestry; 1k/5k/10k scale gates remain open',
                'architecture':'retain the conditional small controller and current runtime score; representation and P3 scheduler changes remain separate experiments',
                'admission':'retain bound evidence reuse as an explicit research option; all timed arms use the same admission setting'},
            'limitations':['seven reused development groups; three training seeds and timing repeats are not new independent inputs',
                'capture has bounded, often truncated event traces; no complete causal attribution',
                'pilot uses row quotas and reports actual teacher CPU shares; the proposed 50/25/25 CPU allocation was not attained',
                'under_covered pilot rows are non-loss student detours, not newly reviewed independent mechanisms',
                'horizon labels are auxiliary observed-graph witnesses, not independently multiplied training samples',
                'no independent confirmation cohort, learned parent adapter, current-parent qualification or fresh wheels'],
            'implementation_commits':['bc05007','f0b16f4'],'source_sha256':{str(p.relative_to(MODULE)):sha(p) for p in (
                Path(__file__),MODULE/'scripts/controller_campaign.py',MODULE/'scripts/qualify_round6.py')}}
    destination=MODULE/'reports/round7_performance.json'
    if destination.exists():raise FileExistsError('round-seven receipt already frozen')
    save(destination,result)
    history={'date':'2026-10-24','report':destination.name,'sha256':sha(destination),
             'implementation_commits':result['implementation_commits'],
             'decision':'Objective-specific metrics and bounded decision tracing qualified. 512 TRAIN requests; 38 checked panels, 36 informative; six matched 288-update MLX fits. Failure data versus control: 102/431/67 at 0.1 s, positive descriptive interval; 70/479/51 at 1 s, interval includes zero. 3600 paths replay. No promotion; broaden original TRAIN mechanisms and independent confirmation coverage.'}
    with (MODULE/'reports/history.jsonl').open('a') as stream:stream.write(json.dumps(history,separators=(',',':'))+'\n')
    print(json.dumps({'report':reference(destination),'comparisons':summaries},indent=2))


def main():
    config = preflight()
    training = load_json(DIRECTORY / 'report.json')
    if training['status'] != 'complete' or len(training['runs']) != 9:
        raise ValueError('nine complete matched fits required')
    rngs = defaultdict(set)
    for row in training['runs']:
        if row['steps'] != 288 or not row['numpy_mlx_parity']:
            raise ValueError('matched updates/parity differ')
        for key in ('training_report', 'export'):
            if sha(DIRECTORY / row[key]['path']) != row[key]['sha256']:
                raise ValueError('objective artifact changed')
        _, final = M.load(DIRECTORY / 'fits' / row['variant'] / f'seed-{row["seed"]}')
        _, exported = M.load(DIRECTORY / 'models' / row['variant'] / f'seed-{row["seed"]}/best')
        if exported['training']['parent_checkpoint_id'] != final['id'] or exported['training']['step'] != 288:
            raise ValueError('export is not the matched final checkpoint')
        rngs[row['seed']].add(digest_json(final['training']['rng']))
    if any(len(states) != 1 for states in rngs.values()):
        raise ValueError('sampler RNG schedules differ across objectives')
    paths = DIRECTORY / 'comparisons'
    primary = {name: paths / (name + '-0.1.json') for name in (
        'reference-reserve0', 'reference-reserve4', 'ns2-full-reserve0', 'ns2-policy-reserve0', 'terminal-full-reserve0')}
    secondary = {name: paths / (name + '-1.json') for name in (
        'reference-reserve0', 'reference-reserve4', 'ns2-full-reserve0')}
    reports = {}
    selected_paths = 0
    for label, collection in (('primary', primary), ('secondary', secondary)):
        for name, path in collection.items():
            doc = load_json(path)
            if doc['kernel'] != kernel.provenance() or len(doc['pairs']) != 300:
                raise ValueError('comparison binary/cohort differs')
            if doc['identity']['script_sha256'] != sha(MODULE / 'scripts/controller_campaign.py'):
                raise ValueError('comparison source differs')
            expected = 4 if 'reserve4' in name else 0
            if doc['identity']['baseline_reserve_every'] != expected:
                raise ValueError('scheduler identity differs')
            for observation in doc['observations']:
                artifact = MODULE / observation['path_artifact']
                if sha(artifact) != observation['path_sha256']:
                    raise ValueError('checked selected path changed')
                if observation['method'] == 'neural' and expected and observation['worker_completed']:
                    if observation['baseline_reserved_actions'] != observation['actions'] // expected:
                        raise ValueError('attempted-action reserve quota differs')
            reports[f'{name}-{label}'] = comparison(path)
            selected_paths += len(doc['observations'])
    qualification = load_json(LOCAL / 'round6-qualification-v1/report.json')
    if not qualification['passed']:
        raise ValueError('native/module qualification incomplete')
    training_rows = [{**row, **{key: reference(DIRECTORY / row[key]['path'])
                               for key in ('training_report', 'export')}} for row in training['runs']]
    qualification_logs = {}
    for name, check in qualification['checks'].items():
        path = LOCAL / 'round6-qualification-v1' / check['log']
        if sha(path) != check['sha256'] or check['returncode']:
            raise ValueError('qualification log changed or failed')
        qualification_logs[name] = reference(path)
    result = {
        'schema': 'neural-round6/1', 'created_utc': datetime.now(timezone.utc).isoformat(),
        'configuration': reference(MODULE / 'configs/performance_round6.json'),
        'kernel': kernel.provenance(), 'native_version': kernel.ws._core.neural.version(),
        'training': {'source': reference(DIRECTORY / 'report.json'), **training, 'runs': training_rows,
                     'same_sampler_rng_by_seed': True},
        'comparisons': reports,
        'protected_vs_unprotected': {
            'primary': paired(primary['reference-reserve4'], primary['reference-reserve0'], .1),
            'secondary': paired(secondary['reference-reserve4'], secondary['reference-reserve0'], 1.)},
        'objectives_vs_matched_full_control': {
            arm: paired(primary[arm + '-reserve0'], primary['ns2-full-reserve0'], .1)
            for arm in ('ns2-policy', 'terminal-full')},
        'qualification': {'source': reference(LOCAL / 'round6-qualification-v1/report.json'), **qualification,
                          'logs': qualification_logs},
        'selected_paths_replayed_by_comparison_runner': selected_paths,
        'production_promoted': False, 'frozen_expression_shards_opened': False,
        'neural_advantage_established': False,
        'decisions': {
            'scheduler': 'retain period four as an explicit research option; positive primary normalized-cost interval, secondary interval includes zero',
            'objective': 'retain work-penalized full objective; policy-only has no clear gain, terminal-only regresses primary search despite lower offline regret',
            'next': 'TRAIN failure gardens and broader independent ancestry coverage before architecture scaling or production promotion'},
        'source_sha256': {str(p.relative_to(MODULE)): sha(p) for p in (
            MODULE / 'scripts/controller_campaign.py', MODULE / 'scripts/round6_campaign.py',
            MODULE / 'scripts/qualify_round6.py', Path(__file__))},
        'limitations': ['only seven reused development ancestry components; no frozen generalization claim',
                        'cross-arm timings are sequential; confidence intervals are descriptive and unadjusted for model selection',
                        'protected ordering covers retained shared proposals, not the independent full-budget B2 graph',
                        'native qualification uses the frozen parent plus adapter, not the moving parent or newly built wheels',
                        'secondary evaluation covers the reference scheduler pair and matched full control; other objective arms have primary results only',
                        'no actual B2-reference advantage target; no new failure gardens or enlarged model in this round']}
    save(MODULE / 'reports/round6_performance.json', result)
    print(json.dumps({'protected_vs_unprotected': result['protected_vs_unprotected'],
                      'objectives_vs_matched_full_control': result['objectives_vs_matched_full_control']}, indent=2))


if __name__ == '__main__':
    import argparse
    parser=argparse.ArgumentParser(description=__doc__);parser.add_argument('--round',type=int,choices=(6,7,8,9,10),default=6)
    args=parser.parse_args()
    {6:main,7:round7,8:round8,9:round9,10:round10}[args.round]()
