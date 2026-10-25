"""Publish a compact, hash-linked receipt for the completed TRAIN screen."""
import argparse
from collections import Counter
import re
from pathlib import Path
from statistics import mean

from wolfsymb_neural.learning.checkpoint import sha
from wolfsymb_neural.learning.decision_pilot import read_checked
from wolfsymb_neural.learning.performance import save
from wolfsymb_neural.serialization import load_json

MODULE = Path(__file__).resolve().parents[1]


def compact(comparisons):
    return {pair: {budget: {**{k: v for k, v in item.items() if k not in ('pairs', 'component_effects')},
        'inputs': len({r['case'] for r in item['pairs']}), 'paired_observations':len(item['pairs']), 'components': len(item['component_effects']),
        'mean_root_normalized_gain': mean(r['delta'] for r in item['pairs'])}
        for budget, item in budgets.items()} for pair, budgets in comparisons.items()}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--runs', type=Path, required=True)
    parser.add_argument('--diagnostic', type=Path, required=True)
    parser.add_argument('--output', type=Path, required=True)
    parser.add_argument('--round', type=int, choices=(13,14,15,16,17,18), default=13)
    args = parser.parse_args()
    args.runs,args.diagnostic,args.output = (p.resolve() for p in (args.runs,args.diagnostic,args.output))
    if args.output.exists():raise FileExistsError('receipt is immutable')
    report = load_json(args.runs / 'report.json');diagnostic = load_json(args.diagnostic / 'report.json')
    config = report['identity']['config']
    qualified = MODULE / config.get('qualification_directory',f'local/round{args.round}-qualification-v1') / 'report.json';qualification = load_json(qualified)
    if not qualification['passed'] or not qualification['default_traces_identical']:raise ValueError('qualification incomplete')
    if report['identity']['kernel'] != diagnostic['identity']['kernel']:raise ValueError('diagnostic runtime differs')
    if qualification['native_source_manifest_sha256'] != sha(MODULE.parent / config.get('source_manifest',f'.build/round{args.round}-source.json')):raise ValueError('native manifest differs')
    if load_json(qualified.with_name('identity.json'))['kernel'] != report['identity']['kernel']:raise ValueError('qualified runtime differs')
    rows = report['observations']
    config = report['identity']['config'];inputs = len(config.get('screen_roots', [])) or 64
    per_input = len(config['arms'])*len(config['budgets'])
    if len(rows) != inputs*per_input*config.get('blocks',1) or len(diagnostic['observations']) != len(config['diagnostic_roots'])*per_input*config.get('diagnostic_blocks',config.get('blocks',1)):raise ValueError('incomplete pilot')
    full = {}
    artifacts = []
    for directory, run in ((args.runs, report), (args.diagnostic, diagnostic)):
        artifacts.append({'path': str((directory / 'report.json').relative_to(MODULE)), 'sha256': sha(directory / 'report.json')})
        for row in run['observations']:
            path = directory / row['artifact']
            if sha(path) != row['sha256']:raise ValueError('observation changed')
            item = read_checked(path)
            if not row['path_replayed']:raise ValueError('unreplayed path')
            full[directory, row['case'], row['seconds'], row['method'], row['block']] = item['envelope']
    for p in (MODULE / f'configs/performance_round{args.round}.json', qualified):
        artifacts.append({'path': str(p.relative_to(MODULE)), 'sha256': sha(p)})
    if args.round==14:
        p=MODULE/'local/round14-typed-gate-v1.json';gate=load_json(p)
        if not gate['passed'] or gate['kernel']!=report['identity']['kernel']:raise ValueError('typed catalogue gate missing')
        artifacts.append({'path':str(p.relative_to(MODULE)),'sha256':sha(p)})
    telemetry = {}
    for method in report['identity']['config']['arms']:
        telemetry[method] = {}
        for budget in report['identity']['config']['budgets']:
            group = [r for r in rows if r['method'] == method and r['seconds'] == budget]
            telemetry[method][str(budget)] = {'worker_completed': sum(r['worker_completed'] for r in group),
                'unavailable_worker_observations': sum(not r['worker_observation_available'] for r in group),
                'mean_actions_attempted': mean(r['actions_attempted'] for r in group),
                'mean_states_expanded': mean(r['states_expanded'] for r in group),
                'mean_network_seconds': mean(r['network_seconds'] for r in group),
                'max_supervisor_overrun_seconds': max(r['overrun'] for r in group)}
            if args.round>=15:
                telemetry[method][str(budget)].update({
                    'active_handoffs':sum(r['handoff_status']=='active' for r in group),
                    'waiting':sum(r['handoff_status']=='waiting' and r['worker_completed'] for r in group),
                    'censored_waiting_telemetry':sum(r['handoff_status']=='waiting' and not r['worker_completed'] for r in group),
                    'handoff_fallbacks':sum(r['handoff_status']=='fallback' for r in group),
                    'mean_takeover_seconds':mean([r['handoff_seconds'] for r in group if r['handoff_actions']]) if any(r['handoff_actions'] for r in group) else None,
                    'max_handoff_candidates_scored':max(r['handoff_scored'] for r in group)})
            if args.round>=16:
                telemetry[method][str(budget)].update({
                    'attempt_timeouts':sum(r['attempt_timeouts'] for r in group),
                    'max_attempt_overrun_seconds':max(r['attempt_overrun_seconds'] for r in group),
                    'timeout_triggered_handoffs':sum(r['handoff_reason']=='attempt_timeout' for r in group)})
            if args.round>=17:
                telemetry[method][str(budget)].update({
                    **{k:sum(r[k] for r in group) for k in ('prepare_timeouts','check_timeouts','retry_deferred','retry_discarded','attempt_retries','retry_successes','retry_improvements')},
                    'max_retry_pending':max(r['retry_pending_peak'] for r in group)})
                if any(r['prepare_timeouts']+r['check_timeouts']!=r['attempt_timeouts'] for r in group):raise ValueError('timeout phase counts differ')
            if args.round>=18:
                telemetry[method][str(budget)].update({k:sum(r[k] for r in group) for k in ('denominator_calls','denominator_cache_hits')})
    startup = []
    for row in diagnostic['observations']:
        envelope = full[args.diagnostic, row['case'], row['seconds'], row['method'], row['block']]
        trace = envelope['result']['stats'].get('decision_trace')
        startup.append({k: row[k] for k in ('case', 'method', 'seconds', 'before', 'after', 'actions_attempted',
            'first_proposal_seconds', 'first_attempt_seconds', 'worker_completed')} | {
            'trace_complete': bool(row['worker_completed'] and trace and not trace['omitted_events']),
            'attempts': [{k: e[k] for k in ('operation', 'target', 'elapsed_seconds')} for e in (trace or {}).get('events', []) if e['kind'] == 'attempt'][:2]})
        if args.round>=16:
            events=(trace or {}).get('events',[])
            timed_out=[e for e in events if e['outcome']=='attempt_time' and e['kind'] in ('result','exact_check')]
            startup[-1].update({k:row[k] for k in ('attempt_timeouts','attempt_overrun_seconds','handoff_reason','handoff_status','handoff_actions','handoff_seconds')})
            startup[-1].update({
                'enumeration_seconds':sum(e['duration_seconds'] for e in events if e['kind']=='enumerate'),
                'attempt_timeout_operations':dict(Counter(e['operation'] for e in timed_out)),
                'attempt_timeout_phases':dict(Counter(e['kind'] for e in timed_out))})
            if args.round>=17:
                startup[-1].update({k:row[k] for k in ('attempt_retries','retry_successes','retry_improvements','retry_deferred','retry_discarded','retry_pending_peak')})
    cases = []
    failures = []
    for row in rows:
        result = full[args.runs, row['case'], row['seconds'], row['method'], row['block']]['result']
        if result['stats']['failures']:
            failures.append({k: row[k] for k in ('case', 'method', 'seconds','block')} | {
                'failures': result['stats']['failures'], 'returned_check': result['check'], 'stop_reason': result['stop_reason']})
    contrasts = [('policy_staged','policy')] if args.round==13 else [('policy_typed','policy'),('policy_typed','policy_staged'),('b2_typed','b2')]
    if args.round>=15:contrasts=config['pairs']
    for left,right in contrasts:
        for budget, comparison in report['comparisons'][left+'-vs-'+right].items():
            changed = [r for r in comparison['pairs'] if r['delta']]
            for row in sorted(changed, key=lambda r: r['delta'])[:5] + sorted(changed, key=lambda r: -r['delta'])[:5]:
                key = row['case'], float(budget)
                if any((c['case'], c['seconds'], c['block'], c['comparison']) == (*key,row['block'],left+'-vs-'+right) for c in cases):continue
                paths = {}
                for arm in (right,left):
                    result = full[args.runs, *key, arm, row['block']]['result']
                    paths[arm] = {'after': result['complexity_after'], 'trace': [s['action']['operation'] for s in result['trace']],
                        'stop_reason': result['stop_reason'], 'failures': result['stats']['failures']}
                cases.append({'comparison':left+'-vs-'+right,'case': row['case'], 'block':row['block'], 'seconds': float(budget), 'root_normalized_gain': row['delta'], 'paths': paths})
    def count(name,pattern):
        found=re.search(pattern,'\n'.join(qualification['checks'][name]['tail']))
        if not found:raise ValueError('qualification count unavailable: '+name)
        return int(found[1])
    document = {'schema': f'neural-round{args.round}-proposals/1', 'date': '2026-10-25', 'implementation_commit': {13:'7ee612e',14:'4ab0278',15:'004cea8',16:'c9ecd7a',17:'dcff363',18:'91a51ea'}[args.round],
        'kernel': report['identity']['kernel'], 'artifacts': artifacts, 'inputs': inputs, 'ancestry_components': len({r['component'] for r in rows}),
        'timed_requests': len(rows), 'diagnostic_requests': len(startup), 'paths_replayed': len(rows) + len(startup),
        'comparisons': compact(report['comparisons']), 'large_comparisons': compact(report['large_comparisons']),
        'saved_policy_win_comparisons': compact(report['saved_policy_win_comparisons']), 'telemetry': telemetry,
        'startup_diagnostic': startup, 'changed_case_examples': cases,
        'failure_records': failures,
        'qualification': {'on_cpp':count('on-ctest',r'out of (\d+)'), 'off_cpp':count('off-ctest',r'out of (\d+)'),
            'asan_ubsan_assertions':count('asan-native',r'\((\d+) assertions'), 'tsan_assertions':count('tsan-native',r'\((\d+) assertions'),
            'native_cases':count('asan-native',r'assertions in (\d+) test'), 'module_on':count('module-on',r'(\d+) passed'),
            'module_off':count('module-off',r'(\d+) passed'), 'module_off_skipped':count('module-off',r'(\d+) skipped'),
            'unchanged_default_trace_cases':qualification['default_trace_cases'], 'fresh_wheels_built': False, 'moving_parent_qualified': False},
        'selected_policy_unchanged': True, 'default_schedule': 'legacy', 'new_schedule_opt_in': True,
        'model_updates': False, 'frozen_test_access': False, 'production_promoted': False,
        'limits': [f"{config.get('blocks',1)} reused TRAIN blocks and one policy seed", 'traced startup runs are diagnostic only',
            'early proposals alone do not imply cheaper transformations or better endpoints']}
    if args.round==14:
        checks={}
        for arm in ('b2','policy'):
            for budget in config['budgets']:
                checks[f'{arm}-{budget}-preserves-legacy']=report['comparisons'][arm+'_typed-vs-'+arm][str(budget)]['losses']==0
                checks[f'{arm}-{budget}-improves-staging']=document['comparisons'][arm+'_typed-vs-'+arm+'_staged'][str(budget)]['mean_root_normalized_gain']>0
        document['engineering_gate']={'checks':checks,'passed':all(checks.values()),'scope':'targeted TRAIN screen only'}
        document['limits'].append('outcome-selected TRAIN regression/stall slice; not an independent benchmark')
    if args.round==15:
        document['implementation_commits']=['004cea8','3964606']
        checks={}
        for budget in config['budgets']:
            for comparator in ('b2','policy'):
                item=document['comparisons']['policy_handoff-vs-'+comparator][str(budget)]
                checks[f'{budget}-positive-vs-{comparator}']=item['mean_root_normalized_gain']>0
            checks[f'{budget}-preserves-b2']=document['comparisons']['policy_handoff-vs-b2'][str(budget)]['losses']==0
        waiting=[r for r in rows if r['method']=='policy_wait']
        checks['waiting-observations-available']=all(r['worker_observation_available'] for r in waiting)
        checks['waiting-zero-inference']=all(full[args.runs,r['case'],r['seconds'],r['method'],r['block']]['result']['stats']['controller_calls']==0 for r in waiting)
        document['engineering_gate']={'checks':checks,'passed':all(checks.values()),'scope':'targeted TRAIN screen only'}
        document['handoff_opt_in']=True
        document['limits'].append('outcome-selected TRAIN slice; handoff cannot interrupt an in-flight operation')
    if args.round==16:
        checks={};by={(r['case'],r['seconds'],r['block'],r['method']):r for r in rows};lost={}
        for budget in config['budgets']:
            for comparator in ('policy_handoff','b2_capped','policy_capped'):
                item=document['comparisons']['policy_handoff_capped-vs-'+comparator][str(budget)]
                checks[f'{budget}-positive-vs-{comparator}']=item['mean_root_normalized_gain']>0
            group=[r for r in rows if r['seconds']==budget and r['method']=='policy_handoff_capped']
            lost[str(budget)]=sum(r['after']>by[r['case'],r['seconds'],r['block'],'b2']['after'] for r in group)
            checks[f'{budget}-preserves-uncapped-b2']=lost[str(budget)]==0
        document['engineering_gate']={'checks':checks,'uncapped_b2_losses':lost,'passed':all(checks.values()),'scope':'targeted TRAIN screen only'}
        document['attempt_limits_opt_in']=True
        document['handoff_opt_in']=True
        document['limits'].extend(['timeouts are censored work, not impossible or bad actions','proposal enumeration is outside the per-attempt cap'])
    if args.round==17:
        for name in ('comparisons','large_comparisons','saved_policy_win_comparisons'):
            for pair,budgets in report[name].items():
                for budget,item in budgets.items():
                    document[name][pair][budget]['mean_checked_anytime_gain']=mean(p['anytime_area_difference'] for p in item['pairs'])
        gate_path=MODULE/'local/round17-retry-paths-v1/report.json';gate=load_json(gate_path)
        if not gate['passed'] or gate['identity']['kernel']!=report['identity']['kernel']:raise ValueError('saved-route gate missing or runtime differs')
        artifacts.append({'path':str(gate_path.relative_to(MODULE)),'sha256':sha(gate_path)})
        for selection,row in zip(config['retry_path_sources'],gate['paths'],strict=True):
            record=load_json(gate_path.with_name(selection['prefix']+'.json'))
            if any(record[k]!=v for k,v in row.items()) or not row['path_replayed']:raise ValueError('saved-route record differs')
            p=gate_path.with_name(selection['prefix']+'.json')
            artifacts.append({'path':str(p.relative_to(MODULE)),'sha256':sha(p)})
        by={(r['case'],r['seconds'],r['block'],r['method']):r for r in rows};checks={};lost={}
        for budget in config['budgets']:
            gain=document['comparisons']['policy_handoff_retry-vs-policy_handoff_capped'][str(budget)]['mean_root_normalized_gain']
            checks[f'{budget}-positive-vs-capped-hybrid']=gain>0
            checks[f'{budget}-no-mean-loss-vs-policy']=document['comparisons']['policy_handoff_retry-vs-policy'][str(budget)]['mean_root_normalized_gain']>=0
            group=[r for r in rows if r['seconds']==budget and r['method']=='policy_handoff_retry']
            lost[str(budget)]=sum(r['after']>by[r['case'],r['seconds'],r['block'],'b2']['after'] for r in group)
            checks[f'{budget}-preserves-uncapped-b2']=lost[str(budget)]==0
        document['saved_route_gate']={'passed':True,'paths':gate['paths'],'offline_hints':True,'seconds':30}
        document['paths_replayed']+=len(gate['paths'])
        document['engineering_gate']={'checks':checks,'uncapped_b2_losses':lost,'passed':all(checks.values()),'scope':'targeted TRAIN screen only'}
        document['attempt_limits_opt_in']=document['attempt_retries_opt_in']=document['handoff_opt_in']=True
        document['limits'].extend(['timeouts are censored work; deferred tickets keep priority at deferral',
            'proposal enumeration is outside per-attempt limits','saved-route hints exclude discovery and use 30 s, not headline timed evidence'])
    if args.round==18:
        document['implementation_commits']=['91a51ea','e648ec3']
        checks={}
        for arm in ('b2','policy'):
            for budget in config['budgets']:
                item=document['comparisons'][arm+'_memo-vs-'+arm][str(budget)]
                checks[f'{arm}-{budget}-preserves-control']=item['losses']==0
                checks[f'{arm}-{budget}-positive-mean']=item['mean_root_normalized_gain']>0
        document['engineering_gate']={'checks':checks,'passed':all(checks.values()),'scope':'reused TRAIN engineering screen only'}
        directory=MODULE/'local/round18-plateau-bridges-v1'
        bridge=load_json(directory/'report.json');probe=load_json(directory/'probe-v2/report.json')
        teacher=load_json(directory/'matched-teachers-v1/bridge-report.json')
        floor=load_json(directory/'floor-probe-v1/report.json');confirmation=load_json(directory/'floor-confirmation-v1/report.json')
        inventory=load_json(directory/'legacy-witness-inventory.json')
        learning_qualified=MODULE/'local/round18-floors-qualification-v1/report.json';learning=load_json(learning_qualified)
        if not learning['passed'] or not learning['default_traces_identical']:raise ValueError('learning qualification incomplete')
        if bridge['identity']['kernel']!=report['identity']['kernel'] or probe['identity']['kernel']!=report['identity']['kernel']:
            raise ValueError('bridge runtime differs')
        if sha(directory/'teacher-rows.json')!=bridge['teacher_rows_sha256']:raise ValueError('bridge export differs')
        for record in bridge['records']:
            for field in ('observation','mined'):
                path=directory/record[field]
                if sha(path)!=record[field+'_sha256']:raise ValueError('bridge artifact changed')
                read_checked(path)
            if not read_checked(directory/record['observation'])['selected_path_replayed']:raise ValueError('bridge source replay missing')
        for row in probe['observations']:
            path=directory/'probe-v2'/row['artifact']
            if sha(path)!=row['sha256'] or not row['path_replayed']:raise ValueError('bridge probe artifact changed')
            read_checked(path)
        for name,run in (('floor-probe-v1',floor),('floor-confirmation-v1',confirmation)):
            for row in run['observations']:
                path=directory/name/row['artifact']
                if sha(path)!=row['sha256'] or not row['path_replayed']:raise ValueError('floor probe artifact changed')
                read_checked(path)
        for path in (directory/'report.json',directory/'teacher-rows.json',directory/'probe-v2/report.json',directory/'matched-teachers-v1/bridge-report.json',directory/'matched-teachers-v1/dataset.json',directory/'floor-probe-v1/report.json',directory/'floor-confirmation-v1/report.json',directory/'legacy-witness-inventory.json',learning_qualified):
            artifacts.append({'path':str(path.relative_to(MODULE)),'sha256':sha(path)})
        document['bridge_collection']={k:bridge[k] for k in ('roots','components','episodes','verified_bridges','bridge_components','multi_step_bridges','temporary_growth_bridges','frontier_branch_bridges','observed_attempts_avoided')}
        document['bridge_probe']={k:probe[k] for k in ('ranks','comparisons','paths_replayed','limits')}
        document['bridge_matched_teachers']={k:teacher[k] for k in ('dataset_id','panels','admitted','informative','shared_expression_store','model_updates')}
        document['witness_floor_probe']={k:floor[k] for k in ('identity','fits','ranks','witness_constraints','resolved_actions','paths_replayed','limits')}
        document['witness_floor_confirmation']={k:confirmation[k] for k in ('identity','comparisons','paths_replayed')}
        document['witness_inventory']={k:inventory[k] for k in ('source_dataset','train_tensors_read','positive_floor_panels','positive_constraints','components','validation_tensors_read','new_algebra_calls')}
        document['learning_qualification']={'module_on':int(re.search(r'(\d+) passed','\n'.join(learning['checks']['module-on']['tail']))[1]),
            'module_off':int(re.search(r'(\d+) passed','\n'.join(learning['checks']['module-off']['tail']))[1]),
            'same_native_source_manifest':learning['native_source_manifest_sha256']==qualification['native_source_manifest_sha256'],
            'default_traces_identical':True,'numpy_mlx_floor_parity_tested':True}
        document['paths_replayed']+=bridge['roots']+probe['paths_replayed']+floor['paths_replayed']+confirmation['paths_replayed']
        document['model_updates']=True
        document['new_models_scope']='64-update post-hoc TRAIN mechanism probe; selected policy unchanged'
        document['proposal_memoization_opt_in']=True
        document['limits'].extend(['one-step bridge routes are ranking examples, not long detour evidence',
            'bridge probes use offline hints and omit prefix/discovery time; no end-to-end speedup claim'])
    save(args.output, document)


if __name__ == '__main__':main()
