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
    parser=argparse.ArgumentParser(description=__doc__);parser.add_argument('--round',type=int,choices=(6,7),default=6)
    args=parser.parse_args()
    round7() if args.round==7 else main()
