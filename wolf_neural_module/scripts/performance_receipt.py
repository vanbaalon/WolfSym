"""Publish bounded round-five controls without promoting a learned policy."""
from datetime import datetime, timezone
from collections import Counter
import json
from pathlib import Path
import shutil

from wolfsymb_neural import kernel
from wolfsymb_neural.learning.checkpoint import sha
from wolfsymb_neural.serialization import load_json
from owned_curriculum_receipt import comparison, paired
from stage_performance_round import stage

MODULE = Path(__file__).resolve().parents[1]
LOCAL = MODULE / 'local'


def reference(path):
    return {'path': str(path.relative_to(MODULE)), 'sha256': sha(path)}


def main():
    stage()
    baseline = LOCAL / 'round4-owned-models-v1/comparison-resident-v2.json'
    prior = LOCAL / 'round5-operation-prior-v1'
    controls = LOCAL / 'round5-cost-controls-v1'
    inventory = LOCAL / 'round5-performance-v1/loss-inventory'
    details = load_json(inventory / 'report.json')
    if details['status'] != 'complete' or details['paths_replayed'] != 198 or details['pairs'] != 99:
        raise ValueError('qualified loss inventory incomplete')
    if sha(inventory / 'performance-source.py') != details['identity']['source_sha256']:
        raise ValueError('loss inventory source snapshot changed')
    cases = [load_json(p) for p in sorted((inventory / 'cases').glob('*.json'))]
    if len(cases) != 99 or any(not v['replay_passed'] for r in cases for v in r['methods'].values()):
        raise ValueError('loss inventory case set incomplete')
    def stratum(leaves):
        return 'under_100' if leaves < 100 else '100_299' if leaves < 300 else '300_999' if leaves < 1000 else '1000_10000'
    inventory_strata = {str(seconds): dict(Counter(stratum(r['methods']['b2']['before']) for r in cases
                                                  if r['pair']['seconds'] == seconds)) for seconds in (.1, 1.)}
    prior_summary = load_json(prior / 'report.json')
    if not prior_summary['repeat_slots_are_identical'] or prior_summary['validation_tensors_read']:
        raise ValueError('operation prior split or repeat convention differs')
    for seed, expected in enumerate(prior_summary['checkpoint_ids']):
        from wolfsymb_neural.learning import controller as M
        _, checkpoint = M.load(prior / f'seed-{seed}' / 'best')
        if checkpoint['id'] != expected or sha(prior / 'performance-source.py') != checkpoint['training']['source_sha256']:
            raise ValueError('operation prior checkpoint or source changed')
    cost_summary = load_json(controls / 'report.json')
    comparisons = {}
    for variant in ('constant-cost', 'floor-cost'):
        path = controls / variant / 'comparison-primary.json'
        comparisons[variant] = {
            'against_fresh_b2': comparison(path),
            'against_qualified_learned_model': paired(path, baseline, .1),
            'against_operation_prior': paired(path, prior / 'comparison-resident-v2.json', .1),
        }
        for row in cost_summary['variants'][variant]:
            _, checkpoint = M.load(controls / variant / f'seed-{row["seed"]}' / 'best')
            if checkpoint['id'] != row['checkpoint_id'] or sha(controls / 'performance-source.py') != checkpoint['training']['source_sha256']:
                raise ValueError('frozen cost control changed')
    secondary = controls / 'floor-cost/comparison-secondary.json'
    if secondary.exists():
        comparisons['floor-cost']['secondary_against_fresh_b2'] = comparison(secondary)
        comparisons['floor-cost']['secondary_against_qualified_learned_model'] = paired(secondary, baseline, 1.)
    tests = {}
    for mode in ('on', 'off'):
        source = Path('/tmp') / f'wolfsymb-round5-tests-{mode}-qualified.log'
        if source.exists():
            text = source.read_text()
            if 'failed' in text or 'passed' not in text:
                raise ValueError('module qualification incomplete or failed')
            destination = LOCAL / 'round5-qualification-v1' / source.name
            destination.parent.mkdir(parents=True, exist_ok=True)
            shutil.copyfile(source, destination)
            tests[mode] = {'source': reference(destination), 'tail': text.splitlines()[-1]}
    result = {
        'schema': 'neural-round5-controls/1', 'created_utc': datetime.now(timezone.utc).isoformat(),
        'kernel': kernel.provenance(), 'loss_inventory': {'source': reference(inventory / 'report.json'),
                                                          'strata': inventory_strata, **details},
        'operation_prior': {'source': reference(prior / 'report.json'), **prior_summary,
                            'against_b2': comparison(prior / 'comparison-resident-v2.json'),
                            'learned_versus_prior': paired(baseline, prior / 'comparison-resident-v2.json')},
        'cost_controls': {'source': reference(controls / 'report.json'), 'comparisons': comparisons},
        'tests': tests,
        'source_sha256': {str(p.relative_to(MODULE)): sha(p) for p in (
            MODULE / 'src/wolfsymb_neural/learning/performance.py',
            MODULE / 'scripts/performance_campaign.py', Path(__file__),
            MODULE / 'tests/test_performance_controls.py')},
        'causal_attribution_complete': False, 'frozen_expression_shards_opened': False,
        'production_promoted': False, 'neural_advantage_established': False,
        'research_decision': 'retain floor-cost as a candidate for matched objective-training controls; original models and defaults unchanged',
        'limitations': ['seven reused development ancestry components; not frozen generalization evidence',
                        'operation prior is deterministic: three repeat slots are not independent fitted models',
                        'paired cross-arm comparisons use sequential runs, not interleaved counterfactual trials',
                        'cost-floor has a separate 1-second check when recorded; constant-cost remains primary-budget only',
                        'unchanged selected-path benefit/stop scores isolate cost-head edits, but wall-time noise remains',
                        'baseline ordering reserve and complete causal loss attribution remain open'],
    }
    from wolfsymb_neural.learning.performance import save
    save(MODULE / 'reports/round5_performance.json', result)
    print(json.dumps({'operation_prior': result['operation_prior']['against_b2'],
                      'cost_controls': {k: v['against_fresh_b2'] for k, v in comparisons.items()}}, indent=2))


if __name__ == '__main__':
    main()
