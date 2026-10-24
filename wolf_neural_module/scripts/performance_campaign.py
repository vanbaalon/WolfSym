"""Run bounded round-five diagnostics and cheap controls on the qualified runtime."""
import argparse
import json
from pathlib import Path

from wolfsymb_neural import kernel
from wolfsymb_neural.learning import performance
from wolfsymb_neural.serialization import load_json
from wolfsymb_neural.learning.checkpoint import sha
from stage_performance_round import stage

MODULE = Path(__file__).resolve().parents[1]
LOCAL = MODULE / 'local'


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('command', choices=('inventory', 'prior', 'cost-controls', 'compare-prior', 'compare-constant', 'compare-floor'))
    parser.add_argument('--seconds', type=float, default=3500)
    parser.add_argument('--budgets', type=float, nargs='+', default=[.1, 1.])
    parser.add_argument('--output', type=Path)
    args = parser.parse_args()
    if not 0 < args.seconds <= 3600:
        raise ValueError('one-hour job bound')
    preflight = stage()
    if kernel.provenance()['binary_sha256'] != preflight['qualified_binary_sha256']:
        raise ValueError('actual import differs from qualified runtime')
    kernel.ws.set_threads(1)
    dataset = LOCAL / 'round4-owned-graph-v1'
    models = LOCAL / 'round5-operation-prior-v1'
    if args.command == 'inventory':
        receipt = load_json(MODULE / 'reports/latest/round4.json')
        result = performance.inventory(MODULE / receipt['comparison']['source']['path'],
                                       LOCAL / ('round5-performance-v1/loss-inventory-' + sha(performance.__file__)[:12]), seconds=args.seconds)
    elif args.command == 'prior':
        result = performance.fit_prior(dataset, models)
    elif args.command == 'cost-controls':
        result = performance.cost_controls(LOCAL / 'round4-owned-models-v1', models, LOCAL / 'round5-cost-controls-v1')
    else:
        from controller_campaign import compare
        if args.command != 'compare-prior':
            models = LOCAL / 'round5-cost-controls-v1' / ('constant-cost' if args.command == 'compare-constant' else 'floor-cost')
        result = compare(dataset, models, args.output or models / 'comparison-resident-v2.json', budgets=tuple(args.budgets),
                         profile='audit-lazy', isolated=True, job_seconds=args.seconds)
    print(json.dumps({k: v for k, v in result.items() if k in
        ('status', 'pairs', 'paths_replayed', 'train_panels', 'wins', 'ties', 'losses', 'component_interval')}, indent=2))


if __name__ == '__main__':
    main()
