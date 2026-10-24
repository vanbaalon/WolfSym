"""Matched training and protected native exploration, bounded to one-hour jobs."""
import argparse
import json
from pathlib import Path

from wolfsymb_neural import kernel
from wolfsymb_neural.learning import objective_round
from wolfsymb_neural.learning.checkpoint import sha
from wolfsymb_neural.serialization import load_json
from stage_performance_round import pinned

MODULE = Path(__file__).resolve().parents[1]
LOCAL = MODULE / 'local'
DIRECTORY = LOCAL / 'round6-objectives-v1'


def preflight():
    config = load_json(MODULE / 'configs/performance_round6.json')
    pinned(config['baseline_receipt'])
    pinned(config['dataset'])
    if kernel.provenance()['binary_sha256'] != config['runtime']['binary_sha256']:
        raise ValueError('round-six qualified native package required')
    if kernel.ws._core.neural.version() != config['runtime']['native_version']:
        raise ValueError('native version differs')
    return config


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('command', choices=('train', 'compare'))
    parser.add_argument('--arm', choices=('reference', 'ns2-full', 'ns2-policy', 'terminal-full'), default='reference')
    parser.add_argument('--reserve', type=int, choices=(0, 4), default=0)
    parser.add_argument('--budgets', type=float, nargs='+', default=[.1])
    parser.add_argument('--seconds', type=float, default=3500)
    args = parser.parse_args()
    config = preflight(); kernel.ws.set_threads(1)
    if args.command == 'train':
        result = objective_round.train(LOCAL / 'round4-owned-graph-v1', DIRECTORY, config, seconds=args.seconds)
    else:
        from controller_campaign import compare
        models = (LOCAL / 'round5-cost-controls-v1/floor-cost' if args.arm == 'reference'
                  else DIRECTORY / 'models' / args.arm)
        suffix = '-'.join(f'{value:g}' for value in args.budgets)
        output = DIRECTORY / 'comparisons' / f'{args.arm}-reserve{args.reserve}-{suffix}.json'
        result = compare(LOCAL / 'round4-owned-graph-v1', models, output, budgets=args.budgets,
                         profile='audit-lazy', isolated=True, reserve_every=args.reserve, job_seconds=args.seconds)
    print(json.dumps({k: v for k, v in result.items() if k in
        ('status', 'expected_steps_per_fit', 'wins', 'ties', 'losses', 'component_interval')}, indent=2))


if __name__ == '__main__':
    main()
