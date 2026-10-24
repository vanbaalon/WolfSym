"""Bounded objective-decomposition jobs; no frozen benchmark access."""
import argparse
import json
from pathlib import Path
import time

from wolfsymb_neural import kernel
from wolfsymb_neural.learning import scheduler_data as D, scheduler_training as T, controller as P
from wolfsymb_neural.learning.checkpoint import atomic, sha


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('stage', choices=('prepare', 'fit', 'compare'))
    parser.add_argument('--dataset', type=Path, required=True)
    parser.add_argument('--output', type=Path, required=True)
    parser.add_argument('--models', type=Path)
    parser.add_argument('--schedulers', type=Path)
    parser.add_argument('--config', type=Path, default=Path(__file__).resolve().parents[1] / 'configs/performance_round11.json')
    parser.add_argument('--seconds', type=float, default=1800)
    args = parser.parse_args()
    if not 0 < args.seconds <= 3600:parser.error('job cap is one hour')
    kernel.ws.set_threads(1)
    if args.stage == 'prepare':
        report = D.prepare(args.dataset, args.output, seconds=args.seconds)
        print(json.dumps({'status': report.get('status', 'complete'), 'dataset_id': report.get('id')}));return
    if args.models is None:parser.error('fit requires frozen --models')
    if args.stage == 'compare':
        if args.schedulers is None:parser.error('compare requires --schedulers')
        from wolfsymb_neural.learning.scheduler_experiment import compare
        report=compare(args.dataset,args.models,args.schedulers,args.output,seconds=args.seconds)
        print(json.dumps({'status':report['status'],'paths_replayed':report.get('paths_replayed')}));return
    config = json.loads(args.config.read_text());source = D.load(args.dataset)[1]
    started = time.monotonic();runs = []
    for seed in config['training']['seeds']:
        parent = args.models / f'seed-{seed}' / 'best';_, manifest = P.load(parent)
        checksum = sha(parent / 'checkpoint.json')
        if time.monotonic() - started >= args.seconds - 2:
            print(json.dumps({'status': 'checkpointed', 'completed_seeds': len(runs)}));return
        report = T.train(args.dataset, args.output / f'seed-{seed}', parent_policy=manifest['id'], seed=seed,
                         epochs=config['training']['epochs'], batch_size=config['training']['batch_size'],
                         seconds=max(1, args.seconds - (time.monotonic() - started)))
        if sha(parent / 'checkpoint.json') != checksum:raise ValueError('frozen policy changed during fitting')
        runs.append(report)
        if report.get('status') == 'checkpointed':
            print(json.dumps(report));return
    report = {'schema': 'scheduler-fit-campaign/1', 'dataset_id': source['id'], 'configuration_sha256': sha(args.config),
              'runs': runs, 'policy_updates': False, 'production_promoted': False,
              'seconds': time.monotonic() - started}
    atomic(args.output / 'report.json', (json.dumps(report, indent=2) + '\n').encode())
    print(json.dumps({'status': 'complete', 'runs': len(runs), 'seconds': report['seconds']}))


if __name__ == '__main__':main()
