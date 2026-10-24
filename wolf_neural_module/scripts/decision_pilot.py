"""Bounded TRAIN diagnostic gates; no training or held evaluation."""
import argparse
import json
from pathlib import Path

from wolfsymb_neural import kernel
from wolfsymb_neural.learning import decision_pilot as P
from wolfsymb_neural.serialization import load_json

MODULE = Path(__file__).resolve().parents[1]


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('stage', choices=('prepare', 'run', 'analyze'))
    parser.add_argument('--output', type=Path, required=True)
    parser.add_argument('--prepared', type=Path)
    parser.add_argument('--runs', type=Path)
    parser.add_argument('--seconds', type=float, default=1800)
    args = parser.parse_args();kernel.ws.set_threads(1)
    config = load_json(MODULE / 'configs/performance_round12.json')
    if args.stage == 'prepare':
        report = P.prepare(MODULE / config['dataset'], MODULE / config['checkpoint'], args.output, config, seconds=args.seconds)
    elif args.stage == 'run':
        if args.prepared is None:parser.error('run requires --prepared')
        report = P.run(args.prepared, args.output, seconds=args.seconds)
    else:
        if args.prepared is None or args.runs is None:parser.error('analyze requires --prepared and --runs')
        report = P.analyze(args.prepared, args.runs, args.output)
    print(json.dumps({'status': report['status'], 'roots': len(report.get('cases', ())),
                      'paths_replayed': report.get('paths_replayed')}))


if __name__ == '__main__':main()
