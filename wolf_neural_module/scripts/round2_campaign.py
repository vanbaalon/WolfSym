"""Run pinned fitting, scheduling and validation diagnostics; no automatic promotion."""
import argparse
import json
from pathlib import Path

from wolfsymb_neural import kernel
from wolfsymb_neural.learning.round2 import diagnose, fit, save

ROOT = Path(__file__).resolve().parents[1]


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('command', choices=(
        'diagnose', 'fit', 'schedule', 'schedule-summary', 'validation',
        'validation-summary', 'pivot-prepare', 'pivot-summary'))
    parser.add_argument('--dataset', type=Path, default=ROOT / 'local/controller-strong-teacher-v8')
    parser.add_argument('--models', type=Path, default=ROOT / 'local/controller-strong-models-v8')
    parser.add_argument('--configs', type=Path, default=ROOT / 'configs/round2')
    parser.add_argument('--directory', type=Path, default=ROOT / 'local/round2-fit-v1')
    parser.add_argument('--output', type=Path)
    parser.add_argument('--micro', action='store_true')
    parser.add_argument('--conditional', action='store_true', help='Freeze typed-action interaction controls')
    parser.add_argument('--seconds', type=float, default=3500)
    parser.add_argument('--count', type=int, default=200)
    parser.add_argument('--corpus', type=Path, default=ROOT / 'local/benchmark-coverage-v2-r2')
    args = parser.parse_args()
    kernel.ws.set_threads(1)

    if args.command in ('validation', 'validation-summary', 'pivot-prepare', 'pivot-summary'):
        from wolfsymb_neural.eval.coverage_study import run, prepare_pivot, summarize, summarize_pivot
        operations = {'pivot-prepare': prepare_pivot, 'pivot-summary': summarize_pivot,
                      'validation-summary': summarize}
        if args.command in operations:
            result = operations[args.command](args.directory)
        else:
            result = run(args.corpus, args.directory, count=args.count, seconds=args.seconds)
        if args.output:
            save(args.output, result)
    elif args.command == 'schedule-summary':
        from wolfsymb_neural.learning.scheduling import summarize
        result = summarize(args.directory / 'report.json')
        if args.output:
            save(args.output, result)
    elif args.command == 'schedule':
        from wolfsymb_neural.learning.scheduling import run
        result = run(ROOT / 'local/strong-teacher-v1/report.json', args.directory,
                     args.output or ROOT / 'reports/round2_scheduling.json', seconds=args.seconds)
    else:
        name = 'round2_diagnostics.json' if args.command == 'diagnose' else (
            'round2_fit_micro.json' if args.micro else 'round2_fit.json')
        output = args.output or ROOT / 'reports' / name
        if args.command == 'diagnose':
            result = diagnose(args.dataset, args.models, args.configs, output, conditional=args.conditional)
        else:
            result = fit(args.dataset, args.directory, args.configs / 'fit.json', output,
                         micro=args.micro, seconds=args.seconds)
    keys = ('schema', 'status', 'fit_cases', 'gate_passed', 'qualifying_controls',
            'passed_cases', 'subset_cases', 'headroom_cases', 'shards', 'tasks', 'time_limit')
    print(json.dumps({key: result[key] for key in keys if key in result}, indent=2))


if __name__ == '__main__':
    main()
