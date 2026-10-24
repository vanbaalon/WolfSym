"""Run the frozen small TRAIN capacity fixture, without exporting a policy."""
import argparse
import json
from pathlib import Path
from wolfsymb_neural import kernel
from wolfsymb_neural.learning.preference_probe import run
from wolfsymb_neural.serialization import load_json

MODULE = Path(__file__).resolve().parents[1]


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--prepared', type=Path, required=True)
    parser.add_argument('--runs', type=Path, required=True)
    parser.add_argument('--output', type=Path, required=True)
    args = parser.parse_args();kernel.ws.set_threads(1)
    report = run(args.prepared, args.runs, args.output, load_json(MODULE / 'configs/preference_probe_round12.json'))
    print(json.dumps({k: report[k] for k in ('panels', 'components', 'pairs', 'frozen_policy_pair_accuracy', 'fitted_pair_accuracy', 'passed_memorization_gate')}))


if __name__ == '__main__':main()
