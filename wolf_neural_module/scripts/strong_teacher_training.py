"""Append checked teacher prefixes, retaining the base mix and held tensors."""
import argparse
from dataclasses import replace
import json
from pathlib import Path

from wolfsymb_neural import kernel
from wolfsymb_neural.learning import controller_data as D
from wolfsymb_neural.learning.checkpoint import atomic, sha
from wolfsymb_neural.learning.teacher_continuations import training_rows
from wolfsymb_neural.serialization import digest_json, load_json

ROOT = Path(__file__).resolve().parents[1]
LOCAL = ROOT / 'local'


def run(args):
    kernel.ws.set_threads(1)
    report = load_json(args.report)
    source = {r['id']: r for r in D.existing_trajectory_seeds(LOCAL / 'search-seeds-500-v1',
        LOCAL / 'search-seed-teacher-current-v2', LOCAL / 'search-seed-current-teachers-v1', maximum=args.sources)}
    selected = [source[k] for k in report['identity']['cases']]
    if digest_json(selected) != report['identity']['inputs']:
        raise ValueError('pinned teacher input rows differ')
    additional = list(training_rows(selected, report))
    if not additional:
        return {'status': 'no_checked_headroom', 'additional': 0}
    args.directory.mkdir(parents=True, exist_ok=True)
    receipt = {'schema': 'teacher-augmentation/1', 'report_sha256': sha(args.report),
        'teacher_source_ids': report['identity']['cases'], 'added_queries': len(additional),
        'inputs': digest_json(additional), 'validation_changed': False,
        'guided_source_sha256': sha(Path(D.__file__).with_name('teacher_continuations.py'))}
    pin = args.directory / 'teacher-receipt.json'
    if pin.exists() and load_json(pin) != receipt:
        raise ValueError('teacher augmentation receipt changed')
    atomic(pin, (json.dumps(receipt, indent=2) + '\n').encode())
    result = D.augment(args.base, additional, args.directory, seconds=args.seconds, workers=args.workers,
        budget=replace(D.DEFAULT, max_actions=256, max_depth=12), panel_size=6, maximum=128)
    if result.get('status') != 'checkpointed':
        result = {'status': 'complete', 'id': result['id'], 'additional': len(additional),
            'labels': D.index_labels(args.directory)}
    return result


if __name__ == '__main__':
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('--report', type=Path, default=LOCAL / 'strong-teacher-v1/report.json')
    p.add_argument('--base', type=Path, default=LOCAL / 'controller-features-v5')
    p.add_argument('--directory', type=Path, default=LOCAL / 'controller-strong-teacher-v8')
    p.add_argument('--sources', type=int, default=144)
    p.add_argument('--seconds', type=float, default=3500)
    p.add_argument('--workers', type=int, default=8)
    print(json.dumps(run(p.parse_args()), indent=2))
