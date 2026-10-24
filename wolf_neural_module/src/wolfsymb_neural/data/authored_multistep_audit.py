"""Isolation and quality audit for the notebook-inspired multi-step collection (keys only)."""
import argparse
from collections import Counter, defaultdict
import gzip
import hashlib
import json
from pathlib import Path

from .. import kernel
from . import authored_multistep as A


def _authored_keys(path):
    digests, canonical, renaming = set(), set(), set()
    for p in sorted(Path(path).rglob('*.json')):
        if p.parent.name not in {path.name, 'slots'} or p.name in {'identity.json', 'summary.json', 'plan.json', 'checkpoint.json', 'attempts.json'}: continue
        row = json.loads(p.read_text())
        if 'expression_cbor' not in row: continue
        digests.add(row['digest'])
        keys = row.get('keys') or {}
        if keys.get('canonical_key'): canonical.add(keys['canonical_key'])
        if keys.get('renaming_key') or row.get('family_key'): renaming.add(keys.get('renaming_key') or row.get('family_key'))
    return digests, canonical, renaming


def audit(directory, *, authored=(), corpora=(), garden_indexes=()):
    directory = Path(directory); rows = A.load_rows(directory)
    selection = json.loads((directory/'selection.json').read_text())
    steps = Counter(r['strategy']['steps'] for r in rows)
    sizes = [r['size']['input_leaves'] for r in rows]
    gain = lambda r: r['difficulty']['best_single_action']-r['size']['reference_leaves']
    report = {'schema': 'authored-multistep-audit/1', 'records': len(rows), 'selected': selection['selected'],
              'families': len({r['family'] for r in rows}), 'groups': dict(Counter(r['group'] for r in rows)),
              'per_family': dict(sorted(Counter(r['family'] for r in rows).items())),
              'steps_histogram': dict(sorted(steps.items())), 'median_steps': sorted(r['strategy']['steps'] for r in rows)[len(rows)//2] if rows else None,
              'with_uphill_steps': sum(r['strategy']['uphill_steps'] > 0 for r in rows),
              'input_leaves': {'min': min(sizes, default=None), 'median': sorted(sizes)[len(sizes)//2] if sizes else None, 'max': max(sizes, default=None)},
              'size_bands': dict(Counter('<100' if n < 100 else '100-299' if n < 300 else '300-999' if n < 1000 else '>=1000' for n in sizes)),
              'margin_over_best_single_action_leaves': {'min': min(map(gain, rows), default=None), 'median': sorted(map(gain, rows))[len(rows)//2] if rows else None},
              'teacher_sources': dict(Counter(r['authoring']['strategy_source'].split('_stop=')[0] for r in rows)),
              'operations_used': dict(Counter(op for r in rows for op in r['strategy']['operations']).most_common()),
              'inspiring_papers': len({m['arxiv'] for r in rows for m in r['inspiration']['motifs']}),
              'inspiring_motifs': len({m['motif_index'] for r in rows for m in r['inspiration']['motifs']}),
              'renaming_status': dict(Counter(r['keys']['renaming_status'] for r in rows)),
              'selection_rejections': selection['rejections'], 'nontrivial_candidates': selection['nontrivial'], 'candidates': selection['candidates']}
    digests, canon, ren = defaultdict(list), defaultdict(list), defaultdict(list)
    for r in rows:
        digests[r['digest']].append(r['slot'])
        if r['keys']['canonical_key']: canon[r['keys']['canonical_key']].append(r['slot'])
        if r['keys']['renaming_key']: ren[r['keys']['renaming_key']].append(r['slot'])
    groups = lambda d: [sorted(v) for v in d.values() if len(v) > 1]
    report['within_collection'] = {'distinct_inputs': len(digests), 'structural_duplicates': groups(digests),
                                   'exact_equivalence_collisions': groups(canon), 'renaming_collisions': groups(ren)}
    pick = lambda mine, theirs: sorted(s for k in set(mine) & theirs for s in mine[k])
    overlaps = {'authored': [], 'frozen_corpora': [], 'garden_indexes': []}
    for path in map(Path, authored):
        d, c, r_ = _authored_keys(path)
        overlaps['authored'].append({'collection': path.name, 'structural': pick(digests, d), 'exact_equivalence': pick(canon, c), 'renaming': pick(ren, r_)})
    for path in map(Path, corpora):
        manifest = json.loads((path/'manifest.json').read_text()); fam, struct = set(), set()
        for split, shard in manifest['shards'].items():
            p = path/shard['path']
            if hashlib.sha256(p.read_bytes()).hexdigest() != shard['sha256']: raise ValueError('frozen shard checksum mismatch')
            with gzip.open(p, 'rt') as stream:
                for line in stream:
                    row = json.loads(line); fam.add(row['family_id']); struct.add(row.get('digest'))
        overlaps['frozen_corpora'].append({'corpus_id': manifest.get('corpus_id'), 'structural': pick(digests, struct), 'renaming': pick(ren, fam),
                                           'solver_called_on_frozen_inputs': False})
    for path in map(Path, garden_indexes):
        index = json.loads((path/'index.json').read_text()); nodes = index['nodes']
        overlaps['garden_indexes'].append({'index': path.name, 'structural': pick(digests, {n['blob'] for n in nodes}),
                                           'exact_equivalence': pick(canon, {n['canonical_digest'] for n in nodes}),
                                           'renaming': pick(ren, {n['family_key'] for n in nodes})})
    report['overlaps'] = overlaps
    report['release'] = {'training_admitted': 0, 'split': 'unassigned', 'human_review': 'pending',
                         'provenance': 'constructions original; inspiration recorded per record; no notebook expression copied'}
    return report


def main(argv=None):
    parser = argparse.ArgumentParser(prog='python -m wolfsymb_neural.data.authored_multistep_audit')
    parser.add_argument('directory', type=Path); parser.add_argument('--output', type=Path, required=True)
    parser.add_argument('--authored', nargs='*', default=[]); parser.add_argument('--corpus', nargs='*', default=[]); parser.add_argument('--garden-index', nargs='*', default=[])
    args = parser.parse_args(argv)
    report = audit(args.directory, authored=args.authored, corpora=args.corpus, garden_indexes=args.garden_index)
    args.output.write_text(json.dumps(report, indent=1, sort_keys=True)+'\n')
    print(json.dumps({k: report[k] for k in ('records', 'families', 'steps_histogram', 'median_steps', 'size_bands', 'inspiring_papers')}, indent=1))


if __name__ == '__main__':
    main()
