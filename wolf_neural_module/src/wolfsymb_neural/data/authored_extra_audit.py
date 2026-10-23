"""Isolation audit for the authored-extra collection, including garden seed indexes.

Kept outside the staging identity so the audit can grow without invalidating a
pinned build. It reads stored keys only and never simplifies frozen inputs.
"""
import argparse
from collections import defaultdict
import json
from pathlib import Path

from . import authored_extra as A


def garden_index_overlap(rows, paths):
    """Compare against garden-overlap-index/1 files: every stored garden state."""
    structural, canonical, renaming = defaultdict(list), defaultdict(list), defaultdict(list)
    for r in rows:
        structural[r['digest']].append(r['slot'])
        if r['keys']['canonical_key']: canonical[r['keys']['canonical_key']].append(r['slot'])
        if r['keys']['renaming_key']: renaming[r['keys']['renaming_key']].append(r['slot'])
    results = []
    for path in map(Path, paths):
        index = json.loads((path/'index.json').read_text())
        if index.get('schema') != 'garden-overlap-index/1': raise ValueError('unsupported garden index schema')
        nodes = index['nodes']
        blobs = {n['blob'] for n in nodes}; canon = {n['canonical_digest'] for n in nodes}; keys = {n['family_key'] for n in nodes}
        pick = lambda mine, theirs: sorted(s for k in set(mine) & theirs for s in mine[k])
        results.append({'index': path.name, 'index_id': index.get('id'), 'garden_families': len(index['families']),
                        'indexed_states': len(nodes), 'index_complete': index.get('complete'),
                        'structural_overlap': pick(structural, blobs), 'exact_equivalence_overlap': pick(canonical, canon),
                        'renaming_overlap': pick(renaming, keys)})
    return results


def main(argv=None):
    parser = argparse.ArgumentParser(prog='python -m wolfsymb_neural.data.authored_extra_audit')
    parser.add_argument('directory', type=Path); parser.add_argument('--output', type=Path, required=True)
    parser.add_argument('--authored', nargs='*', default=[]); parser.add_argument('--corpus', nargs='*', default=[])
    parser.add_argument('--garden', nargs='*', default=[]); parser.add_argument('--garden-index', nargs='*', default=[])
    args = parser.parse_args(argv)
    report = A.audit(args.directory, authored=args.authored, corpora=args.corpus, gardens=args.garden)
    report['overlaps']['garden_indexes'] = garden_index_overlap(A.load_rows(args.directory), args.garden_index)
    report['erased_by_normalization'] = json.loads((args.directory/'plan.json').read_text()).get('erased_by_normalization', [])
    args.output.parent.mkdir(parents=True, exist_ok=True)
    args.output.write_text(json.dumps(report, indent=1, sort_keys=True)+'\n')
    print(json.dumps({k: report[k] for k in ('records', 'size_strata', 'methods', 'families')}, indent=1))


if __name__ == '__main__':
    main()
