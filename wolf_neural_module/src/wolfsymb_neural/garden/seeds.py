"""Owned, size-stratified synthetic seeds; never read evaluation expressions."""
from ..data.benchmark_v2 import REGISTRY, sized_construction
from ..serialization import digest_json

VERSION = 'owned-coverage-garden/1'


def protected_templates(manifests):
    """Reserve historical test ancestry using metadata, without opening shards."""
    import json
    from pathlib import Path
    from ..data.partition_manifest import ALIASES
    groups = set()
    for path in manifests:
        registry = json.loads(Path(path).read_text())['identity']['registry']['templates']
        groups.update(row['relationship_group'] for row in registry if row['split'] == 'test')
    changed = True
    while changed:
        changed = False
        for parent, children in ALIASES.items():
            related = {parent, *children}
            if groups & related and not related <= groups:
                groups.update(related); changed = True
    return tuple(sorted(name for name, info in REGISTRY.items() if info['relationship_group'] in groups))


def descriptor(index, master_seed=20261023, split='train', excluded=()):
    if split not in {'train', 'validation'} or type(index) is not int or index < 0:
        raise ValueError('only synthetic train/validation seeds are supported')
    names = [name for name, info in REGISTRY.items()
             if info['split'] == split and name not in excluded]
    if not names:
        raise ValueError('no eligible seed templates')
    row = {'version': VERSION, 'index': index, 'master_seed': master_seed,
           'split': split, 'template': names[index % len(names)],
           'stratum': (index // len(names)) % 2, 'excluded': sorted(excluded)}
    row['seed'] = int(digest_json(row)[:16], 16)
    row['id'] = digest_json(row)
    return row


def expression(row):
    expected = descriptor(row['index'], row['master_seed'], row['split'], row['excluded'])
    if row != expected:
        raise ValueError('seed descriptor differs from its construction')
    value, size = sized_construction(row['template'], row['seed'], row['stratum'])
    if not 100 <= size['leaf_count'] <= 999:
        raise ValueError('seed outside the 100–999 leaf envelope')
    return value
