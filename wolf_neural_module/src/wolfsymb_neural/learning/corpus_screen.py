"""Screen a historical authored source without evaluating its expressions.

Original exports and partition assignments remain immutable. A shared concrete
construction mechanism reserves the whole connected component, not just the
individual examples where it was first observed.
"""
from collections import Counter, defaultdict
import gzip
import hashlib
import json
from pathlib import Path

from ..serialization import digest_json
from ..data.authored_multistep import validate_row
from .checkpoint import sha

VERSION = 'historical-source-screen/1'


def archived_rows(directory, snapshot, admission, teacher_identity):
    """Validate recorded source bytes; never import or execute archived code."""
    directory, snapshot = Path(directory), Path(snapshot)
    receipt = admission['source_receipt']
    manifest_path = directory/'export/manifest.json'
    path = directory/'export/authored_multistep_500.jsonl.gz'
    if sha(path) != receipt['export_sha256'] or sha(manifest_path) != receipt['manifest_sha256']:
        raise ValueError('historical export/manifest checksum differs')
    manifest = json.loads(manifest_path.read_text()); identity = json.loads((directory/'identity.json').read_text())
    if identity != receipt['source_identity'] or digest_json(identity) != manifest['identity_sha256']:
        raise ValueError('historical construction identity differs')
    for name, expected in identity['sources'].items():
        source = snapshot/name
        if not source.resolve().is_relative_to(snapshot.resolve()) or sha(source) != expected:
            raise ValueError('recorded source snapshot differs: '+name)
    with gzip.open(path, 'rb') as stream: raw = stream.read((128 << 20)+1)
    if len(raw) > 128 << 20 or hashlib.sha256(raw).hexdigest() != manifest['jsonl_sha256']:
        raise ValueError('historical JSONL checksum/size differs')
    rows = []
    for line in raw.splitlines():
        row = json.loads(line); rows.append(validate_row(row, {'slot': row['slot']}))
    if len(rows) != manifest['records'] or len({r['id'] for r in rows}) != len(rows):
        raise ValueError('historical record registry differs')
    roles = teacher_identity['partition']['records']
    if (digest_json(roles) != admission['partition']['records_sha256']
            or {r['id'] for r in roles} != {r['id'] for r in rows}):
        raise ValueError('historical admitted partition differs')
    return rows, roles


def screen(rows, prior_roles, base_rows, *, canonical_owners, structural_owners, mechanism_links):
    """A reservation audit, never a new split or automatic admission decision."""
    roles = {r['id']: r for r in prior_roles}
    if len(roles) != len(prior_roles) or set(roles) != {r['id'] for r in rows}:
        raise ValueError('candidate role registry differs')
    base_families = defaultdict(set)
    for row in base_rows:
        family = row['provenance'].get('descriptor', {}).get('family')
        if family: base_families[family].add((row['component'], row['split']))
    links = defaultdict(list)
    for link in mechanism_links:
        if link['relation'] != 'shared_construction_mechanism':
            raise ValueError('generic topic relations cannot reserve ancestry')
        targets = sorted({anchor for f in link['base_families'] for anchor in base_families.get(f, ())})
        if not targets: raise ValueError('declared mechanism has no registered base family')
        for family in link['candidate_families']:
            links[family].extend({'component': c, 'split': s, 'mechanism': link['mechanism']} for c, s in targets)
    groups = defaultdict(list)
    for row in rows:
        old = roles[row['id']]
        if old['family'] != row['family'] or old['split'] not in ('train', 'validation'):
            raise ValueError('candidate construction or global role changed')
        groups[old['component']].append(row)
    result = []
    for component, members in sorted(groups.items()):
        splits = sorted({roles[r['id']]['split'] for r in members})
        if len(splits) != 1: raise ValueError('historical component crosses global roles')
        anchors = []; matches = Counter()
        for row in members:
            for anchor in links[row['family']]:
                anchors.append(anchor); matches['mechanism'] += 1
            for key, registry, label in ((row['keys'].get('canonical_key'), canonical_owners, 'canonical'),
                                          (row['digest'], structural_owners, 'structural')):
                for c, s in registry.get(key, ()):
                    anchors.append({'component': c, 'split': s, 'mechanism': label}); matches[label] += 1
        unique = [json.loads(k) for k in sorted({json.dumps(a, sort_keys=True) for a in anchors})]
        if splits != ['train']: status = 'reserved_original_validation'
        elif any(a['split'] != 'train' for a in unique): status = 'excluded_cross_global_partition'
        else: status = 'requires_frozen_inner_extension_and_complete_overlap_audit'
        result.append({'component': component, 'original_split': splits[0], 'records': len(members),
            'families': sorted({r['family'] for r in members}), 'status': status, 'anchors': unique,
            'matches': dict(matches), 'metadata_uphill_records': sum(r['strategy']['uphill_steps'] > 0 for r in members),
            'record_ids_sha256': digest_json(sorted(r['id'] for r in members))})
    return {'schema': VERSION, 'source_records': len(rows), 'components': result,
            'records_by_status': dict(Counter({status: sum(g['records'] for g in result if g['status'] == status)
                                              for status in sorted({g['status'] for g in result})})),
            'fitting_admitted': 0, 'expression_decodes': 0, 'v3_replays': 0,
            'global_roles_changed': False, 'original_exports_modified': False,
            'limits': ['A clean key match is not complete ancestry/renaming isolation.',
                       'Historical source admission was engineering-only; this audit adds no release certification.']}
