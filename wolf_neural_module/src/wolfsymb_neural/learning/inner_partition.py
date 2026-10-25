"""Metadata-only ancestry closure for an inner split of existing global TRAIN.

No expression decoder, tensor loader, algebra, model or notebook reader belongs
here. The source registry is closed: adding a collection needs another overlap
audit against the frozen assignment, never a post-outcome repartition.
"""
from collections import defaultdict
import hashlib

from ..serialization import digest_json

VERSION = 'inner-train-ancestry/1'
SALT = 'round19-inner-v1:'


def _name(value):
    if not isinstance(value, str) or not value or len(value) > 256:
        raise ValueError('invalid ancestry identifier')
    return value


def _links(row, families):
    """Only full-state identities and explicit inheritance, never subtrees."""
    provenance = row['provenance']; component = _name(row['component'])
    tokens = {('component', component), ('record', _name(row['id']))}
    descriptor = provenance.get('descriptor', {})
    if descriptor.get('component'):
        tokens.add(('component', _name(descriptor['component'])))
    for key in ('ancestry',):
        if provenance.get(key): tokens.add((key, _name(provenance[key])))
    for key in ('student_root_id', 'source_root_id', 'candidate_context_parent'):
        if provenance.get(key): tokens.add(('record', _name(provenance[key])))
    if row.get('root'): tokens.add(('state', _name(row['root'])))
    if provenance.get('source_state'): tokens.add(('state', _name(provenance['source_state'])))
    for key in ('student_state_digest',):
        if provenance.get(key): tokens.add(('expression', _name(provenance[key])))
    context = row.get('candidate_context')
    if context: tokens.add(('expression', _name(context['source'])))
    for segment in provenance.get('student_segments', ()):
        tokens.add(('expression', _name(segment['source_digest'])))
        for step in segment['trace']:
            tokens.add(('expression', _name(step['action']['source'])))
            tokens.add(('expression', _name(step['after'])))
    family_ids = {row['family']} if row.get('family') else set()
    if provenance.get('source_family'): family_ids.add(provenance['source_family'])
    splits = {row['split']}; reasons = set()
    if row.get('evaluation_only') or provenance.get('external_expression_used') is not False:
        reasons.add('evaluation_only_or_unconfirmed_provenance')
    for family_id in family_ids:
        family_id = _name(family_id)
        if family_id not in families: raise ValueError('missing referenced garden family')
        family = families[family_id]
        tokens.add(('family', family_id)); tokens.add(('canonical', _name(family['canonical'])))
        splits.add(family['split'])
        if family['status'] != 'admitted': reasons.add('unadmitted_garden_family')
        meta = family['provenance']
        if meta.get('component'): tokens.add(('component', _name(meta['component'])))
        if meta.get('seed_id'): tokens.add(('record', _name(meta['seed_id'])))
        if meta.get('root_digest'): tokens.add(('expression', _name(meta['root_digest'])))
    return tokens, splits, reasons


def freeze(rows, families, *, identity, minimum_fit=6, minimum_transfer=4):
    """Close all links before hashing canonical component names into roles."""
    if (type(minimum_fit) is not int or minimum_fit < 1 or
            type(minimum_transfer) is not int or minimum_transfer < 1):
        raise ValueError('inner partition component minima')
    if not rows or len(rows) > 100000 or len({r['id'] for r in rows}) != len(rows):
        raise ValueError('empty, oversized or duplicate source registry')
    parent = list(range(len(rows)))

    def find(i):
        while parent[i] != i:
            parent[i] = parent[parent[i]]; i = parent[i]
        return i

    owners = {}; prepared = []
    for i, row in enumerate(rows):
        if row['split'] not in ('train', 'validation', 'test', 'excluded'):
            raise ValueError('unrecognized global partition')
        links, splits, reasons = _links(row, families); prepared.append((links, splits, reasons))
        for token in sorted(links):
            if token in owners: parent[find(i)] = find(owners[token])
            else: owners[token] = i
    groups = defaultdict(list)
    for i in range(len(rows)): groups[find(i)].append(i)
    rendered = []
    for indices in groups.values():
        components = sorted({r[1] for i in indices for r in prepared[i][0] if r[0] == 'component'})
        splits = sorted({s for i in indices for s in prepared[i][1]})
        reasons = {s for i in indices for s in prepared[i][2]}
        eligible = splits == ['train'] and not reasons
        if 'train' in splits and splits != ['train']: reasons.add('crosses_global_partition')
        if 'train' not in splits: reasons.add('outside_global_train')
        canonical = components[0]
        rendered.append({'canonical_component': canonical, 'members': components,
            'global_splits': splits, 'records': len(indices),
            'record_ids': sorted(rows[i]['id'] for i in indices),
            'record_ids_sha256': digest_json(sorted(rows[i]['id'] for i in indices)),
            'eligible': eligible, 'excluded_reasons': sorted(reasons),
            'assignment_hash': hashlib.sha256((SALT+canonical).encode()).hexdigest(),
            'inner_split': 'pending' if eligible else 'excluded'})
    eligible = sorted((g for g in rendered if g['eligible']), key=lambda g: (g['assignment_hash'], g['canonical_component']))
    transfer_count = len(eligible)//4  # Fixed before outcomes; no coverage-based reshuffle.
    for i, group in enumerate(eligible): group['inner_split'] = 'transfer' if i < transfer_count else 'fit'
    body = {'schema': VERSION, 'identity': identity, 'salt': SALT,
        'canonical_component_policy': 'lexicographically smallest linked declared component',
        'assignment_policy': 'lowest floor(N/4) assignment hashes transfer; remainder fit',
        'groups': sorted(rendered, key=lambda g: g['canonical_component']),
        'source_records': len(rows), 'closure_token_count': len(owners),
        'eligible_components': len(eligible), 'fit_components': len(eligible)-transfer_count,
        'transfer_components': transfer_count,
        'minimum_fit': minimum_fit, 'minimum_transfer': minimum_transfer,
        'coverage_gate_passed': len(eligible)-transfer_count >= minimum_fit and transfer_count >= minimum_transfer,
        'new_sources_admitted': False, 'expression_blobs_opened': False,
        'labels_or_tensors_opened': False, 'frozen_test_access': False}
    body['id'] = digest_json(body)
    return body


def validate(manifest):
    body = dict(manifest); ident = body.pop('id')
    if body['schema'] != VERSION or body['salt'] != SALT or digest_json(body) != ident:
        raise ValueError('inner partition identity differs')
    eligible = sorted((g for g in body['groups'] if g['eligible']), key=lambda g: (g['assignment_hash'], g['canonical_component']))
    seen = set()
    for g in body['groups']:
        if not g['members'] or g['members'] != sorted(set(g['members'])) or g['canonical_component'] != g['members'][0]:
            raise ValueError('invalid ancestry closure members')
        if (g['record_ids'] != sorted(set(g['record_ids'])) or len(g['record_ids']) != g['records']
                or digest_json(g['record_ids']) != g['record_ids_sha256']):
            raise ValueError('ancestry source registry differs')
        if any(c in seen for c in g['members']): raise ValueError('component assigned twice')
        seen.update(g['members'])
        if hashlib.sha256((SALT+g['canonical_component']).encode()).hexdigest() != g['assignment_hash']:
            raise ValueError('component assignment hash differs')
        if g['eligible'] != (g['global_splits'] == ['train'] and not g['excluded_reasons']):
            raise ValueError('inconsistent global ancestry exclusion')
        if not g['eligible'] and g['inner_split'] != 'excluded': raise ValueError('reserved ancestry admitted')
    n = len(eligible); transfer = n//4
    for i, g in enumerate(eligible):
        if g['inner_split'] != ('transfer' if i < transfer else 'fit'): raise ValueError('post-outcome partition change')
    if (body['eligible_components'] != n or body['fit_components'] != n-transfer or body['transfer_components'] != transfer
            or body['coverage_gate_passed'] != (n-transfer >= body['minimum_fit'] and transfer >= body['minimum_transfer'])):
        raise ValueError('partition coverage differs')
    return manifest


def role(row, manifest):
    """Retain global split=train; inner transfer must never enter a fit batch."""
    validate(manifest)
    if row['split'] != 'train' or row.get('evaluation_only') or row['provenance'].get('external_expression_used') is not False:
        raise ValueError('only confirmed owned global TRAIN can have an inner role')
    matches = [g for g in manifest['groups'] if row['component'] in g['members']]
    if len(matches) != 1 or matches[0]['inner_split'] == 'excluded':
        raise ValueError('unregistered or excluded ancestry')
    descriptor = row['provenance'].get('descriptor', {})
    if descriptor.get('component', row['component']) not in matches[0]['members']:
        raise ValueError('new ancestry link requires overlap audit')
    anchors = {row['id']} | {row['provenance'][k] for k in (
        'source_root_id', 'student_root_id', 'candidate_context_parent') if row['provenance'].get(k)}
    registered = {ident: g['canonical_component'] for g in manifest['groups'] for ident in g['record_ids']}
    found = {registered[a] for a in anchors if a in registered}
    if found != {matches[0]['canonical_component']}:
        raise ValueError('new or conflicting parent requires ancestry admission')
    return matches[0]['inner_split']


def select(rows, manifest, inner_split):
    if inner_split not in ('fit', 'transfer'): raise ValueError('unknown inner role')
    validate(manifest)
    if not manifest['coverage_gate_passed']: raise ValueError('inner partition coverage gate failed')
    return [{**r, 'inner_partition': manifest['id'], 'inner_split': inner_split}
            for r in rows if role(r, manifest) == inner_split]
