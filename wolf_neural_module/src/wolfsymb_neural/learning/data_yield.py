"""Measure original TRAIN source yield; graph counts are not independent samples."""
import json
from pathlib import Path
import time

import numpy as np

from .. import kernel
from ..serialization import digest_json, load_json
from ..garden.store import GardenStore
from . import controller_data as D
from .checkpoint import atomic, sha, read_tensors
from .search_diagnostics import GraphArchive, best_path

VERSION = 'train-source-yield/1'


def panel_metrics(arrays):
    known = arrays['mask'] > 0
    values = arrays['ns2_benefit'][known]
    if not np.isfinite(values).all():
        raise ValueError('nonfinite known label')
    informative = int(len(values) >= 2 and float(np.ptp(values)) > .001)
    return {'known_actions': int(known.sum()), 'panel_slots': len(known),
            'informative_panels': informative,
            'known_multistep_actions': int(np.sum(arrays['steps'][known] > 1)),
            'censored_cost_actions': int(np.sum(arrays['censored'] > 0))}


def _selected(dataset, constructor, case_ids=None):
    _, manifest = D.load(dataset)
    if case_ids is None:
        rows = [r for r in manifest['cases'] if r.get('provenance', {}).get('constructor_version') == constructor
                and not r['provenance'].get('student_segments')]
    else:
        requested=set(case_ids)
        rows=[r for r in manifest['cases'] if r['id'] in requested]
        if len(rows)!=len(requested) or any(r.get('provenance',{}).get('constructor_version')!=constructor for r in rows):
            raise ValueError('acquired case identity/constructor differs')
    if not rows: raise ValueError('no source rows for this constructor version')
    if any(r['split'] != 'train' or r.get('evaluation_only')
           or r['provenance'].get('external_expression_used') is not False for r in rows):
        raise ValueError('source yield accepts original TRAIN inputs only')
    return manifest, rows


def _database_keys(archive, families):
    # Bind the scoped SQL content, including WAL-visible changes. Physical file
    # checksums depend on unrelated families and SQLite checkpoint timing.
    result = {}
    for family in families:
        result[family] = digest_json({
            'family': archive.db.execute('SELECT * FROM families WHERE id=?',(family,)).fetchall(),
            'seed': archive.db.execute('SELECT * FROM seeds WHERE family=?',(family,)).fetchall(),
            'edges': archive.db.execute('SELECT * FROM edges WHERE family=? ORDER BY id',(family,)).fetchall(),
            'nodes': archive.db.execute('SELECT * FROM nodes WHERE id IN (SELECT source FROM edges WHERE family=? UNION SELECT target FROM edges WHERE family=? UNION SELECT root FROM seeds WHERE family=?) ORDER BY id',(family,family,family)).fetchall()})
    return result


def summarize(dataset, output, *, constructor):
    dataset, output = Path(dataset), Path(output)
    manifest, rows = _selected(dataset, constructor)
    records = []
    with GraphArchive(manifest['garden_directory']) as archive:
        for row in rows:
            record = {'id': row['id'], 'recipe': row['provenance']['descriptor']['recipe'],
                      'component': row['component'], 'teacher_cpu_seconds': row['teacher_cpu_seconds'],
                      'admitted_panels': int('tensors' in row), 'unresolved_panels': int('unresolved' in row),
                      'duplicate_panels': int(row.get('duplicate', False))}
            if 'tensors' in row:
                path = Path(row.get('artifact_directory', dataset))/'cases'/(row['id']+'.safetensors')
                arrays = read_tensors(path, row['tensors']['shapes'])
                record.update(panel_metrics(arrays))
                graph = archive.graph(row['family'])
                chosen = best_path(row['root'], graph['edges'], graph['costs'], 8)
                costs = [graph['costs'][row['root']], *[graph['costs'][e['target']] for e in chosen['path']]]
                before = costs[0]
                record.update({'root_leaves': before, 'best_observed_leaves': chosen['cost'],
                               'best_path_steps': len(chosen['path']),
                               'multistep_paths': int(len(chosen['path']) > 1),
                               'paths_with_growth': int(any(b > a for a, b in zip(costs, costs[1:]))),
                               'paths_above_root': int(max(costs) > before),
                               'observed_nodes': len(graph['costs']), 'observed_edges': len(graph['edges']),
                               'path_action_ids': [e['action'].id for e in chosen['path']],
                               'timing_censored_branches': sum(o['status'] == 'timing_censored' for o in row['observations'])})
            records.append(record)
    fields = ('admitted_panels', 'unresolved_panels', 'duplicate_panels', 'informative_panels',
              'known_actions', 'panel_slots', 'known_multistep_actions', 'censored_cost_actions',
              'multistep_paths', 'paths_with_growth', 'paths_above_root', 'timing_censored_branches')
    def aggregate(group):
        total = {k: sum(r.get(k, 0) for r in group) for k in fields}
        cpu = sum(r['teacher_cpu_seconds'] for r in group)
        leaves = [r['root_leaves'] for r in group if 'root_leaves' in r]
        return {'requested_roots': len(group), **total, 'teacher_cpu_seconds': cpu,
                'informative_panels_per_teacher_cpu_hour': total['informative_panels']*3600/cpu if cpu else None,
                'known_action_fraction': total['known_actions']/total['panel_slots'] if total['panel_slots'] else None,
                'root_leaf_quantiles': np.quantile(leaves, [0, .5, 1]).tolist() if leaves else None,
                'max_best_path_steps': max((r.get('best_path_steps', 0) for r in group), default=0)}
    result = {'schema': VERSION, 'dataset_id': manifest['id'], 'dataset_sha256': sha(dataset/'dataset.json'),
              'source_sha256': sha(__file__), 'constructor': constructor, 'total': aggregate(records),
              'by_recipe': {name: aggregate([r for r in records if r['recipe'] == name])
                            for name in sorted({r['recipe'] for r in records})},
              'existing_ancestry_components': sorted({r['component'] for r in records}),
              'new_independent_ancestry_claimed': False, 'records': records,
              'label_scope': 'feasible best-known continuations; masked unknown alternatives',
              'path_scope': 'minimum LeafCount then shortest observed path within eight actions',
              'cpu_scope': 'all requested teacher jobs, including unresolved and duplicate results; excludes staging/audit',
              'frozen_expression_shards_opened': False, 'production_promoted': False}
    atomic(output, (json.dumps(result, indent=2)+'\n').encode())
    return result


def audit(dataset, output, *, constructor, seconds=900, case_ids=None):
    """Resume per checked family; shared-graph changes invalidate the checkpoint."""
    if not 0 < seconds <= 3600: raise ValueError('one-hour audit bound')
    dataset, output = Path(dataset), Path(output); started = time.monotonic()
    manifest, rows = _selected(dataset, constructor,case_ids)
    families = sorted({r['family'] for r in rows if 'tensors' in r})
    from ..data import owned_staging
    garden = Path(manifest['garden_directory'])
    with GraphArchive(manifest['garden_directory']) as archive:
        graphs = {fid: archive.graph(fid) for fid in families}
        graph_keys = {fid: digest_json(sorted(e['id'] for e in graph['edges'])) for fid,graph in graphs.items()}
        nodes = {n for graph in graphs.values() for n in graph['costs']}
        blobs = {archive.db.execute('SELECT blob FROM nodes WHERE id=?',(n,)).fetchone()[0] for n in nodes}
        database_keys = _database_keys(archive, families)
    artifact_keys = {str(garden/'blobs'/(blob+'.cbor.gz')):sha(garden/'blobs'/(blob+'.cbor.gz')) for blob in sorted(blobs)}
    identity = {'schema': VERSION+'/audit', 'dataset_sha256': sha(dataset/'dataset.json'),
                'sources': {'data_yield.py': sha(__file__), 'controller_data.py': sha(D.__file__)},
                'constructor_sources':{p:sha(owned_staging.ROOT/p) for p in owned_staging.SOURCES},
                'kernel': kernel.provenance(), 'family_edge_keys': graph_keys, 'constructor': constructor,
                'artifacts':artifact_keys,'scoped_database_keys':database_keys,
                'selected_case_ids':sorted(case_ids) if case_ids is not None else None}
    progress = output.with_suffix('.progress.json')
    saved = load_json(progress) if progress.exists() else {'identity': identity, 'families': {}}
    if saved['identity'] != identity: raise ValueError('audit source/graph identity changed; choose a new output')
    def deadline():
        if time.monotonic()-started >= seconds: raise TimeoutError('source audit checkpointed')
    with GardenStore(manifest['garden_directory']) as store:
        for family in families:
            if family in saved['families']: continue
            try:
                deadline()
                provenance = json.loads(store.db.execute('SELECT provenance FROM families WHERE id=?', (family,)).fetchone()[0])
                with kernel.ws.time_limit(max(.001, seconds-(time.monotonic()-started))):
                    count = D.audit_family(store, family, provenance, deadline)
            except (TimeoutError, kernel.ws.errors.TimeBudgetExceeded):
                atomic(progress, (json.dumps(saved, indent=2)+'\n').encode())
                return {'status': 'checkpointed', 'families': len(saved['families']), 'total': len(families)}
            saved['families'][family] = count
            atomic(progress, (json.dumps(saved, indent=2)+'\n').encode())
            print(json.dumps({'audited_families': len(saved['families']), 'total': len(families)}), flush=True)
    if any(sha(path)!=key for path,key in artifact_keys.items()):raise ValueError('garden changed during audit; no release')
    with GraphArchive(garden) as archive:
        if _database_keys(archive,families)!=database_keys:raise ValueError('garden changed during audit; no release')
    result = {'schema': identity['schema'], 'status': 'complete', 'identity': identity,
              'regenerated_families': len(families), 'replayed_edges': sum(saved['families'].values()),
              'scope': 'selected constructor families only; not a full shared-garden re-audit'}
    atomic(output, (json.dumps(result, indent=2)+'\n').encode()); return result
