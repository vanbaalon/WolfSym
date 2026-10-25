"""Root-disjoint diagnostic folds inside frozen fit ancestry; global roles stay put."""
from collections import defaultdict
import hashlib
import numpy as np

from ..serialization import digest_json
from . import inner_partition as P, teacher_lineage as L

VERSION='fit-root-holdout/1'
SALT='round20-fit-root-v1:'


def freeze(cases, partition):
    P.validate(partition);roots=defaultdict(list)
    for case in cases:
        if P.role(case,partition)!='fit':raise ValueError('diagnostic folds require frozen fit ancestry')
        lineage=L.validate_case(case,require_clean=True)
        if lineage['inner_partition']!=partition['id']:raise ValueError('teacher partition differs')
        parent=case['provenance'].get('source_root_id')
        if not parent:raise ValueError('missing mathematical root parent')
        roots[parent].append(case)
    if len(roots)<4:raise ValueError('too few diagnostic roots')
    ordered=sorted(roots,key=lambda root:hashlib.sha256((SALT+root).encode()).hexdigest())
    held=set(ordered[:len(ordered)//4]);owners={};states={}
    for root,rows in roots.items():
        components={r['component'] for r in rows}
        if len(components)!=1:raise ValueError('root crosses ancestry groups')
        role='validation' if root in held else 'train'
        for row in rows:
            if row['id'] in owners:raise ValueError('duplicate diagnostic case')
            owners[row['id']]=role
            state=row.get('path_context',{}).get('source')
            if state and states.setdefault(state,role)!=role:raise ValueError('full state crosses root holdout')
    body={'schema':VERSION,'salt':SALT,'inner_partition':partition['id'],
        'roots':{root:('validation' if root in held else 'train') for root in sorted(roots)},
        'case_roles':owners,'source_cases':digest_json(sorted(owners)),
        'scope':'root-instance diagnostic within fit ancestry; not independent template transfer',
        'global_splits_preserved':True}
    body['id']=digest_json(body)
    return body


def apply(data, manifest):
    """Make local array folds without changing a case's original split=train."""
    fold=manifest['root_holdout'];body=dict(fold);ident=body.pop('id')
    if digest_json(body)!=ident or body['schema']!=VERSION or body['salt']!=SALT:
        raise ValueError('diagnostic root partition identity differs')
    roots=sorted(body['roots'],key=lambda r:hashlib.sha256((SALT+r).encode()).hexdigest())
    expected={r:('validation' if i<len(roots)//4 else 'train') for i,r in enumerate(roots)}
    if body['roots']!=expected:raise ValueError('diagnostic root holdout changed')
    if set(data)!= {'train'} or any(c['split']!='train' for c in manifest['cases']):
        raise ValueError('root holdouts cannot import outer validation')
    if digest_json(sorted(c['id'] for c in manifest['cases']))!=body['source_cases']:
        raise ValueError('root holdout source registry differs')
    cases={role:[] for role in ('train','validation')};indices={role:[] for role in cases};ordinal=0
    for row in manifest['cases']:
        L.validate_case(row,require_clean=True)
        root=row['provenance']['source_root_id'];role=body['roots'][root]
        if body['case_roles'].get(row['id'])!=role:raise ValueError('prefix crossed mathematical root fold')
        if 'tensors' not in row:continue
        cases[role].append(row);indices[role].append(ordinal);ordinal+=1
    if ordinal!=len(data['train']['x']):raise ValueError('diagnostic array correspondence')
    return {role:{k:v[np.array(indices[role],dtype=int)] for k,v in data['train'].items()} for role in cases},cases
