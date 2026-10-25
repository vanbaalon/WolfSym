"""Fail-closed teacher and candidate-nomination provenance for transfer studies."""
from ..serialization import digest_json

VERSION='teacher-lineage/1'


def make(partition, sources):
    unique={digest_json(s):s for s in sources}
    body={'schema':VERSION,'inner_partition':partition,'sources':[unique[k] for k in sorted(unique)]}
    body['id']=digest_json(body)
    validate(body)
    return body


def validate(lineage, *, require_clean=False):
    if not isinstance(lineage,dict):raise ValueError('teacher lineage is required')
    body=dict(lineage);ident=body.pop('id',None)
    if (body.get('schema')!=VERSION or digest_json(body)!=ident or not body.get('inner_partition')
            or not body.get('sources') or len(body['sources'])>256):raise ValueError('teacher lineage identity differs')
    seen=set()
    for source in body['sources']:
        if (source.get('kind') not in ('deterministic_b2','legacy_r7') or not isinstance(source.get('path'),str)
                or not 0<len(source['path'])<=4096 or not isinstance(source.get('sha256'),str)
                or len(source['sha256'])!=64 or any(c not in '0123456789abcdef' for c in source['sha256'])
                or digest_json(source) in seen):
            raise ValueError('unresolved teacher source lineage')
        seen.add(digest_json(source))
        if source['kind']=='deterministic_b2' and source.get('checkpoint') is not None:
            raise ValueError('deterministic teacher carries a checkpoint')
        if source['kind']=='legacy_r7' and not source.get('checkpoint'):
            raise ValueError('learned teacher checkpoint is missing')
        if require_clean and source['kind']!='deterministic_b2':
            raise ValueError('clean transfer excludes legacy teacher targets and nominations')
    return lineage


def validate_case(case, *, require_clean=False):
    lineage=case.get('provenance',{}).get('teacher_lineage')
    validate(lineage,require_clean=require_clean)
    if case.get('inner_partition',lineage['inner_partition'])!=lineage['inner_partition']:
        raise ValueError('teacher lineage partition differs')
    return lineage
