"""Metadata-only constructor coverage; ancestry is coarser than mechanism.

No expression decoder, algebra, tensor reader, model or endpoint labels belong
here. Coverage is descriptive and never changes an existing partition.
"""
from collections import defaultdict
from pathlib import Path
import argparse,re
from ..serialization import digest_json

VERSION='constructor-mechanism-coverage/1'


def mechanism(descriptor):
    if not isinstance(descriptor,dict) or any(not isinstance(descriptor.get(k),str) or not descriptor[k]
            for k in ('schema','kind','family','component')):raise ValueError('unresolved constructor mechanism')
    # Degree, coefficients, index and variant are instance/size parameters.
    # Explicit boolean structural flags remain part of the mechanism identity.
    flags=sorted(set(re.findall(r'(?:^|[,: ])([A-Za-z_]+)=(True|False)(?=$|[, ])',descriptor.get('key',''))))
    body={'schema':descriptor['schema'],'kind':descriptor['kind'],'family':descriptor['family'],
        'recipe':descriptor.get('recipe',''),'structural_flags':[list(pair) for pair in flags]}
    body['id']=digest_json(body);return body


def audit(fitting_cases,evaluation_metadata):
    roots=defaultdict(set);by_component=defaultdict(set);descriptors={}
    for case in fitting_cases:
        provenance=case['provenance']
        if (case['split']!='train' or case.get('evaluation_only') or provenance.get('evaluation_only')
                or provenance.get('external_expression_used') is not False):raise ValueError('coverage source must be owned fitting data')
        if case.get('inner_split')=='transfer':raise ValueError('reserved ancestry is not fitting coverage')
        descriptor=provenance['descriptor'];key=mechanism(descriptor)
        if descriptor['component']!=case['component']:raise ValueError('descriptor component differs')
        root=provenance.get('source_root_id') or case['id']
        roots[case['component'],key['id']].add(root);by_component[case['component']].add(key['id']);descriptors[key['id']]=key
    cases=[]
    for row in evaluation_metadata:
        descriptor=row['descriptor'];key=mechanism(descriptor);component=row['component']
        if descriptor['component']!=component:raise ValueError('evaluation descriptor component differs')
        seen=key['id'] in by_component.get(component,set())
        cases.append({'case':row['id'],'component':component,'mechanism':key,
            'seen_component':component in by_component,'seen_mechanism_in_component':seen,
            'matching_fitting_roots':len(roots[component,key['id']]) if seen else 0,
            'scope':'constructor metadata coverage, not expression equivalence or model transfer performance'})
    result={'schema':VERSION,'fitting_mechanisms':[{'component':component,'mechanism':descriptors[k],
        'original_roots':len(roots[component,k])} for component,k in sorted(roots)],
        'cases':cases,'evaluated_metadata_records':len(cases),
        'seen_component_cases':sum(c['seen_component'] for c in cases),
        'seen_mechanism_cases':sum(c['seen_mechanism_in_component'] for c in cases),
        'expression_blobs_opened':False,'labels_or_tensors_opened':False,'partition_changed':False,
        'limits':'Boolean flags and declared recipes distinguish known mechanisms; numeric size coverage and undeclared structural differences require separate checks.'}
    result['id']=digest_json(result);return result


if __name__=='__main__':
    from . import controller_data as D
    from .failure_coverage import _pin
    parser=argparse.ArgumentParser();parser.add_argument('--fit-view',type=Path,required=True)
    parser.add_argument('--cohort',type=Path,required=True);parser.add_argument('--output',type=Path,required=True)
    args=parser.parse_args();view=D._manifest(args.fit_view/'dataset.json');cases=view['cases']
    if 'root_holdout' in view:cases=[c for c in cases if view['root_holdout']['case_roles'][c['id']]=='train']
    _pin(args.output,audit(cases,D._manifest(args.cohort)['cases']))
