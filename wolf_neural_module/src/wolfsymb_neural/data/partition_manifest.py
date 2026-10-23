"""Whole-component partition proposals with conservative external reservations.

This module deliberately has no training-admission switch. A valid partition
proposal is not a reviewed corpus, mathematical certificate or training export.
"""
import argparse
from collections import Counter,defaultdict
import gzip
import hashlib
import json
from pathlib import Path
import sys

from ..serialization import canonical_json,digest_json
from . import authored
from .authored_seeds import SEEDS
from .garden_index import build_index,load_index

SCHEMA='corpus-partition-manifest/1'
ROLES=('train','validation','test','regression','excluded','unassigned')
ALIASES={
    'polynomial_products':{'polynomial_representations'},
    'expanded_rational_identities':{'cancellation_identities'},
    'rational_differentiation':{'derivative_entries'},
    'rational_coefficient_collection':{'polynomial_representations'},
    'rational_generating_series':{'polynomial_representations'},
    'interpolation_divided_differences':{'telescoping','finite_difference'},
    'irreducible_spectra':{'repeated_quadratic','coprime_quadratics'},
}


def _sha(path):
    result=hashlib.sha256()
    with Path(path).open('rb') as stream:
        for block in iter(lambda:stream.read(1<<20),b''): result.update(block)
    return result.hexdigest()


def _load_candidates(directory):
    directory=Path(directory)
    if (directory/'quarantine.json').exists(): raise ValueError('quarantined authored collection')
    identity=json.loads((directory/'identity.json').read_text()); variants=identity['variants']
    if identity!=authored._identity(variants): raise ValueError('authored identity differs from recorded environment')
    rows=[]
    for seed in SEEDS:
        for variant in range(variants):
            row=authored.validate_row(json.loads((directory/f'{seed[0]}-{variant}.json').read_text()),seed[0],variant)
            if row['provenance']['ancestry']!=seed[2]: raise ValueError('authored ancestry differs from its source')
            check=row['checks']
            if not check['kernel']['accepted'] or check['independent_endpoint'].get('status')!='passed' or check['independent_endpoint'].get('points',0)<8:
                raise ValueError('unchecked authored candidate')
            rows.append(row)
    receipt={'directory':str(directory.resolve()),'identity_sha256':digest_json(identity),
             'records_sha256':digest_json(sorted(r['id'] for r in rows)),'records':len(rows)}
    return rows,receipt


def _frozen_indexes(corpora):
    receipts=[]; groups=defaultdict(list); keys=defaultdict(list); template_groups=defaultdict(set)
    for corpus in sorted(map(Path,corpora),key=lambda p:str(p.resolve())):
        manifest=json.loads((corpus/'manifest.json').read_text())
        if manifest['schema'] not in ('benchmark-input-freeze/1','benchmark-input-freeze/2'):
            raise ValueError('unsupported frozen corpus schema')
        corpus_id=manifest['corpus_id']
        for template in manifest['identity']['registry']['templates']:
            record={'source':'frozen','corpus_id':corpus_id,'split':template['split'],
                    'template':template['id'],'ancestry':template['relationship_group']}
            groups[record['ancestry']].append(record)
            template_groups[record['template']].add(record['ancestry'])
        for split,shard in sorted(manifest['shards'].items()):
            path=corpus/shard['path']
            if path.is_symlink() or not path.resolve().is_relative_to(corpus.resolve()): raise ValueError('frozen shard escaped its corpus')
            if _sha(path)!=shard['sha256']: raise ValueError('corrupt frozen shard')
            count=0
            with gzip.open(path,'rt') as stream:
                for line in stream:
                    row=json.loads(line); count+=1
                    if row['split']!=split: raise ValueError('frozen split mismatch')
                    keys[row['family_id']].append({'source':'frozen','corpus_id':corpus_id,
                                                  'split':split,'template':row['template'],'match':'equivalence_key'})
            if count!=shard['rows']: raise ValueError('frozen shard count mismatch')
        receipts.append({'directory':str(corpus.resolve()),'corpus_id':corpus_id,
                         'manifest_sha256':_sha(corpus/'manifest.json')})
    return receipts,groups,keys,template_groups


def _deduplicate(values):
    return [json.loads(k) for k in sorted({canonical_json(v) for v in values})]


def make_manifest(rows,*,candidate_receipt,frozen_receipts,groups,keys,template_groups,garden_indexes):
    """Pure policy engine, also tested against adversarial transitive matches."""
    if len({r['id'] for r in rows})!=len(rows): raise ValueError('duplicate candidate record ids')
    parent={r['id']:r['id'] for r in rows}
    def find(node):
        while parent[node]!=node:
            parent[node]=parent[parent[node]]; node=parent[node]
        return node
    def join(a,b): parent[find(a)]=find(b)
    owners={}; anchors=defaultdict(list); garden_matches=[]; frozen_matches=[]
    # Make aliases transitive, so differently named related collections cannot
    # split solely because their ancestry vocabulary changed between versions.
    ancestry_parent={}
    def ancestry_find(name):
        ancestry_parent.setdefault(name,name)
        while ancestry_parent[name]!=name: name=ancestry_parent[name]
        return name
    for name,aliases in ALIASES.items():
        for alias in sorted(aliases): ancestry_parent[ancestry_find(alias)]=ancestry_find(name)
    external_groups=defaultdict(list)
    for group,records in groups.items(): external_groups[ancestry_find(group)].extend(records)
    for index in garden_indexes:
        for family in index['families']:
            reservation={'source':'garden','index_id':index['id'],'family':family['id'],
                         'template':family['template'],'split':family['split']}
            for key in family['state_keys']:
                garden_matches.append((key,reservation))
            for group in template_groups.get(family['template'],set()):
                external_groups[ancestry_find(group)].append({**reservation,'match':'ancestry'})
    garden_keys=defaultdict(list)
    for key,record in garden_matches: garden_keys[key].append(record)
    for row in sorted(rows,key=lambda r:r['id']):
        ident=row['id']; provenance=row['provenance']; ancestry=ancestry_find(provenance['ancestry'])
        tokens=[('ancestry',ancestry),('seed',provenance['seed_id']),('key',row['family_key'])]
        for token in tokens:
            if token in owners: join(ident,owners[token])
            else: owners[token]=ident
        for record in external_groups.get(ancestry,[]): anchors[ident].append({**record,'match':'ancestry'})
        for record in keys.get(row['family_key'],[]):
            anchors[ident].append(record); frozen_matches.append({'record':ident,**record})
        for record in garden_keys.get(row['family_key'],[]):
            anchors[ident].append({**record,'match':'equivalence_key'})
            # Reaching the same garden family joins candidates even if the
            # stored graph contains inconsistent mathematical key classes.
            token=('garden_family',record['index_id'],record['family'])
            if token in owners: join(ident,owners[token])
            else: owners[token]=ident
    components=defaultdict(list)
    for row in rows: components[find(row['id'])].append(row)
    rendered=[]
    incomplete_overlap=not garden_indexes or any(not i['complete'] for i in garden_indexes)
    for members in components.values():
        ids=sorted(r['id'] for r in members); component_id=digest_json({'members':ids,'schema':SCHEMA})
        reservations=_deduplicate(a for ident in ids for a in anchors[ident])
        splits=sorted({r['split'] for r in reservations}); reasons=[]
        if any(s not in ('train','validation','test') for s in splits):
            allowed=['regression','excluded','unassigned']; reasons.append('unrecognized_external_partition')
        elif 'test' in splits:
            allowed=['regression','excluded','unassigned']; reasons.append('existing_test_lineage_evaluation_only')
        elif len(splits)>1:
            allowed=['regression','excluded','unassigned']; reasons.append('existing_train_validation_conflict')
        elif splits:
            allowed=[splits[0],'regression','excluded','unassigned']; reasons.append('existing_'+splits[0]+'_reservation')
        else:
            allowed=list(ROLES); reasons.append('no_external_reservation_found')
        if incomplete_overlap:
            allowed=['regression','excluded','unassigned']; reasons.append('garden_overlap_incomplete')
        rendered.append({'id':component_id,'records':ids,'seed_ids':sorted({r['provenance']['seed_id'] for r in members}),
                         'ancestries':sorted({r['provenance']['ancestry'] for r in members}),
                         'allowed_assignments':allowed,'reasons':reasons,'external_splits':splits,'reservations':reservations,
                         'human_review_pending':sum(r.get('review',{}).get('human_review')!='passed' for r in members)})
    rendered.sort(key=lambda c:c['id'])
    blockers=['human_and_construction_review_not_admitted','partition_assignments_unassigned','training_admission_not_implemented']
    for index in garden_indexes:
        if not index['complete']: blockers.append('garden_overlap_index_incomplete:'+index['id'])
        if not index['kernel_matches_writer']: blockers.append('historical_garden_kernel_differs:'+index['id'])
    if not garden_indexes: blockers.append('no_garden_index_supplied')
    manifest={'schema':SCHEMA,'candidate':candidate_receipt,'frozen':frozen_receipts,
              'garden_indexes':[{'id':i['id'],'complete':i['complete'],'kernel_matches_writer':i['kernel_matches_writer'],
                                 'indexed_nodes':i['indexed_nodes'],'total_nodes':i['total_nodes']} for i in garden_indexes],
              'components':rendered,'assignments':{c['id']:'unassigned' for c in rendered},
              'summary':{'records':len(rows),'components':len(rendered),
                         'exact_frozen_overlapping_records':len({r['record'] for r in frozen_matches}),
                         'exact_garden_overlapping_records':sum(bool(garden_keys.get(r['family_key'])) for r in rows),
                         'garden_overlap_status':'inconclusive' if incomplete_overlap else 'complete_current_kernel_key_scan',
                         'role_capacity_records':{role:sum(len(c['records']) for c in rendered if role in c['allowed_assignments']) for role in ROLES},
                         'reason_records':dict(Counter(reason for c in rendered for _ in c['records'] for reason in c['reasons']))},
              'blockers':sorted(set(blockers)),'status':'draft_restricted','training_admitted':False,
              'trust':'conservative leakage policy; no graph certificate or corpus release',
              'policy_sha256':_sha(Path(__file__))}
    manifest['id']=digest_json(manifest)
    return manifest


def create_manifest(candidates,corpora,index_directories):
    rows,candidate=_load_candidates(candidates)
    receipts,groups,keys,templates=_frozen_indexes(corpora)
    indexes=[load_index(p) for p in sorted(map(Path,index_directories),key=lambda p:str(p.resolve()))]
    result=make_manifest(rows,candidate_receipt=candidate,frozen_receipts=receipts,
                         groups=groups,keys=keys,template_groups=templates,garden_indexes=indexes)
    body=dict(result); body.pop('id')
    body['reproduction']={'candidates':str(Path(candidates).resolve()),
                          'corpora':sorted(str(Path(p).resolve()) for p in corpora),
                          'garden_indexes':sorted(str(Path(p).resolve()) for p in index_directories)}
    body['id']=digest_json(body)
    return body


def validate_proposal(manifest,proposal):
    """Accept only whole-component assignments; admission remains a separate gate."""
    body=dict(manifest); identity=body.pop('id')
    if digest_json(body)!=identity or manifest['schema']!=SCHEMA: raise ValueError('partition manifest checksum/schema mismatch')
    if manifest['policy_sha256']!=_sha(Path(__file__)): raise ValueError('partition policy changed')
    if proposal.get('base_manifest_id')!=identity: raise ValueError('proposal binds a different manifest')
    assignments=proposal.get('assignments',{})
    expected={c['id'] for c in manifest['components']}
    if set(assignments)!=expected: raise ValueError('assign every whole component exactly once; per-record splits are forbidden')
    counts=Counter()
    for component in manifest['components']:
        role=assignments[component['id']]
        if role not in component['allowed_assignments']: raise ValueError('assignment violates external lineage reservation')
        counts[role]+=len(component['records'])
    return {'schema':'partition-proposal-check/1','base_manifest_id':identity,'assignments_valid':True,
            'records_by_role':dict(counts),'training_admitted':False,'release_ready':False,
            'blockers':manifest['blockers'],'proposal_sha256':digest_json(proposal)}


def validate_saved_proposal(path,proposal):
    manifest=json.loads(Path(path).read_text())
    reproduction=manifest['reproduction']
    expected=create_manifest(reproduction['candidates'],reproduction['corpora'],reproduction['garden_indexes'])
    if manifest!=expected: raise ValueError('manifest differs from its source-derived restrictions')
    return validate_proposal(expected,proposal)


def training_records(*_args,**_kwargs):
    raise ValueError('training admission gate has not passed; partition proposals are not training exports')


def _write_new(path,value):
    path=Path(path); path.parent.mkdir(parents=True,exist_ok=True)
    with path.open('x') as stream: stream.write(json.dumps(value,indent=2)+'\n')


def main(argv=None):
    parser=argparse.ArgumentParser(description=__doc__)
    commands=parser.add_subparsers(dest='command',required=True)
    index=commands.add_parser('index-garden'); index.add_argument('garden',type=Path); index.add_argument('directory',type=Path)
    index.add_argument('--workers',type=int,default=8); index.add_argument('--seconds',type=float,default=300)
    build=commands.add_parser('build'); build.add_argument('candidates',type=Path)
    build.add_argument('--corpus',type=Path,nargs='+',required=True)
    build.add_argument('--garden-index',type=Path,nargs='+',required=True)
    build.add_argument('--output',type=Path,required=True)
    check=commands.add_parser('check-proposal'); check.add_argument('manifest',type=Path); check.add_argument('proposal',type=Path)
    args=parser.parse_args(argv)
    try:
        if args.command=='index-garden':
            result=build_index(args.garden,args.directory,workers=args.workers,seconds=args.seconds)
            print(json.dumps({k:result[k] for k in ('id','indexed_nodes','total_nodes','complete','kernel_matches_writer')}))
            return 0 if result['complete'] else 2
        if args.command=='build':
            result=create_manifest(args.candidates,args.corpus,args.garden_index); _write_new(args.output,result)
            print(json.dumps({'id':result['id'],'summary':result['summary'],'blockers':result['blockers']}))
        else:
            result=validate_saved_proposal(args.manifest,json.loads(args.proposal.read_text()))
            print(json.dumps(result,indent=2))
        return 0
    except (ValueError,OSError) as error:
        print(f'partition audit: {error}',file=sys.stderr); return 2


if __name__=='__main__': raise SystemExit(main())
