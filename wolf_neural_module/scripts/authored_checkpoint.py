"""Summarize checked staging and source-lineage restrictions; never promote data."""
from collections import Counter,defaultdict
from datetime import datetime,timezone
import hashlib
import gzip
import json
from pathlib import Path

from wolfsymb_neural.data import authored
from wolfsymb_neural.data.authored_seeds import SEEDS
from wolfsymb_neural.serialization import canonical_json,digest_json

ROOT=Path(__file__).resolve().parents[1]
CORPORA=[ROOT/'local/benchmark-candidate-v3',ROOT/'local/benchmark-coverage-v2-r2']

# Conservative correspondence with the older registry's terminology. It is a
# review restriction, not a claim that these tasks are independent constructions.
ALIASES={
    'polynomial_products':{'polynomial_representations'},
    'expanded_rational_identities':{'cancellation_identities'},
    'rational_differentiation':{'derivative_entries'},
    'rational_coefficient_collection':{'polynomial_representations'},
    'rational_generating_series':{'polynomial_representations'},
    'interpolation_divided_differences':{'telescoping','finite_difference'},
    'irreducible_spectra':{'repeated_quadratic','coprime_quadratics'},
}


def main():
    directory=ROOT/'local/authored-500-candidate-v4'
    pilot=ROOT/'local/authored-review-50-v4'
    assert json.loads((directory/'identity.json').read_text())==authored._identity(10)
    assert json.loads((pilot/'identity.json').read_text())==authored._identity(1)
    summary=authored.summarize(directory,10)
    pilot_summary=authored.summarize(pilot,1)
    assert summary['complete'] and summary['primary_size_quotas_met']
    assert summary['distinct_input_structures']==500
    assert not (directory/'quarantine.json').exists()
    overlap=authored.audit_overlap(directory,CORPORA)
    rows=[]
    for seed in SEEDS:
        for variant in range(10):
            rows.append(authored.validate_row(json.loads((directory/f'{seed[0]}-{variant}.json').read_text()),seed[0],variant))
    groups=defaultdict(list)
    for corpus in CORPORA:
        manifest=json.loads((corpus/'manifest.json').read_text())
        for template in manifest['identity']['registry']['templates']:
            groups[template['relationship_group']].append({'corpus_id':manifest['corpus_id'],
                                                           'split':template['split'],'template':template['id']})
    restrictions=[]
    for seed in SEEDS:
        ancestry=seed[2]; names={ancestry}|ALIASES.get(ancestry,set())
        matches=[{'relationship_group':name,**entry} for name in sorted(names) for entry in groups[name]]
        if matches:
            restrictions.append({'seed_id':seed[0],'ancestry':ancestry,'matches':matches,
                                 'contains_frozen_test_lineage':any(m['split']=='test' for m in matches)})
    parent={s[0]:s[0] for s in SEEDS}
    def find(x):
        while parent[x]!=x: x=parent[x]
        return x
    def join(a,b): parent[find(a)]=find(b)
    ancestry_owner={}
    for seed in SEEDS:
        join(seed[0],ancestry_owner.setdefault(seed[2],seed[0]))
    for seeds in summary['within_collection_family_links']:
        for ident in seeds[1:]: join(seeds[0],ident)
    components=defaultdict(list)
    for seed in SEEDS: components[find(seed[0])].append(seed[0])
    checks=Counter(r['checks']['independent_endpoint']['status'] for r in rows)
    assert checks=={'passed':500} and all(r['checks']['kernel']['accepted'] for r in rows)
    raw=''.join(canonical_json(r)+'\n' for r in rows).encode()
    packed=gzip.compress(raw,mtime=0)
    export_sha=hashlib.sha256(packed).hexdigest()
    export=directory/f'candidates-{export_sha}.jsonl.gz'
    if export.exists(): assert export.read_bytes()==packed
    else: export.write_bytes(packed)
    validations={}
    for mode in ('on','off'):
        path=ROOT/f'local/authored-tests-{mode}.txt'
        output=path.read_text()
        assert 'failed' not in output and 'passed' in output
        validations[mode]={'stdout_sha256':hashlib.sha256(path.read_bytes()).hexdigest(),
                           'summary':output.splitlines()[-1],
                           'scope':'combined module and archived f0c4765 parent Python regressions with isolated goal14 wheel'}
    report={'schema':'authored-checkpoint/1','created_utc':datetime.now(timezone.utc).isoformat(),
            'summary':summary,'pilot':pilot_summary,'overlap':overlap,'ancestry_restrictions':restrictions,
            'conservative_ancestry_components':sorted(components.values()),
            'conservative_ancestry_component_count':len(components),'independent_endpoint_checks':dict(checks),
            'frozen_test_lineage_seeds':[r['seed_id'] for r in restrictions if r['contains_frozen_test_lineage']],
            'record_set_sha256':digest_json(sorted(r['id'] for r in rows)),
            'export':{'path':str(export.relative_to(ROOT)),'sha256':export_sha,'rows':len(rows),
                      'purpose':'authored_engineering_only'},'code_validation':validations,
            'identity':json.loads((directory/'identity.json').read_text()),
            'source_sha256':{str(p.relative_to(ROOT)):hashlib.sha256(p.read_bytes()).hexdigest()
                             for p in (Path(__file__),ROOT/'src/wolfsymb_neural/cli.py',ROOT/'tests/test_authored.py')},
            'passed_engineering_checks':True,'training_admitted':0,'partition_release_gate':'not_passed',
            'human_review':'pending','garden_overlap_audit':'pending','global_optimality':'not_claimed',
            'scope':'assistant-authored literals plus disclosed scripted construction variants; source hashes pinned; no public/private research expressions copied'}
    (ROOT/'reports/authored_500.json').write_text(json.dumps(report,indent=2)+'\n')
    print(json.dumps({'records':len(rows),'independent_checks':checks,'exact_key_overlaps':overlap['overlapping_records'],
                      'conservative_ancestry_components':len(components),'test_lineage_seeds':report['frozen_test_lineage_seeds']}))


if __name__=='__main__': main()
