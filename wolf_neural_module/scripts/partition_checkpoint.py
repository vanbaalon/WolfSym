"""Bind the read-only garden scan, restricted manifest and validation evidence."""
from datetime import datetime,timezone
import hashlib
import json
from pathlib import Path

from wolfsymb_neural.data.garden_index import load_index
from wolfsymb_neural.data.partition_manifest import create_manifest,validate_saved_proposal

ROOT=Path(__file__).resolve().parents[1]


def sha(path): return hashlib.sha256(path.read_bytes()).hexdigest()


def main():
    index=load_index(ROOT/'local/garden-overlap-index-v1')
    manifest_path=ROOT/'reports/authored_partitions_v1.json'
    manifest=json.loads(manifest_path.read_text())
    source=manifest['reproduction']
    assert manifest==create_manifest(source['candidates'],source['corpora'],source['garden_indexes'])
    proposal_path=ROOT/'local/authored-partition-proposal-v1.json'
    proposal=json.loads(proposal_path.read_text())
    checked=validate_saved_proposal(manifest_path,proposal)
    assert checked==json.loads((ROOT/'reports/authored_partition_proposal_v1.json').read_text())
    assert checked['assignments_valid'] and not checked['release_ready'] and not checked['training_admitted']
    authored=json.loads((ROOT/'reports/authored_500.json').read_text())
    for name,digest in authored['identity']['sources'].items():
        assert sha(ROOT/'src/wolfsymb_neural'/name)==digest
    native=json.loads((ROOT/'reports/goal_boundary_checkpoint.json').read_text())
    cpp={name:digest for name,digest in native['source_sha256'].items() if name.startswith('cpp/')}
    assert all(sha(ROOT/name)==digest for name,digest in cpp.items())
    validations={}
    for mode in ('on','off'):
        path=ROOT/f'local/partition-tests-{mode}.txt'; output=path.read_text()
        assert 'passed' in output and 'failed' not in output
        validations[mode]={'summary':output.splitlines()[-1],'stdout_sha256':sha(path),
                           'scope':'combined module and archived f0c4765 parent Python tests; isolated goal14 wheel'}
    new_files=('src/wolfsymb_neural/data/garden_index.py','src/wolfsymb_neural/data/partition_manifest.py',
               'tests/test_partition_manifest.py','scripts/partition_checkpoint.py')
    report={'schema':'partition-checkpoint/1','created_utc':datetime.now(timezone.utc).isoformat(),
            'garden_index':{'id':index['id'],'source':index['identity']['snapshot']['source'],
                            'snapshot_sha256':index['identity']['snapshot']['snapshot_sha256'],
                            'indexed_nodes':index['indexed_nodes'],'total_nodes':index['total_nodes'],
                            'families':len(index['families']),'complete':index['complete'],
                            'kernel_matches_writer':index['kernel_matches_writer'],
                            'corrupt_attempts':index['corrupt_attempts'],'unresolved_nodes':index['unresolved_nodes'],
                            'inconsistent_family_keys':index['inconsistent_family_keys'],
                            'edge_replay_performed':False,'garden_release_certified':False},
            'manifest':{'path':str(manifest_path.relative_to(ROOT)),'sha256':sha(manifest_path),'id':manifest['id'],
                        'summary':manifest['summary'],'blockers':manifest['blockers']},
            'proposal_check':checked,'source_sha256':{p:sha(ROOT/p) for p in new_files},
            'code_validation':validations,'authored_generation_sources_unchanged':True,'native_runtime_sources_unchanged':True,
            'new_native_build_or_sanitizer_claim':False,'new_examples_generated':0,
            'training_admitted':False,'passed_engineering_checks':True}
    (ROOT/'reports/partition_checkpoint.json').write_text(json.dumps(report,indent=2)+'\n')
    print(json.dumps({'indexed_nodes':index['indexed_nodes'],'complete':index['complete'],
                      'manifest_components':manifest['summary']['components'],'assignments_valid':checked['assignments_valid'],
                      'training_admitted':False,'tests':{k:v['summary'] for k,v in validations.items()}}))


if __name__=='__main__': main()
