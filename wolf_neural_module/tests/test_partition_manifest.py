import base64
import copy
import gzip
import hashlib
import json

import pytest

from wolfsymb_neural import kernel
from wolfsymb_neural.data import garden_index as gi
from wolfsymb_neural.data import partition_manifest as pm
from wolfsymb_neural.garden.store import GardenStore
from wolfsymb_neural.serialization import canonical_json,digest_json


def garden_fixture(path,expressions=('(x^2-y^2)/(x-y)','x+y'),split='train'):
    family='fixture-family'
    with GardenStore(path) as store:
        nodes=[]
        for text in expressions:
            value=kernel.parse(text); conditions=list(kernel.conditions(value,pm.authored.LIMITS))
            blob=store.blob(base64.b64decode(kernel.encode(value)))
            node=digest_json({'schema':'garden-state/1','expression':blob,'conditions':conditions})
            store.db.execute('INSERT INTO nodes VALUES(?,?,?,?,?,?)',
                             (node,blob,canonical_json(conditions),1,0,canonical_json({'status':'passed','points':8})))
            nodes.append(node)
        store.db.execute('INSERT INTO families VALUES(?,?,?,?,?,?)',
                         (family,'fixture-template',split,'unused',canonical_json({}),'admitted'))
        store.db.execute('INSERT INTO seeds VALUES(?,?,?)',(family,nodes[0],1))
        for ordinal,node in enumerate(nodes[1:]):
            store.db.execute('INSERT INTO edges VALUES(?,?,?,?,?,?,?,?,?)',
                             (str(ordinal),family,nodes[0],node,'{}',1,'{}',0.,1))
        store.db.execute("INSERT INTO meta VALUES('builder_config',?)",(canonical_json({'kernel':kernel.provenance()}),))
        store.db.commit()
    return path


def files(path):
    return {str(p.relative_to(path)):hashlib.sha256(p.read_bytes()).hexdigest() for p in path.rglob('*') if p.is_file()}


def test_full_state_index_preserves_source_and_resumes_across_worker_counts(tmp_path):
    garden=garden_fixture(tmp_path/'garden'); before=files(garden)
    directory=tmp_path/'index'
    first=gi.build_index(garden,directory,workers=1,seconds=1e-9)
    assert not first['complete'] and first['indexed_nodes']==0
    done=gi.build_index(garden,directory,workers=2,seconds=30)
    assert done['complete'] and done['indexed_nodes']==done['total_nodes']==2
    assert done['exact_key_count']==1 and done['kernel_matches_writer']
    assert not done['edge_replay_performed'] and not done['garden_release_certified']
    assert gi.build_index(garden,directory,workers=1,seconds=30)==done
    assert gi.load_index(directory)==done
    assert files(garden)==before


def test_corrupt_cached_blob_and_changed_database_cannot_hide_behind_index(tmp_path):
    garden=garden_fixture(tmp_path/'garden'); directory=tmp_path/'index'
    gi.build_index(garden,directory,workers=1,seconds=30)
    blob=next((garden/'blobs').glob('*')); previous=blob.read_bytes(); blob.write_bytes(b'corrupt')
    with pytest.raises(gi.CorruptGarden): gi.load_index(directory)
    blob.write_bytes(previous)
    with GardenStore(garden) as store:
        store.db.execute("INSERT INTO meta VALUES('modified','yes')"); store.db.commit()
    with pytest.raises(ValueError,match='source changed'): gi.load_index(directory)


def test_all_states_are_scanned_and_inconsistent_family_never_clears_overlap(tmp_path):
    garden=garden_fixture(tmp_path/'garden',('x','y+1'))
    report=gi.build_index(garden,tmp_path/'index',workers=1,seconds=30)
    assert report['indexed_nodes']==2 and not report['complete']
    assert report['inconsistent_family_keys']==['fixture-family']
    assert len(report['families'][0]['state_keys'])==2


def row(ident,seed,ancestry,key):
    return {'id':ident,'family_key':key,'provenance':{'seed_id':seed,'ancestry':ancestry},
            'review':{'human_review':'pending'}}


def policy(rows,*,groups=None,keys=None,gardens=None):
    if gardens is None: gardens=[{'id':'garden-index','families':[],'complete':True,
                                  'kernel_matches_writer':True,'indexed_nodes':1,'total_nodes':1}]
    return pm.make_manifest(rows,candidate_receipt={'records':len(rows)},frozen_receipts=[],
                            groups=groups or {},keys=keys or {},template_groups={},garden_indexes=gardens)


def proposal(manifest,role='unassigned'):
    return {'base_manifest_id':manifest['id'],'assignments':{c['id']:role for c in manifest['components']}}


def test_test_reservation_propagates_transitively_through_ancestry_keys_and_seed():
    rows=[row('a','s1','alpha','key1'),row('b','s2','alpha','key2'),
          row('c','s3','beta','key2'),row('d','s3','gamma','key3')]
    manifest=policy(rows,keys={'key3':[{'source':'frozen','split':'test','match':'equivalence_key'}]})
    assert len(manifest['components'])==1
    component=manifest['components'][0]
    assert component['records']==['a','b','c','d']
    assert component['allowed_assignments']==['regression','excluded','unassigned']
    with pytest.raises(ValueError,match='violates'): pm.validate_proposal(manifest,proposal(manifest,'train'))
    result=pm.validate_proposal(manifest,proposal(manifest,'regression'))
    assert result['assignments_valid'] and not result['release_ready'] and not result['training_admitted']
    with pytest.raises(ValueError,match='admission'): pm.training_records(manifest)


def test_garden_nonroot_keys_and_validation_anchors_restrict_candidates():
    garden={'id':'g','complete':True,'kernel_matches_writer':False,'indexed_nodes':2,'total_nodes':2,
            'families':[{'id':'family','template':'fixture','split':'validation',
                         'root_key':'root','state_keys':['root','nonroot']}]}
    manifest=policy([row('a','s1','alpha','nonroot'),row('b','s2','beta','root')],gardens=[garden])
    assert len(manifest['components'])==1
    assert manifest['summary']['exact_garden_overlapping_records']==2
    assert 'train' not in manifest['components'][0]['allowed_assignments']
    assert 'historical_garden_kernel_differs:g' in manifest['blockers']


def test_aliases_cannot_split_an_old_ancestry_from_new_terminology():
    manifest=policy([row('a','s1','polynomial_products','k1'),row('b','s2','polynomial_representations','k2')],
                    groups={'polynomial_representations':[{'source':'frozen','split':'validation'}],
                            'polynomial_products':[{'source':'frozen','split':'train'}]})
    assert len(manifest['components'])==1
    assert manifest['components'][0]['reasons']==['existing_train_validation_conflict']
    assert 'train' not in manifest['components'][0]['allowed_assignments']


def test_incomplete_index_and_record_level_split_cannot_clear_admission():
    garden={'id':'g','complete':False,'kernel_matches_writer':True,'indexed_nodes':0,'total_nodes':1,'families':[]}
    manifest=policy([row('a','s1','alpha','k')],gardens=[garden])
    assert manifest['summary']['garden_overlap_status']=='inconclusive'
    assert 'train' not in manifest['components'][0]['allowed_assignments']
    bad={'base_manifest_id':manifest['id'],'assignments':{'a':'train'}}
    with pytest.raises(ValueError,match='whole component'): pm.validate_proposal(manifest,bad)
    edited=copy.deepcopy(manifest); edited['training_admitted']=True
    with pytest.raises(ValueError,match='checksum'): pm.validate_proposal(edited,proposal(manifest))


def test_snapshot_and_cache_tampering_is_detected(tmp_path):
    garden=garden_fixture(tmp_path/'garden'); directory=tmp_path/'index'
    gi.build_index(garden,directory,workers=1,seconds=30)
    report=directory/'index.json'; data=json.loads(report.read_text()); data['complete']=False
    report.write_text(json.dumps(data))
    with pytest.raises(gi.CorruptGarden,match='checksum'): gi.load_index(directory)


def test_snapshot_reads_committed_wal_without_touching_live_source(tmp_path):
    garden=garden_fixture(tmp_path/'garden'); directory=tmp_path/'index'; directory.mkdir()
    with GardenStore(garden) as store:
        store.db.execute("INSERT INTO meta VALUES('wal_marker','present')"); store.db.commit()
        before=files(garden)
        snapshot=gi.prepare_snapshot(garden,directory)
        assert any(r['name']=='garden.sqlite-wal' for r in snapshot['source']['files'])
        import sqlite3
        with sqlite3.connect(directory/'snapshot.sqlite') as db:
            assert db.execute("SELECT value FROM meta WHERE key='wal_marker'").fetchone()==('present',)
        assert files(garden)==before


def test_initial_corruption_quarantines_local_index_and_single_writer_is_enforced(tmp_path):
    garden=garden_fixture(tmp_path/'garden'); directory=tmp_path/'index'
    with gi._writer(directory):
        with pytest.raises(ValueError,match='writer'): gi.build_index(garden,directory)
    next((garden/'blobs').glob('*')).write_bytes(b'bad')
    report=gi.build_index(garden,directory,workers=1,seconds=30)
    assert not report['complete'] and report['corrupt_attempts']
    with pytest.raises(gi.CorruptGarden,match='quarantined'): gi.build_index(garden,directory,workers=1)


def test_resigned_manifest_edits_are_rejected_against_sources(monkeypatch,tmp_path):
    selected=pm.SEEDS[:1]; monkeypatch.setattr(pm,'SEEDS',selected)
    candidates=tmp_path/'candidates'; candidates.mkdir()
    (candidates/'identity.json').write_text(json.dumps(pm.authored._identity(1)))
    candidate=pm.authored.check_case('c01',0)
    (candidates/'c01-0.json').write_text(json.dumps(candidate))
    frozen=tmp_path/'frozen'; frozen.mkdir()
    raw=gzip.compress((canonical_json({'split':'test','template':'fixture-template','family_id':candidate['family_key']})+'\n').encode(),mtime=0)
    (frozen/'test.gz').write_bytes(raw)
    manifest={'schema':'benchmark-input-freeze/2','corpus_id':'fixture',
              'identity':{'registry':{'templates':[{'id':'fixture-template','split':'test','relationship_group':'polynomial_products'}]}},
              'shards':{'test':{'path':'test.gz','sha256':hashlib.sha256(raw).hexdigest(),'rows':1}}}
    (frozen/'manifest.json').write_text(json.dumps(manifest))
    garden=garden_fixture(tmp_path/'garden'); index=tmp_path/'index'
    gi.build_index(garden,index,workers=1,seconds=30)
    result=pm.create_manifest(candidates,[frozen],[index])
    path=tmp_path/'partition.json'; path.write_text(json.dumps(result))
    assert pm.validate_saved_proposal(path,proposal(result,'regression'))['assignments_valid']
    forged=copy.deepcopy(result); forged['components'][0]['allowed_assignments'].append('train')
    forged.pop('id'); forged['id']=digest_json(forged); path.write_text(json.dumps(forged))
    with pytest.raises(ValueError,match='source-derived'):
        pm.validate_saved_proposal(path,proposal(forged,'train'))
