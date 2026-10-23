from dataclasses import asdict
import json
import sqlite3

import pytest

from wolfsymb_neural import kernel
from wolfsymb_neural.check import verify
from wolfsymb_neural.data import benchmark_corpus_v2 as corpus
from wolfsymb_neural.data.benchmark_v2 import (
    REGISTRY, STRATA, construct, registry_manifest, sized_construction,
)
from wolfsymb_neural.errors import VerificationError
from wolfsymb_neural.measures import leaf_count


def test_partitions_keep_construction_lineage_and_cover_each_source_category():
    manifest=registry_manifest()
    assert manifest['split_counts']=={'train':18,'validation':6,'test':6}
    assert all(count>0 for counts in manifest['category_counts'].values() for count in counts.values())
    owners={}
    for entry in REGISTRY.values():
        assert owners.setdefault(entry['relationship_group'],entry['split'])==entry['split']


@pytest.mark.parametrize('template',REGISTRY)
@pytest.mark.parametrize('stratum',range(3))
def test_all_constructors_reach_the_three_size_strata(template,stratum):
    with kernel.ws.time_limit(10):
        expr,size=sized_construction(template,123,stratum)
        lower,upper=STRATA[stratum]
        assert lower<=leaf_count(expr)<=upper
        if 'reference_cbor' in size:
            assert verify(expr,kernel.decode(size['reference_cbor'])).accepted
        if REGISTRY[template]['category']=='natural_swell':
            assert size['provenance']['operation']!='legacy_coordinate_map/1'
            if 'source_cbor' in size['provenance']:
                source=kernel.decode(size['provenance']['source_cbor'])
                assert leaf_count(source)>0
            else:
                assert size['provenance']['diagonal_cbor']


def test_natural_swell_records_the_operator_source_and_exact_order():
    c=construct('series_reciprocal_cubic',17,5)
    source=kernel.decode(c.provenance['source_cbor'])
    x=kernel.ws.symbol('x')
    assert c.value==kernel.series_coefficient(source,x,c.provenance['order'])
    for template in ('gaussian_schur_entry','gaussian_ldu_entry'):
        c=construct(template,17,3)
        assert verify(c.value,c.reference).accepted


def test_large_elimination_reference_remains_inside_validation_node_budget():
    from wolfsymb_neural import Budget
    c=construct('gaussian_schur_entry',123,30)
    # An expanded auxiliary continuant used to exceed max_nodes even though
    # the original Gaussian-elimination DAG was eligible.
    assert kernel.validate(c.value,Budget())
    assert kernel.validate(c.reference,Budget())


def test_resumable_v2_corpus_regenerates_and_freezes_without_touching_v1(tmp_path):
    config=corpus.CorpusConfig(18,6,6,17)
    first=tmp_path/'first'; second=tmp_path/'second'
    assert corpus.build_corpus(first,config,workers=1,seconds=60)['complete']
    assert not corpus.build_corpus(second,config,workers=2,seconds=1e-9)['complete']
    assert corpus.build_corpus(second,config,workers=2,seconds=60)['complete']
    def rows(path):
        with sqlite3.connect(path/'corpus.sqlite') as db: return db.execute('SELECT row FROM tasks ORDER BY slot').fetchall()
    assert rows(first)==rows(second)
    frozen=corpus.freeze_corpus(second,workers=2,seconds=60)
    assert frozen['schema']=='benchmark-input-freeze/2'
    assert frozen['audit']['tasks']==30 and frozen['audit']['cross_partition_overlap']==0
    assert corpus.verify_frozen(second)['passed']
    with pytest.raises(FileExistsError): corpus.freeze_corpus(second)
    shard=second/frozen['shards']['test']['path']
    shard.write_bytes(shard.read_bytes()+b'corrupt')
    with pytest.raises(ValueError,match='checksum'): corpus.verify_frozen(second)


def test_reference_disagreement_is_quarantined_instead_of_selecting_new_seed(monkeypatch,tmp_path):
    config=corpus.CorpusConfig(18,6,6)
    desc=next(corpus.descriptor(config,i) for i in range(30) if corpus.descriptor(config,i)['template']=='rank_one_determinant')
    def disagree(*args,**kwargs): raise VerificationError('injected disagreement')
    monkeypatch.setattr(corpus,'verify',disagree)
    result=corpus._construct(desc)
    assert result['quarantine'] and not result.get('retry_same')
    db,_=corpus._open(tmp_path,config)
    db.execute('INSERT INTO violations VALUES(?,?)',(desc['slot'],json.dumps(result)))
    db.commit(); db.close()
    with pytest.raises(ValueError,match='violations block release'):
        corpus.freeze_corpus(tmp_path)
