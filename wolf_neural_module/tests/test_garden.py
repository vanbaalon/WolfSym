import json
import pytest

from wolfsymb_neural import Budget,Goal,kernel
from wolfsymb_neural.data.templates import TEMPLATES,registry_manifest,template_seed
from wolfsymb_neural.garden.builder import build_family,generate_garden
from wolfsymb_neural.garden.labels import label_family
from wolfsymb_neural.garden.store import GardenStore
from wolfsymb_neural.garden.audit import audit
from wolfsymb_neural.search.native import available

pytestmark=pytest.mark.skipif(not available(),reason="native graph builder required")

def test_template_partition():
    assert len(TEMPLATES)==30
    assert registry_manifest()["split_counts"]=={"train":18,"validation":6,"test":6}
    assert all(TEMPLATES[template_seed(i,split="train")["template"]]["split"]=="train" for i in range(60))

def test_admission_replay_labels_export_and_corrupt_blob(tmp_path):
    from dataclasses import asdict
    record=build_family((template_seed(0,split="train"),asdict(Budget(catalogue="v2",max_actions=64)),12))
    assert "error" not in record,record
    with GardenStore(tmp_path/"garden") as store:
        assert store.admit(record)
        assert not store.admit(record)
        assert audit(store)["passed"]
        label_family(store,record["family"]["id"])
        label_family(store,record["family"]["id"],Goal(required_form="common_denominator_factored"))
        assert store.summary()["labels"]>0
        exported=store.export(tmp_path/"labels.jsonl.gz")
        assert exported["rows"]>0
        key=store.db.execute("SELECT blob FROM nodes LIMIT 1").fetchone()[0]
        (store.blobs/f"{key}.cbor.gz").write_bytes(b"bad")
        with pytest.raises((ValueError,OSError,EOFError)):
            audit(store)
        assert store.summary()['quarantined']==1
        with pytest.raises(ValueError,match='quarantined'):
            store.export(tmp_path/'blocked.jsonl.gz')

def test_resume_and_worker_invariance(tmp_path):
    serial=generate_garden(tmp_path/"a",families=3,workers=1,maximum=30,seconds=30)
    assert serial["families"]==3
    resumed=generate_garden(tmp_path/"a",families=3,workers=1,maximum=30,seconds=30)
    assert resumed["families"]==3
    with pytest.raises(ValueError,match='configuration differs'):
        generate_garden(tmp_path/'a',families=3,workers=1,maximum=31,seconds=30)
    parallel=generate_garden(tmp_path/"b",families=3,workers=2,maximum=30,seconds=30)
    assert parallel["families"]==3
    with GardenStore(tmp_path/"a") as a,GardenStore(tmp_path/"b") as b:
        assert a.db.execute("SELECT id FROM nodes ORDER BY id").fetchall()==b.db.execute("SELECT id FROM nodes ORDER BY id").fetchall()
        assert a.db.execute("SELECT id FROM edges ORDER BY id").fetchall()==b.db.execute("SELECT id FROM edges ORDER BY id").fetchall()
