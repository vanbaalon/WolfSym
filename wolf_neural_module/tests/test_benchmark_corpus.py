import json
import sqlite3

import pytest

from wolfsymb_neural.data.benchmark_corpus import (
    CorpusConfig, _exclusive, audit_corpus, build_corpus, freeze_corpus, verify_frozen,
)


def task_rows(directory):
    with sqlite3.connect(directory/'corpus.sqlite') as db:
        return list(db.execute('SELECT slot,row FROM tasks ORDER BY slot'))


def test_interrupted_resume_and_worker_count_preserve_inputs(tmp_path):
    config = CorpusConfig(train=18, validation=6, test=6, seed=101)
    serial, resumed = tmp_path/'serial', tmp_path/'resumed'
    assert build_corpus(serial, config, workers=1, seconds=30)['complete']
    assert not build_corpus(resumed, config, workers=2, seconds=1e-9)['complete']
    assert build_corpus(resumed, config, workers=2, seconds=30)['complete']
    assert task_rows(serial) == task_rows(resumed)
    assert audit_corpus(resumed, workers=2)['passed']
    with pytest.raises(ValueError, match='source/config/kernel changed'):
        build_corpus(resumed, CorpusConfig(18, 6, 6, 102))
    with _exclusive(resumed):
        with pytest.raises(ValueError, match='active writer'):
            build_corpus(resumed, config)


def test_regeneration_blocks_relabeling_and_exports_detect_corruption(tmp_path):
    config = CorpusConfig(18, 6, 6)
    assert build_corpus(tmp_path, config, workers=2)['complete']
    manifest = freeze_corpus(tmp_path, workers=2)
    assert manifest['audit']['passed'] and not manifest['benchmark_gate_met']
    assert verify_frozen(tmp_path)['tasks'] == 30
    with pytest.raises(FileExistsError):
        freeze_corpus(tmp_path)
    with pytest.raises(ValueError, match='cannot be extended'):
        build_corpus(tmp_path, config)
    shard = tmp_path/manifest['shards']['test']['path']
    shard.write_bytes(shard.read_bytes()+b'bad')
    with pytest.raises(ValueError, match='checksum'):
        verify_frozen(tmp_path)
    with sqlite3.connect(tmp_path/'corpus.sqlite') as db:
        row = json.loads(db.execute('SELECT row FROM tasks WHERE slot=0').fetchone()[0])
        row['split'] = 'test'
        db.execute('UPDATE tasks SET row=? WHERE slot=0', (json.dumps(row),))
    with pytest.raises(ValueError, match='regeneration'):
        audit_corpus(tmp_path, workers=2)


def test_shortage_cannot_be_frozen_and_job_limits_are_bounded(tmp_path):
    config = CorpusConfig(1, 1, 1)
    build_corpus(tmp_path, config, workers=1, seconds=1e-9)
    with pytest.raises(ValueError, match='short corpus'):
        freeze_corpus(tmp_path)
    for options in ({'workers': 9}, {'seconds': 3601}, {'seconds': float('nan')}):
        with pytest.raises(ValueError):
            build_corpus(tmp_path, config, **options)


def test_timeout_observations_do_not_select_a_new_seed_on_resume(tmp_path):
    config = CorpusConfig(1, 1, 1)
    build_corpus(tmp_path, config, workers=1, seconds=1e-9)
    with sqlite3.connect(tmp_path/'corpus.sqlite') as db:
        db.execute("INSERT INTO attempts(slot,attempt,status,seconds,detail) VALUES(0,0,'TimeBudgetExceeded',5,'{}')")
    assert build_corpus(tmp_path, config, workers=2)['complete']
    rows = dict(task_rows(tmp_path))
    assert json.loads(rows[0])['descriptor']['attempt'] == 0
    with sqlite3.connect(tmp_path/'corpus.sqlite') as db:
        assert db.execute('SELECT COUNT(*) FROM attempts WHERE slot=0').fetchone()[0] == 2
