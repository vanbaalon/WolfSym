"""Validation selection and evaluation evidence cannot silently change scope."""
import json
import sqlite3
import pytest
from wolfsymb_neural.eval.coverage_study import prepare, read_report, select, summarize
from wolfsymb_neural.errors import VerificationError
from wolfsymb_neural.learning.checkpoint import sha


def rows():
    return [{'id': str(i), 'split': 'validation', 'template': str(i % 3),
             'size': {'stratum': (i // 3) % 3}} for i in range(90)]


def test_selection_is_balanced_order_invariant_and_validation_only():
    chosen = select(rows(), 27)
    assert chosen == select(list(reversed(rows())), 27)
    assert len({r['id'] for r in chosen}) == 27
    assert all(sum(r['template'] == str(t) and r['size']['stratum'] == s for r in chosen) == 3
               for t in range(3) for s in range(3))
    for changed in (rows() + [rows()[0]], [dict(rows()[0], split='test')]):
        with pytest.raises(ValueError):
            select(changed, 1)
    with pytest.raises(ValueError, match='shortage'):
        select(rows(), 200)


def test_bounded_teacher_summary_counts_censored_work_and_overruns(tmp_path):
    common = {'case': 'a', 'stratum': 0, 'before': 100, 'profile': 'audit-eager'}
    def observation(strategy, cost, seconds, complete):
        return common | {'strategy': strategy, 'after': cost, 'seconds': seconds,
            'action_cap': 8192 if strategy == 'b4' else 64,
            'result': {'search_complete': complete, 'stats': {'elapsed_seconds': seconds + .01,
                       'actions_attempted': 64}}}
    report = {'identity': {'cases': ['a']}, 'observations': [observation('b2', 90, .1, False),
                observation('b4', 80, 1., False)]}
    (tmp_path / 'report.json').write_text(json.dumps(report))
    summary = summarize(tmp_path)
    assert summary['headroom_cases'] == 1
    assert all(r['complete'] == 0 and r['overruns'] == 1 for r in summary['groups'])
    assert summary['bounded_teacher_headroom'][0]['b4'] == 80


def test_preparation_never_decodes_test_rows_and_refuses_changed_selection(tmp_path):
    corpus = tmp_path / 'corpus'
    corpus.mkdir()
    with sqlite3.connect(corpus / 'corpus.sqlite') as db:
        db.execute('CREATE TABLE tasks(split TEXT,row TEXT,id TEXT)')
        db.execute('CREATE TABLE metadata(key TEXT,value TEXT)')
        db.execute("INSERT INTO metadata VALUES ('identity','{}')")
        db.execute('INSERT INTO tasks VALUES (?,?,?)', ('validation', json.dumps(rows()[0]), '0'))
        db.execute('INSERT INTO tasks VALUES (?,?,?)', ('test', 'must never be decoded', '1'))
    selected, identity = prepare(corpus, tmp_path / 'job', 1)
    assert selected == [rows()[0]] and not identity['frozen_test_opened']
    with sqlite3.connect(corpus / 'corpus.sqlite') as db:
        db.execute('UPDATE tasks SET row=? WHERE split=?', (json.dumps(dict(rows()[0], id='changed')), 'validation'))
    with pytest.raises(ValueError, match='configuration changed'):
        prepare(corpus, tmp_path / 'job', 1)


def test_index_rejects_shard_corruption(tmp_path):
    (tmp_path / 'cases').mkdir()
    shard = tmp_path / 'cases' / 'a.json'
    shard.write_text('{}')
    (tmp_path / 'report.json').write_text(json.dumps({'observation_files': [
        {'path': 'cases/a.json', 'sha256': sha(shard)}]}))
    assert read_report(tmp_path)['observations'] == [{}]
    shard.write_text('{"changed":true}')
    with pytest.raises(VerificationError, match='corrupt'):
        read_report(tmp_path)
