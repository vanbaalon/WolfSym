from pathlib import Path
import pytest
from wolfsymb_neural.data import real
from wolfsymb_neural.data.dataset import audit_dataset


def test_inventory_does_not_follow_links_or_read_mx(tmp_path):
    root=tmp_path/'root'; root.mkdir(); (root/'project').mkdir()
    (root/'project'/'a.wl').write_text('x+1')
    (root/'project'/'kernel.mx').write_bytes(b'not loadable')
    outside=tmp_path/'outside'; outside.mkdir(); (outside/'private.wl').write_text('secret')
    (root/'linked').symlink_to(outside,target_is_directory=True)
    report=real._inventory(root)
    assert [r['path'] for r in report['files']]==['project/a.wl']
    assert report['skipped']['mx']==1 and report['skipped']['symlink']==1


def test_static_extraction_shortage_purpose_and_no_execution(tmp_path,monkeypatch):
    root=tmp_path/'root'; root.mkdir(); (root/'p').mkdir()
    (root/'p'/'expression.wl').write_text('+'.join(f'{i}*x^{i}' for i in range(1,30)))
    (root/'p'/'source.wl').write_text('Get["untrusted"]; Print["must never execute"]')
    (root/'p'/'saved.nb').write_text('malformed notebook should not be read')
    monkeypatch.setattr(real,'AUTHORIZED_ROOT',root)
    report=real.extract_text(tmp_path/'out',seconds=10)
    assert report['accepted']==1 and report['shortage']==199
    assert report['purpose']=='evaluation_only' and not report['complete_D1_real_gate']
    assert (tmp_path/'out'/'tasks.jsonl').read_text().count('\n')==1
    with pytest.raises(ValueError): audit_dataset(tmp_path/'out')


def test_parser_crash_is_a_rejected_record(monkeypatch):
    import subprocess
    monkeypatch.setattr(real.subprocess,'run',lambda *a,**k:subprocess.CompletedProcess(a,-11,'',''))
    with pytest.raises(ValueError,match='parser_process_exit_-11'):
        real._isolated_candidate(b'x+1',{'path':'test.wl'},1)
