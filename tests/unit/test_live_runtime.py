import json
import os
from pathlib import Path
import time
import urllib.request
import urllib.error

import pytest
from wolfsymb import live

FUNC='wolfsymb.live.examples:driven_oscillator'
FIX='tests.unit.live_worker_fixtures:'


def until(run,predicate,timeout=5):
    stop=time.monotonic()+timeout
    while time.monotonic()<stop:
        snapshot=run.snapshot()
        if predicate(snapshot):return snapshot
        if snapshot['state']=='failed':raise AssertionError(snapshot['error'])
        time.sleep(.01)
    raise AssertionError(run.snapshot())


def ready(run):return until(run,lambda s:'drive' in s['controls'])


def test_pause_resume_is_deterministic_and_disposes():
    with live.LiveSession() as session:
        run=session.start(FUNC,steps=100,delay=.002)
        ready(run);run.pause();s=until(run,lambda s:s['state']=='paused')
        before=s['canvas']['slots'].get('step');time.sleep(.08)
        assert run.snapshot()['canvas']['slots'].get('step')==before
        run.resume();result=run.result(5);pid=run._process.pid
        run.close();run.close();assert run.snapshot()['state']=='disposed'
        assert run.result()==result and run._process.poll() is not None and not run.folder.exists()
        session.release(run)
        other=session.start(FUNC,steps=100,delay=0)
        assert other.result(5)==result


def test_transactions_deduplication_and_revision_fencing():
    with live.LiveSession() as session:
        run=session.start(FUNC,steps=500,delay=.003);ready(run)
        ack=run.set_parameters({'drive':.4,'report_every':2},expected_revision=0,command_id='edit')
        assert ack['status']=='accepted' and ack['revision']==1
        assert run.set_parameters({'drive':.4,'report_every':2},expected_revision=0,command_id='edit')['id']=='edit'
        with pytest.raises(ValueError):run.set_parameters({'drive':.5},expected_revision=0)
        with pytest.raises(ValueError):run.set_parameters({'drive':.5},expected_revision=1,command_id='edit')
        with pytest.raises(ValueError):run.command('pause',run_id='other')
        with pytest.raises(ValueError):run.set_parameters({'drive':5,'report_every':3},expected_revision=1)
        s=until(run,lambda s:s['applied_revision']==1)
        assert s['controls']['drive']['value']==.4 and s['controls']['report_every']['value']==2
        assert s['history'][0]['revision']==1 and isinstance(s['history'][0]['at'],int)
        run.command('press',{'key':'mark'},command_id='button')
        run.command('press',{'key':'mark'},command_id='button')
        result=run.result(5);assert len(result['marks'])==1
        assert all(c['status']=='applied' for c in run.snapshot()['commands'])
        assert run.snapshot()['canvas']['slots']['step']['updated_revision']==1


def test_worker_failures_limits_and_stop_priority():
    with live.LiveSession(max_commands=1,stop_grace=.1) as session:
        run=session.start(FUNC,steps=1000,delay=.01);ready(run)
        run.pause();until(run,lambda s:s['state']=='paused')
        with pytest.raises(ValueError):run.resume()
        run.stop();assert run.wait(3)['state']=='cancelled';session.release(run)
        for function in ('broken','crash','oversized'):
            run=session.start(FIX+function,max_result_bytes=1024)
            assert run.wait(5)['state']=='failed'
            with pytest.raises(RuntimeError):run.result()
            session.release(run)
        run=session.start(FIX+'blocked',wall_seconds=.3)
        assert run.wait(4)['state']=='cancelled' and 'lost' in run.snapshot()['error']
        assert run._process.poll() is not None


def test_busy_worker_ack_latency_and_two_run_isolation():
    with live.LiveSession(max_runs=2,stop_grace=.1) as session:
        a=session.start(FIX+'blocked');b=session.start(FUNC,steps=300,delay=.004)
        ready(b);until(a,lambda s:'phase' in s['canvas']['slots'])
        t=time.monotonic();ack=a.pause();elapsed=time.monotonic()-t
        assert elapsed<.2 and ack['status']=='accepted'
        a.stop();assert a.wait(3)['state']=='cancelled'
        assert b.snapshot()['state'] not in ('failed','cancelled','disposed')
        b.pause();until(b,lambda s:s['state']=='paused');b.resume();assert b.result(5)['steps']==300


def test_view_reconnect_grace_and_expiry():
    with live.LiveSession(view_grace=.3,stop_grace=.1) as session:
        run=session.start(FUNC,steps=2000,delay=.01);ready(run)
        run.attach('first');run.detach('first');time.sleep(.05);run.attach('reconnect')
        assert run.snapshot()['state']=='running'
        run.detach('reconnect');assert run.wait(3)['state']=='cancelled'
        assert 'last view' in run.snapshot()['stop']['reason']


def test_precision_input_and_json_boundary():
    with live.LiveSession() as session:
        with pytest.raises(ValueError):session.start(lambda:None)
        with pytest.raises((ValueError,TypeError)):session.start(FUNC,invalid=object())
        with pytest.raises(ValueError):session.start(FUNC,steps=2**70)
        run=session.start(FIX+'precision');until(run,lambda s:'mp' in s['controls'])
        for value in (.3,'0.333','__import__("os")'):
            with pytest.raises(ValueError):run.set_parameters({'mp':value},expected_revision=0)
        value='0.'+'3'*30
        run.set_parameters({'mp':value},expected_revision=0)
        assert run.result(5)==value


def test_http_bridge_validation_and_disposal():
    with live.LiveSession(stop_grace=.1) as session:
        run=session.start(FUNC,steps=1000,delay=.01);ready(run);url=session.serve(run)
        s=json.load(urllib.request.urlopen(url+'snapshot?view=test'))
        assert s['run_id']==run.id
        with pytest.raises(urllib.error.HTTPError):urllib.request.urlopen(urllib.request.Request(url+'snapshot?view=test',headers={'Host':'unrelated.invalid'}))
        from urllib.parse import urlsplit
        origin='http://'+urlsplit(url).netloc
        def post(payload,origin_value=origin):
            req=urllib.request.Request(url+'command',data=json.dumps(payload).encode(),headers={'Origin':origin_value,'Content-Type':'application/json'})
            return json.load(urllib.request.urlopen(req))
        payload=dict(kind='pause',run_id=run.id,command_id='http')
        with pytest.raises(urllib.error.HTTPError):post(payload,'http://unrelated.invalid')
        with pytest.raises(urllib.error.HTTPError):post({**payload,'run_id':'wrong'})
        assert post(payload)['status']=='accepted'
        until(run,lambda s:s['state']=='paused');assert post(payload)['id']=='http'
        with pytest.raises(RuntimeError):session.start(FUNC)
        port=session._host.server.server_port
    assert not session._host.thread.is_alive() and run._process.poll() is not None


def test_script_handles_and_static_export(tmp_path):
    import io
    from wolfsymb.script import run_text
    it=run_text('''r := liveStart("wolfsymb.live.examples:driven_oscillator", {20, 0})
answer := liveResult(r)
liveDispose(r)
''',out=io.StringIO())
    with live.LiveSession() as session:
        r=session.start(FUNC,steps=20,delay=0);r.result(5)
        s=r.snapshot();assert len(s['provenance']['function_source_sha256'])==64
        assert s['provenance']['arguments']['kwargs']['steps']==20
        page=r.to_html();assert 'Frozen live run' in page and 'live-run-snapshot' in page
        assert 'controls.js' not in page and '127.0.0.1' not in page
        r.close();assert 'Frozen live run' in r.to_html()


def test_parent_exit_reaps_worker(tmp_path):
    import subprocess,sys
    code='''from wolfsymb import live
r=live.start("tests.unit.live_worker_fixtures:blocked")
print(r._process.pid,flush=True)
'''
    p=subprocess.run([sys.executable,'-c',code],capture_output=True,text=True,timeout=8)
    assert p.returncode==0 and not p.stderr,p.stderr
    pid=int(p.stdout.strip())
    with pytest.raises(ProcessLookupError):os.kill(pid,0)


def test_history_byte_budget_and_invalid_transaction_are_atomic():
    with live.LiveSession(max_commands=2) as session:
        r=session.start(FUNC,steps=1000,delay=.01);ready(r)
        before=r.snapshot()['requested_revision']
        with pytest.raises(ValueError):r.set_parameters({'drive':.1,'missing':1},expected_revision=0)
        assert r.snapshot()['requested_revision']==before
        r.command('pause',command_id='one');r.command('resume',command_id='two')
        with pytest.raises(ValueError):r.command('pause',command_id='three')
        assert r.command('pause',command_id='one')['id']=='one'
        r.stop();assert r.wait(3)['state']=='cancelled'


def test_declared_step_grid_and_disposed_view_snapshot():
    with live.LiveSession() as session:
        r=session.start(FUNC,steps=1000,delay=.01);ready(r)
        with pytest.raises(ValueError):r.set_parameters({'report_every':1.5},expected_revision=0)
        url=session.serve(r);r.close()
        assert json.load(urllib.request.urlopen(url+'snapshot?view=reopen'))['state']=='disposed'


def test_abrupt_parent_death_guard(tmp_path):
    import subprocess,sys,shutil
    code='''import time,json
from wolfsymb import live
r=live.start("tests.unit.live_worker_fixtures:blocked")
while "phase" not in r.snapshot()["canvas"]["slots"]:time.sleep(.01)
print(json.dumps([r._process.pid,str(r.folder)]),flush=True)
time.sleep(20)
'''
    parent=subprocess.Popen([sys.executable,'-c',code],stdout=subprocess.PIPE,stderr=subprocess.PIPE,text=True)
    child=None;folder=None
    try:
        # Bound readiness rather than waiting indefinitely on stdout.
        import select
        assert select.select([parent.stdout],[],[],5)[0]
        child,folder=json.loads(parent.stdout.readline());parent.kill();parent.wait(timeout=3)
        deadline=time.monotonic()+4
        while time.monotonic()<deadline:
            try:os.kill(child,0)
            except ProcessLookupError:break
            time.sleep(.02)
        else:pytest.fail('worker survived parent death')
    finally:
        if parent.poll() is None:parent.kill();parent.wait(timeout=3)
        if child:
            try:os.kill(child,9)
            except ProcessLookupError:pass
        if folder and Path(folder).name.startswith('wolfsymb-live-'):shutil.rmtree(folder,ignore_errors=True)
