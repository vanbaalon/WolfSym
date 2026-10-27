import io
import json
import threading
from pathlib import Path

import pytest
from wolfsymb import live
from wolfsymb.numerics.values import NumericValue


class Sink:
    def __init__(self):self.frames=[]
    def write(self,s):self.frames.append(s)


def test_coalescing_rate_limit_and_final_delivery():
    now=[0.0];sink=Sink();c=live.canvas(sink=sink,clock=lambda:now[0],interval=1)
    c.metric('i',0);assert c.flush()
    for i in range(10000):c.metric('i',i)
    assert not c.flush() and len(c.snapshot()['slots'])==1 and c.retained_bytes<4096
    now[0]=1;assert c.flush()
    assert sink.frames[-1]['slots']['i']['value']==9999
    c.text('last','done');c.finish()
    assert len(sink.frames)==3 and sink.frames[-1]['status']=='completed' and not c.pending
    assert not c.flush(force=True)
    with pytest.raises(RuntimeError):c.text('last','late')


def test_budget_atomic_failure_and_owned_snapshot():
    c=live.canvas(max_bytes=4096,max_slots=2);c.text('a','safe');before=c.snapshot()
    with pytest.raises(ValueError):c.text('a','x'*4096)
    assert c.snapshot()==before
    s=c.snapshot();s['slots']['a']['text']='mutated';assert c.snapshot()==before
    c.progress(.4)
    with pytest.raises(ValueError):c.text('third','over cap')
    with pytest.raises(ValueError):c.metric('a',1)


def test_series_window_declaration_and_precision():
    c=live.canvas();series=c.series('trace',max_points=8)
    for i in range(100):series.append(i,i*i)
    seq=c.snapshot()['sequence'];assert c.series('trace',max_points=8).key=='trace'
    assert c.snapshot()['sequence']==seq
    row=c.snapshot()['slots']['trace'];assert row['points'][0]==[92,92**2] and row['total']==100
    with pytest.raises(ValueError):series.append(2**70,1)
    with pytest.raises(ValueError):series.append(float('nan'),0)
    with pytest.raises(ValueError):c.series('trace',max_points=9)
    c.metric('mp',NumericValue('1.23456789012345678901234567890',digits=30,source='test input'))
    assert c.snapshot()['slots']['mp']['value']['numeric_value']['digits']==30


def test_sink_failure_retries_final_and_concurrent_updates():
    c=live.canvas(interval=0)
    class Bad:
        def write(self,s):raise OSError('offline')
    c.sink=Bad();c.text('phase','working')
    with pytest.raises(OSError):c.finish()
    assert c.pending
    sink=Sink();c.sink=sink;c.finish();assert not c.pending and sink.frames[-1]['status']=='completed'
    c=live.canvas(interval=0)
    class Updating:
        def write(self,s):c.text('new','arrived during I/O')
    c.text('old','before');c.sink=Updating();c.flush();assert c.pending
    c.sink=sink;c.flush();assert not c.pending


def test_two_runs_text_file_and_final_exception(tmp_path):
    out=io.StringIO();a=live.canvas(sink=live.TextSink(out));b=live.canvas()
    assert a.run_id!=b.run_id
    a.text('step','one');a.flush();assert 'step=one' in out.getvalue()
    sink=live.SnapshotFileSink(tmp_path/'snapshot.json');a.sink=sink;a.finish()
    assert json.loads(sink.path.read_text())==a.snapshot()
    assert [p.name for p in tmp_path.iterdir()]==['snapshot.json']
    with pytest.raises(ZeroDivisionError):
        with b:b.text('state','before error');1/0
    assert b.snapshot()['status']=='failed'
    c=live.canvas()
    with pytest.raises(KeyboardInterrupt):
        with c:raise KeyboardInterrupt()
    assert c.snapshot()['status']=='cancelled'


def test_table_progress_and_validation():
    c=live.canvas();c.table('values',['x','label'],[[1,'<script>bad</script>']]);c.progress(None)
    for v in [-.1,1.1,float('inf'),True]:
        with pytest.raises(ValueError):c.progress(v)
    with pytest.raises(ValueError):c.table('values',['x'],[[1,2]])
    with pytest.raises(ValueError):live.canvas(max_slots=True)
    with pytest.raises(TypeError):live.canvas(sink=object())
    with pytest.raises(ValueError):c.finish(status='paused')


def test_concurrent_append_keeps_window_and_total():
    c=live.canvas();s=c.series('trace',max_points=16)
    threads=[threading.Thread(target=lambda:[s.append(i,i) for i in range(100)]) for _ in range(4)]
    for t in threads:t.start()
    for t in threads:t.join()
    v=c.snapshot()['slots']['trace'];assert v['total']==400 and len(v['points'])==16


def test_html_and_figure_snapshot_are_portable():
    import wolfsymb as w
    from wolfsymb import viz
    x=w.symbol('livePlotX');f=viz.plot(x*x,variable=x,domain=(-1,1))
    c=live.canvas(title='<img src=x onerror=alert(1)>');c.figure('plot',f);c.text('unsafe','</script><script>alert(1)</script>')
    source=c.to_html()
    assert '<\\/script' in source or '\\u003c/script' in source
    assert '</script><script>alert(1)' not in source
    assert c.snapshot()['slots']['plot']['spec']==f.spec.to_dict()
    assert Path(live.wolfbook_adapter()).exists()


def test_batched_series_and_unicode_budget():
    c=live.canvas(title='🧮'*256,max_bytes=4096)
    c.text('phase','ok')
    assert len(json.dumps(c.snapshot(),ensure_ascii=True)) <= c.retained_bytes <= c.max_bytes
    c=live.canvas();s=c.series('s',max_points=3)
    s.extend([[i,i] for i in range(100)])
    before=c.snapshot()
    assert before['slots']['s']['points']==[[97,97],[98,98],[99,99]]
    assert before['slots']['s']['total']==100
    with pytest.raises(ValueError):s.extend([[1,2],[3,float('inf')]])
    assert c.snapshot()==before
    s.extend([]);assert c.snapshot()==before
    c.finish()
    with pytest.raises(RuntimeError):s.extend([])


def test_script_facade_and_ordinary_function_result(tmp_path):
    from wolfsymb.script import run_text
    p=str(tmp_path/'snapshot.json');h=str(tmp_path/'snapshot.html')
    code=f'''c := liveCanvas("Script run", "{p}")
canvasText(c, "phase", "working")
canvasMetric(c, "exact", 1/3)
canvasProgress(c, 1/2)
canvasSeries(c, "curve", {{ {{0, 0}}, {{1, 1/2}} }}, 3)
canvasFlush(c)
canvasFinish(c)
saveCanvas(c, "{h}")
'''
    run_text(code,out=io.StringIO())
    result=json.loads(Path(p).read_text())
    assert result['status']=='completed' and result['slots']['exact']['value']=='1/3'
    assert result['slots']['curve']['points']==[[0,0],[1,.5]]
    assert Path(h).is_file()
    import importlib.util
    path=Path(__file__).parents[2]/'examples/live_calculation.py'
    spec=importlib.util.spec_from_file_location('live_example',path);module=importlib.util.module_from_spec(spec);spec.loader.exec_module(module)
    c=live.canvas()
    assert module.oscillator(canvas=c)==module.oscillator()


def test_reporting_hint_preserves_forced_final():
    now=[0.];sink=Sink();c=live.canvas(clock=lambda:now[0],sink=sink)
    assert c.ready
    c.metric('n',0);c.flush();assert not c.ready
    now[0]=.2;assert c.ready
    c.metric('n',1);c.finish();assert not c.ready
    assert sink.frames[-1]['slots']['n']['value']==1


def test_explicit_terminal_state_survives_context_exit():
    with live.canvas() as c:
        c.finish(status='cancelled')
    assert c.snapshot()['status']=='cancelled'


def test_live_script_names_have_help_examples():
    from wolfsymb.reference import help_record
    from wolfsymb.live.script_api import SCRIPT_FUNCTIONS
    for name in SCRIPT_FUNCTIONS:
        record=help_record(name)
        assert record and any(b.get('lang')=='ws' for blocks in record['examples'].values() for b in blocks)
