"""Bounded subprocess ownership and a host-neutral command/acknowledgement API."""
import atexit
import copy
import json
import hashlib
import html
import os
from pathlib import Path
import re
import subprocess
import shutil
import sys
import tempfile
import threading
import time
import uuid

from . import LiveCanvas, SnapshotFileSink, _integer, _json
from .controls import validate_value

TERMINAL=('completed','cancelled','failed','disposed')
_SESSIONS=[]


def _owned_json(value,limit=65536):
    def check(v):
        if type(v) is int and abs(v)>2**53-1:raise ValueError('use strings for integers outside the exact browser range')
        if isinstance(v,dict):
            if any(not isinstance(k,str) for k in v):raise ValueError('JSON mappings require string keys')
            for item in v.values():check(item)
        elif isinstance(v,(list,tuple)):
            for item in v:check(item)
    check(value)
    encoded=_json(value)
    if len(encoded)>limit:raise ValueError('JSON transfer budget exceeded')
    return json.loads(encoded)


class LiveRun:
    """An owned worker with bounded commands; computation changes at checkpoints."""
    def __init__(self, session, function, args, kwargs, *, title, wall_seconds, max_bytes, max_result_bytes):
        if callable(function):
            if function.__name__!=function.__qualname__:raise ValueError('use an importable top-level function')
            function=function.__module__+':'+function.__name__
        if not isinstance(function,str) or not re.fullmatch(r'[A-Za-z_]\w*(?:\.[A-Za-z_]\w*)*:[A-Za-z_]\w*',function) or function.startswith('__main__:'):
            raise ValueError('function must be importable as module:function, not a notebook closure')
        if 'canvas' in kwargs:raise ValueError('the worker supplies its own canvas')
        if type(wall_seconds) not in (int,float) or not 0<wall_seconds<=3600:raise ValueError('wall_seconds must be in (0,3600]')
        _integer(max_result_bytes,1024,16*1024*1024)
        initial=LiveCanvas(title=title,max_bytes=max_bytes).snapshot()
        self.id=initial['run_id'];self.session=session;self._lock=threading.RLock()
        self._sequence=0;self._revision=0;self._commands=[];self._by_id={};self._stop=None
        self._state='created';self._error=None;self._result=None;self._has_result=False;self._partial=None;self._has_partial=False
        self._frame=dict(canvas=initial,controls={},revision=0,phase='running',receipts=[],history=[])
        self._mtime=None;self._closed=False;self._views={};self._ever_view=False
        self._last_view=time.monotonic();self._deadline=time.monotonic()+wall_seconds
        self._stop_deadline=None;self._max_result=max_result_bytes;self._max_bytes=max_bytes
        config=_owned_json(dict(function=function,args=args,kwargs=kwargs,title=title,run_id=self.id,
            parent_pid=os.getpid(),wall_seconds=wall_seconds,max_bytes=max_bytes,max_result_bytes=max_result_bytes))
        self._provenance=dict(function=function,arguments={'args':config['args'],'kwargs':config['kwargs']},
            arguments_sha256=hashlib.sha256(_json([config['args'],config['kwargs']]).encode()).hexdigest(),
            python=sys.version.split()[0],wall_seconds=wall_seconds)
        self.folder=Path(tempfile.mkdtemp(prefix='wolfsymb-live-'))
        SnapshotFileSink(self.folder/'job.json').write(config);self._write_commands()
        # A new interpreter owns its context. No forked native state or pickled closures.
        environment=dict(os.environ)
        environment['PYTHONPATH']=os.pathsep.join(str(Path(p or os.getcwd()).absolute()) for p in sys.path if isinstance(p,str))
        for name in ('OMP_NUM_THREADS','OPENBLAS_NUM_THREADS','VECLIB_MAXIMUM_THREADS'):environment.setdefault(name,'1')
        try:
            self._process=subprocess.Popen([sys.executable,'-m','wolfsymb.live.worker',str(self.folder)],
                stdin=subprocess.DEVNULL,stdout=subprocess.DEVNULL,stderr=subprocess.DEVNULL,env=environment)
        except BaseException:
            shutil.rmtree(self.folder,ignore_errors=True);raise
        self._state='running'
        self._monitor=threading.Thread(target=self._watch,name='live-run-'+self.id[:8],daemon=True)
        self._monitor.start()

    def _write_commands(self):
        SnapshotFileSink(self.folder/'commands.json').write(dict(run_id=self.id,stop=bool(self._stop),commands=self._commands))

    def _refresh(self):
        path=self.folder/'state.json'
        try:
            stat=path.stat()
            if stat.st_mtime_ns==self._mtime:return
            if stat.st_size>self._max_bytes+512*1024:raise ValueError('worker snapshot budget exceeded')
            frame=json.loads(path.read_text())
        except FileNotFoundError:return
        if frame['canvas']['run_id']!=self.id:raise ValueError('worker identity mismatch')
        self._frame=frame;self._mtime=stat.st_mtime_ns;self._sequence+=1
        applied=set(frame['receipts'])
        for entry in self._by_id.values():
            if entry['id'] in applied:entry['status']='applied'
        phase=frame['phase']
        if phase in TERMINAL:
            self._state=phase
        elif self._stop:self._state='stopping'
        else:
            lifecycle=next((c for c in reversed(self._commands) if c['kind'] in ('pause','resume')),None)
            self._state='pausing' if lifecycle and lifecycle['kind']=='pause' and lifecycle['id'] not in applied else phase

    def _settle(self):
        if self._stop:self._stop['status']='applied' if self._state=='cancelled' else 'not-applied'
        for entry in self._by_id.values():
            if entry['status']=='accepted':entry['status']='not-applied'
        p=self.folder/'result.json'
        if self._state=='completed' and p.exists():
            if p.stat().st_size>self._max_result+32:raise ValueError('result budget exceeded')
            self._result=json.loads(p.read_text())['value'];self._has_result=True
        p=self.folder/'partial.json'
        if self._state=='cancelled' and p.exists():
            if p.stat().st_size>self._max_result+32:raise ValueError('partial result budget exceeded')
            self._partial=json.loads(p.read_text())['value'];self._has_partial=True
        p=self.folder/'error.json'
        if p.exists() and p.stat().st_size<=32768:self._error=json.loads(p.read_text())['error']
        self._sequence+=1

    def _watch(self):
        try:
            while True:
                with self._lock:
                    if self._closed:return
                    self._refresh();now=time.monotonic()
                    code=self._process.poll()
                    if code is not None:
                        self._refresh()
                        if self._state not in TERMINAL:
                            self._state='cancelled' if self._stop else 'failed'
                            self._error=f'Worker exited with code {code}; in-memory state was lost'
                        self._settle();return
                    expired=now>=self._deadline
                    orphan=self._ever_view and not any(now-t<self.session.view_grace for t in self._views.values()) and now-self._last_view>=self.session.view_grace
                    if (expired or orphan) and not self._stop:
                        self._request_stop('wall-clock deadline' if expired else 'last view disconnected')
                    if self._stop_deadline is not None and now>=self._stop_deadline:
                        self._process.kill();self._process.wait(timeout=2)
                        self._state='cancelled';self._error='Owned worker terminated after stop grace; in-memory state was lost'
                        self._settle();return
                time.sleep(.02)
        except BaseException as error:
            with self._lock:
                if self._process.poll() is None:self._process.kill();self._process.wait(timeout=2)
                self._state='failed';self._error=f'Monitor failure: {type(error).__name__}: {str(error)[:1000]}'
                self._sequence+=1

    def _request_stop(self,reason):
        if self._stop:return self._stop.copy()
        if self._state in TERMINAL:return {'id':'stop','kind':'stop','status':'not-applied','reason':'already terminal'}
        self._stop=dict(id='stop',kind='stop',status='accepted',reason=reason)
        self._stop_deadline=time.monotonic()+self.session.stop_grace
        self._state='stopping'
        try:self._write_commands()
        except OSError:self._error='Stop mailbox unavailable; owned worker will be terminated after grace'
        self._sequence+=1
        return self._stop.copy()

    def command(self,kind,payload=None,*,command_id=None,expected_revision=None,run_id=None):
        payload=_owned_json({} if payload is None else payload,8192)
        if not isinstance(payload,dict):raise ValueError('command payload must be a mapping')
        identifier=uuid.uuid4().hex if command_id is None else command_id
        if not isinstance(identifier,str) or not re.fullmatch(r'[A-Za-z0-9_-]{1,64}',identifier):raise ValueError('invalid command ID')
        with self._lock:
            if run_id is not None and run_id!=self.id:raise ValueError('command belongs to another run')
            if self._closed:raise RuntimeError('run disposed')
            self._refresh()
            signature=(kind,payload,expected_revision)
            if identifier in self._by_id:
                old=self._by_id[identifier]
                if (old['kind'],old['payload'],old['expected_revision'])!=signature:raise ValueError('command ID reused with different data')
                return copy.deepcopy(old)
            if self._state in TERMINAL:raise RuntimeError('run has finished')
            if kind=='stop':return self._request_stop('requested')
            if self._stop:raise RuntimeError('run is stopping')
            if kind not in ('set','press','pause','resume'):raise ValueError('unsupported command')
            if len(self._commands)>=self.session.max_commands:raise ValueError('command history budget exhausted; stop remains available')
            revision=self._revision
            if kind=='set':
                if type(expected_revision) is not int or expected_revision!=revision:raise ValueError('stale requested revision')
                if not isinstance(payload,dict) or not payload:raise ValueError('set needs a nonempty mapping')
                for key,value in payload.items():
                    spec=self._frame['controls'].get(key)
                    if spec is None or spec['kind']=='button':raise ValueError('unknown or non-settable control')
                    validate_value(spec,value)
                revision+=1
            elif kind=='press':
                spec=self._frame['controls'].get(payload.get('key')) if isinstance(payload,dict) else None
                if set(payload)!={'key'} or not spec or spec['kind']!='button':raise ValueError('unknown button')
            elif payload:raise ValueError('lifecycle commands take no payload')
            command=dict(id=identifier,kind=kind,payload=payload,sequence=len(self._commands)+1,revision=revision)
            if len(_json(self._commands+[command]))>128*1024:raise ValueError('command byte budget exhausted; stop remains available')
            # Commit state only after atomic mailbox publication succeeds.
            self._commands.append(command)
            try:self._write_commands()
            except BaseException:self._commands.pop();raise
            self._revision=revision
            receipt={**command,'status':'accepted','expected_revision':expected_revision}
            self._by_id[identifier]=receipt;self._sequence+=1
            if kind=='pause':self._state='pausing'
            return copy.deepcopy(receipt)

    def set_parameters(self,values,*,expected_revision,command_id=None):
        return self.command('set',values,expected_revision=expected_revision,command_id=command_id)
    def __repr__(self):return f'LiveRun(state={self._state!r}, revision={self._revision})'

    def pause(self):return self.command('pause')
    def resume(self):return self.command('resume')
    def stop(self):return self.command('stop')

    def snapshot(self):
        with self._lock:
            return _owned_json(dict(schema='wolfsymb.live-run/1',run_id=self.id,sequence=self._sequence,
                state=self._state,requested_revision=self._revision,applied_revision=self._frame['revision'],
                controls=self._frame['controls'],canvas=self._frame['canvas'],history=self._frame['history'],
                provenance={**self._provenance,**self._frame.get('provenance',{})},
                commands=list(self._by_id.values()),stop=self._stop,error=self._error,result_available=self._has_result,partial_result_available=self._has_partial),
                self._max_bytes+1024*1024)

    def wait(self,timeout=None):
        self._monitor.join(timeout)
        if self._monitor.is_alive():raise TimeoutError('live run is still active')
        return self.snapshot()

    def result(self,timeout=None):
        self.wait(timeout)
        if not self._has_result:raise RuntimeError(self._error or 'run has no completed result')
        return copy.deepcopy(self._result)

    def partial_result(self,timeout=None):
        """Return cooperative-stop data explicitly; never masquerade as completion.

        No partial result is promised after a crash, hard kill or worker deadline.
        The bounded result remains available after close(), like result().
        """
        self.wait(timeout)
        if not self._has_partial:raise RuntimeError(self._error or 'run has no cooperative partial result')
        return copy.deepcopy(self._partial)

    def attach(self,view_id):
        if not isinstance(view_id,str) or not re.fullmatch(r'[A-Za-z0-9_-]{1,64}',view_id):raise ValueError('invalid view ID')
        with self._lock:
            if self._closed:raise RuntimeError('run disposed')
            now=time.monotonic()
            self._views={k:v for k,v in self._views.items() if now-v<self.session.view_grace}
            if view_id not in self._views and len(self._views)>=8:raise ValueError('view budget exceeded')
            self._views[view_id]=now;self._ever_view=True;self._last_view=now

    def detach(self,view_id):
        with self._lock:
            self._views.pop(view_id,None)
            if not self._views:self._last_view=time.monotonic()

    def to_html(self):
        from . import snapshot_html
        state=self.snapshot();page=snapshot_html(state['canvas'])
        summary='<section><h1>Frozen live run</h1><p>'+html.escape(state['state'])+'; applied revision '+str(state['applied_revision'])+'</p><ul>'
        for key,spec in state['controls'].items():summary+='<li>'+html.escape(key+': '+str(spec['value']))+'</li>'
        summary+='</ul><p>Controls are inactive. The embedded run snapshot retains parameter history and provenance.</p></section>'
        payload=_json(state).replace('<','\\u003c').replace('>','\\u003e').replace('&','\\u0026')
        return page.replace('<main id="canvas">',summary+'<main id="canvas">').replace('</html>','<script type="application/json" id="live-run-snapshot">'+payload+'</script></html>')

    def close(self):
        with self._lock:
            if self._closed:return
            if self._process.poll() is None:self._request_stop('disposed')
        self._monitor.join(self.session.stop_grace+3)
        with self._lock:
            if self._process.poll() is None:self._process.kill();self._process.wait(timeout=2)
            self._closed=True;self._state='disposed';self._sequence+=1
            shutil.rmtree(self.folder,ignore_errors=True)
    def __enter__(self):return self
    def __exit__(self,*exc):self.close()


class LiveSession:
    """Own a bounded number of runs and an optional loopback browser bridge."""
    def __init__(self,*,max_runs=1,max_commands=256,stop_grace=1.,view_grace=5.):
        self.max_runs=_integer(max_runs,1,4);self.max_commands=_integer(max_commands,1,1024)
        if not 0<stop_grace<=10 or not .2<=view_grace<=60:raise ValueError('invalid lifecycle grace')
        self.stop_grace=stop_grace;self.view_grace=view_grace
        self._runs={};self._lock=threading.RLock();self._host=None;self._closed=False
        _SESSIONS.append(self)

    def start(self,function,*args,title='Calculation',wall_seconds=45,max_bytes=16*1024*1024,max_result_bytes=1024*1024,**kwargs):
        with self._lock:
            if self._closed:raise RuntimeError('session closed')
            # Keep handles/results bounded too; explicitly close/remove old runs.
            if len(self._runs)>=self.max_runs:raise RuntimeError('session run budget exhausted; release an old run first')
            run=LiveRun(self,function,args,kwargs,title=title,wall_seconds=wall_seconds,max_bytes=max_bytes,max_result_bytes=max_result_bytes)
            self._runs[run.id]=run;return run

    def release(self,run):
        with self._lock:
            if self._runs.get(run.id) is not run:raise ValueError('run is not owned by this session')
            run.close();del self._runs[run.id]

    def serve(self,run):
        """Explicitly start a loopback-only transport; return a URL, open no browser."""
        from .host import BrowserHost
        with self._lock:
            if self._closed or self._runs.get(run.id) is not run:raise ValueError('session does not own this run')
            if self._host is None:self._host=BrowserHost(self)
            return self._host.url(run)

    def close(self):
        with self._lock:
            if self._closed:return
            self._closed=True
            if self._host:self._host.close()
            for run in list(self._runs.values()):run.close()
            self._runs.clear()
            if self in _SESSIONS:_SESSIONS.remove(self)
    def __enter__(self):return self
    def __exit__(self,*exc):self.close()


_DEFAULT=None

def start(function,*args,**kwargs):
    """Start on the default one-run session. Use a LiveSession for explicit scope."""
    global _DEFAULT
    if _DEFAULT is None or _DEFAULT._closed:_DEFAULT=LiveSession()
    # A disposed default handle no longer consumes the run slot.
    for run in list(_DEFAULT._runs.values()):
        if run._closed:_DEFAULT.release(run)
    return _DEFAULT.start(function,*args,**kwargs)


@atexit.register
def _close_sessions():
    for session in list(_SESSIONS):session.close()
