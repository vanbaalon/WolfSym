"""Owned spawned worker. Only imported functions and bounded JSON cross the boundary."""
import importlib
import hashlib
import inspect
import json
import os
from pathlib import Path
import threading
import time
import traceback

from . import LiveCanvas, SnapshotFileSink, _json, _label
from .controls import ControlState, declaration, validate_value, Stopped


class WorkerCanvas(LiveCanvas):
    def __init__(self, folder, config):
        super().__init__(title=config['title'],max_bytes=config['max_bytes'])
        self.run_id=config['run_id'];self.folder=folder;self.controls={}
        self.provenance={};self.revision=0;self.receipts=[];self.history=[];self._cursor=0
        self.phase='running';self.effective=None;self._declared=False;self._first=True
        self.sink=self
        self._output=SnapshotFileSink(folder/'state.json')
        self._parent=config['parent_pid']
        self._command_stamp=None;self._quiet_state=None

    def write(self,snapshot):
        self._output.write(dict(canvas=snapshot,controls=self.controls,revision=self.revision,
                                phase=self.phase,receipts=self.receipts,history=self.history,provenance=self.provenance))

    def _store(self,key,slot):
        return super()._store(key,{**slot,'updated_revision':self.revision})

    def _declare(self,key,kind,value,**kwargs):
        _label(key)
        if self._declared:raise RuntimeError('declare controls before the first checkpoint')
        if key in self.controls or len(self.controls)>=32:raise ValueError('duplicate control or control limit exceeded')
        self.controls[key]=declaration(kind,value,label=kwargs.pop('label',key),**kwargs)
        return key

    def slider(self,key,*,value,minimum,maximum,step=None,policy='driven',**kw):
        return self._declare(key,'slider',value,minimum=minimum,maximum=maximum,step=step,policy=policy,**kw)
    def number(self,key,*,value,minimum,maximum,digits=None,policy='algorithm',**kw):
        return self._declare(key,'number',value,minimum=minimum,maximum=maximum,digits=digits,policy=policy,**kw)
    def select(self,key,*,value,options,policy='observation',**kw):
        return self._declare(key,'select',value,options=options,policy=policy,**kw)
    def button(self,key,*,policy='observation',**kw):
        return self._declare(key,'button',0,policy=policy,**kw)

    def checkpoint(self, *, at=None):
        if at is not None and (not isinstance(at,(str,int,float)) or len(_json(at))>256):
            raise ValueError('checkpoint label must be a small JSON scalar')
        self._declared=True;changed=set();presses={}
        while True:
            if os.getppid()!=self._parent:raise Stopped()
            mailbox=self.folder/'commands.json'
            stat=mailbox.stat();stamp=(stat.st_ino,stat.st_mtime_ns,stat.st_size)
            # Parent atomically replaces the mailbox. Unchanged files need neither
            # JSON parsing nor replay of the bounded command history at every step.
            if stamp==self._command_stamp and self.phase=='running' and self._quiet_state is not None:
                self.flush()
                return self._quiet_state
            commands=json.loads(mailbox.read_text())
            self._command_stamp=stamp
            if commands['run_id']!=self.run_id:raise RuntimeError('wrong run mailbox')
            if commands['stop']:
                self.phase='cancelled';raise Stopped()
            old_cursor,old_phase=self._cursor,self.phase
            for command in commands['commands']:
                if command['sequence']<=self._cursor:continue
                kind=command['kind'];payload=command['payload']
                if kind=='set':
                    for key,value in payload.items():validate_value(self.controls[key],value)
                    for key,value in payload.items():
                        if self.controls[key]['value']!=value:changed.add(key)
                        self.controls[key]['value']=value
                    self.revision=command['revision']
                elif kind=='press':
                    key=payload['key'];self.controls[key]['value']+=1
                    presses[key]=presses.get(key,0)+1
                elif kind=='pause':self.phase='paused'
                elif kind=='resume':self.phase='running'
                else:raise ValueError('unknown worker command')
                self._cursor=command['sequence']
                self.receipts.append(command['id'])
                self.history.append(dict(id=command['id'],kind=kind,revision=self.revision,at=at,payload=payload))
            # Values applied while paused are reported, but compute does not advance.
            self.flush(force=self._first or self._cursor!=old_cursor or self.phase!=old_phase)
            self._first=False
            if self.phase!='paused':break
            time.sleep(.02)
        values={k:v['value'] for k,v in self.controls.items()}
        self._quiet_state=ControlState(values,self.revision,(),{})
        return ControlState(values,self.revision,changed,presses)

    def flush(self,*,force=False):
        # Control/status acknowledgements need a fresh frame even with no plot changes.
        if force:
            with self._lock:self._seq+=1
        return super().flush(force=force)


def main(folder):
    folder=Path(folder);config=json.loads((folder/'job.json').read_text())
    # Best-effort parent-death and deadline guard independent of cooperative Python
    # checkpoints. A native call holding the GIL can delay this guard; parent owns
    # a separate hard deadline and can kill this isolated worker.
    def guard():
        deadline=time.monotonic()+config['wall_seconds']+2
        while True:
            time.sleep(.1)
            if os.getppid()!=config['parent_pid'] or time.monotonic()>deadline:os._exit(72)
    threading.Thread(target=guard,daemon=True,name='live-worker-guard').start()
    c=WorkerCanvas(folder,config)
    try:
        module,name=config['function'].split(':')
        function=getattr(importlib.import_module(module),name)
        source=inspect.getsourcefile(function)
        c.provenance={'function_source_sha256':hashlib.sha256(Path(source).read_bytes()).hexdigest() if source else None}
        result=function(*config['args'],canvas=c,**config['kwargs'])
        if json.loads((folder/'commands.json').read_text())['stop']:raise Stopped()
        encoded=_json(result)
        if len(encoded)>config['max_result_bytes']:raise ValueError('result exceeds JSON transfer budget')
        SnapshotFileSink(folder/'result.json').write({'value':result})
        c.phase='completed';c.finish()
    except Stopped as stopped:
        if stopped.partial is not None:
            try:
                encoded=_json(stopped.partial)
                if len(encoded)>config['max_result_bytes']:raise ValueError('partial result exceeds JSON transfer budget')
                SnapshotFileSink(folder/'partial.json').write({'value':stopped.partial})
            except Exception as error:
                SnapshotFileSink(folder/'error.json').write({'error':f'Partial result unavailable: {str(error)[:1000]}'})
        c.phase='cancelled';c.finish(status='cancelled')
    except BaseException as error:
        # Bound error text; do not retain an unbounded traceback or stdout stream.
        c.phase='failed'
        SnapshotFileSink(folder/'error.json').write({'error':f'{type(error).__name__}: {str(error)[:2000]}',
                                                    'traceback':traceback.format_exc()[-6000:]})
        c.finish(status='failed')


if __name__=='__main__':
    import sys
    main(sys.argv[1])
