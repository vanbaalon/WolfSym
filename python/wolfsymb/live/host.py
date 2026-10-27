"""Explicit loopback transport for owned runs. No framework, remote binding or eval."""
from http.server import BaseHTTPRequestHandler, HTTPServer
import json
from pathlib import Path
import secrets
import threading
from urllib.parse import urlsplit, parse_qs

from . import _json


class BrowserHost:
    def __init__(self,session):
        self.session=session;self.token=secrets.token_hex(24)
        owner=self
        class Handler(BaseHTTPRequestHandler):
            def log_message(self,*args):pass  # Never put the capability URL in logs.
            def setup(self):
                super().setup();self.connection.settimeout(2)
            def send(self,status,body,kind='application/json'):
                body=body.encode('utf-8')
                self.send_response(status);self.send_header('Content-Type',kind+'; charset=utf-8')
                self.send_header('Content-Length',str(len(body)));self.send_header('Cache-Control','no-store')
                self.send_header('X-Content-Type-Options','nosniff')
                self.send_header('Referrer-Policy','no-referrer')
                self.send_header('Content-Security-Policy',"default-src 'self'; script-src 'self'; style-src 'self' 'unsafe-inline'; img-src 'self' data: blob:; worker-src blob:; connect-src 'self'; frame-ancestors 'none'")
                self.end_headers();self.wfile.write(body)
            def route(self):
                if self.headers.get('Host')!=owner.address:raise ValueError('invalid host')
                parsed=urlsplit(self.path);parts=parsed.path.strip('/').split('/')
                if len(parts) not in (2,3) or not secrets.compare_digest(parts[0],owner.token):raise ValueError('unknown route')
                run=owner.session._runs.get(parts[1])
                if run is None:raise ValueError('unknown run')
                return run,parts[2] if len(parts)==3 else '',parse_qs(parsed.query)
            def do_GET(self):
                try:
                    run,part,query=self.route()
                    if part=='snapshot':
                        if run.snapshot()['state']!='disposed':run.attach(query.get('view',[''])[0])
                        self.send(200,_json(run.snapshot()))
                    elif part in ('viewer.js','controls.js','wolfviz.js'):
                        root=Path(__file__).parent
                        path=(root.parent/'viz/_assets/wolfviz.js') if part=='wolfviz.js' else root/part
                        self.send(200,path.read_text(),'text/javascript')
                    elif part=='':
                        if not self.path.endswith('/'):
                            self.send_response(307);self.send_header('Location',self.path+'/');self.end_headers();return
                        self.send(200,HTML,'text/html')
                    else:self.send(404,'{}')
                except (ValueError,RuntimeError,KeyError) as error:self.send(400,_json({'error':str(error)}))
            def do_POST(self):
                try:
                    run,part,_=self.route()
                    if self.headers.get('Origin')!='http://'+owner.address:raise ValueError('origin mismatch')
                    size=int(self.headers.get('Content-Length','0'))
                    if not 0<size<=16384:raise ValueError('request budget exceeded')
                    payload=json.loads(self.rfile.read(size))
                    if not isinstance(payload,dict):raise ValueError('expected object')
                    if part=='command':
                        allowed={'kind','payload','command_id','expected_revision','run_id'}
                        if set(payload)-allowed or payload.get('run_id')!=run.id:raise ValueError('command identity mismatch')
                        result=run.command(**payload)
                    elif part=='detach':run.detach(payload['view']);result={'detached':True}
                    elif part=='dispose':run.close();result={'disposed':True}
                    else:raise ValueError('unknown command route')
                    self.send(200,_json(result))
                except (ValueError,RuntimeError,KeyError,TypeError) as error:self.send(400,_json({'error':str(error)}))
        self.server=HTTPServer(('127.0.0.1',0),Handler)
        self.address='127.0.0.1:'+str(self.server.server_port)
        self.thread=threading.Thread(target=self.server.serve_forever,kwargs={'poll_interval':.05},name='live-browser-bridge',daemon=True)
        self.thread.start()
    def url(self,run):return 'http://'+self.address+'/'+self.token+'/'+run.id+'/'
    def close(self):
        self.server.shutdown();self.server.server_close();self.thread.join(timeout=2)


HTML='''<!doctype html><html lang="en"><meta charset="utf-8"><meta name="viewport" content="width=device-width">
<title>WolfSymb live calculation</title>
<style>body{font:15px system-ui,sans-serif;margin:24px auto;max-width:1000px;padding:0 20px;background:Canvas;color:CanvasText}button,input,select{font:inherit}button{padding:6px 12px;margin:4px}label{display:block;margin:12px 0}label span{display:inline-block;min-width:150px}input,select{max-width:320px;margin:0 8px}#error{color:#b3261e;white-space:pre-wrap}#status{display:block;margin:12px 0}#controls{border:1px solid #8885;border-radius:8px;padding:12px}#commands{font-size:13px;white-space:pre-wrap}small{display:block;opacity:.75}#canvas>section>output[role=status]{display:none}</style>
<h1>Live calculation</h1><output id="status" role="status">Connecting…</output>
<nav aria-label="Run actions"><button id="pause">Pause</button><button id="resume">Resume</button><button id="stop">Stop</button><button id="dispose">Dispose</button></nav>
<div id="controls" aria-label="Calculation controls"></div><output id="commands" aria-live="polite"></output>
<p id="error" role="alert"></p><main id="canvas"></main>
<script src="wolfviz.js"></script><script src="viewer.js"></script><script src="controls.js"></script></html>'''
