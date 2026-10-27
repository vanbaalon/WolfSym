"""Finite sequential N2 measurements: startup, HTTP acknowledgement, application and RSS."""
import hashlib
import json
import platform
from pathlib import Path
import resource
import statistics
import subprocess
import sys
import time
import urllib.request
from urllib.parse import urlsplit

from wolfsymb import live


def until(run,test):
    deadline=time.monotonic()+5
    while time.monotonic()<deadline:
        s=run.snapshot()
        if test(s):return s
        time.sleep(.002)
    raise RuntimeError(run.snapshot())


def distribution(samples):
    ordered=sorted(samples)
    return dict(samples_ms=samples,median_ms=statistics.median(samples),p95_ms=ordered[min(len(samples)-1,int(.95*len(samples)))])


def main():
    result={'platform':platform.platform(),'python':sys.version.split()[0]}
    with live.LiveSession(stop_grace=.15) as session:
        t=time.perf_counter();run=session.start('tests.unit.live_worker_fixtures:blocked')
        until(run,lambda s:'phase' in s['canvas']['slots'])
        result['startup_to_first_output_ms']=1000*(time.perf_counter()-t)
        result['worker_rss_mib']=int(subprocess.check_output(['ps','-o','rss=','-p',str(run._process.pid)]).strip())/1024
        url=session.serve(run);origin='http://'+urlsplit(url).netloc;times=[]
        for i in range(20):
            data=json.dumps(dict(kind='pause',run_id=run.id,command_id='bench'+str(i))).encode()
            request=urllib.request.Request(url+'command',data=data,headers={'Origin':origin,'Content-Type':'application/json'})
            t=time.perf_counter();ack=json.load(urllib.request.urlopen(request));times.append(1000*(time.perf_counter()-t))
            assert ack['status']=='accepted'
        result['http_ack_while_worker_blocked']=distribution(times)
        t=time.perf_counter();run.stop();s=run.wait(3)
        result['noncooperative_stop_ms']=1000*(time.perf_counter()-t)
        assert run._process.poll() is not None and s['state']=='cancelled'
        result['hard_stop_reported_loss']='lost' in s['error'];session.release(run)
        run=session.start('wolfsymb.live.examples:driven_oscillator',steps=2000,delay=.003)
        until(run,lambda s:'drive' in s['controls']);times=[]
        for i in range(20):
            t=time.perf_counter();run.set_parameters({'drive':i/100},expected_revision=i)
            until(run,lambda s:s['applied_revision']==i+1);times.append(1000*(time.perf_counter()-t))
        result['command_to_applied_checkpoint']=distribution(times)
        run.stop();run.wait(3)
        result['bounded_commands']=len(run.snapshot()['commands'])
        result['processes_reaped']=run._process.poll() is not None
        result['snapshot_bytes']=len(json.dumps(run.snapshot()))
    result['host_thread_closed']=not session._host or not session._host.thread.is_alive()
    result['parent_peak_rss_mib']=resource.getrusage(resource.RUSAGE_SELF).ru_maxrss/(1024**2 if sys.platform=='darwin' else 1024)
    root=Path(__file__).resolve().parents[2]
    paths=[Path(__file__).resolve(),*sorted((root/'python/wolfsymb/live').glob('*.py'))]
    result['sha256']={str(p.relative_to(root)):hashlib.sha256(p.read_bytes()).hexdigest() for p in paths}
    print(json.dumps(result,indent=2))


if __name__=='__main__':main()
