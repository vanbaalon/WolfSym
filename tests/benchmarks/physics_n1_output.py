"""Sequential live-output microbenchmarks; no kernel, children, or browser.
Run from the checkout: python tests/benchmarks/physics_n1_output.py
Timings are producer/serialization costs, not browser paint latency.
"""
import hashlib
import json
from pathlib import Path
import platform
import resource
import statistics
import sys
import tempfile
import time
import tracemalloc

from wolfsymb import live


def timed(fn, repeats=5):
    samples=[]
    for _ in range(repeats):
        start=time.perf_counter();fn();samples.append(time.perf_counter()-start)
    return {'median_seconds':statistics.median(samples),'samples_seconds':samples}


def solve(canvas=None, every=10000, gated=False):
    x,v=1.,0.;dt=.0001
    series=canvas.series('x',max_points=1000) if canvas else None
    for i in range(200000):
        v-=.5*dt*x;x+=dt*v;v-=.5*dt*x
        if (i+1)%every==0 and canvas and (not gated or canvas.ready or i==199999):
            series.append((i+1)*dt,x);canvas.progress((i+1)/200000);canvas.flush()
    if canvas:canvas.finish()
    return x,v


def main():
    base=solve()
    assert solve(live.canvas())==base
    result={'platform':platform.platform(),'python':sys.version.split()[0], 'steps':200000,
            'notes':['Same Verlet arithmetic and reporting-boundary branch with output on/off.',
                     'No sleep in timing. File sink is throttled at 10Hz; final flush forced.',
                     'No Mathematica numerical speed comparison: this packet adds output only.']}
    result['disabled']=timed(solve)
    result['null_20_reports']=timed(lambda:solve(live.canvas()))
    result['gated_200_boundaries']=timed(lambda:solve(live.canvas(),every=1000,gated=True))
    result['null_200_reports']=timed(lambda:solve(live.canvas(),every=1000))
    with tempfile.TemporaryDirectory() as folder:
        result['file_20_reports']=timed(lambda:solve(live.canvas(sink=live.SnapshotFileSink(Path(folder)/'frame.json'))))
    for key in ['null_20_reports','null_200_reports','file_20_reports','gated_200_boundaries']:
        result[key]['overhead_percent']=100*(result[key]['median_seconds']/result['disabled']['median_seconds']-1)
    c=live.canvas();s=c.series('trace',max_points=1000)
    batch=[[i,i*.25] for i in range(100)]
    result['100000_points_batched']=timed(lambda:[s.extend(batch) for _ in range(1000)],repeats=3)
    tracemalloc.start()
    for _ in range(1000):s.extend(batch)
    current1,_=tracemalloc.get_traced_memory()
    for _ in range(1000):s.extend(batch)
    current2,peak=tracemalloc.get_traced_memory();tracemalloc.stop()
    result['bounded_window']={'retained_points':len(c.snapshot()['slots']['trace']['points']),
        'total_points':c.snapshot()['slots']['trace']['total'],'retained_bytes_bound':c.retained_bytes,
        'traced_current_first_bytes':current1,'traced_current_second_bytes':current2,'traced_peak_bytes':peak}
    result['peak_rss_mib']=resource.getrusage(resource.RUSAGE_SELF).ru_maxrss/(1024**2 if sys.platform=='darwin' else 1024)
    root=Path(__file__).resolve().parents[2]
    result['sha256']={str(p.relative_to(root)):hashlib.sha256(p.read_bytes()).hexdigest()
        for p in [Path(__file__).resolve(),root/'python/wolfsymb/live/__init__.py']}
    print(json.dumps(result,indent=2))


if __name__=='__main__':main()
