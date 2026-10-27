"""Warm observer overhead with identical numerical routes and a real file mailbox."""
import hashlib
import json
import os
import math
from pathlib import Path
import platform
import statistics
import tempfile
import time

import scipy
import wolfsymb as w
from wolfsymb.numerics.roots import find_root
from wolfsymb.numerics.optimize import find_minimum
from wolfsymb.numerics.quadrature import nintegrate
from wolfsymb.live import SnapshotFileSink
from wolfsymb.live.worker import WorkerCanvas
from wolfsymb.live.jobs import IterationObserver

x,y=w.symbols('observerBenchmarkX observerBenchmarkY')
fn=w.NumericFunction(lambda t: t*t-2, jacobian=lambda t:[[2*t]])
objective=(1-x)**2+100*(y-x*x)**2

def case(name,observer):
    if name=='root':return find_root(fn,initial=1.,method='newton',observer=observer)
    if name=='minimum':return find_minimum(objective,[x,y],[-1,1],observer=observer)
    return nintegrate(w.exp(-x*x),(x,*[k/4 for k in range(17)]),method='gauss-kronrod',observer=observer)


def run():
    records=[]
    with tempfile.TemporaryDirectory(prefix='n3b-bench-') as directory:
        folder=Path(directory)
        config=dict(title='Observer benchmark',max_bytes=65536,run_id='a'*32,parent_pid=os.getppid())
        SnapshotFileSink(folder/'commands.json').write(dict(run_id=config['run_id'],stop=False,commands=[]))
        for name in ('root','minimum','quadrature'):
            baseline=case(name,None)
            mode_names=('ordinary','discard_observer','live_observer')
            def solve(mode):
                observer=None if mode=='ordinary' else (lambda event:None) if mode=='discard_observer' else IterationObserver(WorkerCanvas(folder,config))
                return case(name,observer)
            for mode in mode_names:assert repr(solve(mode))==repr(baseline)
            samples={mode:[] for mode in mode_names}
            for repeat in range(7):
                # Rotate order to reduce consistent warm-up/drift bias.
                for mode in mode_names[repeat%3:]+mode_names[:repeat%3]:
                    start=time.perf_counter()
                    for _ in range(100):solve(mode)
                    samples[mode].append((time.perf_counter()-start)/100)
            modes={mode:dict(seconds=values,median_seconds=statistics.median(values)) for mode,values in samples.items()}
            value=float(baseline.root if name=='root' else baseline.value)
            truth=math.sqrt(2) if name=='root' else 0. if name=='minimum' else math.sqrt(math.pi)*math.erf(4)/2
            absolute_error=abs(value-truth)
            assert baseline.converged and absolute_error<1e-10
            records.append(dict(case=name,evaluations=baseline.evaluations,converged=baseline.converged,
                                value=str(baseline.root if name=='root' else baseline.value),absolute_error=absolute_error,modes=modes))
    return dict(python=platform.python_version(),scipy=scipy.__version__,platform=platform.platform(),
                scope='warm full solver call, 7 rotating batches of 100; live includes actual mailbox/checkpoint and snapshot writes; excludes worker startup/UI',cases=records)


if __name__=='__main__':
    import sys
    result=run()
    root=Path(__file__).resolve().parents[2]
    paths=['python/wolfsymb/numerics/'+p+'.py' for p in ('observers','roots','optimize','quadrature')]+['python/wolfsymb/live/jobs.py','tests/benchmarks/physics_n3b_observers.py']
    result['sha256']={p:hashlib.sha256((root/p).read_bytes()).hexdigest() for p in paths}
    Path(sys.argv[1]).write_text(json.dumps(result,indent=2)+'\n')
    print(json.dumps(result,indent=2))
