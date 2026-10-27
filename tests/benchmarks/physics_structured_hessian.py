"""Matched fresh public solves; import costs excluded, validation outside timers.

Use the same script and native binary against parent and implementation trees.
Seven warm solves per case, with new per-solve state; cold clears preparation and
symbolic derivative caches. All tangent eigenvalues must still be returned.
"""
from pathlib import Path
import argparse,cProfile,hashlib,json,platform,resource,statistics,time
import numpy as np
import scipy
import wolfsymb as w
from wolfsymb.numerics import optimize as opt
from wolfsymb.numerics.cache import clear_caches,caches


def cases():
    for kind,sizes in [('diagonal',(20,100,300,1000)),('chain',(20,100,300,1000)),('band2',(100,300)),('dense',(20,100,300))]:
        for n in sizes:
            vs=w.symbols(' '.join('structuredX'+str(i) for i in range(n)))
            f=sum((i+1)*(v-1)**2 for i,v in enumerate(vs))
            if kind in ('chain','band2'):
                f+=sum((a-b)**2 for a,b in zip(vs,vs[1:]))
            if kind=='band2':f+=sum((a-b)**2 for a,b in zip(vs,vs[2:]))
            if kind=='dense':f+=sum(v-1 for v in vs)**2
            yield kind+str(n),n,f,vs


def run(profile=False):
    from scipy.optimize import minimize
    from scipy.linalg import cholesky_banded,eigvalsh_tridiagonal
    rows=[]
    for name,n,f,vs in cases():
        clear_caches();opt._derivatives.cache_clear()
        def call():return w.find_minimum(f,vs,[0]*n)
        def verify(r):
            assert r.converged and r.stability.classification=='strict_local_minimum',(name,r.reason)
            assert len(r.stability.tangent_eigenvalues)==n
            error=max(abs(float(v)-1) for v in r.point)
            assert error<1e-9 and abs(float(r.value))<1e-12,(name,error)
            return error
        start=time.perf_counter();r=call();cold=time.perf_counter()-start;verify(r)
        samples=[]
        for _ in range(7):
            start=time.perf_counter();r=call();samples.append(time.perf_counter()-start);error=verify(r)
        if profile and name=='chain300':
            pr=cProfile.Profile();pr.runcall(call);pr.dump_stats('/tmp/structured-hessian.prof')
        row=dict(name=name,n=n,first_call_seconds=cold,seconds=statistics.median(samples),samples=samples,point_error=error,stationarity=r.stability.stationarity,classification=r.stability.classification,eigenvalues=list(r.stability.tangent_eigenvalues),cache=[c.info() for c in caches()],process_peak_rss_bytes=resource.getrusage(resource.RUSAGE_SELF).ru_maxrss)
        rows.append(row);print(name,round(cold*1000,3),round(row['seconds']*1000,3),'ms cold/warm',flush=True)
    return dict(python=platform.python_version(),numpy=np.__version__,scipy=scipy.__version__,platform=platform.platform(),native_sha256=hashlib.sha256(Path(w._core.__file__).read_bytes()).hexdigest(),methodology=__doc__,memory='Cumulative macOS process peak RSS, not case-specific allocation; cache budgets are accounted estimates.',rows=rows)

if __name__=='__main__':
    parser=argparse.ArgumentParser();parser.add_argument('--output',type=Path,required=True);parser.add_argument('--profile',action='store_true');a=parser.parse_args()
    a.output.write_text(json.dumps(run(a.profile),indent=2)+'\n')
