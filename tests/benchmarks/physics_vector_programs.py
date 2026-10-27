"""Public solves/vector evaluation with seven fresh warm calls and no answer cache.

Use the same harness and native binary in parent and implementation Python trees.
Cold time clears both numerical and derivative caches, after library imports.
Compilation counts are measured separately, outside all timing samples.
"""
from pathlib import Path
from unittest.mock import patch
import argparse,cProfile,hashlib,json,platform,resource,statistics,time
import numpy as np
import scipy
import wolfsymb as w
from wolfsymb.numerics import optimize as opt,functions as nf
from wolfsymb.numerics.cache import clear_caches,caches
from physics_structured_hessian import cases as previous_cases


def cases():
    for name,n,f,vs in previous_cases():
        if name in ('diagonal1000','chain300','band2300','dense20','dense100','dense300'):
            yield name,n,15,lambda f=f,vs=vs:w.find_minimum(f,vs,[0]*len(vs)),[1]*n
    n=400;vs=w.symbols(' '.join('vectorDense'+str(i) for i in range(n)))
    f=sum((i+1)*(v-1)**2 for i,v in enumerate(vs))+sum(v-1 for v in vs)**2
    yield 'dense400',n,15,lambda:w.find_minimum(f,vs,[0]*n),[1]*n
    x,y=w.symbols('vectorBenchX vectorBenchY');s=w.sin(x+y)+w.cos(x-y)
    for digits in (15,50):
        f=w.NumericFunction([(i+1)*s+s*s for i in range(1000)],(x,y))
        # sin(0)+cos(0)=1: exact truth, no dependency on either evaluator.
        yield 'shared1000d'+str(digits),1000,digits,lambda f=f,d=digits:f(0,0,digits=d),list(range(2,1002))
    vs=w.symbols(' '.join('vectorIndependent'+str(i) for i in range(1000)))
    f=w.NumericFunction([w.sin(v)+v*v for v in vs],vs)
    yield 'independent1000',1000,15,lambda:f(*([0]*1000)),[0]*1000


def run(profile=False):
    from scipy.optimize import minimize
    from scipy.linalg import cholesky_banded
    rows=[]
    for name,n,digits,call,truth in cases():
        clear_caches();opt._derivatives.cache_clear()
        def verify(r):
            if hasattr(r,'converged'):
                assert r.converged and r.stability.classification=='strict_local_minimum',(name,r.reason)
                assert len(r.stability.tangent_eigenvalues)==n
                assert abs(float(r.value))<1e-12
                values=r.point
            else:values=r.values
            error=max(abs(float(v)-t) for v,t in zip(values,truth))
            assert len(values)==n and error<1e-9,(name,error)
            return error
        start=time.perf_counter();r=call();cold=time.perf_counter()-start;verify(r)
        samples=[]
        for _ in range(7):
            start=time.perf_counter();r=call();samples.append(time.perf_counter()-start);error=verify(r)
        with patch.object(nf,'_compile_program',wraps=nf._compile_program) as compiler:
            verify(call());warm_compilations=compiler.call_count
        if profile and name=='dense300':
            pr=cProfile.Profile();pr.runcall(call);pr.dump_stats('/tmp/vector-programs.prof')
        row=dict(name=name,n=n,digits=digits,first_call_seconds=cold,seconds=statistics.median(samples),samples=samples,warm_compilations=warm_compilations,error=error,cache=[c.info() for c in caches()],process_peak_rss_bytes=resource.getrusage(resource.RUSAGE_SELF).ru_maxrss)
        if hasattr(r,'stability'):row.update(stationarity=r.stability.stationarity,eigenvalues=list(r.stability.tangent_eigenvalues))
        rows.append(row);print(name,round(cold*1000,3),round(row['seconds']*1000,3),'ms cold/warm;',warm_compilations,'warm compilations',flush=True)
    return dict(python=platform.python_version(),numpy=np.__version__,scipy=scipy.__version__,platform=platform.platform(),native_sha256=hashlib.sha256(Path(w._core.__file__).read_bytes()).hexdigest(),methodology=__doc__,memory='Cumulative macOS process peak RSS; cache accounted bytes are storage estimates, not strict heap bounds.',rows=rows)

if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('--output',type=Path,required=True);p.add_argument('--profile',action='store_true');a=p.parse_args()
    a.output.write_text(json.dumps(run(a.profile),indent=2)+'\n')
