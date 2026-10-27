"""Compare derivative construction and full solves on a fixed native binary.

Public timings clear numerical and derivative caches before the first call, with
imports warmed. Seven warm calls follow. Verification is outside timing. The
optional probe measures scalar entries, dependency-selected reverse rows and the
native dense Hessian; the latter includes the initial gradient and dense storage.
"""
from pathlib import Path
from unittest.mock import patch
import argparse,cProfile,hashlib,json,platform,statistics,time
import numpy as np
import scipy
import wolfsymb as w
from wolfsymb.numerics import optimize as opt,functions as nf
from wolfsymb.numerics.cache import clear_caches,caches
from physics_vector_programs import cases as vector_cases


def cases():
    for name,n,d,call,truth in vector_cases():
        if not name.startswith(('shared','independent')):yield name,n,d,call,truth
    n=100;vs=tuple(w.symbols(' '.join('fullDense'+str(i) for i in range(n))))
    # Strictly diagonally dominant dense rational matrix; not diagonal+rank one.
    A=np.array([[1+((min(i,j)+2)*(max(i,j)+7)+i*j)%11 for j in range(n)] for i in range(n)],dtype=int)
    np.fill_diagonal(A,0)
    for i in range(n):A[i,i]=1+sum(abs(A[i,j]) for j in range(n))
    f=sum(int(A[i,j])*(vs[i]-1)*(vs[j]-1) for i in range(n) for j in range(i,n))
    yield 'fullDense100',n,15,lambda:w.find_minimum(f,vs,[0]*n),[1]*n


def probes():
    rows=[]
    for kind,n in [('diag',100),('pair',100),('chain',100),('band4',100),('dense',20),('dense',100),('dense',300)]:
        vs=tuple(w.symbols(' '.join('probeH'+str(i) for i in range(n))))
        f=sum((i+1)*(v-1)**2 for i,v in enumerate(vs))
        if kind in ('chain','band4'):
            for d in range(1,5 if kind=='band4' else 2):f+=sum((a-b)**2 for a,b in zip(vs,vs[d:]))
        if kind=='pair':f+=sum((vs[i]-vs[i+1])**2 for i in range(0,n,2))
        if kind=='dense':f+=sum(v-1 for v in vs)**2
        start=time.perf_counter();g=w.gradient(f,vs);gt=time.perf_counter()-start
        columns={v:i for i,v in enumerate(vs)}
        deps=[tuple(sorted(columns[v] for v in w.free_symbols(e) if v in columns)) for e in g]
        calls={'scalar':lambda:[[w.diff(e,vs[j]) for j in js] for e,js in zip(g,deps)],
               'rows':lambda:[w.gradient(e,[vs[j] for j in js]) if js else [] for e,js in zip(g,deps)],
               'native':lambda:w.hessian(f,vs)}
        row=dict(name=kind+str(n),gradient_seconds=gt);reference=None
        for method,call in calls.items():
            times=[]
            for _ in range(3):
                start=time.perf_counter();result=call();times.append(time.perf_counter()-start)
            if method=='scalar':reference=result
            if method=='rows':assert result==reference
            if method=='native':assert [[r[j] for j in js] for r,js in zip(result,deps)]==reference
            row[method]=dict(seconds=statistics.median(times),samples=times)
        rows.append(row);print(row['name'],*[round(row[k]['seconds']*1000,3) for k in calls],'ms scalar/rows/native',flush=True)
    return rows


def run(profile=False):
    from scipy.optimize import minimize
    from scipy.linalg import cholesky_banded
    rows=[]
    for name,n,d,call,truth in cases():
        clear_caches();opt._derivatives.cache_clear()
        def verify(r):
            assert r.converged and r.stability.classification=='strict_local_minimum',(name,r.reason)
            assert len(r.stability.tangent_eigenvalues)==n and abs(float(r.value))<1e-10
            err=max(abs(float(v)-t) for v,t in zip(r.point,truth));assert err<1e-9
            return err
        start=time.perf_counter();r=call();cold=time.perf_counter()-start;verify(r)
        samples=[]
        for _ in range(7):
            start=time.perf_counter();r=call();samples.append(time.perf_counter()-start);err=verify(r)
        with patch.object(nf,'_compile_program',wraps=nf._compile_program) as compiler:verify(call());warm_compilations=compiler.call_count
        if profile and name=='dense300':
            clear_caches();opt._derivatives.cache_clear()
            p=cProfile.Profile();p.runcall(call);p.dump_stats('/tmp/hessian-preparation-cold.prof')
        row=dict(name=name,n=n,digits=d,first_call_seconds=cold,seconds=statistics.median(samples),samples=samples,error=err,warm_compilations=warm_compilations,stationarity=r.stability.stationarity,eigenvalues=list(r.stability.tangent_eigenvalues),cache=[c.info() for c in caches()])
        rows.append(row);print(name,round(cold*1000,3),round(row['seconds']*1000,3),'ms cold/warm',flush=True)
    return rows

if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('--output',type=Path,required=True);p.add_argument('--probes',action='store_true');p.add_argument('--profile',action='store_true');a=p.parse_args()
    result=dict(baseline_commit='c4465ca',python=platform.python_version(),numpy=np.__version__,scipy=scipy.__version__,platform=platform.platform(),native_sha256=hashlib.sha256(Path(w._core.__file__).read_bytes()).hexdigest(),methodology=__doc__,rows=probes() if a.probes else run(a.profile))
    a.output.write_text(json.dumps(result,indent=2)+'\n')
