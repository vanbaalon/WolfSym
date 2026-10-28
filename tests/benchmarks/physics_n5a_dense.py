"""Sequential, watchdog-bounded MP full-output benchmark against frozen c10af99."""
import argparse,ast,hashlib,json,os,platform,resource,statistics,subprocess,sys,time
from fractions import Fraction as F
from pathlib import Path
import wolfsymb as w
from wolfsymb.numerics import ode
from wolfsymb.numerics.values import context
ROOT=Path(__file__).resolve().parents[2]
BASE='c10af991fb30ea4c47453886e8ce2e3ab60544d5'


def select(variant):
    if variant=='parent':
        source=subprocess.check_output(['git','show',BASE+':python/wolfsymb/numerics/ode.py'],cwd=ROOT,text=True)
        node=next(n for n in ast.parse(source).body if isinstance(n,ast.ClassDef) and n.name=='_Polynomial')
        ns={'api':w.api};exec(compile(ast.Module(body=[node],type_ignores=[]),'<frozen parent _Polynomial>','exec'),ns)
        ode._Polynomial=ns['_Polynomial'];w._core.DENSE_POLYNOMIAL_MAX_DEGREE=256
    elif variant!='dyadic':raise ValueError(variant)


def workload(n,d,samples=64):
    start=time.perf_counter();cpu=time.process_time()
    t=w.symbol('n5Time');ys=w.symbols(' '.join('n5Y'+str(i) for i in range(n)))
    rhs=[ys[0]]+[ys[i]+ys[i-1] for i in range(1,n)]
    solution=w.solve_ivp(w.ODESystem(rhs,ys,t),(0,F(1,4)),[1]*n,digits=d,method='Taylor',
        rtol=F(1,10**(d-6)),atol=F(1,10**(d-4)),max_steps=1000,max_evaluations=10000)
    assert solution.complete,solution.reason
    vals=[solution(F(k,4*samples)) for k in range(1,samples+1)]
    elapsed=time.perf_counter()-start;cpu=time.process_time()-cpu
    c=context(d+50);error=c.zero
    for k,values in enumerate(vals,1):
        x=c.mpf(k)/(4*samples);term=c.one;s=c.one;e=c.exp(x)
        for i,v in enumerate(values.values):
            if i:term*=x/i;s+=term
            error=max(error,abs(v.to_mpmath(c)-e*s))
    assert error<c.mpf(10)**(-d+10),(n,d,str(error))
    return dict(seconds=elapsed,cpu_seconds=cpu,error=str(error),steps=solution.steps,
        evaluations=solution.evaluations,samples=samples,output_values=n*samples,
        degrees=[max(len(row)-1 for row in segment[2].coefficients) for segment in solution.segments],
        native_segments=sum(bool(segment[2]._native) for segment in solution.segments))


def child(case):
    select(case['variant']);workload(case['states'],case['digits'],case.get('samples',64))
    rows=[workload(case['states'],case['digits'],case.get('samples',64)) for _ in range(case.get('repeats',3))]
    return dict(**case,status='passed',median_seconds=statistics.median(r['seconds'] for r in rows),
        median_cpu_seconds=statistics.median(r['cpu_seconds'] for r in rows),runs=rows,
        peak_rss_bytes=resource.getrusage(resource.RUSAGE_SELF).ru_maxrss)


def bounded(case):
    p=subprocess.Popen([sys.executable,__file__,'--case',json.dumps(case)],stdout=subprocess.PIPE,stderr=subprocess.PIPE,text=True)
    start=time.monotonic();peak=0;failure=None
    try:
        while p.poll() is None:
            try:rss=int(subprocess.check_output(['ps','-o','rss=','-p',str(p.pid)],text=True).strip() or 0)*1024
            except (subprocess.CalledProcessError,ValueError):rss=0
            peak=max(peak,rss)
            if rss>512*1024**2:failure='rss_limit';break
            if time.monotonic()-start>60:failure='timeout';break
            time.sleep(.1)
    finally:
        if p.poll() is None:
            p.terminate()
            try:p.wait(timeout=2)
            except subprocess.TimeoutExpired:p.kill();p.wait()
    out,err=p.communicate()
    row=dict(**case,status=failure or 'failed',stderr=err[-1800:]) if failure or p.returncode else json.loads(out)
    row['observed_peak_rss_bytes']=peak
    return row


if __name__=='__main__':
    a=argparse.ArgumentParser();a.add_argument('--case');a.add_argument('--output',default='tests/benchmarks/physics_n5a_results.json');args=a.parse_args()
    if args.case:print(json.dumps(child(json.loads(args.case))));sys.exit()
    files=['python/wolfsymb/numerics/ode.py','bindings/numeric_interpolation.cpp','bindings/numeric_dyadic.hpp','tests/benchmarks/physics_n5a_dense.py']
    receipt=dict(parent=BASE,python=platform.python_version(),platform=platform.platform(),
        native_sha256=hashlib.sha256(Path(w._core.__file__).read_bytes()).hexdigest(),
        source_sha256={p:hashlib.sha256((ROOT/p).read_bytes()).hexdigest() for p in files},
        scope='whole symbolic preparation, coupled Taylor solve and all 64 full-state public NumericArray outputs; oracle outside timing',
        limits=dict(seconds_per_process=60,rss_bytes=512*1024**2),cases=[])
    for d in (30,50,100,200):
        for n in (2,20,64,128):
            for variant in ('parent','dyadic'):
                row=bounded(dict(states=n,digits=d,variant=variant,repeats=3));receipt['cases'].append(row)
                Path(args.output).write_text(json.dumps(receipt,indent=2)+'\n')
                print(n,d,variant,row['status'],row.get('median_seconds'),flush=True)
                if row['status']!='passed':sys.exit(1)
