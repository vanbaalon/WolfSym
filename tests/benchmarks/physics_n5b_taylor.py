"""Sequential bounded N5b full-output audit, frozen N5a TaylorProgram baseline."""
import argparse,hashlib,json,platform,resource,statistics,subprocess,sys,time
from fractions import Fraction as F
from pathlib import Path
import wolfsymb as w
from wolfsymb.numerics import ode_taylor
from wolfsymb.numerics.values import context,scalar
ROOT=Path(__file__).resolve().parents[2]
BASE='c7286735473f96cdc5252be24e48f9b835137ad3'


def select(variant):
    if variant=='parent':
        source=subprocess.check_output(['git','show',BASE+':python/wolfsymb/numerics/ode_taylor.py'],cwd=ROOT,text=True)
        ns={'__name__':'wolfsymb.numerics._frozen_taylor','__package__':'wolfsymb.numerics'}
        exec(compile(source,'<frozen N5a TaylorProgram>','exec'),ns)
        ode_taylor.TaylorProgram=ns['TaylorProgram']
    elif variant!='native':raise ValueError(variant)


def workload(n,d,kind):
    start=time.perf_counter();cpu=time.process_time()
    t=w.symbol('n5bTime');ys=w.symbols(' '.join('n5bY'+str(i) for i in range(n)))
    end=F(1,4) if kind=='linear' else F(1,8)
    initial=[1]*n
    if kind=='linear':rhs=[ys[0]]+[ys[i]+ys[i-1] for i in range(1,n)]
    elif kind=='square':rhs=[ys[0]*v for v in ys]
    elif kind=='cancellation':rhs=[10**60-v for v in ys];initial=[10**60-1]*n
    elif kind=='unsupported':rhs=[w.sin(t)]*n
    else:raise ValueError(kind)
    solution=w.solve_ivp(w.ODESystem(rhs,ys,t),(0,end),initial,digits=d,method='Taylor',
        rtol=F(1,10**(d-6)),atol=F(1,10**(d-4)),max_steps=1000,max_evaluations=10000)
    assert solution.complete,solution.reason
    values=[solution(end*F(k,64)) for k in range(1,65)]
    elapsed=time.perf_counter()-start;cpu=time.process_time()-cpu
    c=context(d+60);error=c.zero
    for k,row in enumerate(values,1):
        x=scalar(end*F(k,64),c);term=c.one;partial=c.one;e=c.exp(x)
        for i,v in enumerate(row.values):
            if kind=='linear':
                if i:term*=x/i;partial+=term
                truth=e*partial
            elif kind=='square':truth=1/(1-x)
            elif kind=='cancellation':truth=10**60-c.exp(-x)
            else:truth=2-c.cos(x)
            # Cancellation control measures the small observable A-y, in absolute
            # units, not a deceptively easy relative error of the huge state.
            error=max(error,abs(v.to_mpmath(c)-truth))
    target=c.mpf(10)**(-d+10+(60 if kind=='cancellation' else 0))
    assert error<target,(n,d,kind,str(error),str(target))
    return dict(seconds=elapsed,cpu_seconds=cpu,error=str(error),error_target=str(target),
        steps=solution.steps,evaluations=solution.evaluations,output_values=n*64,
        degrees=[max(len(row)-1 for row in s[2].coefficients) for s in solution.segments])


def child(case):
    select(case['variant']);workload(case['states'],case['digits'],case['kind'])
    rows=[workload(case['states'],case['digits'],case['kind']) for _ in range(case.get('repeats',3))]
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
    a=argparse.ArgumentParser();a.add_argument('--case');a.add_argument('--output',default='tests/benchmarks/physics_n5b_results.json');args=a.parse_args()
    if args.case:print(json.dumps(child(json.loads(args.case))));sys.exit()
    files=['python/wolfsymb/numerics/ode_taylor.py','bindings/numeric_interpolation.cpp','bindings/numeric_taylor.hpp','bindings/numeric_dyadic.hpp','tests/benchmarks/physics_n5b_taylor.py']
    receipt=dict(parent=BASE,python=platform.python_version(),platform=platform.platform(),
        native_sha256=hashlib.sha256(Path(w._core.__file__).read_bytes()).hexdigest(),
        source_sha256={p:hashlib.sha256((ROOT/p).read_bytes()).hexdigest() for p in files},
        scope='symbolic preparation + Taylor solve + 64 full-state public outputs; analytic oracle outside timing',
        limits=dict(seconds_per_process=60,rss_bytes=512*1024**2),cases=[])
    cases=[(n,d,'linear') for d in (30,50,100,200) for n in (2,20,64,128)]
    cases += [(n,d,'square') for d in (50,200) for n in (2,20,64,128)]
    cases += [(20,100,'cancellation'),(2,50,'unsupported')]
    for index,(n,d,kind) in enumerate(cases):
        for variant in (('parent','native') if index%2==0 else ('native','parent')):
            row=bounded(dict(states=n,digits=d,kind=kind,variant=variant,repeats=3));receipt['cases'].append(row)
            Path(args.output).write_text(json.dumps(receipt,indent=2)+'\n')
            print(n,d,kind,variant,row['status'],row.get('median_seconds'),flush=True)
            if row['status']!='passed':sys.exit(1)
