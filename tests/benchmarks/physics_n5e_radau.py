"""Radau tableau cold/warm preparation and full-output accuracy audit."""
import argparse,hashlib,json,platform,resource,statistics,subprocess,sys,time
from pathlib import Path
from fractions import Fraction as F
from types import SimpleNamespace
import wolfsymb as w
from wolfsymb.numerics import ode_radau
from wolfsymb.numerics.values import context
ROOT=Path(__file__).resolve().parents[2]
BASE='207f38dfe35fdcb69e8e2e1a14bd6c067776ffdc'

def select(variant):
    assert hasattr(w._core,'radau_tableau'),'Rebuild native extension before benchmarking'
    if variant=='parent':
        source=subprocess.check_output(['git','show',BASE+':python/wolfsymb/numerics/ode_radau.py'],cwd=ROOT,text=True)
        ns={'__name__':'wolfsymb.numerics._frozen_radau','__package__':'wolfsymb.numerics'}
        exec(compile(source,'<frozen N5d Radau>','exec'),ns);ode_radau.Radau=ns['Radau'];ode_radau.Dense=ns['Dense'];ode_radau.coefficients=ns['coefficients']
    elif variant not in ('native_cold','native_warm'):raise ValueError(variant)

def clear_tableaux():
    from wolfsymb.numerics.cache import caches
    cache=caches()[1]
    for key in list(cache.entries):
        if isinstance(key,tuple) and key[:1]==('radau-tableau-v1',):
            _,weight=cache.entries.pop(key);cache.weight-=weight


def tableau(n,d,s):
    c=context(d+max(25,s+12))
    start=time.perf_counter();cpu=time.process_time();nodes,A,basis=ode_radau.coefficients(c,s)
    elapsed=time.perf_counter()-start;cpu=time.process_time()-cpu
    high=context(c.dps+60);xs=[high.make_mpf(x._mpf_) for x in nodes];error=high.zero
    for i in range(s):
        for degree in range(s):
            error=max(error,abs(high.fsum(high.make_mpf(A[i][j]._mpf_)*xs[j]**degree for j in range(s))-xs[i]**(degree+1)/(degree+1)))
    for degree in range(2*s-1):
        error=max(error,abs(high.fsum(high.make_mpf(A[-1][j]._mpf_)*xs[j]**degree for j in range(s))-high.one/(degree+1)))
    target=high.mpf(10)**(-c.dps+s+3);assert error<target
    return dict(seconds=elapsed,cpu_seconds=cpu,error=str(error),error_target=str(target),output_values=2*s*s+2*s)

def ivp(n,d,s):
    start=time.perf_counter();cpu=time.process_time()
    t=w.symbol('n5eTime');ys=w.symbols(' '.join('n5eY'+str(i) for i in range(n)))
    # Coupled triangular system; every state has an independent analytic oracle.
    rhs=[-20*ys[0]]+[-20*ys[i]+ys[i-1] for i in range(1,n)]
    end=F(1,10**6) if d==200 else F(1,20);goal=d-8
    sol=w.solve_ivp(w.ODESystem(rhs,ys,t),(0,end),[1]*n,digits=d,method='Radau',radau_stages=s,
        rtol=F(1,10**goal),atol=F(1,10**goal),max_steps=300,max_evaluations=50000)
    assert sol.complete,sol.reason
    rows=[sol(end*F(k,64)) for k in range(1,65)]
    elapsed=time.perf_counter()-start;cpu=time.process_time()-cpu
    c=context(d+50);error=c.zero
    for k,row in enumerate(rows,1):
        x=c.mpf(end.numerator*k)/(end.denominator*64);term=c.one;partial=c.one
        for i,v in enumerate(row.values):
            if i:term*=x/i;partial+=term
            error=max(error,abs(v.to_mpmath(c)-c.exp(-20*x)*partial))
    target=c.mpf(10)**(-d+6);assert error<target,(str(error),str(target))
    return dict(seconds=elapsed,cpu_seconds=cpu,error=str(error),error_target=str(target),
        output_values=n*64,steps=sol.steps,evaluations=sol.evaluations,diagnostics=sol.implicit_diagnostics)

def child(case):
    select(case['variant']);f=tableau if case['kind']=='tableau' else ivp
    args=case['states'],case['digits'],case['stages']
    def run():
        if case['variant']=='native_cold':clear_tableaux()
        return f(*args)
    run();rows=[run() for _ in range(case.get('repeats',3))]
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
    row['observed_peak_rss_bytes']=peak;return row

if __name__=='__main__':
    a=argparse.ArgumentParser();a.add_argument('--case');a.add_argument('--output',default='tests/benchmarks/physics_n5e_results.json');a.add_argument('--suite',choices=['tableau','ivp','all'],default='all');args=a.parse_args()
    if args.case:print(json.dumps(child(json.loads(args.case))));sys.exit()
    files=['python/wolfsymb/numerics/ode_radau.py','bindings/numeric_linear.cpp','bindings/numeric_radau_tableau.hpp','python/wolfsymb/numerics/cache.py','bindings/numeric_dyadic.hpp','tests/benchmarks/physics_n5e_radau.py']
    receipt=dict(parent=BASE,python=platform.python_version(),platform=platform.platform(),
        native_sha256=hashlib.sha256(Path(w._core.__file__).read_bytes()).hexdigest(),
        source_sha256={p:hashlib.sha256((ROOT/p).read_bytes()).hexdigest() for p in files},
        scope='tableau: complete nodes, matrix and basis preparation including cache restoration; IVP: symbolic preparation + complete solve + 64 full-state public outputs; independent moment/analytic oracles outside timing; cold clears only tableaux, warm retains them',
        limits=dict(seconds_per_process=60,rss_bytes=512*1024**2),cases=[])
    specs=[]
    if args.suite in ('tableau','all'):
        specs += [('tableau',1,d,s) for d,s in [(30,3),(30,9),(30,17),(50,17),(100,33),(200,41)]]
    if args.suite in ('ivp','all'):specs += [('ivp',n,d,s) for n,d,s in [(2,30,9),(4,30,17),(8,30,17),(2,50,17),(2,100,33),(2,200,41)]]
    for index,(kind,n,d,s) in enumerate(specs):
        for variant in (('parent','native_cold','native_warm') if index%2==0 else ('native_warm','native_cold','parent')):
            row=bounded(dict(kind=kind,states=n,digits=d,stages=s,variant=variant,repeats=3));receipt['cases'].append(row)
            Path(args.output).write_text(json.dumps(receipt,indent=2)+'\n')
            print(kind,n,d,s,variant,row['status'],row.get('median_seconds'),flush=True)
