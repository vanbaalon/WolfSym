"""Bounded native Radau audit: complete linear corrections and full IVP outputs."""
import argparse,hashlib,json,platform,resource,statistics,subprocess,sys,time
from pathlib import Path
from fractions import Fraction as F
from types import SimpleNamespace
import wolfsymb as w
from wolfsymb.numerics import ode_radau
from wolfsymb.numerics.values import context
ROOT=Path(__file__).resolve().parents[2]
BASE='c12d0b64a68de98be0734e802ca7710b255fd3ec'

def select(variant):
    assert hasattr(w._core,'NFloatLUFactor'),'Rebuild native extension before benchmarking'
    if variant=='parent':
        source=subprocess.check_output(['git','show',BASE+':python/wolfsymb/numerics/ode_radau.py'],cwd=ROOT,text=True)
        ns={'__name__':'wolfsymb.numerics._frozen_radau','__package__':'wolfsymb.numerics'}
        exec(compile(source,'<frozen N5b Radau>','exec'),ns);ode_radau.Radau=ns['Radau']
    elif variant!='native':raise ValueError(variant)

def linear(n,d,s):
    c=context(d);e=ode_radau.Radau(c,s,lambda t,y:y,None,SimpleNamespace(linear_factorizations=0),c.mpf('1e-20'),c.mpf('1e-22'))
    J=[[(-c.mpf(20+i) if i==j else c.mpf(1)/(i+j+2)) for j in range(n)] for i in range(n)]
    h=c.mpf(1)/10;rhs=[c.matrix([c.mpf((-1)**i)/(i+k) for i in range(n*s)]) for k in (1,2,3)]
    start=time.perf_counter();cpu=time.process_time()
    factor=e.factor(h,False,J);xs=[e.linear(factor,b) for b in rhs]
    elapsed=time.perf_counter()-start;cpu=time.process_time()-cpu
    M=c.matrix([[(1 if i==j and k==l else 0)-h*e.A[i][j]*J[k][l] for j in range(s) for l in range(n)] for i in range(s) for k in range(n)])
    error=max(c.norm(M*x-b,'inf')/(1+c.norm(b,'inf')+c.mnorm(M,'inf')*c.norm(x,'inf')) for b,x in zip(rhs,xs))
    assert error<1000*n*s*c.eps,str(error)
    return dict(seconds=elapsed,cpu_seconds=cpu,error=str(error),output_values=3*n*s,diagnostics=e.info)

def ivp(n,d,s):
    start=time.perf_counter();cpu=time.process_time()
    t=w.symbol('n5cTime');ys=w.symbols(' '.join('n5cY'+str(i) for i in range(n)))
    # Coupled triangular system; every state has an independent analytic oracle.
    rhs=[-20*ys[0]]+[-20*ys[i]+ys[i-1] for i in range(1,n)]
    end=F(1,20);goal=d-8
    sol=w.solve_ivp(w.ODESystem(rhs,ys,t),(0,end),[1]*n,digits=d,method='Radau',radau_stages=s,
        rtol=F(1,10**goal),atol=F(1,10**goal),max_steps=300,max_evaluations=50000)
    assert sol.complete,sol.reason
    rows=[sol(end*F(k,64)) for k in range(1,65)]
    elapsed=time.perf_counter()-start;cpu=time.process_time()-cpu
    c=context(d+50);error=c.zero
    for k,row in enumerate(rows,1):
        x=c.mpf(k)/1280;term=c.one;partial=c.one
        for i,v in enumerate(row.values):
            if i:term*=x/i;partial+=term
            error=max(error,abs(v.to_mpmath(c)-c.exp(-20*x)*partial))
    target=c.mpf(10)**(-d+6);assert error<target,(str(error),str(target))
    return dict(seconds=elapsed,cpu_seconds=cpu,error=str(error),error_target=str(target),
        output_values=n*64,steps=sol.steps,evaluations=sol.evaluations,diagnostics=sol.implicit_diagnostics)

def child(case):
    select(case['variant']);f=linear if case['kind']=='linear' else ivp
    args=case['states'],case['digits'],case['stages'];f(*args)
    rows=[f(*args) for _ in range(case.get('repeats',3))]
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
    a=argparse.ArgumentParser();a.add_argument('--case');a.add_argument('--output',default='tests/benchmarks/physics_n5c_results.json');a.add_argument('--suite',choices=['linear','ivp','all'],default='all');args=a.parse_args()
    if args.case:print(json.dumps(child(json.loads(args.case))));sys.exit()
    files=['python/wolfsymb/numerics/ode_radau.py','bindings/numeric_linear.cpp','bindings/numeric_lu.hpp','bindings/numeric_dyadic.hpp','tests/benchmarks/physics_n5c_radau.py']
    receipt=dict(parent=BASE,python=platform.python_version(),platform=platform.platform(),
        native_sha256=hashlib.sha256(Path(w._core.__file__).read_bytes()).hexdigest(),
        source_sha256={p:hashlib.sha256((ROOT/p).read_bytes()).hexdigest() for p in files},
        scope='linear: assembly + guarded factor + three checked full corrections; IVP: symbolic preparation + complete solve + 64 full-state outputs; independent oracles outside timing',
        limits=dict(seconds_per_process=60,rss_bytes=512*1024**2),cases=[])
    specs=[]
    if args.suite in ('linear','all'):
        specs += [('linear',n,d,s) for n,d,s in [(2,50,5),(2,50,9),(4,50,17),(8,50,17),(8,50,32),(4,100,17),(4,200,17),(8,200,32)]]
    if args.suite in ('ivp','all'):specs += [('ivp',n,d,s) for n,d,s in [(2,30,9),(4,30,17),(8,30,17),(2,50,17),(2,100,33)]]
    for index,(kind,n,d,s) in enumerate(specs):
        for variant in (('parent','native') if index%2==0 else ('native','parent')):
            row=bounded(dict(kind=kind,states=n,digits=d,stages=s,variant=variant,repeats=3 if n*s<=136 else 1));receipt['cases'].append(row)
            Path(args.output).write_text(json.dumps(receipt,indent=2)+'\n')
            print(kind,n,d,s,variant,row['status'],row.get('median_seconds'),flush=True)
