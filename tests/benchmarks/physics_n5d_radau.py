"""Bounded native Radau audit: complete linear corrections and full IVP outputs."""
import argparse,hashlib,json,platform,resource,statistics,subprocess,sys,time
from pathlib import Path
from fractions import Fraction as F
from types import SimpleNamespace
import wolfsymb as w
from wolfsymb.numerics import ode_radau
from wolfsymb.numerics.values import context
ROOT=Path(__file__).resolve().parents[2]
BASE='9ee8d2d4a48566ab2ba73a19951f87a370b3f744'

def select(variant):
    assert hasattr(w._core,'ArfRadauPlan'),'Rebuild native extension before benchmarking'
    if variant=='parent':
        source=subprocess.check_output(['git','show',BASE+':python/wolfsymb/numerics/ode_radau.py'],cwd=ROOT,text=True)
        ns={'__name__':'wolfsymb.numerics._frozen_radau','__package__':'wolfsymb.numerics'}
        exec(compile(source,'<frozen N5c Radau>','exec'),ns);ode_radau.Radau=ns['Radau'];ode_radau.Dense=ns['Dense']
    elif variant!='native':raise ValueError(variant)

def stage(n,d,s,variant):
    c=context(d);nodes,A,basis=ode_radau.coefficients(c,s)
    y=[c.mpf(1)/(j+1) for j in range(n)];h=c.mpf(1)/10;rt=c.mpf('1e-20');at=c.mpf('1e-22')
    K=[list(y) for _ in range(s)];D=[[v*c.mpf('1e-4') for v in y] for _ in range(s)];Z=[list(y) for _ in range(s)]
    start=time.perf_counter();cpu=time.process_time()
    plan=w._core.ArfRadauPlan(A,basis,c.prec) if variant=='native' else None
    state=plan.start(y,h,rt,at) if plan else None
    for _ in range(3):
        if state:
            raw,r=state.residual(K);R=[[c.mpf(v) for v in row] for row in raw];res=c.mpf(r)
            raw,r=state.correct(D);Z=[[c.mpf(v) for v in row] for row in raw];corr=c.mpf(r)
        else:
            R=[[y[k]+h*c.fsum(A[i][j]*K[j][k] for j in range(s))-Z[i][k] for k in range(n)] for i in range(s)]
            scales=[[at+rt*max(abs(y[k]),abs(Z[i][k])) for k in range(n)] for i in range(s)]
            res=max(abs(R[i][k])/scales[i][k] for i in range(s) for k in range(n))
            corr=max(abs(D[i][k])/scales[i][k] for i in range(s) for k in range(n))
            Z=[[Z[i][k]+D[i][k] for k in range(n)] for i in range(s)]
    dense=ode_radau.Dense(c.zero,h,y,K,basis,c,plan) if plan else ode_radau.Dense(c.zero,h,y,K,basis,c)
    outputs=[dense(h*c.mpf(k)/32,order) for order in (0,1) for k in range(1,33)]
    elapsed=time.perf_counter()-start;cpu=time.process_time()-cpu
    digest=hashlib.sha256()
    for row in [*R,*Z,*dense._coefficients,*outputs,[res,corr]]:
        for v in row:digest.update(repr(v._mpf_).encode());digest.update(b'\n')
    return dict(seconds=elapsed,cpu_seconds=cpu,output_sha256=digest.hexdigest(),output_values=64*n)

def ivp(n,d,s):
    start=time.perf_counter();cpu=time.process_time()
    t=w.symbol('n5dTime');ys=w.symbols(' '.join('n5dY'+str(i) for i in range(n)))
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
    select(case['variant']);f=stage if case['kind']=='stage' else ivp
    args=(case['states'],case['digits'],case['stages'])+((case['variant'],) if case['kind']=='stage' else ());f(*args)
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
    a=argparse.ArgumentParser();a.add_argument('--case');a.add_argument('--output',default='tests/benchmarks/physics_n5d_results.json');a.add_argument('--suite',choices=['stage','ivp','all'],default='all');args=a.parse_args()
    if args.case:print(json.dumps(child(json.loads(args.case))));sys.exit()
    files=['python/wolfsymb/numerics/ode_radau.py','bindings/numeric_linear.cpp','bindings/numeric_radau.hpp','bindings/numeric_dyadic.hpp','tests/benchmarks/physics_n5d_radau.py']
    receipt=dict(parent=BASE,python=platform.python_version(),platform=platform.platform(),
        native_sha256=hashlib.sha256(Path(w._core.__file__).read_bytes()).hexdigest(),
        source_sha256={p:hashlib.sha256((ROOT/p).read_bytes()).hexdigest() for p in files},
        scope='stage: plan preparation + three residual/update iterations + dense preparation + 32 values and 32 derivatives, full-state outputs; IVP: symbolic preparation + complete solve + 64 full-state outputs; digest/analytic audits outside timing',
        limits=dict(seconds_per_process=60,rss_bytes=512*1024**2),cases=[])
    specs=[]
    if args.suite in ('stage','all'):
        specs += [('stage',n,d,s) for n,d,s in [(1,30,3),(4,50,17),(128,50,17),(128,200,41),(1024,200,41)]]
    if args.suite in ('ivp','all'):specs += [('ivp',n,d,s) for n,d,s in [(2,30,9),(4,30,17),(8,30,17),(2,50,17),(2,100,33),(2,200,41)]]
    for index,(kind,n,d,s) in enumerate(specs):
        for variant in (('parent','native') if index%2==0 else ('native','parent')):
            row=bounded(dict(kind=kind,states=n,digits=d,stages=s,variant=variant,repeats=3 if n*s<=136 else 1));receipt['cases'].append(row)
            Path(args.output).write_text(json.dumps(receipt,indent=2)+'\n')
            print(kind,n,d,s,variant,row['status'],row.get('median_seconds'),flush=True)
    for x in receipt['cases']:
        if x['kind']=='stage' and x['variant']=='native' and x['status']=='passed':
            p=next(y for y in receipt['cases'] if all(y[k]==x[k] for k in ('kind','states','digits','stages')) and y['variant']=='parent')
            if p['status']=='passed':assert {r['output_sha256'] for r in x['runs']}=={r['output_sha256'] for r in p['runs']},'Stage output mismatch'
