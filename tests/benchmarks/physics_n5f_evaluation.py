"""Bounded native ODE expression throughput and complete-solve comparisons."""
import argparse,hashlib,json,platform,resource,runpy,statistics,subprocess,sys,time,types
from pathlib import Path
from fractions import Fraction as F
import wolfsymb as w
from wolfsymb.numerics.values import context
from wolfsymb.numerics.functions import NumericFunction
from wolfsymb.numerics.ode_native import Evaluator,statistics as counters
ROOT=Path(__file__).resolve().parents[2]
BASE='9e6a67e72b71881673b8f6577387eb88d2df6400'

def select(variant):
    assert hasattr(w._core,'ArfODEProgram')
    if variant=='parent':
        name='wolfsymb.numerics._n5e_frozen_ode';m=types.ModuleType(name);m.__package__='wolfsymb.numerics';sys.modules[name]=m
        source=subprocess.check_output(['git','show',BASE+':python/wolfsymb/numerics/ode.py'],cwd=ROOT,text=True)
        exec(compile(source,'<frozen N5e ODE>','exec'),m.__dict__)
        from wolfsymb.numerics import ode
        m.ODESystem=ode.ODESystem;m.ODEEvent=ode.ODEEvent;m.ODESolution=ode.ODESolution
        w.solve_ivp=m.solve_ivp


def vector(n,d,variant):
    c=context(d);t=w.symbol('n5fT');xs=w.symbols(' '.join('n5fX'+str(i) for i in range(n)))
    fn=NumericFunction([v*v+t*v+1/(1+v*v) for v in xs],[t,*xs]);point=[c.mpf(1)/7]+[c.mpf(i+1)/(n+3) for i in range(n)]
    oracle=fn._values(point,c,d);start=time.perf_counter();stats=counters();e=Evaluator(fn,c,stats,'rhs')
    preparation=time.perf_counter()-start;assert e.program is not None
    f=(lambda:fn._values(point,c,d)) if variant=='parent' else (lambda:e(point))
    f();start=time.perf_counter();cpu=time.process_time()
    for _ in range(64):values=f()
    elapsed=time.perf_counter()-start;cpu=time.process_time()-cpu
    assert [v._mpf_ for v in values]==[v._mpf_ for v in oracle]
    return dict(seconds=elapsed,cpu_seconds=cpu,preparation_seconds=preparation,output_values=64*n,bitwise_equal=True)


def ivp(n,d,s,nonlinear=False):
    start=time.perf_counter();cpu=time.process_time();t=w.symbol('n5fTime');ys=w.symbols(' '.join('n5fY'+str(i) for i in range(n)))
    end=F(1,10**6) if d==200 else F(1,20);goal=d-8
    rhs=[-v-v*v for v in ys] if nonlinear else [-20*ys[0]]+[-20*ys[i]+ys[i-1] for i in range(1,n)]
    sol=w.solve_ivp(w.ODESystem(rhs,ys,t),(0,end),[1]*n,digits=d,method='Radau',radau_stages=s,
        rtol=F(1,10**goal),atol=F(1,10**goal),max_steps=300,max_evaluations=50000)
    assert sol.complete,sol.reason
    rows=[sol(end*F(k,64)) for k in range(1,65)];elapsed=time.perf_counter()-start;cpu=time.process_time()-cpu
    c=context(d+50);error=c.zero;digest=hashlib.sha256()
    for k,row in enumerate(rows,1):
        x=c.mpf(end.numerator*k)/(end.denominator*64);term=c.one;partial=c.one
        for i,v in enumerate(row.values):
            if i:term*=x/i;partial+=term
            truth=c.exp(-x)/(2-c.exp(-x)) if nonlinear else c.exp(-20*x)*partial
            value=v.to_mpmath(c);error=max(error,abs(value-truth));digest.update(str(value._mpf_).encode())
    target=c.mpf(10)**(-d+6);assert error<target,(str(error),str(target))
    return dict(seconds=elapsed,cpu_seconds=cpu,error=str(error),error_target=str(target),output_values=n*64,
        output_digest=digest.hexdigest(),steps=sol.steps,evaluations=sol.evaluations,diagnostics=sol.implicit_diagnostics)


def child(case):
    select(case['variant'])
    def run():
        if case['kind']=='vector':return vector(case['states'],case['digits'],case['variant'])
        return ivp(case['states'],case['digits'],case['stages'],case['kind']=='nonlinear')
    run();rows=[run() for _ in range(3)]
    return dict(**case,status='passed',median_seconds=statistics.median(r['seconds'] for r in rows),runs=rows,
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
    a=argparse.ArgumentParser();a.add_argument('--case');a.add_argument('--output',default='tests/benchmarks/physics_n5f_results.json');args=a.parse_args()
    if args.case:print(json.dumps(child(json.loads(args.case))));sys.exit()
    files=['python/wolfsymb/numerics/ode.py','python/wolfsymb/numerics/ode_native.py','bindings/numeric_linear.cpp','bindings/numeric_ode_program.hpp','tests/benchmarks/physics_n5f_evaluation.py']
    receipt=dict(parent=BASE,python=platform.python_version(),platform=platform.platform(),native_sha256=hashlib.sha256(Path(w._core.__file__).read_bytes()).hexdigest(),
      source_sha256={p:hashlib.sha256((ROOT/p).read_bytes()).hexdigest() for p in files},
      scope='one warm-up, three timed repetitions; full IVP includes symbolic preparation and 64 full-state outputs, with warm tableau cache; vector times 64 prepared calls, preparation recorded separately; independent oracles outside timing',
      limits=dict(seconds_per_process=60,rss_bytes=512*1024**2),cases=[])
    specs=[('vector',n,d,0) for n,d in [(16,30),(128,50),(1024,200)]]
    specs += [('ivp',n,d,s) for n,d,s in [(2,30,9),(4,30,17),(8,30,17),(20,30,9),(2,50,17),(2,100,33),(2,200,41)]]
    specs += [('nonlinear',n,d,s) for n,d,s in [(2,30,9),(32,30,17)]]
    for index,(kind,n,d,s) in enumerate(specs):
        for variant in (('parent','native') if index%2==0 else ('native','parent')):
            row=bounded(dict(kind=kind,states=n,digits=d,stages=s,variant=variant));receipt['cases'].append(row)
            Path(args.output).write_text(json.dumps(receipt,indent=2)+'\n');print(kind,n,d,s,variant,row['status'],row.get('median_seconds'),flush=True)
