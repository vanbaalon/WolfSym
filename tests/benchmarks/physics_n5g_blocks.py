"""SCC block factors versus frozen N5f dense factors, with bounded full outputs."""
import argparse,hashlib,json,platform,resource,statistics,subprocess,sys,time
from pathlib import Path
import wolfsymb as w
from wolfsymb.numerics import ode_radau
from wolfsymb.numerics.values import context
from physics_n5f_evaluation import ivp
ROOT=Path(__file__).resolve().parents[2]
BASE='09a1e907f523baf812997218f1d6d0c66c7da9f3'
CLASS=w._core.NFloatLUFactor

def select(variant):
    assert hasattr(CLASS,'radau_dense')
    if variant=='parent':
        source=subprocess.check_output(['git','show',BASE+':python/wolfsymb/numerics/ode_radau.py'],cwd=ROOT,text=True)
        ns={'__name__':'wolfsymb.numerics._n5f_radau','__package__':'wolfsymb.numerics'}
        exec(compile(source,'<frozen N5f Radau>','exec'),ns)
        ode_radau.Radau=ns['Radau'];ode_radau.Dense=ns['Dense'];ode_radau.coefficients=ns['coefficients']
        class DenseOnly:
            radau=staticmethod(CLASS.radau_dense)
        w._core.NFloatLUFactor=DenseOnly


def factor(n,d,s,variant,irreducible):
    c=context(d)
    if irreducible:
        M=[[c.mpf(n+1) if i==j else c.one/(i+j+2) for j in range(n)] for i in range(n)]
        create=lambda: (CLASS.dense if variant=='parent' else CLASS)(M,c.prec)
    else:
        nodes,A,basis=ode_radau.coefficients(c,s);J=[[(-c.mpf(20) if i==j else c.one if i==j+1 else c.zero) for j in range(n)] for i in range(n)]
        h=c.mpf(1)/17;M=[[(1 if i==j and k==l else 0)-h*A[i][j]*J[k][l] for j in range(s) for l in range(n)] for i in range(s) for k in range(n)]
        create=lambda:(CLASS.radau_dense if variant=='parent' else CLASS.radau)(A,J,h,False,False,c.prec)
    size=len(M);b=[c.mpf((-1)**i)/(i+1) for i in range(size)]
    start=time.perf_counter();cpu=time.process_time();f=create();preparation=time.perf_counter()-start
    for _ in range(8):raw,res=f.solve_checked(b)
    elapsed=time.perf_counter()-start;cpu=time.process_time()-cpu
    high=context(d+60);mh=high.matrix([[high.make_mpf(v._mpf_) for v in row] for row in M]);bh=high.matrix([high.make_mpf(v._mpf_) for v in b]);x=high.matrix([high.make_mpf(v) for v in raw])
    error=high.norm(mh*x-bh,'inf')/(1+high.norm(bh,'inf')+high.mnorm(mh,'inf')*high.norm(x,'inf'))
    target=1000*size*high.mpf(c.eps._mpf_);assert error<target
    return dict(seconds=elapsed,cpu_seconds=cpu,preparation_seconds=preparation,block_sizes=f.block_sizes(),error=str(error),error_target=str(target),output_values=8*size)


def child(case):
    select(case['variant'])
    def run():
        if case['kind'] in ('factor','dense'):return factor(case['states'],case['digits'],case['stages'],case['variant'],case['kind']=='dense')
        return ivp(case['states'],case['digits'],case['stages'],case['kind']=='nonlinear')
    run();rows=[run() for _ in range(3)]
    return dict(**case,status='passed',median_seconds=statistics.median(r['seconds'] for r in rows),runs=rows,peak_rss_bytes=resource.getrusage(resource.RUSAGE_SELF).ru_maxrss)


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
    a=argparse.ArgumentParser();a.add_argument('--case');a.add_argument('--paired',action='store_true');a.add_argument('--output',default='tests/benchmarks/physics_n5g_results.json');args=a.parse_args()
    if args.case:print(json.dumps(child(json.loads(args.case))));sys.exit()
    files=['bindings/numeric_lu.hpp','python/wolfsymb/numerics/ode_radau.py','tests/benchmarks/physics_n5g_blocks.py','tests/benchmarks/physics_n5f_evaluation.py']
    receipt=dict(parent=BASE,flint_threads=w.get_threads(),python=platform.python_version(),platform=platform.platform(),native_sha256=hashlib.sha256(Path(w._core.__file__).read_bytes()).hexdigest(),
      source_sha256={p:hashlib.sha256((ROOT/p).read_bytes()).hexdigest() for p in files},
      scope='one warm-up and three repetitions; factor preparation plus eight checked solves, input assembly excluded; full IVP includes symbolic preparation and 64 full-state outputs, warm tableau cache; independent residual/analytic oracles outside timing; parent uses frozen N5f Radau and forced original dense LU',
      limits=dict(seconds_per_process=60,rss_bytes=512*1024**2),cases=[])
    if args.paired:
        receipt['scope']='interleaved same-process factor plus eight solves; four runs after warm-ups; independent original-matrix residual outside timing'
        for n,d,s in [(6,200,41),(8,50,17)]:
            for variant in ['parent','blocks']:factor(n,d,s,variant,False)
            for i in range(4):
                for variant in (['parent','blocks'] if i%2==0 else ['blocks','parent']):
                    receipt['cases'].append(dict(states=n,digits=d,stages=s,variant=variant,**factor(n,d,s,variant,False)))
        receipt['peak_rss_bytes']=resource.getrusage(resource.RUSAGE_SELF).ru_maxrss
        Path(args.output).write_text(json.dumps(receipt,indent=2)+'\n');sys.exit()
    specs=[('factor',n,d,s) for n,d,s in [(2,50,17),(8,50,17),(64,30,4),(6,200,41)]]
    specs += [('dense',n,50,0) for n in [32,128,256]]
    specs += [('ivp',n,d,s) for n,d,s in [(2,30,9),(4,30,17),(8,30,17),(20,30,9),(28,30,9),(2,50,17),(2,100,33),(2,200,41)]]
    specs += [('nonlinear',32,30,17)]
    for index,(kind,n,d,s) in enumerate(specs):
        for variant in (('parent','blocks') if index%2==0 else ('blocks','parent')):
            row=bounded(dict(kind=kind,states=n,digits=d,stages=s,variant=variant));receipt['cases'].append(row)
            Path(args.output).write_text(json.dumps(receipt,indent=2)+'\n');print(kind,n,d,s,variant,row['status'],row.get('median_seconds'),flush=True)
