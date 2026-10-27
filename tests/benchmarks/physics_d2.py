"""D2 full-solution controls; sequential children, 60 s / 512 MiB RSS watchdog.

Query timing includes all 192 public NumericArray outputs. Oracle/defect checks
are separate. Cases retain all dense intervals and never stream the solution.
"""
from pathlib import Path
from fractions import Fraction as F
import argparse,hashlib,json,os,platform,resource,signal,subprocess,sys,time
import wolfsymb as w
from wolfsymb.numerics.values import context,scalar
from physics_r3b_methods import analytic_fixture,rg_fixture

ROOT=Path(__file__).resolve().parents[2]
HERE=Path(__file__).resolve().parent


def build(case):
    digits,n,K=case['digits'],case['n'],case['stiffness'];name=case['fixture']
    c=context(digits+70)
    if name=='rg20':
        from physics_stage7_rg import uv_problem
        return uv_problem(),(0,F(-1,10)),[1]*20,None
    if name=='rg2':
        cache={}
        def fixture(ctx):
            key=(id(ctx),ctx.prec)
            if key not in cache:cache[key]=rg_fixture(ctx)
            return cache[key]
        return w.ODESystem(lambda t,y,ctx:fixture(ctx)[0](t,y),dimension=2,precision='arbitrary',jacobian=lambda t,y,ctx:fixture(ctx)[1](t,y)),(0,F(-1,10)),[1,1],None
    if name=='gamma':
        def rhs(t,y,ctx):
            phi=1/(1+t)
            return [-phi**2-k*(z-phi)-ctx.loggamma(2+z-phi) for k,z in zip(([1,K]*n)[:n],y)]
        def jac(t,y,ctx):
            phi=1/(1+t)
            return [[-(([1,K]*n)[i]+ctx.digamma(2+y[i]-phi)) if i==j else ctx.zero for j in range(n)] for i in range(n)]
        system=w.ODESystem(rhs,dimension=n,precision='arbitrary',jacobian=jac)
    else:
        t=w.symbol('d2Time');ys=w.symbols(' '.join('d2State'+str(i) for i in range(n)));phi=1/(1+t)
        if name=='coupled':
            a=(ys[0]+ys[1])/2-phi;b=(ys[0]-ys[1])/2-phi
            f=-phi**2-a-a*a;g=-phi**2-K*b-b*b
            rhs=[f+g,f-g]
        else:rhs=[-phi**2-k*(z-phi)-(z-phi)**2 for k,z in zip(([1,K]*n)[:n],ys)]
        system=w.ODESystem(rhs,ys,t)
    _,_,exact,initial,end,_=analytic_fixture(c,name,n,K)
    initial=[2,0] if name=='coupled' else [2 if name=='transient' else 1]*n
    return system,(0,F(10,K) if name=='transient' else 1),initial,exact


def one(case):
    if case['fixture']=='rg_validation':
        from physics_d2_rg_validation import validate
        return {**case,**validate(case['n'])}
    start=time.perf_counter();system,interval,initial,exact=build(case);prepare=time.perf_counter()-start
    digits=case['digits'];goal={30:20,50:35,80:60}[digits]
    options=dict(digits=digits,method='Radau',rtol=F(1,10**(goal+2)),atol=F(1,10**(goal+2)),max_steps=10000,max_evaluations=500000)
    if 'stages' in case:options['radau_stages']=case['stages']
    begin=time.perf_counter();s=w.solve_ivp(system,interval,initial,**options);elapsed=time.perf_counter()-begin
    row=dict(**case,complete=s.complete,reason=s.reason,prepare_seconds=prepare,solve_seconds=elapsed,steps=s.steps,evaluations=s.evaluations,jacobians=s.jacobian_evaluations,factorizations=s.linear_factorizations,
             implicit=s.implicit_diagnostics,actual_domain=[str(x) for x in s.domain],target='1e-'+str(goal))
    if s.complete:
        xs=[interval[1]*F(k,192) for k in range(1,193)]
        begin=time.perf_counter();values=[s(x) for x in xs];queries=time.perf_counter()-begin
        row['query_seconds']=queries;row['solve_and_query_seconds']=elapsed+queries
        c=context(digits+70)
        row['endpoint']=[str(v) for v in values[-1].values]
        if exact is not None:
            error=c.zero;defect=c.zero
            for x,vs in zip(xs,values):
                xx=scalar(x,c);truth=exact(xx);z=[v.to_mpmath(c) for v in vs.values]
                error=max(error,max(abs(a-b) for a,b in zip(z,truth))/(1+max(abs(v) for v in truth)))
            # Off-mesh differential defect is assessed in internal guard precision;
            # this is independent validation, excluded from solve/query timing.
            for left,right,dense in s.segments:
                x=left+(right-left)*c.mpf(2)/7;z=dense(x);dz=dense(x,1);f=system.values(x,z,s._c,digits)
                defect=max(defect,max(abs(a-b) for a,b in zip(dz,f))/(1+max(abs(v) for v in dz)))
            row.update(scaled_sample_error=str(error),scaled_defect=str(defect),meets_target=bool(error<c.mpf(10)**(-goal)))
    row['peak_rss_bytes']=resource.getrusage(resource.RUSAGE_SELF).ru_maxrss*(1 if sys.platform=='darwin' else 1024)
    return row


def child(case):
    env=dict(os.environ,OMP_NUM_THREADS='1',OPENBLAS_NUM_THREADS='1',VECLIB_MAXIMUM_THREADS='1')
    cmd=[sys.executable,str(Path(__file__).resolve()),'--case',json.dumps(case)]
    begin=time.perf_counter();proc=subprocess.Popen(cmd,env=env,text=True,stdout=subprocess.PIPE,stderr=subprocess.PIPE)
    def stop_child(*_):
        proc.terminate()
        try:proc.wait(timeout=2)
        except subprocess.TimeoutExpired:proc.kill();proc.wait()
        raise SystemExit(143)
    old_handler=signal.signal(signal.SIGTERM,stop_child)
    status=None;peak=0
    while proc.poll() is None:
        try:
            rss=int(subprocess.check_output(['ps','-o','rss=','-p',str(proc.pid)],text=True).strip() or 0)*1024
        except (subprocess.CalledProcessError,ValueError):rss=0
        peak=max(peak,rss)
        if rss>512*2**20:status='rss_limit'
        if time.perf_counter()-begin>case.get('seconds',60):status='timeout'
        if status:
            proc.terminate()
            try:proc.wait(timeout=2)
            except subprocess.TimeoutExpired:proc.kill();proc.wait()
            break
        time.sleep(.1)
    out,err=proc.communicate()
    signal.signal(signal.SIGTERM,old_handler)
    if status:row=dict(**case,status=status,complete=False)
    elif proc.returncode:row=dict(**case,status='failed',failure=err[-3000:],complete=False)
    else:row=json.loads(out);row['status']='completed' if row['complete'] else 'partial'
    row.update(cold_process_seconds=time.perf_counter()-begin,observed_peak_rss_bytes=peak)
    return row


def suite(output,scale=False,quick=False):
    cases=([dict(fixture='slow',n=n,digits=d,stiffness=k) for n in [2,20,100] for d in [30,50,80] for k in [100,10**5,10**8]] if scale else
           [dict(fixture=f,n=2,digits=d,stiffness=k) for f,k in [('slow',100),('slow',10**5),('transient',100),('transient',10**5),('gamma',100),('coupled',100)] for d in [30,50,80]])
    if quick:cases=[dict(fixture='slow',n=n,digits=d,stiffness=10**8,seconds=20) for n in [2,20,100] for d in [30,50,80]]
    if not scale and not quick:cases += [dict(fixture='rg2',n=2,digits=30,stiffness=0,stages=9),dict(fixture='rg20',n=20,digits=30,stiffness=0,stages=7)]
    paths=[ROOT/'python/wolfsymb/numerics/ode.py',ROOT/'python/wolfsymb/numerics/ode_radau.py',ROOT/'python/wolfsymb/numerics/ode_equations.py',Path(w._core.__file__),Path(__file__).resolve()]
    data=dict(date='2026-10-27',schema='wolfsymb-d2/1',head=subprocess.check_output(['git','rev-parse','HEAD'],cwd=ROOT,text=True).strip(),python=platform.python_version(),platform=platform.platform(),
              source_sha256={str(p.relative_to(ROOT)):hashlib.sha256(p.read_bytes()).hexdigest() for p in paths},limits={'wall_seconds':20 if quick else 60,'rss_bytes':512*2**20,'monitor':'parent watchdog polling RSS; not a kernel-enforced allocation limit'},rows=[])
    for case in cases:
        row=child(case);data['rows'].append(row);Path(output).write_text(json.dumps(data,indent=2)+'\n')
        print(case,row['status'],row.get('solve_and_query_seconds'),row.get('scaled_sample_error'),flush=True)


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('--case');p.add_argument('--output');p.add_argument('--scale',action='store_true');p.add_argument('--scale-quick',action='store_true');a=p.parse_args()
    if a.case:print(json.dumps(one(json.loads(a.case))))
    elif a.output:suite(a.output,a.scale,a.scale_quick)
    else:p.error('--output or --case required')
