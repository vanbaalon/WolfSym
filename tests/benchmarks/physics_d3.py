"""Sequential, bounded D3 accuracy/work controls with complete dense outputs."""
import argparse,json,os,resource,subprocess,sys,time,hashlib,platform,statistics
from pathlib import Path
from fractions import Fraction as F
import wolfsymb as w
from wolfsymb.numerics.values import context
HERE=Path(__file__).resolve().parent;ROOT=HERE.parent.parent


def one(case):
    kind=case['kind'];n=case['parameters'];d=case.get('digits',15);mode=case['mode']
    c=context(90);start=time.perf_counter()
    if kind=='dense':
        from wolfsymb.numerics.ode import _Polynomial
        cc=context(d+20);degree=case['degree'];queries=case['queries']
        rows=[[cc.one/(j+1)]*(degree+1) for j in range(n)]
        poly=_Polynomial(cc.zero,rows,cc)
        xs=[cc.mpf(k%7-3)/4 for k in range(queries)]
        vals=[poly(x) for x in xs];elapsed=time.perf_counter()-start
        error=max(abs(c.convert(v)-(1-c.convert(x)**(degree+1))/(1-c.convert(x))/(j+1)) for x,row in zip(xs,vals) for j,v in enumerate(row))
        return dict(**case,status='completed',seconds=elapsed,max_error=str(error),meets_target=bool(error<c.mpf('1e-20')),native_prepared=bool(getattr(poly,'_native',{})))
    if kind=='mode':
        from physics_d3_mode import solve
        r=solve(mode);elapsed=time.perf_counter()-start
        error=max(abs(r.parameters.values[0].to_mpmath(c)-c.pi**2),abs(r.parameters.values[1].to_mpmath(c)-c.pi*c.sqrt(2)))
        return dict(**case,status='completed' if r.converged else 'failed',seconds=elapsed,flows=r.flow_integrations,max_error=str(error),meets_target=bool(error<c.mpf('1e-8')),boundary_residual=r.boundary_residual)
    if kind=='flow':
        t,y=w.symbols('d3Time d3State');ps=w.symbols(' '.join('d3P'+str(i) for i in range(n)));bindings={p:F(1,10*n) for p in ps}
        rate=sum(p/F(i+1) for i,p in enumerate(ps));rhs=rate*y*y
        options=dict(digits=d,method='DOP853' if d<=15 else 'Taylor',rtol=F(1,10**11) if d<=15 else F(1,10**24),atol=F(1,10**13) if d<=15 else F(1,10**26),max_evaluations=200000,max_steps=10000)
        xs=[F(k,192) for k in range(1,193)]
        if mode=='sensitivity':
            s=w.solve_sensitivities(w.ODESystem([rhs],[y],t,parameters=bindings),(0,1),[1],parameters=ps,**options)
            if not s.complete:return dict(**case,status='partial',reason=s.reason)
            vals=[[v.to_mpmath(c) for v in s.sensitivities(x).values] for x in xs];flows=1;evals=s.evaluations
        else:
            h=F(1,10000) if d<=15 else F(1,10**12);vals=[[c.zero]*n for _ in xs];evals=0;flows=2*n
            if d>15:options.update(digits=50,rtol=F(1,10**40),atol=F(1,10**42))
            for j,p in enumerate(ps):
                pairs=[]
                for sign in [-1,1]:
                    b=dict(bindings);b[p]+=sign*h;s=w.solve_ivp(w.ODESystem([rhs],[y],t,parameters=b),(0,1),[1],**options)
                    if not s.complete:return dict(**case,status='partial',reason=s.reason)
                    evals+=s.evaluations;pairs.append([s(x).values[0].to_mpmath(c) for x in xs])
                for i in range(len(xs)):vals[i][j]=(pairs[1][i]-pairs[0][i])/(2*c.mpf(h.numerator)/h.denominator)
        elapsed=time.perf_counter()-start
        rate=sum(c.mpf(1)/(10*n*(i+1)) for i in range(n));error=c.zero
        for x,row in zip(xs,vals):
            xx=c.mpf(x.numerator)/x.denominator
            error=max(error,max(abs(v-xx/(j+1)/(1-rate*xx)**2) for j,v in enumerate(row)))
        target=c.mpf('1e-7' if d<=15 else '1e-20')
        return dict(**case,status='completed',seconds=elapsed,flows=flows,evaluations=evals,max_error=str(error),meets_target=bool(error<target),samples=192,fd_digits=50 if mode=='difference' and d>15 else d)
    if kind=='shooting':
        factory=lambda p,ctx:w.ODESystem(lambda t,y,ctx:[p[i]*y[i] for i in range(n)],dimension=n,precision='arbitrary',jacobian=lambda t,y,ctx:[[p[i] if i==j else 0 for j in range(n)] for i in range(n)])
        args=(factory,lambda p,ctx:[1]*n,lambda a,b,p,ctx:[v-2 for v in b],(0,1),[F(7,10)]*n)
        extra={} if mode=='difference' else dict(sensitivity_rhs=lambda t,y,p,ctx:[[y[i] if i==j else 0 for j in range(n)] for i in range(n)],initial_jacobian=lambda p,ctx:[[0]*n for _ in range(n)],boundary_jacobian=lambda a,b,p,ctx:([[0]*n for _ in range(n)],[[int(i==j) for j in range(n)] for i in range(n)],[[0]*n for _ in range(n)]))
        r=w.shooting_solve(*args,digits=15,residual_tolerance=F(1,10**9),ode_options={'rtol':F(1,10**11),'atol':F(1,10**13)},**extra)
        elapsed=time.perf_counter()-start;error=max(abs(v.to_mpmath(c)-c.log(2)) for v in r.parameters.values)
        return dict(**case,status='completed' if r.converged else 'failed',seconds=elapsed,flows=r.flow_integrations,iterations=r.root_result.iterations,max_error=str(error),meets_target=bool(error<c.mpf('1e-8')))
    raise ValueError(kind)


def bounded(case):
    cmd=[sys.executable,__file__,'--case',json.dumps(case)]
    env=dict(os.environ,OMP_NUM_THREADS='1',OPENBLAS_NUM_THREADS='1',VECLIB_MAXIMUM_THREADS='1')
    p=subprocess.Popen(cmd,stdout=subprocess.PIPE,stderr=subprocess.PIPE,text=True,env=env);begin=time.perf_counter();peak=0;status=None
    try:
        while p.poll() is None:
            try:rss=int(subprocess.check_output(['ps','-o','rss=','-p',str(p.pid)],text=True).strip() or 0)*1024
            except (subprocess.CalledProcessError,ValueError):rss=0
            peak=max(peak,rss)
            if rss>512*2**20:status='rss_limit';break
            if time.perf_counter()-begin>45:status='timeout';break
            time.sleep(.1)
    finally:
        if p.poll() is None:
            p.terminate()
            try:p.wait(timeout=2)
            except subprocess.TimeoutExpired:p.kill();p.wait()
    out,err=p.communicate()
    if status:r=dict(**case,status=status)
    elif p.returncode:r=dict(**case,status='failed',error=err[-1500:])
    else:r=json.loads(out)
    r['observed_peak_rss_bytes']=peak
    return r


if __name__=='__main__':
    ap=argparse.ArgumentParser();ap.add_argument('--case');ap.add_argument('--output');ap.add_argument('--warm',action='store_true');ap.add_argument('--dense',action='store_true');args=ap.parse_args()
    if args.case:
        case=json.loads(args.case)
        if case.get('repeats'):
            one(case)
            samples=[one(case) for _ in range(case['repeats'])]
            assert all(r['status']=='completed' and r['meets_target'] for r in samples),samples
            r=samples[-1];r['timing_samples']=[s['seconds'] for s in samples];r['seconds']=statistics.median(r['timing_samples']);r['max_error']=max((s['max_error'] for s in samples),key=float)
        else:r=one(case)
        r['peak_rss_bytes']=resource.getrusage(resource.RUSAGE_SELF).ru_maxrss;print(json.dumps(r))
    else:
        files=[ROOT/'python/wolfsymb/numerics'/x for x in ['sensitivity.py','shooting.py','inverse.py','ode.py','ode_taylor.py']]+[ROOT/'bindings/numeric_interpolation.cpp',Path(w._core.__file__),Path(__file__).resolve()]
        data=dict(date='2026-10-27',python=platform.python_version(),platform=platform.platform(),source_sha256={str(p.relative_to(ROOT)):hashlib.sha256(p.read_bytes()).hexdigest() for p in files},limits={'seconds':45,'rss_bytes':512*2**20},rows=[])
        if args.dense:
            for n in [1,21]:
                for queries in [1,4,8,16,32,192]:
                    row=bounded(dict(kind='dense',parameters=n,digits=30,mode='polynomial',degree=40,queries=queries,repeats=3))
                    data['rows'].append(row);Path(args.output).write_text(json.dumps(data,indent=2)+'\n');print(row,flush=True)
            sys.exit(0)
        for kind in ['flow','shooting','mode']:
            for n in ([2] if kind=='mode' else [1,4,20]):
                for d in ([15,30] if kind=='flow' else [15]):
                    for mode in ['sensitivity','difference']:
                        row=bounded(dict(kind=kind,parameters=n,digits=d,mode=mode,**({'repeats':3} if args.warm else {})));data['rows'].append(row);Path(args.output).write_text(json.dumps(data,indent=2)+'\n');print(row,flush=True)
