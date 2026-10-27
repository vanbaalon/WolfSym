"""R2 authored scaling fixtures, distinct from full downloaded notebook reproduction."""
from fractions import Fraction as F
from pathlib import Path
import argparse,hashlib,json,platform,statistics,time,os,resource
import wolfsymb as w


def run(repeats=5,repeat_model_evaluation=False):
    if repeat_model_evaluation:
        import wolfsymb.numerics.fitting as fitting
        fitting._linear_residuals=lambda fn,xs,ys,evaluated,solution,c,digits:[fn._values([x,*solution],c,digits)[0]-y for x,y in zip(xs,ys)]
    import scipy,mpmath,numpy
    x,a,b=w.symbols('r2x r2a r2b');rows=[]
    for digits in [15,50]:
        for n in [16,256,4096]:
            xs=[F(i,n-1) for i in range(n)]
            data=[(t,F(-3,4)+F(2,5)*(1-t)) for t in xs]
            values=[t**3-2*t+1 for t in xs]
            if digits==15:
                xs=list(map(float,xs));data=[tuple(map(float,r)) for r in data];values=list(map(float,values))
            points=[F(2*i+1,2*(n-1)) for i in range(n-1)]
            funcs={'fit':lambda:w.find_fit(data,a+b*(1-x),[a,b],x,digits=digits),
                'interpolation_build_eval_integral':lambda:interp(xs,values,points,digits)}
            for case,f in funcs.items():
                ts=[];out=None
                for _ in range(repeats):
                    start=time.perf_counter();out=f();ts.append(time.perf_counter()-start)
                if case=='fit':
                    c=mpmath.mp.clone();c.dps=70
                    err=max(abs(out.point[0].to_mpmath(c)+c.mpf(3)/4),abs(out.point[1].to_mpmath(c)-c.mpf(2)/5))
                    diagnostics={'parameter_error':str(err),'residual_norm':str(out.residual_norm),'rank':out.rank}
                else:
                    v,q=out;c=mpmath.mp.clone();c.dps=70
                    err=max(abs(vv.to_mpmath(c)-(c.mpf(t.numerator)/t.denominator)**3+2*c.mpf(t.numerator)/t.denominator-1) for t,vv in zip(points,v.values))
                    diagnostics=dict(value_error=str(err),integral_error=str(abs(q.to_mpmath(c)-c.mpf(1)/4)))
                rows.append(dict(case=case,digits=digits,n=n,seconds=ts,median_seconds=statistics.median(ts),**diagnostics))
    root=Path(__file__).resolve().parents[2]
    paths=['python/wolfsymb/numerics/fitting.py','python/wolfsymb/numerics/interpolation.py','python/wolfsymb/numerics/observable_optimize.py','python/wolfsymb/numerics/optimize.py','tests/benchmarks/physics_round2_r2.py',str(Path(w._core.__file__).resolve())]
    return dict(peak_rss=resource.getrusage(resource.RUSAGE_SELF).ru_maxrss,peak_rss_units="bytes" if platform.system()=="Darwin" else "KiB",repeat_model_evaluation=repeat_model_evaluation,platform=platform.platform(),python=platform.python_version(),scipy=scipy.__version__,mpmath=mpmath.__version__,numpy=numpy.__version__,threads={k:os.environ.get(k) for k in ['OPENBLAS_NUM_THREADS','OMP_NUM_THREADS','VECLIB_MAXIMUM_THREADS']},source_sha256={p:hashlib.sha256((root/p).read_bytes()).hexdigest() for p in paths},rows=rows)


def interp(xs,values,points,digits):
    f=w.interpolation(xs,values,method='local-cubic');v=f.evaluate_many(points,digits=digits);q=f.integrate(0,1,digits=digits)
    return v,q

def cosmology_workflow():
    """Short R1 equations from Andriot 2505.10410v2; authored EOS composition."""
    from physics_round2_r1 import cosmology
    from wolfsymb.numerics.ode_script import substitute_ode
    rows=[]
    for digits in [15,30,50]:
        eq,outputs,interval,_=cosmology();t=interval[0];H,P,dP=outputs
        V=3*w.rational(6850,10000)*(1+w.rational(76365999931,100000000000))/2*w.exp(-w.sqrt(2)*P)
        K=H**2*dP**2/2
        sol=w.ndsolve(eq,outputs,interval,digits=digits)
        f=substitute_ode((K-V)/(K+V),list(zip(outputs,sol.outputs)))
        a,w0,wa=w.symbols('scaleFactor w0 wa');pts=[F(-1,4)+F(i,30) for i in range(16)]
        data=[(w.exp(w.number(p)),f(p)) for p in pts]
        fit=w.find_fit(data,w0+wa*(1-a),[w0,wa],a,digits=digits)
        maximum=w.find_maximum(f,t,0,bounds=[interval[1:]],digits=digits)
        rows.append(dict(digits=digits,complete=sol.complete,parameters=[str(v) for v in fit.point],
            residual_norm=str(fit.residual_norm),maximum=str(maximum.value),location=[str(v) for v in maximum.point],
            classification=maximum.stability.classification,converged=maximum.converged,
            source_error_info=maximum.source_error_info))
    return rows


if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('--output',required=True);p.add_argument('--repeats',type=int,default=5);p.add_argument('--repeat-model-evaluation',action='store_true');p.add_argument('--workflow',action='store_true');a=p.parse_args()
    Path(a.output).write_text(json.dumps(cosmology_workflow() if a.workflow else run(a.repeats,a.repeat_model_evaluation),indent=2)+'\n')
