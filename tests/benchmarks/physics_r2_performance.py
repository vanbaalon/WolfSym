"""End-to-end R2 API timings with complete residuals/diagnostics and fixed inputs.

Run this same script with frozen parent/new PYTHONPATHs in A-B-B-A order.
No Wolfram kernel is launched; the existing-kernel counterpart is a .wb fixture.
"""
from pathlib import Path
from fractions import Fraction as F
import argparse,hashlib,json,platform,resource,statistics,time,os
import wolfsymb as w


def run(repeats=5):
    import scipy,numpy,mpmath
    x,a,b=w.symbols('r2x r2a r2b');rows=[]
    for digits in [15,50]:
        for n in ([16,256,4096,16384] if digits==15 else [16,256,4096]):
            exact=[F(i,n-1) for i in range(n)]
            xs=list(map(float,exact)) if digits==15 else exact
            vals=[t**3-2*t+1 for t in exact];data=[(t,F(-3,4)+F(2,5)*(1-t)) for t in exact]
            if digits==15:vals=list(map(float,vals));data=[tuple(map(float,r)) for r in data]
            points=[F(2*i+1,2*(n-1)) for i in range(n-1)]
            def fit():return w.find_fit(data,a+b*(1-x),[a,b],x,digits=digits)
            def interpolate():
                f=w.interpolation(xs,vals,method='local-cubic')
                return f.evaluate_many(points,digits=digits),f.integrate(0,1,digits=digits)
            for name,fn in [('fit',fit),('interpolation_build_eval_integral',interpolate)]:
                times=[]
                for _ in range(repeats):
                    start=time.perf_counter();r=fn();times.append(time.perf_counter()-start)
                c=mpmath.mp.clone();c.dps=70
                if name=='fit':
                    error=max(abs(r.point[0].to_mpmath(c)+c.mpf(3)/4),abs(r.point[1].to_mpmath(c)-c.mpf(2)/5))
                    diagnostics=dict(parameter_error=str(error),residual_norm=str(r.residual_norm),rank=r.rank)
                    assert r.converged and r.rank==2
                else:
                    values,integral=r;error=max(abs(v.to_mpmath(c)-(c.mpf(t.numerator)/t.denominator)**3+2*c.mpf(t.numerator)/t.denominator-1) for t,v in zip(points,values.values))
                    diagnostics=dict(value_error=str(error),integral_error=str(abs(integral.to_mpmath(c)-c.mpf(1)/4)))
                assert error<c.mpf('1e-12' if digits==15 else '1e-45')
                rows.append(dict(case=name,digits=digits,n=n,seconds=times,median_seconds=statistics.median(times),**diagnostics))
    package=Path(w.__file__).resolve().parent
    sources={str(package/p):hashlib.sha256((package/p).read_bytes()).hexdigest() for p in ['numerics/fitting.py','numerics/interpolation.py','numerics/values.py']}
    sources[str(Path(w._core.__file__).resolve())]=hashlib.sha256(Path(w._core.__file__).read_bytes()).hexdigest()
    return dict(python=platform.python_version(),platform=platform.platform(),scipy=scipy.__version__,numpy=numpy.__version__,mpmath=mpmath.__version__,peak_rss=resource.getrusage(resource.RUSAGE_SELF).ru_maxrss,peak_rss_units='bytes' if platform.system()=='Darwin' else 'KiB',threads={k:os.environ.get(k) for k in ['OPENBLAS_NUM_THREADS','OMP_NUM_THREADS','VECLIB_MAXIMUM_THREADS']},source_sha256=sources,benchmark_sha256=hashlib.sha256(Path(__file__).read_bytes()).hexdigest(),rows=rows)

if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('--output',required=True);p.add_argument('--repeats',type=int,default=5);a=p.parse_args()
    Path(a.output).write_text(json.dumps(run(a.repeats),indent=2)+'\n')
