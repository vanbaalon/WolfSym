"""Research probes only: no production dispatch or shared-context policy change.

Run with --output PATH. Primitive timings are not public-API Mathematica comparisons.
Different amplitudes ensure that reused quadrature nodes are not cached answers.
"""
from pathlib import Path
import argparse, cProfile, hashlib, io, json, platform, pstats, statistics, time
from fractions import Fraction
import mpmath as mp
import numpy as np
import scipy
from scipy.linalg import expm
from scipy.sparse.linalg import expm_multiply
import wolfsymb as w


def run():
    rows=[];x,y,z=w.symbols('probeX probeY probeZ')
    def measure(name,fn,truth,parameters,repeats=5,tolerance=1e-40):
        fn(parameters[0])
        times=[];errors=[]
        for _ in range(repeats):
            for a in parameters:
                start=time.perf_counter();value=fn(a);times.append(time.perf_counter()-start)
                error=abs(value-truth(a));assert error<tolerance,(name,error)
                errors.append(float(error))
        rows.append(dict(name=name,seconds=statistics.median(times),maximum_error=max(errors),samples=len(times)))
    high=mp.mp.clone();high.dps=90
    truth=lambda a:high.sqrt(high.pi)*high.erf(high.sqrt(a))/(2*high.sqrt(a))
    ctx=mp.mp.clone();ctx.dps=65
    for rule in ('tanh-sinh','gauss-legendre'):
        fs={a:w.NumericFunction(lambda t,ctx,a=a:ctx.exp(-a*t*t),precision='arbitrary') for a in (1,2,3)}
        def public(a):
            r=w.nintegrate(fs[a],(x,0,1),digits=50,method=rule,atol=Fraction(1,10**35),rtol=Fraction(1,10**35))
            assert r.converged
            return r.value.to_mpmath(high)
        measure('public_'+rule,public,truth,[1,2,3])
        def primitive(a,reuse):
            c=ctx if reuse else mp.mp.clone()
            c.dps=65
            return high.mpf(str(c.quad(lambda t:c.exp(-a*t*t),[0,1],method=rule)))
        measure('primitive_fresh_'+rule,lambda a:primitive(a,False),truth,[1,2,3])
        measure('primitive_reused_nodes_'+rule,lambda a:primitive(a,True),truth,[1,2,3])
    def cube(a,separate):
        if separate:
            values=[w.nintegrate(w.exp(-a*v*v),(v,0,1)).value for v in (x,y,z)]
            return np.prod([float(v) for v in values])
        r=w.nintegrate(w.exp(-a*(x*x+y*y+z*z)),(x,0,1),(y,0,1),(z,0,1),method='cubature',max_evaluations=1000000)
        assert r.converged
        return float(r.value)
    for separate in (False,True):
        measure('cube_factorized' if separate else 'cube_cubature',lambda a:cube(a,separate),lambda a:float(truth(a)**3),[1],repeats=3,tolerance=1e-9)
    for n in (8,32,128,512):
        a=-2*np.eye(n)+.25*np.eye(n,k=1)+.25*np.eye(n,k=-1);b=np.arange(1,n+1,dtype=float)/n
        # Symmetric tridiagonal sine eigenbasis gives an independent reference.
        k=np.arange(1,n+1);q=np.sqrt(2/(n+1))*np.sin(np.pi*np.outer(k,k)/(n+1));lam=-2+.5*np.cos(np.pi*k/(n+1))
        def reference(t):return q@(np.exp(t*lam)*(q.T@b))
        for action in (False,True):
            samples=[];errors=[]
            for t in (.1,.3,.7):
                start=time.perf_counter();v=expm_multiply(t*a,b,traceA=t*np.trace(a)) if action else expm(t*a)@b;samples.append(time.perf_counter()-start)
                error=np.linalg.norm(v-reference(t),np.inf);assert error<1e-11;errors.append(float(error))
            rows.append(dict(name=('exp_action_' if action else 'exp_dense_')+str(n),seconds=statistics.median(samples),maximum_error=max(errors),samples=3))
    profile=cProfile.Profile();f=w.NumericFunction(lambda t,ctx:ctx.exp(-t*t),precision='arbitrary')
    profile.enable()
    for _ in range(10):w.nintegrate(f,(x,0,1),digits=50)
    profile.disable();stream=io.StringIO();pstats.Stats(profile,stream=stream).strip_dirs().sort_stats('cumulative').print_stats(20)
    import wolfsymb.numerics.quadrature as quadrature
    return dict(environment=dict(platform=platform.platform(),python=platform.python_version(),scipy=scipy.__version__,mpmath=mp.__version__,quadrature_sha256=hashlib.sha256(Path(quadrature.__file__).read_bytes()).hexdigest()),methodology='Exploratory same-process probes on a shared host; no fresh Mathematica run. Node reuse is primitive-only and serial; no production context mutation. Exponential trials include three distinct times; these are exploratory medians, not warmed public workloads.',rows=rows,profile=stream.getvalue())


if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('--output',type=Path,required=True);args=p.parse_args()
    result=run();args.output.write_text(json.dumps(result,indent=2)+'\n')
    for row in result['rows']:print(row['name'],round(row['seconds']*1000,4),'ms')
    print(result['profile'])
