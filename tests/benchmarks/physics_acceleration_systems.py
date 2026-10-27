"""Linear Newton-step benchmarks and large sparse end-to-end nonlinear validation."""
from pathlib import Path
import json,statistics,time
import numpy as np
import scipy.sparse as sp
import mpmath as mp
import wolfsymb as w
from wolfsymb.numerics.linear import solve_step
from wolfsymb.numerics.values import context
HERE=Path(__file__).resolve().parent

def measure(f,repeats=5):
    f();samples=[]
    for _ in range(repeats):
        t=time.perf_counter();f();samples.append(time.perf_counter()-t)
    return statistics.median(samples)

def run():
    reference=json.loads((HERE/'physics_acceleration_systems_mathematica.json').read_text());rows=[]
    for ref in reference['rows']:
        kind,n,d=ref['kind'],ref['size'],ref['digits'];c=context(d if d<=15 else d+20)
        if kind=='sparse':
            a=sp.diags([-np.ones(n-1),4*np.ones(n),-np.ones(n-1)],[-1,0,1],format='csc');exact=np.ones(n);b=a@exact
        elif d==15:
            i=np.arange(1,n+1);a=4*np.eye(n)+1/(i[:,None]+i[None,:]+1);exact=i/n;b=a@exact
        else:
            a=[[c.mpf(4 if i==j else 0)+c.mpf(1)/(i+j+3) for j in range(n)] for i in range(n)]
            exact=[c.mpf(i+1)/n for i in range(n)];b=[c.fdot(row,exact) for row in a]
        for mode in (['auto','mixed'] if kind=='sparse' or d==15 or n>64 else ['dense','mixed']):
            call=lambda:solve_step(a,b,c,d,mode)
            result,condition,backend,iterations=call()
            error=max(abs(x-y) for x,y in zip(result,exact));assert error<c.mpf(10)**(-d+3),(kind,n,d,mode,error)
            seconds=measure(call,3 if mode=='dense' and d>15 else 5)
            rows.append(dict(kind=kind,size=n,digits=d,mode=mode,backend=backend,refinements=iterations,error=str(error),seconds=seconds,mathematica_seconds=ref['seconds'],speedup=ref['seconds']/seconds))
            print(kind,n,d,mode,backend,round(seconds*1e3,3),'ms',flush=True)
    nonlinear=[]
    for n in [128,512,2048,8192]:
        a=sp.diags([-np.ones(n-1),4*np.ones(n),-np.ones(n-1)],[-1,0,1],format='csc')
        target=np.linspace(.25,1,n);rhs=a@target+.01*target*target
        def f(*xs):
            z=np.asarray(xs);return a@z+.01*z*z-rhs
        fn=w.numeric_function(f,dimension=n,shape=(n,),jacobian=lambda *xs:a+sp.diags(.02*np.asarray(xs),format='csc'))
        start=time.perf_counter();out=w.find_root(fn,initial=[0]*n);seconds=time.perf_counter()-start
        assert out.converged,out
        result=out.root.to_numpy();res=float(np.max(np.abs(a@result+.01*result*result-rhs)));error=float(np.max(np.abs(result-target)))
        assert res<1e-11 and error<1e-11
        nonlinear.append(dict(size=n,seconds=seconds,residual=res,error=error,iterations=out.iterations,evaluations=out.evaluations,solver=out.linear_solver))
        print('nonlinear sparse',n,seconds,'seconds',flush=True)
    report=dict(method='Prepared dense Cauchy-plus-diagonal matrices (16,64,128) at 15/50/80 digits and sparse tridiagonal matrices up to 8192. Median of 5 single linear-step calls after warmup (3 for costly full multiprecision LU); Mathematica uses prepared LinearSolve. Python includes condition estimation and refinement verification. Full-precision Python baseline is limited to n<=64; n=128 auto/mixed are the same accelerated algorithm. Large nonlinear sparse solves are Python correctness/scaling checks, not Mathematica speed comparisons. No GPU used.',mathematica=reference['version'],rows=rows,nonlinear=nonlinear)
    (HERE/'physics_acceleration_systems_results.json').write_text(json.dumps(report,indent=2)+'\n')
if __name__=='__main__':run()
