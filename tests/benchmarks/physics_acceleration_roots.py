"""Bracket method comparisons: wall time, evaluations and independent residual checks."""
from pathlib import Path
import json,re,statistics,time
import mpmath as mp
import wolfsymb as w
HERE=Path(__file__).resolve().parent
x=w.symbol('physicsNativeRoot')
PROBLEMS={'cos':(w.cos(x)-x,(0,1)), 'cubic':(x**3-2,(0,2)), 'exp':(w.exp(x)-3,(0,2)),
          'flat':((x-1)**7,(0,3)), 'oscillatory':(w.sin(20*x)-w.rational(1,2),(0,w.rational(1,20))), 'log':(w.log(x)-1,(1,4))}
def measure(f):
    f();samples=[]
    for _ in range(7):
        start=time.perf_counter()
        for _ in range(20):f()
        samples.append((time.perf_counter()-start)/20)
    return statistics.median(samples)
def run():
    reference=json.loads((HERE/'physics_acceleration_roots_mathematica.json').read_text());rows=[]
    for ref in reference['rows']:
        name,d=ref['name'],ref['digits'];expr,bracket=PROBLEMS[name];fn=w.numeric_function(expr,x)
        c=mp.mp.clone();c.dps=d+40;expected={'cos':lambda:c.findroot(lambda t:c.cos(t)-t,1),'cubic':lambda:c.root(2,3),'exp':lambda:c.log(3),'flat':lambda:c.mpf(1),'oscillatory':lambda:c.pi/120,'log':lambda:c.e}[name]()
        mma=c.mpf(re.sub(r'`[0-9.]*','',ref['root']).replace('*^','e'))
        for method in ['itp','newton','bisect']+(['brent','toms748'] if d==15 else []):
            call=lambda:w.find_root(fn,bracket=bracket,digits=d,method=method,max_iterations=500)
            result=call()
            z=result.root.to_mpmath(c);error=abs(z-expected)
            residual={'cos':lambda:abs(c.cos(z)-z),'cubic':lambda:abs(z**3-2),'exp':lambda:abs(c.exp(z)-3),'flat':lambda:abs((z-1)**7),'oscillatory':lambda:abs(c.sin(20*z)-c.mpf(1)/2),'log':lambda:abs(c.log(z)-1)}[name]()
            tol=c.mpf(10)**(-d+3)
            if result.converged:assert error<(20 if name=="flat" else 10)*tol and residual<10*tol,(name,d,method,error,residual)
            seconds=measure(call)
            rows.append(dict(name=name,digits=d,method=method,converged=result.converged,reason=result.reason,seconds=seconds,evaluations=result.evaluations,iterations=result.iterations,error=str(error),residual=str(residual),mathematica_error=str(abs(mma-expected)),mathematica_seconds=ref['seconds'],mathematica_converged=ref["converged"],speedup=ref['seconds']/seconds if result.converged and ref["converged"] else None))
            print(name,d,method,f'{seconds*1e6:.1f} us',result.evaluations,'evals',f'{ref["seconds"]/seconds:.2f}x')
    (HERE/'physics_acceleration_roots_results.json').write_text(json.dumps(dict(method='7 medians of 20 warmed public solves; 500-iteration budget. Same exact expression, bracket, output digits and digits-3 accuracy/precision goals. Mathematica Brent; independent digits+40 residual and root-error checks. Prepared Python DAG outside timing. Work counters include final serialized-output validation. Concurrent shared-host timings.',mathematica=reference['version'],rows=rows),indent=2)+'\n')
if __name__=='__main__':run()
