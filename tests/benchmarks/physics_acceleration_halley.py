"""Fused Taylor Halley and first-order Taylor Newton; matched Mathematica goals."""
from pathlib import Path
import json,re
import mpmath as mp
import wolfsymb as w
from physics_acceleration_roots import measure
HERE=Path(__file__).resolve().parent
x=w.symbol('physicsHalleyX')
CASES={'cos':(w.cos(x)-x,1),'cubic':(x**3-2,1),'exp':(w.exp(x)-3,1),
       'oscillatory':(w.sin(20*x)-w.rational(1,2),w.rational(1,40)),'log':(w.log(x)-1,2),
       'stiff-scalar':(1001*x-1-x*x/10,1)}
def run():
    reference=json.loads((HERE/'physics_acceleration_halley_mathematica.json').read_text());rows=[]
    for ref in reference['rows']:
        name,d=ref['name'],ref['digits'];expr,guess=CASES[name];fn=w.numeric_function(expr,x)
        c=mp.mp.clone();c.dps=d+40
        expected={'cos':lambda:c.findroot(lambda t:c.cos(t)-t,1),'cubic':lambda:c.root(2,3),'exp':lambda:c.log(3),'oscillatory':lambda:c.pi/120,'log':lambda:c.e,'stiff-scalar':lambda:2/(1001+c.sqrt(1001**2-c.mpf(2)/5))}[name]()
        mma=c.mpf(re.sub(r'`[0-9.]*','',ref['root']).replace('*^','e'))
        for method in ['newton','halley']:
            call=lambda:w.find_root(fn,initial=guess,digits=d,method=method)
            result=call();assert result.converged,(name,d,method,result)
            z=result.root.to_mpmath(c);error=abs(z-expected)
            residual={'cos':lambda:abs(c.cos(z)-z),'cubic':lambda:abs(z**3-2),'exp':lambda:abs(c.exp(z)-3),'oscillatory':lambda:abs(c.sin(20*z)-c.mpf(1)/2),'log':lambda:abs(c.log(z)-1),'stiff-scalar':lambda:abs(1001*z-1-z*z/10)}[name]()
            tol=c.mpf(10)**(-d+3);assert error<10*tol and residual<10*tol,(name,d,method,error,residual)
            seconds=measure(call)
            rows.append(dict(name=name,digits=d,method=method,seconds=seconds,iterations=result.iterations,evaluations=result.evaluations,error=str(error),residual=str(residual),mathematica_error=str(abs(mma-expected)),mathematica_seconds=ref['seconds'],speedup=ref['seconds']/seconds if ref['converged'] else None))
            print(name,d,method,f'{seconds*1e6:.1f} us',result.iterations,'iterations',f'{ref["seconds"]/seconds:.2f}x')
    (HERE/'physics_acceleration_halley_results.json').write_text(json.dumps(dict(method='7 medians of 20 warmed public calls. Same exact expressions, initial points, digits and digits-3 goals; residual and root checked independently at digits+40. Native Newton propagates first derivatives only; native Halley propagates first and second derivatives. Both backtrack for residual decrease and validate serialized output. No output cache. Shared-host timings.',mathematica=reference['version'],rows=rows),indent=2)+'\n')
if __name__=='__main__':run()
