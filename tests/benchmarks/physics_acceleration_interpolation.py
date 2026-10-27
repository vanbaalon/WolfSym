"""Prepared interpolants; public results, all points checked independently.
Refresh the Mathematica .wl through Wolfbook. No plotting or answer caching timed.
"""
import json,statistics,time,platform
from fractions import Fraction as Q
from pathlib import Path
import mpmath as mp
import wolfsymb as w
HERE=Path(__file__).resolve().parent

def measure(f):
    f();samples=[]
    for _ in range(7):
        start=time.perf_counter()
        for _ in range(10):f()
        samples.append((time.perf_counter()-start)/10)
    return statistics.median(samples)

def run():
    reference=json.loads((HERE/'physics_acceleration_interpolation_mathematica.json').read_text())
    rows=[]
    for ref in reference['rows']:
        kind,d,n=ref['name'],ref['digits'],ref['size'];order=int(kind=='hermite-derivative')
        knots=[Q(i,16) for i in range(129)]
        f=w.interpolation(knots,[x**3-2*x+1 for x in knots],derivatives=None if kind=='linear' else [3*x*x-2 for x in knots])
        points=[8*Q((37*k)%10007,10007) for k in range(n)]
        c=mp.mp.clone();c.dps=d+30
        actual=f.evaluate_many(points,digits=d,order=order);err=c.mpf(0)
        for x,v in zip(points,actual.values):
            if kind=='linear':
                i=min(int(x*16),127);a=knots[i];b=knots[i+1]
                ya=a**3-2*a+1;yb=b**3-2*b+1;exact=ya+(x-a)*(yb-ya)/(b-a)
            else:exact=3*x*x-2 if order else x**3-2*x+1
            err=max(err,abs(v.to_mpmath(c)-c.mpf(exact.numerator)/exact.denominator))
        assert err<c.mpf(10)**(-d+4),(ref,err)
        batch=measure(lambda:f.evaluate_many(points,digits=d,order=order))
        single=measure(lambda:[f.derivative(x,order=order,digits=d) for x in points])
        row=dict(ref,batch_seconds=batch,scalar_loop_seconds=single,max_error=str(err),mathematica_over_batch=ref['seconds']/batch)
        rows.append(row);print(kind,d,n,f'{batch/n*1e6:.2f} us/point',f'{row["mathematica_over_batch"]:.2f}x Mathematica')
    report=dict(method='Median of 7 groups of 10 calls; identical 129-knot exact cubic data and unsorted varying rational query points. All outputs checked against independent rational arithmetic at digits+30. Mathematica maps its interpolant over preconverted points; WolfSymb includes exact-rational input conversion, NumericValue metadata and NumericArray construction. Construction and display excluded. Shared-host timings are observational.',python=platform.python_version(),mpmath=mp.__version__,mathematica=reference['version'],rows=rows)
    (HERE/'physics_acceleration_interpolation_results.json').write_text(json.dumps(report,indent=2)+'\n')
if __name__=='__main__':run()
