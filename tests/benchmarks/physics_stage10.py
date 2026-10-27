"""Stage 10: prepared certified transport, cleared solution caches, median of five."""
from fractions import Fraction as F
from pathlib import Path
import json,time,statistics,platform,resource,re
import mpmath as mp
import wolfsymb as w
from wolfsymb.hypergeom import ThetaOperator
from wolfsymb.hypergeom.continuation import _CACHE
HERE=Path(__file__).resolve().parent

def period_system():
    x,t=w.symbols('x t')
    op=ThetaOperator.from_polynomial(t**4-x*(t+F(1,5))*(t+F(2,5))*(t+F(3,5))*(t+F(4,5)),t,x)
    return w.RationalLinearSystem.from_scalar(op.to_d(),x)

def cases():
    x=w.symbol('x')
    yield 'oscillator',lambda:w.RationalLinearSystem([[0,1],[-1,0]],x),[0,1]
    yield 'period4',period_system,[F(1,4),F(1,2)]
    yield 'companion8',lambda:w.RationalLinearSystem.from_scalar([1]+[0]*7+[1],x),[0,1]

def run():
    refpath=HERE/'physics_stage10_mathematica.json'
    refs={(r['name'],r['digits']):r for r in json.loads(refpath.read_text())['rows']} if refpath.exists() else {}
    rows=[];c=mp.mp.clone();c.dps=100
    for name,make,path in cases():
        start=time.perf_counter();s=make();prep=time.perf_counter()-start
        for digits in (30,60):
            timings=[];v=None
            for i in range(6):
                _CACHE.clear();start=time.perf_counter();v=s.transport(path,digits=digits);elapsed=time.perf_counter()-start
                if i:timings.append(elapsed)
            ref=refs.get((name,digits));error=None
            if ref:
                def parse(a):return c.mpf(re.sub(r'`[0-9.]*','',a).replace('*^','e'))
                error=max(abs(c.mpc(v.matrix[i,j].to_mpc(100))-parse(ref['values'][i][j])) for i in range(s.dimension) for j in range(s.dimension))
                assert error<c.mpf(10)**(-digits+2),(name,digits,error)
            inverse=s.transport(list(reversed(path)),digits=digits).matrix
            assert (inverse@v.matrix).contains_identity()
            sec=statistics.median(timings)
            best=min(ref['seconds'],ref['matrix_exp_seconds']) if ref and ref.get('matrix_exp_seconds') else ref['seconds'] if ref else None
            row=dict(best_mathematica_seconds=best,best_mathematica_speedup=best/sec if best else None,matrix_exp_seconds=ref.get('matrix_exp_seconds') if ref else None,name=name,dimension=s.dimension,digits=digits,working_digits=v.working_digits,preparation_seconds=prep,seconds=sec,mathematica_seconds=ref['seconds'] if ref else None,speedup=ref['seconds']/sec if ref else None,mathematica_error=str(error),condition_estimate=v.condition_estimate,max_radius=str(max(e.radius_exact for e in v.matrix.entries)),process_peak_rss_bytes=resource.getrusage(resource.RUSAGE_SELF).ru_maxrss)
            rows.append(row);print(name,digits,sec,'speedup',row['speedup'],flush=True)
    (HERE/'physics_stage10_results.json').write_text(json.dumps(dict(environment=platform.platform(),methodology=__doc__,memory='macOS process peak RSS, cumulative high-water mark, not isolated allocation or Mathematica comparison',rows=rows),indent=2)+'\n')
    return rows
if __name__=='__main__':run()
