"""Matched public quadrature calls, independent truths and separate error evidence."""
from pathlib import Path
from fractions import Fraction as F
import sys,time,json,re,statistics,platform
import mpmath as mp
import wolfsymb as w
from physics_stage8_cosmology import problem as cosmo_problem
HERE=Path(__file__).resolve().parent

def cases():
 x,y,z,t=w.symbols('x y z t')
 for d in (15,50):
  yield 'smooth',d,w.exp(-x*x),[(x,0,1)],{}
  yield 'endpoint',d,1/w.sqrt(x),[(x,0,1)],{}
  yield 'infinite',d,w.exp(-x),[(x,0,w.oo)],{}
  yield 'pv',d,(1+x)/x,[(x,-1,2)],dict(principal_value=True)
  yield 'contour',d,1/z,[w.Contour(z,w.exp(w.I*t),t,0,2*w.pi)],{}
  yield 'callback',d,w.NumericFunction(lambda x,ctx:ctx.exp(-x*x),precision='arbitrary'),[(x,0,1)],{}
  yield 'nested',d,x+y,[(x,0,1),(y,0,x)],dict(max_subdivisions=10000)
 yield 'cube',15,w.exp(-x*x-y*y-z*z),[(x,0,1),(y,0,1),(z,0,1)],dict(method='cubature',max_evaluations=1000000)
 yield 'oscillatory',15,w.NumericFunction(w.exp(-x),[x]),[(x,0,w.oo)],dict(oscillation=('cos',100))
 f,ranges=cosmo_problem(True)
 yield 'cosmology',15,f,ranges,dict(method='cubature',max_subdivisions=10000,truncation_error=None)

def run(verify=False):
 refs={}
 for group in ('small','larger'):
  path=HERE/f'physics_stage8_{group}_mathematica.json'
  if path.exists():
   for row in json.loads(path.read_text())['rows']:refs[row['name'],row['digits']]=row
 rows=[]
 for name,d,f,ranges,options in cases():
  goal=8 if name=='cosmology' else 10 if d==15 else 35
  def solve():return w.nintegrate(f,*ranges,digits=d,atol=F(1,10**goal),rtol=F(1,10**goal),**options)
  r=solve();assert r.converged,(name,d,r.reason)
  c=mp.mp.clone();c.dps=d+30;value=r.value.to_mpmath(c)
  exact={'smooth':c.sqrt(c.pi)*c.erf(1)/2,'endpoint':2,'infinite':1,'pv':3+c.log(2),'contour':2*c.j*c.pi,'callback':c.sqrt(c.pi)*c.erf(1)/2,'nested':c.mpf(1)/2,'cube':(c.sqrt(c.pi)*c.erf(1)/2)**3,'oscillatory':c.mpf(1)/10001}.get(name)
  error=abs(value-exact) if exact is not None else None
  if error is not None:assert error<c.mpf(10)**(-goal+1),(name,d,error)
  reference=refs.get((name,d));difference=None
  assert reference is not None and not reference.get('failed'),(name,d,'missing Mathematica reference')
  def number(s):return re.sub(r'`[0-9.]*','',s).replace('*^','e')
  if reference:
   difference=abs(value-c.mpc(number(reference['real']),number(reference['imag'])))
   assert difference<c.mpf(10)**(-goal+1),(name,d,difference)
  times=[]
  if not verify:
   for _ in range(3):
    start=time.perf_counter();trial=solve();assert trial.converged;times.append(time.perf_counter()-start)
  seconds=statistics.median(times) if times else None
  rows.append(dict(name=name,digits=d,seconds=seconds,mathematica_seconds=reference['seconds'] if reference else None,speedup=reference['seconds']/seconds if reference and seconds else None,reference_verified=reference is not None,analytic_error=None if error is None else str(error),reference_error=None if difference is None else str(difference),value=str(value),quadrature_error=r.quadrature_error,inner_error=r.inner_error,source_error=r.source_error,interpolation_error=r.interpolation_error,truncation_error=r.truncation_error,certified=r.certified,evaluations=r.evaluations,subintervals=r.subintervals))
  print(name,d,r.method,seconds,error,difference,flush=True)
 if not verify:(HERE/'physics_stage8_results.json').write_text(json.dumps(dict(environment=platform.platform(),methodology='Warm public call, median of 3; prepared expression/function. Matching tolerance goals; no answer cache.',rows=rows),indent=2)+'\n')
 return rows
if __name__=='__main__':run('--verify-only' in sys.argv)
