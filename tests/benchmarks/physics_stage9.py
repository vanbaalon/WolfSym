"""Stage 9 matched public-call timings and separate physical acceptance checks."""
from pathlib import Path
from fractions import Fraction as F
import json,platform,statistics,time
import wolfsymb as w
HERE=Path(__file__).resolve().parent

def cases():
 x,y,g,L=w.symbols('x y g L');vs=w.symbols(' '.join('q'+str(i) for i in range(20)))
 yield 'reduce6',lambda:w.reduce_real(w.and_(w.ge((x*x-2)*(x*x-9)/(x*x-1),0),w.ne(x,0)),x)
 yield 'reduce5',lambda:w.reduce_real(w.gt((x**5-x+1)/(x-2),0),x)
 yield 'integer',lambda:w.find_instance(w.eq(27*x*y,27),[x,y],domain='integers',bounds=[(-20,20)]*2,count=10,max_candidates=2000)
 quadratic=sum((i+1)*(v-1)**2 for i,v in enumerate(vs))
 yield 'quadratic20',lambda:w.find_minimum(quadratic,vs,[0]*20)
 yield 'boundary',lambda:w.find_minimum((x+1)**2+(y-2)**2,[x,y],[1,0],bounds=[(0,3),(-3,3)])
 yield 'equality',lambda:w.find_minimum(x*x+y*y,[x,y],[0,0],constraints=[w.eq(x+y,1)])
 f=(3-6*g*L*L)**2+(w.rational(1,2)-g*L)**2
 for d in (15,50):
  yield 'vacuum'+str(d),lambda d=d:w.find_minimum(f,[g,L],[F(2,5),F(6,5)],bounds=[(F(1,10),1),(F(1,10),3)],digits=d)
 yield 'cancellation70',lambda:w.find_minimum((x-1-w.rational(1,10**30))**2,x,1,digits=70,tol='1e-55')


def run():
 reference_path=HERE/'physics_stage9_mathematica.json'
 refs={r['name']:r for r in json.loads(reference_path.read_text())['rows']} if reference_path.exists() else {}
 rows=[]
 for name,call in cases():
  r=call();samples=[]
  for _ in range(7):
   start=time.perf_counter();r=call();samples.append(time.perf_counter()-start)
  row=dict(name=name,seconds=statistics.median(samples),samples=samples)
  if isinstance(r,w.MinimumResult):
   assert r.converged,(name,r)
   row.update(value=r.value.real,point=[v.real for v in r.point],stationarity=r.stability.stationarity,violation=r.stability.constraint_violation,classification=r.stability.classification,iterations=r.iterations,evaluations=r.evaluations)
   expected=1 if name=='boundary' else .5 if name=='equality' else 0
   assert abs(float(r.value)-expected)<1e-12
  elif isinstance(r,w.RealSet): row['condition']=str(r.condition)
  else:
   assert r.exhaustive and len(r.witnesses)==2
   row.update(witnesses=[{str(k):str(v) for k,v in a.items()} for a in r.witnesses],checked=r.candidates_checked)
  if name in refs:
   row['mathematica_seconds']=refs[name]['seconds'];row['mathematica_over_wolfsymb']=refs[name]['seconds']/row['seconds']
   assert refs[name]['verified'],name
  rows.append(row)
  print(name,round(row['seconds']*1000,3),'ms',round(row.get('mathematica_over_wolfsymb',0),2),'x')
 import scipy,numpy,mpmath
 result=dict(platform=platform.platform(),python=platform.python_version(),scipy=scipy.__version__,numpy=numpy.__version__,mpmath=mpmath.__version__,repetitions=7,scope='warm public calls; WolfSymb includes independent KKT/curvature validation; Mathematica validation separately outside timer',rows=rows)
 (HERE/'physics_stage9_results.json').write_text(json.dumps(result,indent=2)+'\n')
 return result

if __name__=='__main__':run()
