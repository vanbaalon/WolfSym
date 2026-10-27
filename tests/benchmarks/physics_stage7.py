"""Warm public IVP calls including dense sampling; matched goals and independent truths."""
from pathlib import Path
from fractions import Fraction as F
import json,re,time,statistics,sys,platform
import mpmath as mp
import wolfsymb as w
from physics_stage7_rg import uv_problem
HERE=Path(__file__).resolve().parent

def decimal(s):return re.sub(r'`[0-9.]*','',s).replace('*^','e')

def cases():
 t,u,v=w.symbols('t u v')
 for d in (15,50):
  yield 'oscillator',d,w.ODESystem([v,-u],[u,v],t),(0,1),[1,0],[F(1,3),F(2,3),1],{}
  yield 'stiff-nonlinear',d,w.ODESystem([-1000*u+v*v,-v],[u,v],t),(0,1),[1,1],[F(1,1000),F(1,10),1],{}
  yield 'nonlinear',d,w.ODESystem([u*u],[u],t),(0,F(1,2)),[1],[F(1,6),F(1,3),F(1,2)],{}
  yield 'backward',d,w.ODESystem([-u],[u],t),(1,0),[w.exp(-1)],[F(2,3),F(1,3),0],{}
  yield 'complex',d,w.ODESystem([w.conjugate(u)],[u],t),(0,1),[1+w.I],[F(1,3),F(2,3),1],{}
  yield 'event',d,w.ODESystem([1],[u],t),(0,1),[0],[],dict(events=[w.ODEEvent(u-F(1,3),True)])
  yield 'breakpoint',d,w.ODESystem(lambda t,y,ctx:[ctx.mpf(1) if t<ctx.mpf(1)/2 else -ctx.mpf(2)],dimension=1,precision='arbitrary'),(0,1),[0],[F(1,4),F(3,4),1],dict(breakpoints=[F(1,2)])
 for n in (64,256):
  yield 'large-'+str(n),15,w.ODESystem(lambda t,y:[complex(0,1+i%7)*v for i,v in enumerate(y)],dimension=n),(0,1),[1]*n,[1],{}
 for d in (15,50):yield 'rg-uv-20',d,uv_problem(),(0,-F(1,10)),[1]*20,[-F(1,10)],{}

def run(verify=False):
 refs={}
 for group in ('small','large','rg'):
  p=HERE/f'physics_stage7_{group}_mathematica.json'
  if p.exists():
   for row in json.loads(p.read_text())['rows']:refs[row['name'],row['digits']]=row
 rows=[]
 for name,d,system,span,initial,samples,opts in cases():
  goal=10 if d==15 else d-10;tol=F(1,10**goal)
  def solve():
   solution=w.solve_ivp(system,span,initial,digits=d,atol=tol,rtol=tol,**opts)
   assert solution.complete,(name,solution.reason)
   vals=[solution.events[0].time,*solution.events[0].state.values] if name=='event' else [v for x in samples for v in solution(x).values]
   return solution,vals
  sol,out=solve();c=mp.mp.clone();c.dps=d+30;z=[v.to_mpmath(c) for v in out];xs=[c.mpf(x.numerator)/x.denominator if isinstance(x,F) else c.mpf(x) for x in samples]
  expected=None
  if name=='oscillator':expected=[v for x in xs for v in (c.cos(x),-c.sin(x))]
  elif name=='stiff-nonlinear':expected=[v for x in xs for v in (c.exp(-1000*x)+(c.exp(-2*x)-c.exp(-1000*x))/998,c.exp(-x))]
  elif name=='nonlinear':expected=[1/(1-x) for x in xs]
  elif name=='backward':expected=[c.exp(-x) for x in xs]
  elif name=='complex':expected=[c.exp(x)+c.j*c.exp(-x) for x in xs]
  elif name=='event':expected=[c.mpf(1)/3,c.mpf(1)/3]
  elif name=='breakpoint':expected=[c.mpf(1)/4,0,-c.mpf(1)/2]
  elif name.startswith('large'):expected=[c.exp(c.j*(1+i%7)) for i in range(system.dimension)]
  err=max((abs(x-y) for x,y in zip(z,expected)),default=c.zero) if expected else None
  residual=c.zero
  for x in samples:
   y=sol._values(w.numerics.values.scalar(x,sol._c));dy=sol._values(w.numerics.values.scalar(x,sol._c),1)
   f=system.values(w.numerics.values.scalar(x,sol._c),y,sol._c,d)
   residual=max(residual,max(abs(a-b)/(1+abs(a)+abs(b)) for a,b in zip(dy,f)))
  limit=c.mpf(10)**(-goal+2)
  assert err is None or err<limit,(name,d,err)
  assert residual<c.sqrt(limit),(name,d,residual)
  ref=refs.get((name,d));difference=None
  if ref:
   rz=[c.mpc(decimal(a),decimal(b)) for a,b in zip(ref['real'],ref['imag'])]
   assert len(z)==len(rz),(name,'reference length')
   difference=max(abs(a-b) for a,b in zip(z,rz));assert difference<limit,(name,d,difference)
  timings=[]
  if not verify:
   for _ in range(5):
    start=time.perf_counter();solve();timings.append(time.perf_counter()-start)
  seconds=statistics.median(timings) if timings else None
  rows.append(dict(name=name,digits=d,backend=sol.backend,steps=sol.steps,evaluations=sol.evaluations,seconds=seconds,
                   mathematica_seconds=ref['seconds'] if ref else None,speedup=ref['seconds']/seconds if ref and seconds else None,
                   analytic_error=None if err is None else str(err),residual=str(residual),mathematica_error=None if difference is None else str(difference),reference_verified=ref is not None,values=[str(x) for x in z]))
  print(name,d,sol.backend,seconds,'error',err,'reference',difference,flush=True)
 if not verify:(HERE/'physics_stage7_results.json').write_text(json.dumps(dict(environment=platform.platform(),methodology='Prepared systems, warm public solve plus dense samples, median of five; matched local tolerances; no solved-answer cache.',rows=rows),indent=2)+'\n')
 return rows
if __name__=='__main__':run('--verify-only' in sys.argv)
