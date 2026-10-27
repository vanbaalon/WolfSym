from pathlib import Path
import sys,time,json
sys.path.insert(0,str(Path.cwd()/'tests/benchmarks'))
from fractions import Fraction as F
import mpmath as mp
import wolfsymb as w
from physics_stage8_curvature import problem,coefficients
from physics_stage8_cosmology import problem as cosmology
out=Path('tests/benchmarks');rows=[];x=w.symbol('t8');c=mp.mp.clone();c.dps=80
for n,d,upper in [(16,30,64),(32,30,64),(64,30,96),(100,30,96),(100,50,160),(120,50,160)]:
 start=time.perf_counter();f,base,coef=problem(2,n,d);prep=time.perf_counter()-start
 goal=20 if d==30 else 35
 start=time.perf_counter();r=w.nintegrate(f,(x,0,1,2,4,8,16,32,64,*([96] if upper==96 else [96,160] if upper==160 else [])),digits=d,atol=F(1,10**goal),rtol=F(1,10**goal),max_evaluations=1000000,max_subdivisions=10000,truncation_error=None)
 seconds=time.perf_counter()-start;assert r.converged,(n,d,r.reason)
 value=r.value.to_mpmath(c)+base.to_mpmath(c)
 tail=sum(abs(c.mpf(v)) for v in coef.values())*c.exp(-upper)/(upper*(1-c.exp(-upper)))
 row=dict(cutoff=n,digits=d,upper=upper,value=str(value),seconds=seconds,preparation_seconds=prep,quadrature_error=r.quadrature_error,finite_integral_tail_bound=str(tail),series_truncation_error=None,evaluations=r.evaluations)
 rows.append(row);print(row,flush=True)
 (out/'physics_stage8_curvature_results.json').write_text(json.dumps(rows,indent=2)+'\n')
 if n in (16,100) and d==30:
  (out/f'physics_stage8_curvature_coefficients_{n}.json').write_text(json.dumps(dict(g=2,cutoff=n,source_digits=70,base=str(base),rows=[[a,b,v] for (a,b),v in sorted(coef.items())]),indent=2)+'\n')
cos=[]
for square,d,goal in [(False,30,18),(True,30,18),(False,50,28)]:
 f,ranges=cosmology(square);start=time.perf_counter()
 r=w.nintegrate(f,*ranges,digits=d,method='gauss-legendre',atol=F(1,10**goal),rtol=F(1,10**goal),max_degree=7,max_evaluations=1000000,max_subdivisions=100000,truncation_error=None)
 assert r.converged,r.reason
 row=dict(square=square,digits=d,value=str(r.value),seconds=time.perf_counter()-start,quadrature_error=r.quadrature_error,inner_error=r.inner_error,truncation_error=None,evaluations=r.evaluations);print(row,flush=True);cos.append(row)
 (out/'physics_stage8_cosmology_results.json').write_text(json.dumps(cos,indent=2)+'\n')
# Refinement checks compare independent domains/precision and the saved source point.
v30=c.mpf(next(r['value'] for r in rows if r['cutoff']==100 and r['digits']==30))
v50=c.mpf(next(r['value'] for r in rows if r['cutoff']==100 and r['digits']==50))
saved=c.mpf('0.1598532716248750424738901992882569633891653574700255978835')
assert abs(v30-v50)<c.mpf('1e-27')
assert abs(v50-saved)<c.mpf('1e-23')
assert abs(c.mpf(cos[0]['value'])-c.mpf(cos[1]['value']))<c.mpf('1e-28')
assert abs(c.mpf(cos[0]['value'])-c.mpf(cos[2]['value']))<c.mpf('1e-28')

import re
refpath=out/'physics_stage8_curvature_mathematica_16.json'
if refpath.exists():
 ref=json.loads(refpath.read_text())
 refvalue=c.mpf(re.sub(r'`[0-9.]*','',ref['value']).replace('*^','e'))
 assert abs(c.mpf(rows[0]['value'])-refvalue)<c.mpf('1e-20')
