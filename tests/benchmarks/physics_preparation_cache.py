"""Fresh public solves: cold preparation, seven warm samples, compilation counts.

Run this same script against the parent and implementation Python trees. No
monkeypatch optimization or answer cache; the compile spy runs outside timers.
"""
from pathlib import Path
from fractions import Fraction as F
from unittest.mock import patch
import argparse,json,time,statistics,resource,platform,hashlib
import mpmath as mp
import wolfsymb as w
from wolfsymb.numerics import functions as nf,optimize as opt
try:
 from wolfsymb.numerics.cache import caches,clear_caches
except ImportError:
 caches=lambda:()
 clear_caches=lambda:None
HERE=Path(__file__).resolve().parent

def cases():
 for n in (20,63,64,65,100,300):
  vs=w.symbols(' '.join('prepQ'+str(i) for i in range(n)))
  f=sum((i+1)*(v-1)**2 for i,v in enumerate(vs))
  yield 'quadratic'+str(n),15,lambda f=f,vs=vs:w.find_minimum(f,vs,[0]*len(vs)),[1]*n
 for n in (100,300):
  vs=w.symbols(' '.join('prepQ'+str(i) for i in range(n)))
  f=sum((i+1)*(v-1)**2 for i,v in enumerate(vs))+sum((a-b)**2 for a,b in zip(vs,vs[1:]))
  yield 'chain'+str(n),15,lambda f=f,vs=vs:w.find_minimum(f,vs,[0]*len(vs)),[1]*n
 x,g,l=w.symbols('prepX prepG prepL')
 f=(3-6*g*l*l)**2+(F(1,2)-g*l)**2
 for d in (15,50):
  yield 'vacuum'+str(d),d,lambda d=d:w.find_minimum(f,[g,l],[F(2,5),F(6,5)],bounds=[(F(1,10),1),(F(1,10),3)],digits=d),[F(1,2),1]
 yield 'cancellation70',70,lambda:w.find_minimum((x-1-w.rational(1,10**30))**2,x,1,digits=70,tol='1e-55'),[1+w.rational(1,10**30)]

def run():
 import scipy,numpy
 # Exclude first import costs from cold preparation, for both versions.
 from scipy.optimize import minimize
 from scipy.linalg import cho_factor
 c=mp.mp.clone();c.dps=90;rows=[]
 def verify(name,d,r,expected):
  assert r.converged and r.stability.classification=='strict_local_minimum',(name,r)
  vals=[v.to_mpmath(c) for v in r.point]
  truth=[w.approx(v,digits=85).to_mpmath(c) for v in expected]
  err=max(abs(a-b) for a,b in zip(vals,truth))
  limit=c.mpf('1e-7') if d==15 else c.mpf('1e-23') if d==50 else c.mpf('1e-55')
  assert err<limit,(name,err)
  assert float(r.stability.scaled_violation)<1e-12
  return str(err)
 for name,d,call,truth in cases():
  clear_caches();opt._derivatives.cache_clear()
  start=time.perf_counter();r=call();cold=time.perf_counter()-start;err=verify(name,d,r,truth)
  samples=[]
  for _ in range(7):
   start=time.perf_counter();r=call();samples.append(time.perf_counter()-start);err=verify(name,d,r,truth)
  with patch.object(nf,'_compile_program',wraps=nf._compile_program) as compiler:verify(name,d,call(),truth);compiled=compiler.call_count
  row=dict(name=name,digits=d,first_call_seconds=cold,seconds=statistics.median(samples),samples=samples,warm_compilations=compiled,point_error=err,value=r.value.real,stationarity=r.stability.stationarity,scaled_violation=r.stability.scaled_violation,classification=r.stability.classification,cache=[a.info() for a in caches()],process_peak_rss_bytes=resource.getrusage(resource.RUSAGE_SELF).ru_maxrss)
  rows.append(row);print(name,round(row['seconds']*1000,3),'ms',compiled,'compilations',flush=True)
 return dict(python=platform.python_version(),platform=platform.platform(),native_sha256=hashlib.sha256(Path(w._core.__file__).read_bytes()).hexdigest(),methodology=__doc__,memory='Cumulative macOS process peak RSS; cache accounted bytes are conservative storage estimates, not a strict heap/RSS bound.',rows=rows)
def stage9():
 import tempfile
 import physics_stage9
 with tempfile.TemporaryDirectory() as folder:
  original=physics_stage9.HERE
  try:
   physics_stage9.HERE=Path(folder)
   (Path(folder)/'physics_stage9_mathematica.json').write_bytes((HERE/'physics_preparation_cache_mathematica.json').read_bytes())
   return physics_stage9.run()
  finally:physics_stage9.HERE=original

if __name__=='__main__':
 p=argparse.ArgumentParser();p.add_argument('--output',type=Path,required=True);p.add_argument('--stage9',action='store_true');a=p.parse_args();a.output.write_text(json.dumps(stage9() if a.stage9 else run(),indent=2)+'\n')
