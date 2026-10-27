"""Crossover audit: five cleared-cache calls, then 21 warm calls per mode.

Archived data were measured on the affine prototype before dense storage compaction.
The DAG mode disables only the affine evaluator; no answer caching in either mode.
"""
import json,time,statistics,argparse
from pathlib import Path
from unittest.mock import patch
import wolfsymb as w
from wolfsymb.numerics import optimize as o
from wolfsymb.numerics.cache import clear_caches
from scipy.optimize import minimize
from scipy.linalg import cho_factor
out=[]
for n in (20,32,48,64,100,300):
 vs=tuple(w.symbols(' '.join('cross'+str(i) for i in range(n))));f=sum((i+1)*(v-1)**2 for i,v in enumerate(vs))+sum(v-1 for v in vs)**2
 record={'n':n}
 for label,disabled in [('dag',True),('affine',False)]:
  cold=[];warm=[]
  from contextlib import nullcontext
  with patch.object(o,'_affine_offsets',return_value=None) if disabled else nullcontext():
   for k in range(5):
    clear_caches();o._derivatives.cache_clear()
    t=time.perf_counter();r=w.find_minimum(f,vs,[0]*n);cold.append(time.perf_counter()-t)
    assert r.converged
   for k in range(21):
    t=time.perf_counter();r=w.find_minimum(f,vs,[0]*n);warm.append(time.perf_counter()-t)
    assert r.converged
  record[label]={'cold':statistics.median(cold),'warm':statistics.median(warm),'cold_samples':cold,'warm_samples':warm}
 print(n,[(k,round(record[k]['cold']*1e3,3),round(record[k]['warm']*1e3,3)) for k in ('dag','affine')],flush=True);out.append(record)
p=argparse.ArgumentParser();p.add_argument('--output',type=Path,required=True);a=p.parse_args()
a.output.write_text(json.dumps(out,indent=2)+'\n')
