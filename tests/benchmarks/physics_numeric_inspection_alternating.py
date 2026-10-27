"""Ten alternating cleared-cache solves per case, five with/without graph retention.

Both modes use the new implementation; disabling retention is an isolation probe,
not a substitute for the separately recorded parent comparison.
"""
import sys,time,statistics,json,argparse
from pathlib import Path
p=argparse.ArgumentParser();p.add_argument("--output",type=Path,required=True);a=p.parse_args()
from unittest.mock import patch
sys.path.insert(0,'tests/benchmarks')
from physics_preparation_traversal import cases
from wolfsymb.numerics import functions as nf,optimize as opt
from wolfsymb.numerics.cache import clear_caches
from scipy.optimize import minimize
from scipy.linalg import cho_factor
rows=[]
for name,n,d,call,truth in cases():
 if name not in ('dense300','fullDense100','fullDense200','quartic40'):continue
 row={'name':name,'reuse':[],'discard':[]}
 for i in range(10):
  label='reuse' if i%2 else 'discard'
  with patch.object(nf,'_INSPECTION_MAX_BYTES',2*1024*1024 if label=='reuse' else 0):
   clear_caches();opt._derivatives.cache_clear()
   t=time.perf_counter();r=call();row[label].append(time.perf_counter()-t)
   assert r.converged
 print(name,[(k,round(statistics.median(row[k])*1e3,3)) for k in ('reuse','discard')],flush=True);rows.append(row)
a.output.write_text(json.dumps(rows,indent=2)+'\n')
