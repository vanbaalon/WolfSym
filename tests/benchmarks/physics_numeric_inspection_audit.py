"""Balanced within-process retention audit; preserve every cold and warm sample.

Alternate retained/discarded inspection with ABBA order, clearing both caches
before each preparation. Each cold solve is followed by seven timed warm solves.
The disabled mode uses the new code with retention disabled, not the parent code.
This isolates inspection retention from process/import and machine-load drift.
"""
from pathlib import Path
import argparse,json,time,statistics
from unittest.mock import patch
from scipy.optimize import minimize
from scipy.linalg import cho_factor
from physics_preparation_traversal import cases
from wolfsymb.numerics import functions as nf,optimize as opt
from wolfsymb.numerics.cache import clear_caches,caches

if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('--output',type=Path,required=True);a=p.parse_args();rows=[]
    for name,n,d,call,truth in cases():
        if name not in ('dense300','dense600','fullDense100','fullDense200','quartic40'):continue
        row={'name':name,'retained':[],'discarded':[]}
        for retained in (True,False,False,True)*2:
            with patch.object(nf,'_INSPECTION_MAX_BYTES',2*1024*1024 if retained else 0):
                clear_caches();opt._derivatives.cache_clear()
                start=time.perf_counter();r=call();cold=time.perf_counter()-start
                assert r.converged and r.stability.classification=='strict_local_minimum'
                samples=[]
                for _ in range(7):
                    start=time.perf_counter();r=call();samples.append(time.perf_counter()-start)
                    assert r.converged and len(r.stability.tangent_eigenvalues)==n
                    assert max(abs(float(v)-t) for v,t in zip(r.point,truth))<1e-9
                row['retained' if retained else 'discarded'].append(dict(cold=cold,warm=samples,cache=[c.info() for c in caches()]))
        row['summary']={mode:dict(cold=statistics.median(r['cold'] for r in row[mode]),warm=statistics.median(t for r in row[mode] for t in r['warm'])) for mode in ('retained','discarded')}
        print(name,row['summary'],flush=True);rows.append(row)
    a.output.write_text(json.dumps(dict(methodology=__doc__,minimum_nodes=nf._INSPECTION_MIN_NODES,rows=rows),indent=2)+'\n')
