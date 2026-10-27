"""ABBA crossover on general dense quadratics; first and seven warm public solves.

Both modes use the new binary/Python code; only the native dispatch threshold is
changed. This isolates dispatch from process-load drift and source construction.
"""
from pathlib import Path
import argparse,json,time,statistics
from unittest.mock import patch
import numpy as np
from scipy.optimize import minimize
from scipy.linalg import cho_factor
import wolfsymb as w
from wolfsymb.numerics import functions as nf,optimize as opt
from wolfsymb.numerics.cache import clear_caches,caches

if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('--output',type=Path,required=True);a=p.parse_args();rows=[]
    for n in (8,16,24,40,64,100,200):
        vs=tuple(w.symbols(' '.join('machineCross'+str(i) for i in range(n))))
        A=np.array([[1+((min(i,j)+2)*(max(i,j)+7)+i*j)%11 for j in range(n)] for i in range(n)],dtype=int)
        np.fill_diagonal(A,0)
        for i in range(n):A[i,i]=1+sum(abs(A[i,j]) for j in range(n))
        f=sum(int(A[i,j])*(vs[i]-1)*(vs[j]-1) for i in range(n) for j in range(i,n))
        row=dict(n=n,nodes=len(nf._walk(f)),native=[],portable=[])
        for native in (True,False,False,True)*2:
            with patch.object(nf,'_MACHINE_PROGRAM_MIN_NODES',0 if native else 10**9):
                clear_caches();opt._derivatives.cache_clear()
                start=time.perf_counter();r=w.find_minimum(f,vs,[0]*n);cold=time.perf_counter()-start
                assert r.converged
                samples=[]
                for _ in range(7):
                    start=time.perf_counter();r=w.find_minimum(f,vs,[0]*n);samples.append(time.perf_counter()-start)
                    assert r.converged and len(r.stability.tangent_eigenvalues)==n
                    assert max(abs(float(v)-1) for v in r.point)<1e-9
                row['native' if native else 'portable'].append(dict(cold=cold,warm=samples))
        row['summary']={mode:dict(cold=statistics.median(r['cold'] for r in row[mode]),warm=statistics.median(t for r in row[mode] for t in r['warm'])) for mode in ('native','portable')}
        print(n,row['nodes'],row['summary'],flush=True);rows.append(row)
    a.output.write_text(json.dumps(dict(methodology=__doc__,rows=rows),indent=2)+'\n')
