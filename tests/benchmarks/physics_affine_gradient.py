"""Paired public solves for exact affine gradient preparation.

Reuse the Hessian preparation harness: imports warmed, objective construction
excluded, Python numerical/derivative caches cleared for each first call, then
seven warm solves. All solves include full KKT and curvature checks. Additional
600-variable and general dense 200-variable cases cover the vector-program limit.
"""
from pathlib import Path
import argparse,hashlib,json,platform
import numpy as np
import scipy
import wolfsymb as w
import physics_hessian_preparation as previous

base_cases=previous.cases

def cases():
    yield from base_cases()
    for kind,n in [('dense',600),('fullDense',200)]:
        vs=tuple(w.symbols(' '.join('affineLarge'+str(i) for i in range(n))))
        if kind=='dense':f=sum((i+1)*(v-1)**2 for i,v in enumerate(vs))+sum(v-1 for v in vs)**2
        else:
            A=np.array([[1+((min(i,j)+2)*(max(i,j)+7)+i*j)%11 for j in range(n)] for i in range(n)],dtype=int)
            np.fill_diagonal(A,0)
            for i in range(n):A[i,i]=1+sum(abs(A[i,j]) for j in range(n))
            f=sum(int(A[i,j])*(vs[i]-1)*(vs[j]-1) for i in range(n) for j in range(i,n))
        yield kind+str(n),n,15,lambda f=f,vs=vs:w.find_minimum(f,vs,[0]*len(vs)),[1]*n

if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('--output',type=Path,required=True);a=p.parse_args()
    previous.cases=cases
    result=dict(baseline_commit='7f8c8d0',python=platform.python_version(),numpy=np.__version__,scipy=scipy.__version__,platform=platform.platform(),native_sha256=hashlib.sha256(Path(w._core.__file__).read_bytes()).hexdigest(),methodology=__doc__,rows=previous.run())
    a.output.write_text(json.dumps(result,indent=2)+'\n')
