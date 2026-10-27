"""First/warm public solves after dense-layout and shared-traversal preparation fixes.

Same cases, cache clearing, seven warm samples and correctness checks as the
preceding affine-gradient benchmark, plus a genuinely nonlinear quartic control.
Construction and imports are outside timing. Full curvature remains inside each
WolfSymb solve. Parent/implementation use the same native binary.
"""
from pathlib import Path
import argparse,hashlib,json,platform
import numpy as np
import scipy
import wolfsymb as w
import physics_hessian_preparation as harness
from physics_affine_gradient import cases as affine_cases

def cases():
    yield from affine_cases()
    n=40;vs=tuple(w.symbols(' '.join('traversalQuartic'+str(i) for i in range(n))))
    f=sum((i+1)*(v-1)**2 for i,v in enumerate(vs))+(sum(v-1 for v in vs)/n)**4
    yield 'quartic40',n,15,lambda:w.find_minimum(f,vs,[0]*n),[1]*n

if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('--output',type=Path,required=True);a=p.parse_args()
    harness.cases=cases
    result=dict(baseline_commit='98b1e40',python=platform.python_version(),numpy=np.__version__,scipy=scipy.__version__,platform=platform.platform(),native_sha256=hashlib.sha256(Path(w._core.__file__).read_bytes()).hexdigest(),methodology=__doc__,rows=harness.run())
    a.output.write_text(json.dumps(result,indent=2)+'\n')
