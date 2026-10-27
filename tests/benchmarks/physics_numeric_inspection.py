"""Bounded graph reuse: paired first/warm public solves, including general dense and nonlinear controls.

Uses the preceding preparation-traversal fixtures and validation. Imports and
objective construction are excluded, Python caches cleared before the first call,
then seven warm solves follow. All WolfSymb solves retain full curvature checks.
"""
from pathlib import Path
import argparse,hashlib,json,platform
import numpy as np
import scipy
import wolfsymb as w
from wolfsymb.numerics import functions as nf
import physics_hessian_preparation as harness
from physics_preparation_traversal import cases

if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('--output',type=Path,required=True);a=p.parse_args()
    harness.cases=cases
    result=dict(baseline_commit='c626006',python=platform.python_version(),numpy=np.__version__,scipy=scipy.__version__,platform=platform.platform(),native_sha256=hashlib.sha256(Path(w._core.__file__).read_bytes()).hexdigest(),methodology=__doc__,inspection_policy={k:getattr(nf,k,None) for k in ('_INSPECTION_MIN_NODES','_INSPECTION_MAX_BYTES','_INSPECTION_MAX_EDGES')},rows=harness.run())
    a.output.write_text(json.dumps(result,indent=2)+'\n')
