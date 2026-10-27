"""Native scalar arithmetic vs parent Python evaluator, on the same rebuilt binary.

Reuse eleven authored preparation/solve cases. Objective construction and imports
are excluded. First calls clear Python caches; seven warm solves follow. All
WolfSymb solves include full curvature checks; this is not an answer-cache test.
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
    result=dict(baseline_commit='8706761',python=platform.python_version(),numpy=np.__version__,scipy=scipy.__version__,platform=platform.platform(),native_sha256=hashlib.sha256(Path(w._core.__file__).read_bytes()).hexdigest(),native_available=hasattr(w._core,'MachineArithmeticProgram'),dispatch_min_nodes=getattr(nf,'_MACHINE_PROGRAM_MIN_NODES',None),methodology=__doc__,rows=harness.run())
    a.output.write_text(json.dumps(result,indent=2)+'\n')
