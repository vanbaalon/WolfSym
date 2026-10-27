"""Authored R1 fixtures; equations trace to Solutions.nb cell 3, not its program.

The cosmology fixture uses the published parameters but a short [-1/4,1/4]
interval. It does not reproduce the full notebook trajectory, fits or plots.
"""
from fractions import Fraction as F
import argparse
import hashlib
import json
from pathlib import Path
import platform
import statistics
import time
import wolfsymb as w


def cosmology():
    t=w.symbol('efolds');h=w.function('hubble',1);phi=w.function('field',1)
    H=h(t);P=phi(t);dH=w.diff(H,t);dP=w.diff(P,t)
    radiation=w.rational(1,10000);matter=w.rational(3149,10000);dark=w.rational(6850,10000)
    eos=-w.rational(76365999931,100000000000);slope=w.sqrt(2);coupling=w.rational(1,8);alpha=w.sqrt(w.rational(2,3))
    potential=3*dark*(1-eos)/2
    force_h=4*radiation*w.exp(-4*t)+3*matter*w.exp(-3*t)*(1+coupling*(1-w.exp(-alpha*P)))+H**2*dP**2
    force_phi=3*H**2*dP-slope*potential*w.exp(-slope*P)+3*matter*w.exp(-3*t)*coupling*alpha*w.exp(-alpha*P)
    forms=[H**2*w.diff(P,t,2)+H*dH*dP+force_phi,2*H*dH+force_h]
    equations=[*[(e,0) for e in forms],(h(0),1),(phi(0),0),(w.substitute(dP,{t:0}),w.sqrt(3*dark*(1+eos)))]
    return equations,[H,P,dP],(t,F(-1,4),F(1,4)),forms


def oscillator():
    t=w.symbol('time');y=w.function('oscillator',1);dy=w.diff(y(t),t)
    return [(w.diff(y(t),t,2),-y(t)),(y(0),1),(w.substitute(dy,{t:0}),0)],[y(t),dy],(t,-1,1),[]


def run(repeats=5,*,recompute_prefix=False):
    if recompute_prefix:
        from wolfsymb.numerics.ode_taylor import TaylorProgram
        extend=TaylorProgram.coefficient_orders
        def recompute(self,t,y,degrees):
            for degree in degrees:yield next(extend(self,t,y,[degree]))
        TaylorProgram.coefficient_orders=recompute
    rows=[]
    for name,factory in [('oscillator',oscillator),('cosmology_short',cosmology)]:
        eq,outputs,interval,_=factory()
        for digits in [15,30,50]:
            times=[];solution=None
            for _ in range(repeats):
                start=time.perf_counter();solution=w.ndsolve(eq,outputs,interval,digits=digits)
                # End-to-end includes requested output evaluations at 3 points.
                values=[[v(x) for v in solution.outputs] for x in [interval[1],0,interval[2]]]
                times.append(time.perf_counter()-start)
                samples=[[str(v) for v in row] for row in values]
            rows.append(dict(case=name,digits=digits,seconds=times,median_seconds=statistics.median(times),complete=solution.complete,
                backend=solution.backend,steps=solution.steps,evaluations=solution.evaluations,samples=samples))
    root=Path(__file__).resolve().parents[2]
    files=['python/wolfsymb/numerics/ode.py','python/wolfsymb/numerics/ode_equations.py','python/wolfsymb/numerics/ode_script.py','python/wolfsymb/numerics/ode_taylor.py','tests/benchmarks/physics_round2_r1.py',str(Path(w._core.__file__).resolve())]
    import scipy,mpmath
    return dict(prefix_reuse=not recompute_prefix,scipy=scipy.__version__,mpmath=mpmath.__version__,platform=platform.platform(),python=platform.python_version(),source_sha256={p:hashlib.sha256((root/p).read_bytes()).hexdigest() for p in files},rows=rows)

if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('--output',required=True);p.add_argument('--repeats',type=int,default=5);p.add_argument('--recompute-prefix',action='store_true');a=p.parse_args()
    Path(a.output).write_text(json.dumps(run(a.repeats,recompute_prefix=a.recompute_prefix),indent=2)+'\n')
