"""Parent-compatible endpoint controls. Run with a frozen PYTHONPATH/native build."""
from fractions import Fraction as F
import hashlib
import json
from pathlib import Path
import platform
import time
import wolfsymb as w


def run():
    t=w.symbol('t');f=w.function('control',1);df=w.diff(f(t),t)
    rows=[]
    for name,eq in [('oscillator',[(w.diff(f(t),t,2),-f(t)),(f(0),1),(w.substitute(df,{t:0}),0)]),
                    ('nonlinear',[(df,f(t)**2),(f(0),1)])]:
        for digits in [15,50]:
            times=[]
            for _ in range(7):
                start=time.perf_counter();s=w.ndsolve(eq,f(t),(t,0,F(1,4)),digits=digits)
                values=[s(x).values for x in [0,F(1,8),F(1,4)]];times.append(time.perf_counter()-start)
            rows.append(dict(case=name,digits=digits,seconds=times,complete=s.complete,samples=[[str(v) for v in row] for row in values]))
    source=Path(w.__file__).parent
    files=['numerics/ode.py','numerics/ode_equations.py','numerics/ode_taylor.py']
    return dict(python=platform.python_version(),package=str(source),native_sha256=hashlib.sha256(Path(w._core.__file__).read_bytes()).hexdigest(),
                source_sha256={p:hashlib.sha256((source/p).read_bytes()).hexdigest() for p in files},rows=rows)

if __name__=='__main__':print(json.dumps(run()))
