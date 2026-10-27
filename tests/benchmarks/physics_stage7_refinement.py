from pathlib import Path
import sys,json
HERE=Path(__file__).resolve().parent
sys.path.insert(0,str(HERE))
from physics_stage7_rg import uv_problem,problem,original_initial,gauge
import wolfsymb as w
from wolfsymb.numerics.values import context,scalar
from fractions import Fraction as F
c=context(90);system=uv_problem();rows=[];values=[]
for d in (30,50,80):
 s=w.solve_ivp(system,(0,-F(1,10)),[1]*20,digits=d,rtol=F(1,10**(d-10)),atol=F(1,10**(d-10)))
 assert s.complete
 values.append([v.to_mpmath(c) for v in s(-F(1,10)).values]);rows.append(dict(digits=d,steps=s.steps,backend=s.backend))
for row,val in zip(rows,values):row['difference_from_80']=str(max(abs(a-b) for a,b in zip(val,values[-1])))
assert max(abs(a-b) for a,b in zip(values[1],values[-1]))<c.mpf('1e-48')
full=w.solve_ivp(problem(50),(60000,60000-F(1,10)),[1]*20,digits=50,rtol=F(1,10**40),atol=F(1,10**40))
assert full.complete
err=max(abs(v.to_mpmath(c)-a) for v,a in zip(full(60000-F(1,10)).values,values[-1]));assert err<c.mpf('1e-45')
y=[scalar(x,c) for x in original_initial()];stop=abs(y[4])>y[4] or abs(y[5])>y[4]
assert stop
record=dict(precision_refinement=rows,full_gauge_short_window_difference=str(err),full_gauge_window=['60000','59999.9'],original_stop_initially_true=bool(stop),initial_yt=str(y[4]),initial_yb=str(y[5]),gauge_squares_at_60000=[str(x*x) for x in gauge(c.mpf(60000),c)],scope='Original stop predicate audited, not silently repaired. Short-window full gauge and labelled UV reduction only; no full original trajectory claimed.')
(HERE/'physics_stage7_refinement.json').write_text(json.dumps(record,indent=2)+'\n');print(json.dumps(record,indent=2))
