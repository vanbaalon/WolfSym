"""D2 original-equation defects and independent RG dense-value comparisons.

Run after physics_d2_rg_validation.wl through Wolfbook. No downloaded code runs.
The parent physics_d2.child watchdog bounds each Python solve separately.
"""
from fractions import Fraction as F
from pathlib import Path
import json,re,time,resource,sys
from physics_d2 import build,ROOT,HERE
from wolfsymb.numerics.values import context,scalar
import wolfsymb as w


def wl_number(text,c):
    return c.mpf(re.sub(r'`[^* ]*','',text).replace('*^','e'))


def validate(n):
    system,interval,initial,_=build(dict(fixture='rg2' if n==2 else 'rg20',n=n,digits=30,stiffness=0))
    s=w.solve_ivp(system,interval,initial,digits=30,method='Radau',radau_stages=9 if n==2 else 7,rtol=F(1,10**22),atol=F(1,10**22),max_steps=1000,max_evaluations=100000)
    if not s.complete:return dict(n=n,complete=False,reason=s.reason)
    c=context(100);xs=[F(-1,30),F(-1,15),F(-1,10)]
    vals=[[v.to_mpmath(c) for v in s(x).values] for x in xs]
    refs=json.loads((HERE/'physics_d2_rg_validation_mathematica.json').read_text())['rows']
    refs={r['wp']:r for r in refs if r['n']==n and r['status']=='completed'}
    assert set(refs)=={55,75},'Incomplete independent reference'
    rv={p:[[wl_number(v,c) for v in row] for row in r['values']] for p,r in refs.items()}
    discrepancy=max(abs(x-y)/(1+abs(y)) for a,b in zip(vals,rv[75]) for x,y in zip(a,b))
    refinement=max(abs(x-y)/(1+abs(y)) for a,b in zip(rv[55],rv[75]) for x,y in zip(a,b))
    defect=c.zero
    for left,right,dense in s.segments:
        x=left+(right-left)*s._c.mpf(2)/7;z=dense(x);dz=dense(x,1);rhs=system.values(x,z,s._c,30)
        defect=max(defect,max(abs(a-b) for a,b in zip(dz,rhs))/(1+max(abs(v) for v in dz)))
    return dict(n=n,complete=True,steps=s.steps,scaled_dense_difference=str(discrepancy),reference_refinement=str(refinement),scaled_defect=str(defect),meets_target=bool(discrepancy<c.mpf('1e-20')),peak_rss_bytes=resource.getrusage(resource.RUSAGE_SELF).ru_maxrss)


if __name__=='__main__':
    if sys.argv[1]=='--all':
        from physics_d2 import child
        rows=[child(dict(fixture='rg_validation',n=n,seconds=60)) for n in [2,20]]
        (HERE/'physics_d2_rg_validation_python.json').write_text(json.dumps(dict(rows=rows),indent=2)+'\n')
        print(json.dumps(rows,indent=2))
    else:print(json.dumps(validate(int(sys.argv[1]))))
