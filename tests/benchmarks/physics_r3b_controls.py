"""Gated dimension/precision sweep and existing-backend controls for D1."""
from pathlib import Path
import argparse
import hashlib
import json
import os
import platform
import resource
import subprocess
import sys
import time
from fractions import Fraction as Q
from physics_r3b_study import child, ROOT, HERE
from physics_r3b_methods import context, analytic_fixture


def native(case):
    import wolfsymb as w
    t,u,v=w.symbols('studyTime studyU studyV');phi=1/(1+t)
    system=w.ODESystem([-phi**2-k*(y-phi)-(y-phi)**2 for k,y in zip([1,case['stiffness']],[u,v])],[u,v],t)
    end=Q(10,case['stiffness']) if case['fixture']=='transient' else 1
    initial=[2,2] if case['fixture']=='transient' else [1,1]
    c=context(case['digits']);_,_,exact,_,right,_=analytic_fixture(c,case['fixture'],2,case['stiffness'])
    begin=time.perf_counter()
    sol=w.solve_ivp(system,(0,end),initial,digits=case['digits'],method=case['method'],rtol='1e-22' if case['digits']==30 else '1e-12',atol='1e-24' if case['digits']==30 else '1e-14')
    seconds=time.perf_counter()-begin
    # Same fixed external query grid as the independent Mathematica control.
    samples=[Q(k,64) for k in range(1,65)]+[Q(3*k+j,192) for k in range(64) for j in [1,2]]
    error=c.zero
    if sol.complete:
        for q in samples:
            x=q*end;truth=exact(c.mpf(x.numerator)/x.denominator if isinstance(x,Q) else x)
            vals=c.matrix([z.to_mpmath(c) for z in sol(x).values])
            error=max(error,c.norm(vals-truth,'inf')/(1+c.norm(truth,'inf')))
    return dict(**case,status='completed' if sol.complete else 'incomplete',seconds=seconds,scaled_sample_error=str(error) if sol.complete else None,steps=sol.steps,rhs=sol.evaluations,actual_method=sol.backend,reason=sol.reason,
                native_sha256=hashlib.sha256(Path(w._core.__file__).read_bytes()).hexdigest())


def controls(output):
    rows=[]
    for fixture in ['slow','transient']:
        for k in [100,100000]:
            for method,digits in [('Radau',15),('BDF',15),('Taylor',30)]:
                case=dict(fixture=fixture,stiffness=k,method=method,digits=digits)
                try:
                    p=subprocess.run([sys.executable,__file__,'--native-case',json.dumps(case)],text=True,capture_output=True,timeout=60)
                    row=json.loads(p.stdout) if p.returncode==0 else dict(**case,status='failed',failure=p.stderr[-1500:])
                except subprocess.TimeoutExpired:
                    row=dict(**case,status='timeout',seconds_limit=60)
                rows.append(row);print(case,row['status'],row.get('seconds'),flush=True)
                Path(output).write_text(json.dumps(dict(date='2026-10-27',rows=rows),indent=2)+'\n')


def scale(gate,output):
    proof=json.loads(Path(gate).read_text())
    passed=set((r['fixture'],r['stiffness']) for r in proof['rows'] if r.get('meets_target') and r['fixture'] in ['slow','gamma','transient','coupled'])
    required=set((f,k) for f in ['slow','gamma','transient','coupled'] for k in [100,100000])
    if not required.issubset(passed):
        raise RuntimeError('2-state smoke accuracy gate not satisfied')
    data=dict(date='2026-10-27',schema='wolfsymb-r3b-scale/1',gate_sha256=hashlib.sha256(Path(gate).read_bytes()).hexdigest(),
              source_sha256={str(p.relative_to(ROOT)):hashlib.sha256(p.read_bytes()).hexdigest() for p in [Path(__file__).resolve(),HERE/'physics_r3b_study.py',HERE/'physics_r3b_methods.py']},
              platform=platform.platform(),hardware=subprocess.check_output(['sysctl','-n','machdep.cpu.brand_string','hw.memsize'],text=True).strip() if sys.platform=='darwin' else platform.processor(),fixture='diagonal slow manifold, fixed 32-step work sweep; higher-precision error-target misses must be reported',rows=[])
    for n in [2,20,100]:
        for digits in [30,50,80]:
            for k in [100,100000,100000000]:
                row=child(dict(fixture='slow',n=n,digits=digits,stiffness=k,method='radau9',steps=32,seconds=60))
                data['rows'].append(row);Path(output).write_text(json.dumps(data,indent=2)+'\n')
                print(n,digits,k,row['status'],row.get('offmesh_scaled_error'),round(row['cold_process_seconds'],3),flush=True)


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('--native-case');p.add_argument('--gate');p.add_argument('--output');a=p.parse_args()
    if a.native_case:
        print(json.dumps(native(json.loads(a.native_case))))
    elif a.gate:scale(a.gate,a.output)
    elif a.output:controls(a.output)
    else:p.error('--output or --native-case required')
