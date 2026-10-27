"""Bounded sequential D1 work/precision experiment, including failed cells.

Each case is a fresh child; --case exposes it for reproduction. Fixed-step curves
are method studies, not tolerance controllers. No downloaded code is executed.
"""
from pathlib import Path
import argparse
from dataclasses import asdict
import hashlib
import json
import os
import platform
import resource
import subprocess
import sys
import time
import mpmath
from physics_r3b_methods import Prototype, context, analytic_fixture, rg_fixture

HERE=Path(__file__).resolve().parent
ROOT=HERE.parents[1]


def run_case(case):
    c=context(case['digits'])
    t0=time.perf_counter()
    fixture=rg_fixture(c) if case['fixture']=='rg' else analytic_fixture(c,case['fixture'],case['n'],case['stiffness'])
    f,j,exact,y,end,diagonal=fixture
    fixture_seconds=time.perf_counter()-t0
    t0=time.perf_counter()
    p=Prototype(c,case['method'],f,j,diagonal=diagonal,seconds=case.get('seconds',60))
    prepare_seconds=time.perf_counter()-t0
    t0=time.perf_counter();endpoint_error=c.zero;dense_error=c.zero;max_defect=c.zero
    points=[];status='completed';failure=None;solve_seconds=0;dense_seconds=0
    h=end/case['steps']
    try:
        for k in range(case['steps']):
            begin=time.perf_counter();y,dense=p.step(k*h,y,h);solve_seconds+=time.perf_counter()-begin
            if exact is not None:
                truth=exact((k+1)*h)
                endpoint_error=max(endpoint_error,c.norm(y-truth,'inf')/(1+c.norm(truth,'inf')))
            for q in [c.mpf(1)/3,c.mpf(2)/3]:
                x=(k+q)*h;begin=time.perf_counter();v=dense(q);dense_seconds+=time.perf_counter()-begin
                if exact is not None:
                    truth=exact(x)
                    dense_error=max(dense_error,c.norm(v-truth,'inf')/(1+c.norm(truth,'inf')))
                # Original-equation defect from differentiating dense polynomial;
                # no RHS call through Prototype, so record these separately.
                deriv=dense.derivative(q)
                defect=c.norm(deriv-c.matrix(f(x,list(v))),'inf')/(1+c.norm(deriv,'inf'))
                max_defect=max(max_defect,defect)
            if k in (0,case['steps']//2,case['steps']-1):
                points.append([str((k+1)*h),*[str(v) for v in y]])
    except Exception as e:
        status='failed';failure=type(e).__name__+': '+str(e)
    total=time.perf_counter()-t0
    target=c.mpf(10)**(-{30:20,50:35,80:60}[case['digits']])
    return dict(**case,status=status,failure=failure,fixture_seconds=fixture_seconds,prepare_seconds=prepare_seconds,solve_and_validation_seconds=total,step_seconds=solve_seconds,dense_sample_seconds=dense_seconds,
                peak_rss_bytes=resource.getrusage(resource.RUSAGE_SELF).ru_maxrss*(1 if sys.platform=='darwin' else 1024),
                diagonal_structure=diagonal,working_digits=c.dps,endpoint_scaled_error=str(endpoint_error) if exact else None,
                offmesh_scaled_error=str(dense_error) if exact else None,original_equation_defect=str(max_defect),
                proposed_target=str(target),meets_target=(status=='completed' and max(endpoint_error,dense_error)<=target) if exact else None,
                validation_rhs=2*p.work.steps,jacobian_internal_rhs=(f.calls-p.work.rhs-2*p.work.steps) if hasattr(f,'calls') else 0,work={k:str(v) if k.startswith('max_') else v for k,v in asdict(p.work).items()},points=points)


def child(case):
    t0=time.perf_counter()
    env=dict(os.environ,OMP_NUM_THREADS='1',OPENBLAS_NUM_THREADS='1',VECLIB_MAXIMUM_THREADS='1')
    cmd=[sys.executable,str(Path(__file__).resolve()),'--case',json.dumps(case)]
    try:
        p=subprocess.run(cmd,env=env,text=True,capture_output=True,timeout=case.get('seconds',60)+5)
        row=json.loads(p.stdout) if p.returncode==0 else dict(**case,status='process_failed',failure=p.stderr[-2000:])
    except subprocess.TimeoutExpired:
        row=dict(**case,status='timeout',failure='hard subprocess wall-time limit')
    row['cold_process_seconds']=time.perf_counter()-t0
    return row


def study(output,round_number):
    # Round 1: practical low/high-order baselines. Round 2: increase collocation
    # order and mesh density. Smoke failures gate the expensive Cartesian sweep.
    methods=['sdirk3','esdirk4','radau5'] if round_number==1 else ['radau9']
    meshes=[8,16,32] if round_number==1 else [32,128,512]
    cases=[dict(fixture=f,n=2,digits=30,stiffness=k,method=m,steps=steps,seconds=60)
           for f in ['slow','gamma','transient','coupled'] for k in [100,100000] for m in methods for steps in meshes]
    cases += [dict(fixture='slow',n=2,digits=30,stiffness=1,method=m,steps=steps,seconds=60) for m in methods for steps in meshes]
    cases += [dict(fixture='rg',n=2,digits=30,stiffness=0,method=m,steps=steps,seconds=60) for m in methods for steps in [4,8]]
    data=dict(schema='wolfsymb-r3b-method-study/1',round=round_number,date='2026-10-27',head=subprocess.check_output(['git','rev-parse','HEAD'],cwd=ROOT,text=True).strip(),python=platform.python_version(),mpmath=mpmath.__version__,platform=platform.platform(),machine=platform.machine(),threads={k:'1' for k in ['OMP_NUM_THREADS','OPENBLAS_NUM_THREADS','VECLIB_MAXIMUM_THREADS']},
              source_sha256={str(p.relative_to(ROOT)):hashlib.sha256(p.read_bytes()).hexdigest() for p in [Path(__file__).resolve(),HERE/'physics_r3b_methods.py',HERE/'physics_stage7_rg.py']},
              memory_contract='Peak RSS measured; no portable enforced RSS cap on macOS. Small smoke cases only; 1 GiB is a reporting gate.',
              timing_contract='Fresh child each case; preparation separate; solve includes all requested dense samples, oracle error and defect checks. These validation-inclusive times are not pure solver speed comparisons.',rows=[])
    for case in cases:
        row=child(case);data['rows'].append(row)
        Path(output).write_text(json.dumps(data,indent=2)+'\n')
        print(case['fixture'],case['stiffness'],case['method'],case['steps'],row['status'],row.get('offmesh_scaled_error'),round(row['cold_process_seconds'],3),flush=True)
    valid=[r for r in data['rows'] if r['fixture'] in ('slow','gamma','transient','coupled') and r.get('meets_target')]
    data['scale_gate']=dict(target='1e-20 offmesh and mesh errors at 30 requested digits',passed_fixture_stiffness=sorted(set((r['fixture'],r['stiffness']) for r in valid)),required=8,
                           full_sweep='deferred until all eight 2-state smoke combinations have a successful target-reaching curve point within budget')
    Path(output).write_text(json.dumps(data,indent=2)+'\n')


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('--case');p.add_argument('--round',type=int,choices=[1,2],default=1);p.add_argument('--output');a=p.parse_args()
    if a.case: print(json.dumps(run_case(json.loads(a.case))))
    elif a.output: study(a.output,a.round)
    else: p.error('--case or --output required')
