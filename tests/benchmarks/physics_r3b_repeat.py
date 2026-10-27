"""Short in-process repetitions; coefficient preparation remains in each solve."""
from pathlib import Path
import hashlib
import json
import platform
from physics_r3b_study import run_case, HERE


def run():
    rows=[]
    for fixture,steps in [('slow',32),('transient',128)]:
        for repetition in range(4):
            row=run_case(dict(fixture=fixture,n=2,digits=30,stiffness=100,method='radau9',steps=steps,seconds=60))
            row['repetition']=repetition
            row['process_phase']='first fixture call' if repetition==0 else 'warm process; new context and tableau'
            rows.append(row)
    data=dict(date='2026-10-27',python=platform.python_version(),timing_contract='Imports already loaded; first fixture call plus three warm-process repetitions, rebuilding context and coefficients each time. Compare with cold subprocess costs in the main rounds. Shared host; no matched-output Mathematica speed claim.',
              source_sha256={p.name:hashlib.sha256(p.read_bytes()).hexdigest() for p in [Path(__file__),HERE/'physics_r3b_methods.py',HERE/'physics_r3b_study.py']},rows=rows)
    (HERE/'physics_r3b_repeats.json').write_text(json.dumps(data,indent=2)+'\n')
    assert all(r['status']=='completed' and r['meets_target'] for r in rows)
    print('8 first/warm process checks completed and meet target')


if __name__=='__main__':run()
