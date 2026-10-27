"""Recompute numerical decision summaries; no new timing in this report."""
from pathlib import Path
import json
import re
import statistics
import hashlib
import mpmath
HERE=Path(__file__).resolve().parent
c=mpmath.mp.clone();c.dps=100

def wl_number(x):
    return c.mpf(re.sub(r'`[0-9.]+','',x).replace('*^','e'))


def report():
    rounds=[json.loads((HERE/f'physics_r3b_round{i}.json').read_text()) for i in [1,2]]
    scale=json.loads((HERE/'physics_r3b_scale.json').read_text())
    reference=json.loads((HERE/'physics_r3b_rg_mathematica.json').read_text())['rows']
    exact=[wl_number(x) for x in reference[1]['values'][0]]
    rg=[]
    for row in rounds[0]['rows']+rounds[1]['rows']:
        if row['fixture']=='rg' and row['status']=='completed':
            vals=[c.mpf(v) for v in row['points'][-1][1:]]
            rg.append(dict(method=row['method'],steps=row['steps'],endpoint_error_against_65digit_mathematica=str(max(abs(x-y) for x,y in zip(vals,exact))),defect=row['original_equation_defect']))
    winners=[]
    for f in ['slow','gamma','transient','coupled']:
        for k in [100,100000]:
            candidates=[r for d in rounds for r in d['rows'] if r['fixture']==f and r['stiffness']==k and r.get('meets_target')]
            if candidates:
                r=min(candidates,key=lambda x:x['step_seconds']+x['dense_sample_seconds']+x['prepare_seconds'])
                winners.append({key:r[key] for key in ['fixture','stiffness','method','steps','endpoint_scaled_error','offmesh_scaled_error','step_seconds','dense_sample_seconds','prepare_seconds','original_equation_defect']})
    data=dict(smoke_winners=winners,rg=rg,rg_reference_refinement=str(max(abs(wl_number(x)-y) for x,y in zip(reference[0]['values'][0],exact))),
              scale_cases=len(scale['rows']),scale_completed=sum(r['status']=='completed' for r in scale['rows']),scale_target_met=sum(r.get('meets_target',False) for r in scale['rows']),
              peak_rss_bytes=max(r.get('peak_rss_bytes',0) for d in rounds+[scale] for r in d['rows']),
              round_cases=[len(d['rows']) for d in rounds],source_sha256={p.name:hashlib.sha256(p.read_bytes()).hexdigest() for p in sorted(HERE.glob('physics_r3b_*.py'))})
    for name in ['mathematica','mathematica_stiff']:
        p=HERE/f'physics_r3b_{name}.json'
        if not p.exists():continue
        rows=json.loads(p.read_text())['rows'];out=[]
        for fixture,k in dict.fromkeys((r['fixture'],r['stiffness']) for r in rows):
            group=[r for r in rows if r['fixture']==fixture and r['stiffness']==k]
            done=[r for r in group if r['status']=='completed']
            out.append(dict(fixture=fixture,stiffness=k,completed=len(done),repeats=len(group),median_seconds=statistics.median(r['secondsIncludingValidation'] for r in done) if done else None,
                            max_sample_error=str(max(wl_number(r['scaledSampleError']) for r in done)) if done else None))
        data[name]=out
    (HERE/'physics_r3b_summary.json').write_text(json.dumps(data,indent=2)+'\n')
    print(json.dumps(data,indent=2))


if __name__=='__main__':report()
