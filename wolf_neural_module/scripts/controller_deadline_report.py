"""Cold/resident isolated wall-time diagnostics on held source components."""
import argparse
import base64
from dataclasses import asdict
import json
from pathlib import Path
import time
import numpy as np
from wolfsymb_neural import kernel,Budget
from wolfsymb_neural.check import replay
from wolfsymb_neural.garden.store import GardenStore
from wolfsymb_neural.learning import controller_data as D,controller as M
from wolfsymb_neural.learning.deadline import DeadlineSolver
from wolfsymb_neural.learning.checkpoint import atomic,sha


def main():
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('dataset',type=Path);p.add_argument('checkpoint',type=Path);p.add_argument('output',type=Path)
    args=p.parse_args();_,manifest=D.load(args.dataset);groups={}
    for row in manifest['cases']:
        if row['split']=='validation' and 'tensors' in row:groups.setdefault(row['component'],row)
    observations=[]
    with GardenStore(manifest.get('garden_directory',args.dataset/'garden')) as store:
        for index,(component,row) in enumerate(sorted(groups.items())):
            blob=store.db.execute('SELECT blob FROM nodes WHERE id=?',(row['root'],)).fetchone()[0]
            expr=kernel.decode(base64.b64encode(store.read_blob(blob)).decode())
            for method,checkpoint in [('b2',None),('neural',args.checkpoint)][::1 if index%2==0 else -1]:
                with DeadlineSolver(checkpoint) as solver:
                    tick=time.monotonic();solver.warm();startup=time.monotonic()-tick
                    for seconds in (.1,1.,10.):
                        budget=Budget(seconds=seconds,catalogue='v2',max_actions=512,max_states=64,max_depth=8,max_candidates=4,max_subsets=4,max_terms=20000)
                        out=solver.solve(expr,budget=budget)
                        if replay(out['result'])!=kernel.decode(out['result']['output_cbor']):raise ValueError('isolated replay failed')
                        observations.append({'component':component,'case':row['id'],'method':method,'seconds':seconds,
                            'regime':'resident','startup_separately_seconds':startup,'before':out['result']['complexity_before'],
                            'after':out['result']['complexity_after'],'wall_seconds':out['wall_seconds'],'overrun_seconds':out['overrun_seconds'],
                            'snapshots':out['snapshots_admitted'],'worker_completed':out['worker_completed'],'worker_replacements':out['worker_replacements']})
                # Constructor is cheap; spawn/import/checkpoint cost belongs inside solve.
                with DeadlineSolver(checkpoint) as cold:
                    out=cold.solve(expr,budget=Budget(seconds=.1,catalogue='v2',max_actions=512,max_depth=8,max_candidates=4,max_subsets=4))
                    replay(out['result'])
                    observations.append({'component':component,'case':row['id'],'method':method,'seconds':.1,'regime':'cold',
                        'before':out['result']['complexity_before'],'after':out['result']['complexity_after'],'wall_seconds':out['wall_seconds'],
                        'overrun_seconds':out['overrun_seconds'],'snapshots':out['snapshots_admitted'],'worker_completed':out['worker_completed'],
                        'worker_replacements':out['worker_replacements'],'startup_inside_seconds':out['startup_seconds']})
    resident=[r for r in observations if r['regime']=='resident'];pairs=[]
    for row in resident:
        if row['method']!='neural':continue
        base=next(r for r in resident if r['case']==row['case'] and r['seconds']==row['seconds'] and r['method']=='b2')
        pairs.append(base['after']-row['after'])
    _,checkpoint=M.load(args.checkpoint)
    report={'schema':'isolated-controller-diagnostics/1','dataset_id':manifest['id'],'checkpoint_id':checkpoint['id'],
            'kernel':kernel.provenance(),'budget':{'actions':512,'states':64,'depth':8,'catalogue':'v2'},'observations':observations,
            'p99_overrun_seconds':float(np.quantile([r['overrun_seconds'] for r in observations],.99)),
            'wins':sum(d>0 for d in pairs),'ties':sum(d==0 for d in pairs),'losses':sum(d<0 for d in pairs),
            'replays_passed':len(observations),'script_sha256':sha(Path(__file__)),'production_promoted':False,
            'strict_real_time_guarantee':False,'frozen_test_opened':False,
            'limitations':['one seed and three held components; descriptive diagnostics only','IPC, Python scheduling and OS pauses can still overrun','model-free and learned workers use the same snapshot protocol']}
    atomic(args.output,(json.dumps(report,indent=2)+'\n').encode());print(json.dumps({k:report[k] for k in ('wins','ties','losses','p99_overrun_seconds')}))


if __name__=='__main__':main()
