"""Matched f0-parent old/new runtime diagnostic on one development input."""
import argparse
from dataclasses import asdict
import gzip
import hashlib
import json
import os
from pathlib import Path
import subprocess
import sys
import time

ROOT=Path(__file__).resolve().parents[2]
MODULE=ROOT/'wolf_neural_module'


def worker():
    from wolfsymb_neural import Budget,Goal,kernel,simplify
    from wolfsymb_neural.check import replay
    task=json.load(sys.stdin)
    expression=kernel.decode(task['expression_cbor'])
    rows=[]
    for strategy in ('b0','b1','b2','b3','b4'):
        start=time.monotonic()
        result=simplify(expression,budget=Budget(seconds=.1,catalogue='v2',max_actions=100000,max_states=10000),
                        goal=Goal(required_form='common_denominator_factored'),strategy=strategy,backend='native')
        wall=time.monotonic()-start
        assert result.check.accepted and replay(result.to_dict())==result.value
        rows.append({'strategy':strategy,'wall_seconds':wall,'stats':asdict(result.stats),
                     'goal_satisfied':result.goal_satisfied,'checked':True,'replayed':True,
                     'result_digest':kernel.digest(result.value)})
    print(json.dumps({'runtime':kernel.ws._core.neural.version(),'kernel':kernel.provenance(),'rows':rows}))


def main():
    parser=argparse.ArgumentParser(); parser.add_argument('--worker',action='store_true')
    if parser.parse_args().worker: return worker()
    from wolfsymb_neural.data.benchmark_corpus_v2 import verify_frozen
    corpus=MODULE/'local/benchmark-coverage-v2-r2'
    integrity=verify_frozen(corpus)
    manifest=json.loads((corpus/'manifest.json').read_text())
    with gzip.open(corpus/manifest['shards']['validation']['path'],'rt') as stream:
        tasks=[r for line in stream if (r:=json.loads(line))['template']=='quadratic_spectral_sum' and r['size']['stratum']==2]
    task=min(tasks,key=lambda r:r['id'])
    results={}
    for key,tag in [('before','f0-on'),('after','goal14-on')]:
        env={**os.environ,'PYTHONPATH':str(ROOT/'build-neural-wheel-inspect'/tag)+os.pathsep+str(MODULE/'src')}
        run=subprocess.run([sys.executable,str(Path(__file__).resolve()),'--worker'],input=json.dumps(task),
                           capture_output=True,text=True,env=env,timeout=90,check=True)
        results[key]=json.loads(run.stdout)
    report={'schema':'goal-boundary-diagnostic/1','parent_commit':'f0c4765caa34a4770f3d6ae56cfae68e7949417b',
            'corpus_id':integrity['corpus_id'],'task_id':task['id'],'results':results,
            'source_sha256':{str(p.relative_to(MODULE)):hashlib.sha256(p.read_bytes()).hexdigest()
                             for p in (Path(__file__),MODULE/'src/wolfsymb_neural/search/native.py')},
            'scope':'one validation input, identical parent and Python client, fresh subprocess per runtime; no test expression solved',
            'cold_cache_claim':False,'performance_claim':False,'neural_benefit_claimed':False}
    (MODULE/'reports/goal_boundary.json').write_text(json.dumps(report,indent=2)+'\n')
    print(json.dumps({key:{'runtime':value['runtime'],'wall_seconds':[round(r['wall_seconds'],6) for r in value['rows']]}
                      for key,value in results.items()}))


if __name__=='__main__': main()
