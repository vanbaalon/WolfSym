"""Resumable checked tables on development category/size cells; no model runs."""
import argparse
from dataclasses import asdict
import gzip
import hashlib
import json
from pathlib import Path
import statistics
import time

from wolfsymb_neural import Budget, Goal, kernel, simplify
from wolfsymb_neural.check import replay
from wolfsymb_neural.data.benchmark_corpus_v2 import verify_frozen
from wolfsymb_neural.search import native

ROOT=Path(__file__).resolve().parents[1]


def main():
    parser=argparse.ArgumentParser()
    parser.add_argument('--directory',type=Path,default=ROOT/'local/benchmark-coverage-v2-r2')
    parser.add_argument('--seconds',type=float,default=.1)
    parser.add_argument('--job-seconds',type=float,default=300)
    parser.add_argument('--run-directory',type=Path,default=ROOT/'local/coverage-baselines-v2')
    parser.add_argument('--report',type=Path,default=ROOT/'reports/coverage_baselines.json')
    args=parser.parse_args()
    if not 0<args.job_seconds<=3600: raise ValueError('job must last at most one hour')
    integrity=verify_frozen(args.directory)
    manifest=json.loads((args.directory/'manifest.json').read_text())
    selected={}
    for split in ('train','validation'):
        with gzip.open(args.directory/manifest['shards'][split]['path'],'rt') as stream:
            for line in stream:
                row=json.loads(line)
                category=manifest['identity']['registry']['templates']
                category=next(t['category'] for t in category if t['id']==row['template'])
                key=(split,category,row['size']['stratum'])
                if key not in selected or row['id']<selected[key]['id']: selected[key]=row
    if len(selected)!=24: raise ValueError('missing development split/category/size cell')
    budget=Budget(seconds=args.seconds,max_actions=100000,max_states=10000,catalogue='v2')
    identity={'corpus_id':integrity['corpus_id'],'budget':asdict(budget),'kernel':kernel.provenance(),
              'source_sha256':{str(p.relative_to(ROOT)):hashlib.sha256(p.read_bytes()).hexdigest()
                               for p in (Path(__file__),Path(native.__file__))}}
    local=args.run_directory; local.mkdir(parents=True,exist_ok=True)
    header=local/'identity.json'
    if header.exists() and json.loads(header.read_text())!=identity:
        raise ValueError('baseline source/kernel/config changed; choose a new run directory')
    header.write_text(json.dumps(identity,indent=2)+'\n')
    started=time.monotonic(); rows=[]; stopped=False
    for key,task in sorted(selected.items()):
        for form in (None,'common_denominator_factored'):
            for strategy in ('b0','b1','b2','b3','b4'):
                if time.monotonic()-started>=args.job_seconds:
                    stopped=True; break
                path=local/f"{task['id']}-{form or 'leaf_count'}-{strategy}.json"
                if path.exists():
                    saved=json.loads(path.read_text())
                    assert saved['result']['source_digest']==task['digest']
                    assert kernel.digest(replay(saved['result']))==saved['row']['result_digest']
                    rows.append(saved['row']); continue
                expr=kernel.decode(task['expression_cbor'])
                begin=time.monotonic()
                result=simplify(expr,budget=budget,goal=Goal(required_form=form),strategy=strategy,backend='native')
                wall=time.monotonic()-begin
                document=result.to_dict()
                assert replay(document)==result.value
                row={'task_id':task['id'],'split':key[0],'category':key[1],'stratum':key[2],
                     'template':task['template'],'strategy':strategy,'required_form':form,
                     'before':result.complexity_before,'after':result.complexity_after,'goal_satisfied':result.goal_satisfied,
                     'wall_seconds':wall,'within_wall_budget':wall<=budget.seconds,'stats':asdict(result.stats),
                     'result_digest':kernel.digest(result.value),'checked':result.check.accepted,'replayed':True}
                temporary=path.with_suffix('.tmp')
                temporary.write_text(json.dumps({'row':row,'result':document},separators=(',',':'))+'\n')
                temporary.replace(path); rows.append(row)
            if stopped: break
        if stopped: break
        print(json.dumps({'split':key[0],'category':key[1],'stratum':key[2],'observations':len(rows)}),flush=True)
    tables=[]
    for s in range(3):
        for form in (None,'common_denominator_factored'):
            for strategy in ('b0','b1','b2','b3','b4'):
                cell=[r for r in rows if (r['stratum'],r['required_form'],r['strategy'])==(s,form,strategy)]
                if not cell: continue
                tables.append({'stratum':s,'required_form':form,'strategy':strategy,'tasks':len(cell),
                               'median_cost_ratio':statistics.median(r['after']/r['before'] for r in cell),
                               'median_wall_seconds':statistics.median(r['wall_seconds'] for r in cell),
                               'within_wall_budget':sum(r['within_wall_budget'] for r in cell),
                               'goal_satisfied':sum(r['goal_satisfied'] for r in cell)})
    report={'schema':'coverage-baselines/2','identity':identity,'observations':len(rows),'complete':len(rows)==240,
            'scope':'one minimum-SHA input per train/validation category/stratum; test checked for integrity only, never passed to a solver',
            'cache_scope':'fresh native session per problem, reused kernel, uncontrolled OS caches; original timings retained on resume',
            'wall_scope':'full simplify call; input decode and post-run replay excluded; late results are diagnostic only',
            'within_wall_budget':sum(r['within_wall_budget'] for r in rows),'tables':tables,'rows':rows,
            'cold_process_timing':False,'performance_claim':False,'neural_benefit_claimed':False}
    args.report.write_text(json.dumps(report,indent=2)+'\n')
    print(json.dumps({k:report[k] for k in ('observations','complete','within_wall_budget')}))


if __name__=='__main__': main()
