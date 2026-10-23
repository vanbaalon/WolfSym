"""Isolated cache ownership/RSS diagnostics; not a cold-cache speed claim."""
import argparse
import gc
import hashlib
import json
from pathlib import Path
import resource
import subprocess
import sys
import time

from wolfsymb_neural import Budget,kernel
from wolfsymb_neural.search.native import native_limits

ROOT=Path(__file__).resolve().parents[1]


def rss_bytes():
    value=resource.getrusage(resource.RUSAGE_SELF).ru_maxrss
    return value if sys.platform=='darwin' else value*1024


def worker(capacity):
    kernel.ws.set_threads(1)
    before=rss_bytes(); session=kernel.ws._core.neural.Session(capacity)
    limits=native_limits(Budget(seconds=2,max_actions=64,catalogue='v2'))
    observations=[]; started=time.monotonic()
    for cycle in range(3):
        for i in range(12):
            expr=kernel.parse(f'((x+{i+1}*y)^3-z^3)/(x+{i+1}*y-z)')
            result=session.search(expr,limits,'leaf_count','b2')
            current=session.cache_info()
            assert current['bytes_estimate']<=capacity
            observations.append(current['bytes_estimate'])
            del result,expr
    retained=session.cache_info(); peak=rss_bytes()
    session.clear(); gc.collect(); cleared=session.cache_info()
    assert cleared['bytes_estimate']==0 and cleared['owned_nodes']==0 and cleared['snapshots']==0
    return {'capacity_bytes':capacity,'observations':len(observations),'cache':retained,'after_clear':cleared,
            'max_observed_estimate':max(observations),'rss_high_water_before_bytes':before,
            'rss_high_water_after_bytes':peak,'rss_high_water_increase_bytes':max(0,peak-before),
            'elapsed_seconds':time.monotonic()-started,'owning_cache_bound_passed':True}


def main():
    parser=argparse.ArgumentParser(); parser.add_argument('--capacity',type=int)
    args=parser.parse_args()
    if args.capacity is not None:
        print(json.dumps(worker(args.capacity)));return
    rows=[]
    for capacity in (64<<10,1<<20,8<<20):
        rows.append(json.loads(subprocess.check_output([sys.executable,__file__,'--capacity',str(capacity)],text=True,timeout=120)))
    report={'schema':'cache-memory-diagnostic/1','kernel':kernel.provenance(),'rows':rows,
            'scope':'fresh subprocess per capacity, same 36 searches and one FLINT thread; no model loaded',
            'rss_scope':'process RSS high-water increase, including transient kernel/search allocations; not live cache allocation accounting',
            'cache_scope':'owning bookkeeping estimates are bounded and clearable; RSS is a separate diagnostic',
            'source_sha256':hashlib.sha256(Path(__file__).read_bytes()).hexdigest(),'performance_claim':False}
    (ROOT/'reports/cache_memory.json').write_text(json.dumps(report,indent=2)+'\n')
    print(json.dumps({'capacities':len(rows),'bounded_and_cleared':all(r['owning_cache_bound_passed'] for r in rows)}))


if __name__=='__main__': main()
