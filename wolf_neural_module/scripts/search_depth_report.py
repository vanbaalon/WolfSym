"""Serial native depth diagnostic; same parent snapshot for before and after."""
from dataclasses import asdict
import argparse
import json
from pathlib import Path
import time
from wolfsymb_neural import Budget,kernel,simplify
from wolfsymb_neural.check import replay
from wolfsymb_neural.data.benchmark_v2 import sized_construction


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('output',type=Path)
    parser.add_argument('--limits',type=float,nargs='+',default=[.1,1,10])
    args=parser.parse_args();kernel.ws.set_threads(1)
    rows=[]
    for template,seed,stratum in [('shared_mass',71823,0),('shared_mass',72824,1),
                                 ('shared_mass',73825,2),('disguised_zero',74826,1)]:
        expr,size=sized_construction(template,seed,stratum)
        for seconds in args.limits:
            budget=Budget(seconds=seconds,catalogue='v2',max_states=256,max_actions=16384,
                          max_depth=12,max_candidates=16,max_subsets=64)
            started=time.monotonic();result=simplify(expr,budget=budget,backend='native')
            wall=time.monotonic()-started
            assert result.check.accepted and replay(result.to_dict())==result.value
            stats=asdict(result.stats)
            if kernel.ws._core.neural.version()<'0.1.5':
                stats['max_depth_expanded']=stats['max_depth_reached']=None
            row={'template':template,'seed':seed,'stratum':stratum,'source_digest':kernel.digest(expr),
                 'leaves':size['leaf_count'],'seconds':seconds,'budget':asdict(budget),
                 'before':result.complexity_before,'after':result.complexity_after,
                 'trace_depth':len(result.trace),'wall_seconds':wall,'stats':stats,
                 'stop_reason':result.stop_reason,'path_replay':'passed',
                 'performance_protocol':'serial fresh solver sessions; kernel/OS caches shared; diagnostic, not cold-cache'}
            rows.append(row);print(json.dumps({k:row[k] for k in ('template','stratum','seconds','after','trace_depth')}),flush=True)
    report={'schema':'search-depth-diagnostic/1','runtime':kernel.ws._core.neural.version(),
            'kernel':kernel.provenance(),'parent_snapshot':'e56131e',
            'observations':rows,'neural_benefit_claimed':False}
    args.output.write_text(json.dumps(report,indent=2)+'\n')


if __name__=='__main__':main()
