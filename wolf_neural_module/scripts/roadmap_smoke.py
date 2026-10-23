"""Engineering comparison only: fixed actions, old fixtures, no speedup claim."""
import hashlib
import json
import subprocess
from dataclasses import asdict
from pathlib import Path

from wolfsymb_neural import Budget, kernel, simplify
from wolfsymb_neural.check import replay
from wolfsymb_neural.serialization import digest_json

ROOT=Path(__file__).resolve().parents[1]

def main():
    if kernel.ws._core.neural.capabilities().get('timing_version') != 'algebra-boundary/1':
        raise RuntimeError('this timing report requires native runtime 0.1.2 with algebra-boundary/1 accounting')
    checkpoint=json.loads((ROOT/'reports/native_checkpoint.json').read_text())
    if checkpoint['kernel'] != kernel.provenance() or not checkpoint['passed']:
        raise RuntimeError('run verify_native.py for this kernel before recording the smoke comparison')
    suite_path=ROOT/'benchmarks/g1-g3-smoke-v0/suite.json'
    suite=json.loads(suite_path.read_text())
    reference=json.loads((suite_path.parent/'mathematica.json').read_text())
    budget=Budget(seconds=30,max_actions=2000,max_states=400,catalogue='v2')
    observations=[]
    for task in suite['tasks']:
        expr=kernel.parse(task['input_fullform'],'mathematica')
        python=simplify(expr,budget=budget,backend='python')
        native=simplify(expr,budget=budget,backend='native')
        assert python.value==native.value and python.trace==native.trace
        assert replay(native.to_dict())==native.value
        refs=[r for r in reference['runs'] if r['task_id']==task['id'] and r['operation']=='FullSimplify']
        reference_cost=min(r['leaf_count'] for r in refs if r.get('leaf_count') is not None)
        old=next(r['result']['complexity_after'] for r in task['module_outputs'] if r['strategy']=='b2')
        observations.append({'task_id':task['id'],'generator':task['generator'],'input':native.complexity_before,
                             'previous_b2':old,'current':native.complexity_after,'previous_fullsimplify':reference_cost,
                             'trace_parity':True,'replayed':True,'result':native.to_dict(),
                             'python_stats':asdict(python.stats)})
    kernel_time=sum(r['result']['stats']['kernel_seconds'] for r in observations)
    orchestration=sum(r['result']['stats']['orchestration_seconds'] for r in observations)
    apply_time=sum(r['result']['stats']['apply_call_seconds'] for r in observations)
    report={'schema':'roadmap-engineering/2','purpose':'engineering_fixture_only',
            'parent_commit':checkpoint['parent_baseline'],
            'workspace_head':subprocess.check_output(['git','rev-parse','HEAD'],text=True).strip(),
            'kernel':kernel.provenance(),'budget':asdict(budget),
            'suite_sha256':hashlib.sha256(suite_path.read_bytes()).hexdigest(),
            'source_sha256':{str(p.relative_to(ROOT)):hashlib.sha256(p.read_bytes()).hexdigest()
                             for directory in ('cpp','src') for p in sorted((ROOT/directory).rglob('*'))
                             if p.is_file() and p.suffix in {'.cpp','.hpp','.py'}},
            'script_sha256':hashlib.sha256(Path(__file__).read_bytes()).hexdigest(),
            'timing_scope':'fresh solver sessions; reused kernel; uncontrolled OS caches; engineering only',
            'timing_definition':'kernel_seconds counts outer bridge algebra/rebuild calls, including proposal algebra and hard-form predicates; excludes metadata, caches and exact checks. apply_call_seconds is a separate overlapping diagnostic, not added to the partition.',
            'g2_previous_losses':sum(r['generator']=='g2' and r['previous_b2']>r['previous_fullsimplify'] for r in observations),
            'g2_remaining_losses':sum(r['generator']=='g2' and r['current']>r['previous_fullsimplify'] for r in observations),
            'native_apply_call_seconds':apply_time,'algebra_seconds':kernel_time,'orchestration_seconds':orchestration,
            'orchestration_to_algebra_ratio':orchestration/kernel_time if kernel_time else None,
            'phase_A_timing_gate_met':orchestration<=kernel_time,
            'fine_grained_algebra_control_split':'measured','tasks':observations}
    report['report_id']=digest_json(report)
    path=ROOT/'reports/roadmap_engineering.json'
    path.write_text(json.dumps(report,indent=2,allow_nan=False)+'\n')
    print(json.dumps({k:v for k,v in report.items() if k not in {'tasks','source_sha256'}},indent=2))

if __name__=='__main__': main()
