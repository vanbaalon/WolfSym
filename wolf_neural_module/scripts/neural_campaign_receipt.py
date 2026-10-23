"""Bind the larger-garden pilot to sources, binaries, checks and gate decisions."""
from datetime import datetime,timezone
import hashlib
import json
import os
from pathlib import Path
import sqlite3
import subprocess
import sys

ROOT=Path(__file__).resolve().parents[2]
MODULE=ROOT/'wolf_neural_module'
BASE=ROOT/'build-neural-depth15baseline'


def sha(path):
    with Path(path).open('rb') as stream:return hashlib.file_digest(stream,'sha256').hexdigest()


def main():
    local=MODULE/'local';garden=local/'garden-larger-v2'
    data=json.loads((local/'neural-graph-teacher-v1/dataset.json').read_text())
    analysis=json.loads((garden/'analysis.json').read_text())
    generation=json.loads((garden/'generation_report.json').read_text())
    report=json.loads((MODULE/'reports/graph_neural_pilot.json').read_text())
    before=json.loads((local/'depth14-before.json').read_text())
    interim=json.loads((local/'depth15-after.json').read_text())
    after=json.loads((local/'depth16-after.json').read_text())
    for previous,current in zip(before['observations'],after['observations']):
        assert (previous['source_digest'],previous['budget'])==(current['source_digest'],current['budget'])
    checks={}
    expected={'pytest-on-final.log':'343 passed','pytest-off-final.log':'319 passed, 24 skipped',
              'parent-on-depth16.log':'573 passed','parent-off-depth16.log':'573 passed',
              'ctest-depth16.log':'100% tests passed out of 79',
              'asan-final.log':'159 assertions in 6 test cases','tsan-final.log':'159 assertions in 6 test cases'}
    for name,marker in expected.items():
        text=(BASE/name).read_text();passed=marker in text
        checks[name]={'passed':passed,'sha256':sha(BASE/name),'stdout_tail':text[-1800:]}
        assert passed,name
    binaries={}
    for mode,path in [('on',ROOT/'build-neural-wheel-inspect/depth16-on/wolfsymb'),
                      ('off',ROOT/'build-neural-wheel-inspect/depth15-off/wolfsymb')]:
        binary=next(path.glob('_core*.so'))
        links=subprocess.check_output(['otool','-L',str(binary)],text=True)
        assert 'flint' in links.lower() and not any(term in links.lower() for term in ('mlx','accelerate','libpython'))
        binaries[mode]={'sha256':sha(binary),'dynamic_flint':True,'ml_framework_linked':False,'links':links}
        code="import sys; from wolfsymb_neural import kernel; assert 'numpy' not in sys.modules; assert not any(x=='mlx' or x.startswith('mlx.') for x in sys.modules); "
        if mode=='on':
            code+="n=kernel.ws._core.neural; assert n.version()=='0.1.6'; e=kernel.parse('x+1'); assert n.ping(e) is e; assert n.same_node(e,kernel.parse('x+1'))"
        else:code+="assert not hasattr(kernel.ws._core,'neural')"
        subprocess.run([sys.executable,'-c',code],check=True,capture_output=True,
                       env={**os.environ,'PYTHONPATH':str(path.parent)+os.pathsep+str(MODULE/'src')})
        binaries[mode]['isolated_import_and_optional_backends']=True
    native=BASE/'build-on/wolf_neural_module/cpp/wolfsymb_neural_tests'
    links=subprocess.check_output(['otool','-L',str(native)],text=True)
    assert not any(term in links.lower() for term in ('python','nanobind','mlx','accelerate'))
    sources={}
    tracked=subprocess.check_output(['git','ls-files','-z','wolf_neural_module'],cwd=ROOT).decode().split('\0')
    for name in tracked:
        path=ROOT/name
        if path.exists() and path.suffix in {'.py','.hpp','.cpp'}:sources[str(path.relative_to(MODULE))]=sha(path)
    sources['scripts/neural_campaign_receipt.py']=sha(__file__)
    for path in (MODULE/'cpp').rglob('*'):
        if path.is_file():assert path.read_bytes()==(BASE/'wolf_neural_module/cpp'/path.relative_to(MODULE/'cpp')).read_bytes()
    graph={'schema':'larger-garden-checkpoint/1','generation':generation,'analysis':analysis,
           'audit':data['audit'],'dataset_id':data['id'],'dataset_sha256':data['dataset_sha256'],
           'train_queries':len(data['records']['train']),'validation_queries':len(data['records']['validation']),
           'feature_shape':data['identity']['shape'],'excluded_shapes_or_queries':len(data['rejections']),
           'garden_database_sha256':data['identity']['garden_database_sha256'],
           'source_snapshot':data['identity']['garden_config'],
           'unused_prefetch_recovery':json.loads((garden/'prefetch_recovery.json').read_text()),
           'usage':'engineering_only','phase_c_scale_gate_passed':False,'production_certified':False}
    (MODULE/'reports/larger_garden_checkpoint.json').write_text(json.dumps(graph,indent=2)+'\n')
    depth={'schema':'search-depth-checkpoint/1','parent_snapshot':'e56131e','before':before,'interim':interim,'after':after,
           'gate_decision':'Correctness/depth repairs pass; final throughput approximately restores the prior runtime. Largest-case depth remains unresolved.',
           'quality_improved_on_this_diagnostic':False,'cold_cache_performance_claimed':False,
           'interim_note':'0.1.5 proved every computed operation, including discarded duplicates, and reduced throughput. 0.1.6 defers that proof until admission; public actions and garden edges remain checked.'}
    (MODULE/'reports/search_depth_checkpoint.json').write_text(json.dumps(depth,indent=2)+'\n')
    receipt={'schema':'neural-campaign-checkpoint/1','created_utc':datetime.now(timezone.utc).isoformat(),
             'module_baseline_commit':'e56131e','search_pipeline_commit':'15f79d6','training_commit':'42baa43',
             'parent_build_snapshot':'e56131e','concurrent_parent_changes_excluded':True,'runtime':'0.1.6',
             'checks':checks,'binaries':binaries,'native_python_free':True,'new_wheels_built':False,
             'source_sha256':sources,'graph_report_sha256':sha(MODULE/'reports/larger_garden_checkpoint.json'),
             'depth_report_sha256':sha(MODULE/'reports/search_depth_checkpoint.json'),
             'neural_report_sha256':sha(MODULE/'reports/graph_neural_pilot.json'),
             'resume':json.loads((local/'neural-graph-resume-v1.json').read_text()),
             'gates':report['gates'],'production_promoted':False,
             'limitations':['parent checks use fixed e56131e snapshot, not concurrent HEAD',
                            'ON/OFF CMake extension builds checked; updated wheel packaging remains open',
                            'factory/scale, inverse-scramble, ranking stability and frozen evaluation gates remain open']}
    (MODULE/'reports/neural_campaign_checkpoint.json').write_text(json.dumps(receipt,indent=2)+'\n')
    print(json.dumps({'checks':{k:v['passed'] for k,v in checks.items()},'gates':receipt['gates']},indent=2))


if __name__=='__main__':main()
