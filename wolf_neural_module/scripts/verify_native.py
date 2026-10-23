"""Reproduce scalar/native checks against the archived 943decb parent."""
import hashlib
import json
import os
import subprocess
import sys
import zipfile
from concurrent.futures import ThreadPoolExecutor
from datetime import datetime,timezone
from pathlib import Path

ROOT=Path(__file__).resolve().parents[2]
MODULE=ROOT/'wolf_neural_module'
BASELINE=ROOT/'build-neural-943baseline'
COMMIT='943decbc8265f60f9d2261986c7f5f3dcd0ebf49'


def environment(mode='on'):
    result=os.environ.copy()
    result['PYTHONPATH']=str(ROOT/'build-neural-wheel-inspect'/f'943-{mode}')+os.pathsep+str(MODULE/'src')
    return result


def run(item):
    name,command=item
    result=subprocess.run(command,cwd=ROOT,env=environment('off' if name.endswith('_off') else 'on'),capture_output=True,text=True,timeout=300)
    return name,{'command':command,'exit_code':result.returncode,'stdout_tail':result.stdout[-5000:],
                 'stderr_tail':result.stderr[-3000:],'passed':result.returncode==0}


def main():
    for mode in ('on','off'):
        wheel=next((ROOT/'build-neural-wheels'/f'943-{mode}').glob('*.whl'))
        with zipfile.ZipFile(wheel) as archive: archive.extractall(ROOT/'build-neural-wheel-inspect'/f'943-{mode}')
    checks=[('module_python',[sys.executable,'-m','pytest','-q','wolf_neural_module/tests']),
            ('module_python_off',[sys.executable,'-m','pytest','-q','wolf_neural_module/tests']),
            ('parent_baseline_python',[sys.executable,'-m','pytest','-q',*[str(BASELINE/'tests'/p) for p in ('unit','golden','property','fuzz')]]),
            ('parent_baseline_python_off',[sys.executable,'-m','pytest','-q',*[str(BASELINE/'tests'/p) for p in ('unit','golden','property','fuzz')]]),
            ('native_only_ctest',['ctest','--test-dir',str(BASELINE/'build-tests-on'),'--output-on-failure']),
            ('native_asan_ubsan',[str(BASELINE/'build-asan/wolf_neural_module/cpp/wolfsymb_neural_tests')]),
            ('native_tsan',[str(BASELINE/'build-tsan/wolf_neural_module/cpp/wolfsymb_neural_tests')])]
    with ThreadPoolExecutor(max_workers=4) as pool: results=dict(pool.map(run,checks))
    wheels=[]
    for mode in ('on','off'):
        wheel=next((ROOT/'build-neural-wheels'/f'943-{mode}').glob('*.whl'))
        destination=ROOT/'build-neural-wheel-inspect'/f'943-{mode}'
        with zipfile.ZipFile(wheel) as archive:
            archive.extractall(destination); names=archive.namelist()
        assert sum(p.endswith('.so') for p in names)==1
        code=f'import sys; sys.path.insert(0,{str(destination)!r}); import wolfsymb as w; assert hasattr(w._core,"neural")=={mode=="on"!r}'
        subprocess.run([sys.executable,'-S','-c',code],check=True,capture_output=True)
        binary=next(destination.glob('wolfsymb/*.so'))
        dependencies=subprocess.check_output(['otool','-L',str(binary)],text=True).splitlines()[1:]
        linked='\n'.join(dependencies).lower()
        assert 'flint' in linked and not any(name in linked for name in ('mlx','python','accelerate'))
        wheels.append({'mode':mode,'sha256':hashlib.sha256(wheel.read_bytes()).hexdigest(),'members':names,
                       'isolated_import':True,'dynamic_flint':True,'dependencies':dependencies})
    source_hashes={str(path.relative_to(MODULE)):hashlib.sha256(path.read_bytes()).hexdigest()
                   for directory in ('src','cpp','scripts') for path in sorted((MODULE/directory).rglob('*'))
                   if path.is_file() and path.suffix in {'.py','.hpp','.cpp'}}
    provenance=json.loads(subprocess.check_output([sys.executable,'-c','import json; from wolfsymb_neural import kernel; print(json.dumps(kernel.provenance()))'],env=environment(),text=True))
    report={'schema':'native-checkpoint/2','created_utc':datetime.now(timezone.utc).isoformat(),
            'parent_baseline':COMMIT,'kernel':provenance,
            'source_sha256':source_hashes,'checks':results,'wheels':wheels,
            'passed':all(r['passed'] for r in results.values()),
            'sanitizer_scope':'native runtime binaries run without Catch2 name filters; no suppressions',
            'known_filtered_ctest_issue':'Homebrew Catch2 trim/string container annotations fail for some ASan name filters',
            'full_roadmap_complete':False,'neural_benefit_claimed':False}
    (MODULE/'reports/native_checkpoint.json').write_text(json.dumps(report,indent=2)+'\n')
    print(json.dumps({name:r['passed'] for name,r in results.items()},indent=2))
    raise SystemExit(0 if report['passed'] else 1)


if __name__=='__main__':main()
