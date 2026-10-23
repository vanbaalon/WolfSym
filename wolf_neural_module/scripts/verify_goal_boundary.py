"""Check runtime 0.1.4 wheels/native sanitizers against the archived f0 parent."""
from concurrent.futures import ThreadPoolExecutor
from datetime import datetime,timezone
import hashlib
import json
import os
from pathlib import Path
import subprocess
import sys
from zipfile import ZipFile

ROOT=Path(__file__).resolve().parents[2]
MODULE=ROOT/'wolf_neural_module'
BASE=ROOT/'build-neural-goal14baseline'


def main():
    wheels=[]
    for source in sorted((MODULE/'cpp').rglob('*')):
        if source.is_file():
            assert source.read_bytes()==(BASE/'wolf_neural_module/cpp'/source.relative_to(MODULE/'cpp')).read_bytes()
    environments={}
    for mode in ('on','off'):
        wheel=next((ROOT/f'build-neural-wheels/goal14-{mode}').glob('*.whl'))
        target=ROOT/f'build-neural-wheel-inspect/goal14-{mode}'
        with ZipFile(wheel) as archive:
            assert sum(p.endswith('.so') for p in archive.namelist())==1
            archive.extractall(target)
        binary=next((target/'wolfsymb').glob('*.so'))
        linked=subprocess.check_output(['otool','-L',str(binary)],text=True)
        assert 'flint' in linked.lower() and not any(s in linked.lower() for s in ('mlx','accelerate','libpython'))
        env={**os.environ,'PYTHONPATH':str(target)+os.pathsep+str(MODULE/'src')}
        environments[mode]=env
        code='import wolfsymb as w; '
        code+='assert w._core.neural.version()=="0.1.4"' if mode=='on' else 'assert not hasattr(w._core,"neural")'
        subprocess.run([sys.executable,'-c',code],env=env,check=True,capture_output=True)
        wheels.append({'mode':mode,'sha256':hashlib.sha256(wheel.read_bytes()).hexdigest(),
                       'binary_sha256':hashlib.sha256(binary.read_bytes()).hexdigest(),
                       'single_extension':True,'dynamic_flint':True,'isolated_import':True})
    checks=[('on',[sys.executable,'-m','pytest','-q',str(MODULE/'tests'),*[str(BASE/'tests'/p) for p in ('unit','golden','property','fuzz')]]),
            ('off',[sys.executable,'-m','pytest','-q',str(MODULE/'tests'),*[str(BASE/'tests'/p) for p in ('unit','golden','property','fuzz')]]),
            ('native_only',['ctest','--test-dir',str(BASE/'build-tests-on'),'--output-on-failure']),
            ('asan_ubsan',[str(BASE/'build-asan/wolf_neural_module/cpp/wolfsymb_neural_tests')]),
            ('tsan',[str(BASE/'build-tsan/wolf_neural_module/cpp/wolfsymb_neural_tests')])]
    def run(item):
        name,command=item
        result=subprocess.run(command,cwd=ROOT,env=environments['off' if name=='off' else 'on'],
                              capture_output=True,text=True,timeout=300)
        return name,{'command':command,'exit_code':result.returncode,'stdout_tail':result.stdout[-3000:],
                     'stderr_tail':result.stderr[-2000:],'passed':result.returncode==0}
    with ThreadPoolExecutor(max_workers=3) as pool: results=dict(pool.map(run,checks))
    sources={str(p.relative_to(MODULE)):hashlib.sha256(p.read_bytes()).hexdigest()
             for d in ('cpp','src','tests','scripts') for p in sorted((MODULE/d).rglob('*'))
             if p.is_file() and p.suffix in ('.py','.hpp','.cpp')}
    report={'schema':'goal-boundary-checkpoint/1','created_utc':datetime.now(timezone.utc).isoformat(),
            'parent_commit':'f0c4765caa34a4770f3d6ae56cfae68e7949417b','native_version':'0.1.4',
            'wheels':wheels,'source_sha256':sources,'checks':results,'passed':all(r['passed'] for r in results.values()),
            'scope':'immutable f0 parent archive; excludes concurrent main-checkout changes',
            'sanitizer_scope':'full native runtime binaries without Catch2 name filters or suppressions',
            'research_environment_upgraded':False,'neural_benefit_claimed':False}
    (MODULE/'reports/goal_boundary_checkpoint.json').write_text(json.dumps(report,indent=2)+'\n')
    print(json.dumps({name:r['passed'] for name,r in results.items()}))
    if not report['passed']: raise SystemExit(1)


if __name__=='__main__': main()
