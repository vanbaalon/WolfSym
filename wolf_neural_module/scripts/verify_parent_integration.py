"""ON/OFF no-model integration against an immutable f0c4765 parent archive."""
from concurrent.futures import ThreadPoolExecutor
import hashlib
import json
import os
from pathlib import Path
import subprocess
import sys
from zipfile import ZipFile

ROOT=Path(__file__).resolve().parents[2]
MODULE=ROOT/'wolf_neural_module'
BASE=ROOT/'build-neural-f0baseline'
COMMIT='f0c4765caa34a4770f3d6ae56cfae68e7949417b'


def environment(mode):
    return {**os.environ,'PYTHONPATH':str(ROOT/f'build-neural-wheel-inspect/f0-{mode}')+os.pathsep+str(MODULE/'src')}


def main():
    wheels=[]
    for mode in ('on','off'):
        wheel=next((ROOT/f'build-neural-wheels/f0-{mode}').glob('*.whl'))
        target=ROOT/f'build-neural-wheel-inspect/f0-{mode}'
        with ZipFile(wheel) as z:
            assert sum(p.endswith('.so') for p in z.namelist())==1
            z.extractall(target)
        binary=next((target/'wolfsymb').glob('*.so'))
        linked=subprocess.check_output(['otool','-L',str(binary)],text=True)
        assert 'flint' in linked.lower() and not any(name in linked.lower() for name in ('mlx','accelerate','libpython'))
        code=f'import wolfsymb; assert hasattr(wolfsymb._core,"neural")=={mode=="on"!r}'
        subprocess.run([sys.executable,'-c',code],env=environment(mode),check=True,capture_output=True)
        wheels.append({'mode':mode,'sha256':hashlib.sha256(wheel.read_bytes()).hexdigest(),'binary_sha256':hashlib.sha256(binary.read_bytes()).hexdigest(),'dynamic_flint':True,'single_extension':True})
    def check(mode):
        command=[sys.executable,'-m','pytest','-q',str(MODULE/'tests'),*[str(BASE/'tests'/p) for p in ('unit','golden','property','fuzz')]]
        result=subprocess.run(command,cwd=ROOT,env=environment(mode),capture_output=True,text=True,timeout=300)
        return mode,{'command':command,'exit_code':result.returncode,'stdout_tail':result.stdout[-2500:],
                     'stderr_tail':result.stderr[-1000:],'passed':result.returncode==0}
    with ThreadPoolExecutor(max_workers=2) as pool: checks=dict(pool.map(check,('on','off')))
    command=['ctest','--test-dir',str(BASE/'build-tests-on'),'--output-on-failure']
    result=subprocess.run(command,capture_output=True,text=True,timeout=120)
    checks['native_only']={'command':command,'exit_code':result.returncode,'stdout_tail':result.stdout[-2000:],'passed':result.returncode==0}
    source={str(p.relative_to(MODULE)):hashlib.sha256(p.read_bytes()).hexdigest()
            for directory in ('src','cpp','tests') for p in sorted((MODULE/directory).rglob('*'))
            if p.is_file() and p.suffix in ('.py','.cpp','.hpp')}
    report={'schema':'parent-integration/1','parent_commit':COMMIT,'wheels':wheels,'checks':checks,
            'module_source_sha256':source,'passed':all(r['passed'] for r in checks.values()),
            'scope':'archived committed parent only; concurrent main-checkout edits excluded',
            'new_parent_sanitizer_claim':False,'model_loaded':False}
    (MODULE/'reports/parent_integration_f0.json').write_text(json.dumps(report,indent=2)+'\n')
    print(json.dumps({key:r['passed'] for key,r in checks.items()}))
    if not report['passed']: raise SystemExit(1)


if __name__=='__main__': main()
