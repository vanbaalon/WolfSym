"""Resumable isolated native/module qualification; no editor or kernel control."""
import argparse
import json
import os
from pathlib import Path
import shutil
import signal
import subprocess
import sys
import time

from wolfsymb_neural.learning.checkpoint import sha
from wolfsymb_neural.learning.performance import save
from wolfsymb_neural.serialization import load_json
from round6_campaign import MODULE, LOCAL, preflight

PROJECT = MODULE.parent
CACHE = (PROJECT / '.build').resolve()
OUTPUT = LOCAL / 'round6-qualification-v1'


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--seconds', type=float, default=3500)
    parser.add_argument('--round', type=int, choices=(6,7,11,13,14,15,16,17,18,19), default=6)
    parser.add_argument('--revision',default='')
    args = parser.parse_args()
    if not 0 < args.seconds <= 3600:
        raise ValueError('qualification job bound')
    if len(args.revision)>16 or any(c not in 'abcdefghijklmnopqrstuvwxyz0123456789-' for c in args.revision):
        raise ValueError('invalid qualification revision')
    global OUTPUT
    base_name=f'round{args.round}'
    round_name=base_name+('-'+args.revision if args.revision else '')
    OUTPUT=LOCAL/(round_name+'-qualification-v1')
    started = time.monotonic()
    config = preflight() if args.round==6 else load_json(MODULE/('configs/performance_'+base_name+'.json'))
    if args.round==7:
        from wolfsymb_neural import kernel
        if kernel.ws._core.neural.version()!=config['runtime']['native_version'] or kernel.provenance()['binary_sha256']!=config['runtime']['binary_sha256']:
            raise ValueError('round-seven native package differs')
    if args.round==11:
        from wolfsymb_neural import kernel
        if kernel.ws._core.neural.version()!='0.3.3' or kernel.ws._core.neural.capabilities().get('scheduler')!='joint-witness-scheduler/1':
            raise ValueError('round-eleven scheduler runtime differs')
    if args.round==13:
        from wolfsymb_neural import kernel
        if kernel.ws._core.neural.version()!='0.3.4' or kernel.ws._core.neural.capabilities().get('proposal_schedule')!='primitive-prefix/1':
            raise ValueError('round-thirteen staged runtime differs')
    if args.round==14:
        from wolfsymb_neural import kernel
        if kernel.ws._core.neural.version()!='0.3.5' or kernel.ws._core.neural.capabilities().get('typed_proposals')!='structural-polynomial-prefix/1':
            raise ValueError('round-fourteen typed runtime differs')
    if args.round==15:
        from wolfsymb_neural import kernel
        if kernel.ws._core.neural.version()!='0.3.6' or kernel.ws._core.neural.capabilities().get('handoff')!='deterministic-plateau/1':
            raise ValueError('round-fifteen handoff runtime differs')
    if args.round==16:
        from wolfsymb_neural import kernel
        if kernel.ws._core.neural.version()!='0.3.7' or kernel.ws._core.neural.capabilities().get('attempt_limits')!='cooperative-per-attempt/1':
            raise ValueError('round-sixteen attempt runtime differs')
    if args.round==17:
        from wolfsymb_neural import kernel
        if kernel.ws._core.neural.version()!='0.3.8' or kernel.ws._core.neural.capabilities().get('attempt_retries')!='bounded-deferral/1':
            raise ValueError('round-seventeen retry runtime differs')
    if args.round==18:
        from wolfsymb_neural import kernel
        if kernel.ws._core.neural.version()!='0.3.9' or kernel.ws._core.neural.capabilities().get('proposal_memoization')!='owned-denominators/1':
            raise ValueError('round-eighteen proposal memoization differs')
    if args.round==19:
        from wolfsymb_neural import kernel
        if kernel.ws._core.neural.version()!='0.3.10' or kernel.ws._core.neural.capabilities().get('candidate_context')!='native-candidate-context/1':
            raise ValueError('round-nineteen candidate context differs')
    source = load_json(CACHE / (round_name+'-source.json'))
    for name, expected in source['module_cpp'].items():
        if sha(MODULE / 'cpp' / name) != expected or sha(Path(source['source']) / 'wolf_neural_module/cpp' / name) != expected:
            raise ValueError('qualified native source changed')
    identity = {'schema': round_name+'-qualification/1', 'config_sha256': sha(MODULE / ('configs/performance_'+base_name+'.json')),
                'native_source': source, 'script_sha256': sha(__file__),
                'python_sources': {str(p.relative_to(MODULE)): sha(p) for p in (MODULE / 'src').rglob('*.py')},
                'test_sources': {str(p.relative_to(MODULE)): sha(p) for p in (MODULE / 'tests').glob('*.py')}}
    if args.round in (11,13,14,15,16,17,18,19):identity['kernel']=kernel.provenance()
    pin = OUTPUT / 'identity.json'
    if pin.exists() and load_json(pin) != identity:
        raise ValueError('qualification inputs changed; use a new round')
    save(pin, identity); save(OUTPUT / 'source.json', source)
    checks = {}

    def run(name, command, env=None):
        job = OUTPUT / 'jobs' / (name + '.json')
        if job.exists():
            result = load_json(job)
            if result['command'] != command or sha(OUTPUT / result['log']) != result['sha256']:
                raise ValueError('qualification resume artifact changed')
            if result['returncode'] == 0:
                checks[name] = result
                return
        remaining = args.seconds - (time.monotonic() - started)
        if remaining < 2:
            raise TimeoutError('qualification checkpointed at job boundary')
        log = OUTPUT / (name + '.log'); tick = time.monotonic()
        with log.open('w') as output:
            process = subprocess.Popen(command, cwd=PROJECT, env=env, stdout=output, stderr=subprocess.STDOUT, start_new_session=True)
            try:
                code = process.wait(timeout=min(1200, remaining))
            except subprocess.TimeoutExpired:
                os.killpg(process.pid, signal.SIGTERM); process.wait()
                raise TimeoutError('private qualification job exceeded allowance')
        result = {'command': command, 'returncode': code, 'seconds': time.monotonic() - tick,
                  'log': log.name, 'sha256': sha(log), 'tail': log.read_text().splitlines()[-3:]}
        save(job, result); checks[name] = result
        print(json.dumps({'check': name, 'returncode': code, 'seconds': result['seconds']}), flush=True)
        if code:
            raise ValueError(f'qualification failed: {log}')

    common = ['-G', 'Ninja', '-DWOLFSYMB_BUILD_TESTS=ON', '-DWOLFSYMB_BUILD_LIBRARYLINK=OFF']
    for mode, definitions in (
        ('off', ['-DCMAKE_BUILD_TYPE=Release', '-DWOLFSYMB_WITH_NEURAL=OFF', '-DWOLFSYMB_BUILD_PYTHON=ON', f'-DPython_EXECUTABLE={PROJECT}/.venv/bin/python']),
        ('asan', ['-DCMAKE_BUILD_TYPE=Debug', '-DWOLFSYMB_WITH_NEURAL=ON', '-DWOLFSYMB_BUILD_PYTHON=OFF', '-DWOLFSYMB_SANITIZE=ON']),
        ('tsan', ['-DCMAKE_BUILD_TYPE=Debug', '-DWOLFSYMB_WITH_NEURAL=ON', '-DWOLFSYMB_BUILD_PYTHON=OFF', '-DWOLFSYMB_TSAN=ON'])):
        build = str(CACHE / 'native' / (round_name+'-' + mode))
        run(mode + '-configure', ['cmake', '-S', source['source'], '-B', build, *common, *definitions])
        command = ['cmake', '--build', build, '--parallel', '8']
        if mode != 'off':
            command += ['--target', 'wolfsymb_neural_tests']
        run(mode + '-build', command)
        if mode == 'off':
            run('off-ctest', ['ctest', '--test-dir', build, '--output-on-failure'])
        else:
            run(mode + '-native', [str(Path(build) / 'wolf_neural_module/cpp/wolfsymb_neural_tests')])
    run('on-ctest', ['ctest', '--test-dir', str(CACHE / ('native/'+round_name+'-on')), '--output-on-failure'])
    off = CACHE / ('packages/'+round_name+'/off/wolfsymb')
    if not off.exists():
        shutil.copytree(CACHE / 'legacy/build-neural-round3-packages/off-final/wolfsymb', off)
    binary = next((CACHE / ('native/'+round_name+'-off')).glob('_core*.so'))
    temporary = off / (binary.name + '.pending'); shutil.copy2(binary, temporary); temporary.replace(off / binary.name)
    for mode in ('on', 'off'):
        env = {**os.environ, 'MLX_ENABLE_TF32': '0', 'PYTHONPATH': os.pathsep.join(map(str, (
            CACHE / ('packages/'+round_name+'/' + mode), MODULE / 'src', CACHE / 'legacy/build-neural-priorities-dependencies')))}
        run('module-' + mode, [sys.executable, '-m', 'pytest', '-q', 'wolf_neural_module/tests'], env=env)
    probe = OUTPUT / 'default_trace_probe.py'
    probe.write_text('''import json
from wolfsymb_neural import kernel,Budget
from wolfsymb_neural.search.native import search
from wolfsymb_neural.check import replay
kernel.ws.set_threads(1)
rows=[]
for text in ("(x+y)^3+(x^2-1)/(x-1)","1/(x+1)+1/(x+2)","(a+b+c)*(x+y+z)"):
 for cap in (0,1,24):
  b=Budget(seconds=30,catalogue="v3",max_states=128,max_actions=cap,max_depth=6,max_candidates=8,max_subsets=8)
  e=kernel.parse(text);s=kernel.ws._core.neural.Session();s.search_profile("audit-lazy",512)
  out=search(e,budget=b,session=s);d=out.to_dict();assert replay(d)==out.value
  rows.append({"input":text,"cap":cap,"output":d["output_digest"],"trace":d["trace"],"counts":{k:d["stats"][k] for k in ("states_expanded","actions_attempted","identity_results","distinct_children")}})
print(json.dumps(rows,sort_keys=True))
''')
    for name, package in (('old', 'legacy/build-neural-round3-packages/on-final'), ('new', 'packages/'+round_name+'/on')):
        env = {**os.environ, 'PYTHONPATH': os.pathsep.join(map(str, (CACHE / package, MODULE / 'src', CACHE / 'legacy/build-neural-priorities-dependencies')))}
        run('default-trace-' + name, [sys.executable, str(probe)], env=env)
    if (OUTPUT / 'default-trace-old.log').read_bytes() != (OUTPUT / 'default-trace-new.log').read_bytes():
        raise ValueError('default B2 fixed-work traces changed')
    run('native-linkage', ['otool', '-L', str(CACHE / ('native/'+round_name+'-asan/wolf_neural_module/cpp/wolfsymb_neural_tests'))])
    links = (OUTPUT / 'native-linkage.log').read_text().lower()
    if 'flint' not in links or any(name in links for name in ('libpython', 'nanobind', 'mlx')):
        raise ValueError('native-only linkage differs')
    save(OUTPUT / 'report.json', {'schema': identity['schema'], 'passed': True, 'checks': checks,
                                 'default_trace_cases': 9, 'default_traces_identical': True,
                                 'native_source_manifest_sha256': sha(OUTPUT / 'source.json'),
                                 'off_binary_sha256': sha(off / binary.name), 'moving_parent_qualified': False,
                                 'new_wheels_built': False, 'sanitizer_suppressions_added': False})


if __name__ == '__main__':
    main()
