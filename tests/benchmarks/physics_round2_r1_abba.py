"""Sequential parent/new and recomputed/reused-prefix comparisons.

Run in the new tree with --parent-pythonpath pointing at the frozen parent's
python directory. Both packages must use the same frozen native binary.
"""
import argparse
import json
import os
from pathlib import Path
import subprocess
import sys


def main():
    parser=argparse.ArgumentParser();parser.add_argument('--parent-pythonpath',required=True)
    args=parser.parse_args();root=Path(__file__).resolve().parents[2];bench=root/'tests/benchmarks'
    def environment(package):
        return dict(os.environ,PYTHONPATH=str(package)+os.pathsep+os.environ.get('PYTHONPATH',''),OPENBLAS_NUM_THREADS='1',OMP_NUM_THREADS='1')
    blocks=[]
    for label,package in [('parent',args.parent_pythonpath),('new',root/'python'),('new',root/'python'),('parent',args.parent_pythonpath)]:
        result=subprocess.run([sys.executable,str(bench/'physics_round2_r1_controls.py')],env=environment(package),cwd=root,check=True,capture_output=True,text=True)
        blocks.append(dict(variant=label,**json.loads(result.stdout)))
    assert len({b['native_sha256'] for b in blocks})==1,'parent/new native binaries differ'
    (bench/'physics_round2_r1_parent_abba.json').write_text(json.dumps(dict(order=['parent','new','new','parent'],threads=1,blocks=blocks),indent=2)+'\n')
    import tempfile
    blocks=[]
    with tempfile.TemporaryDirectory() as temp:
        for i,legacy in enumerate([True,False,False,True]):
            output=Path(temp)/f'{i}.json'
            command=[sys.executable,str(bench/'physics_round2_r1.py'),'--output',str(output),'--repeats','5']
            if legacy:command.append('--recompute-prefix')
            subprocess.run(command,env=environment(root/'python'),cwd=root,check=True)
            blocks.append(json.loads(output.read_text()))
    (bench/'physics_round2_r1_prefix_abba.json').write_text(json.dumps(dict(order=['recompute','reuse','reuse','recompute'],threads=1,blocks=blocks),indent=2)+'\n')
    print('Completed endpoint-parent and Taylor-prefix ABBA controls')

if __name__=='__main__':main()
