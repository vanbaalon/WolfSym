"""Run pinned R0 diagnostics and R1 fitting; later stages retain explicit gates."""
import argparse
import json
from pathlib import Path
from wolfsymb_neural import kernel
from wolfsymb_neural.learning.round2 import diagnose,fit

ROOT=Path(__file__).resolve().parents[1]


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('command',choices=('diagnose','fit','schedule'))
    p.add_argument('--dataset',type=Path,default=ROOT/'local/controller-strong-teacher-v8')
    p.add_argument('--models',type=Path,default=ROOT/'local/controller-strong-models-v8')
    p.add_argument('--configs',type=Path,default=ROOT/'configs/round2')
    p.add_argument('--directory',type=Path,default=ROOT/'local/round2-fit-v1')
    p.add_argument('--output',type=Path)
    p.add_argument('--micro',action='store_true')
    p.add_argument('--conditional',action='store_true',help='Freeze explicit typed-action interaction controls')
    p.add_argument('--seconds',type=float,default=3500)
    a=p.parse_args();kernel.ws.set_threads(1)
    if a.command=='schedule':
        from wolfsymb_neural.learning.scheduling import run
        result=run(ROOT/'local/strong-teacher-v1/report.json',a.directory,a.output or ROOT/'reports/round2_scheduling.json',seconds=a.seconds)
        print(json.dumps({k:result[k] for k in ('status','gate_passed','passed_cases','subset_cases') if k in result},indent=2))
        raise SystemExit(0)
    out=a.output or ROOT/'reports'/('round2_diagnostics.json' if a.command=='diagnose' else 'round2_fit_micro.json' if a.micro else 'round2_fit.json')
    result=diagnose(a.dataset,a.models,a.configs,out,conditional=a.conditional) if a.command=='diagnose' else fit(a.dataset,a.directory,a.configs/'fit.json',out,micro=a.micro,seconds=a.seconds)
    print(json.dumps({k:result[k] for k in ('schema','status','fit_cases','gate_passed','qualifying_controls') if k in result},indent=2))
