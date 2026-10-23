"""Bounded, resumable larger-seed engineering garden with checked teachers."""
import argparse
import json
from pathlib import Path
from wolfsymb_neural.garden.builder import generate_garden
from wolfsymb_neural.garden.seeds import protected_templates
from wolfsymb_neural.learning.checkpoint import atomic,sha


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('directory',type=Path)
    p.add_argument('--reservations',type=Path,nargs='+',required=True)
    p.add_argument('--families',type=int,default=50)
    p.add_argument('--workers',type=int,default=8)
    p.add_argument('--seconds',type=float,default=3500)
    args=p.parse_args()
    excluded=protected_templates(args.reservations)
    report=generate_garden(args.directory,families=args.families,workers=args.workers,seconds=args.seconds,
                           maximum=64,seed_mode='coverage_v2',policy='best_first',max_depth=12,
                           max_actions=2048,max_candidates=2,max_subsets=8,
                           teachers=('b2','b3','b4'),teacher_actions=512,excluded=excluded,
                           progress=lambda row:print(json.dumps(row),flush=True))
    report.update(usage='engineering_only',test_shards_opened=False,excluded_templates=excluded,
                  reservations=[{'path':str(path.resolve()),'sha256':sha(path)} for path in args.reservations],
                  promotion_ready=False,teacher_observations='stored separately; checked and replayed')
    atomic(args.directory/'generation_report.json',(json.dumps(report,indent=2)+'\n').encode())
    print(json.dumps(report,indent=2),flush=True)


if __name__=='__main__':main()
