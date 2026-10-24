"""Keep corrected contrast tensors, strengthen owned-seed domains, reuse one garden."""
import argparse
import json
from pathlib import Path
from wolfsymb_neural.learning import controller_data as D
from wolfsymb_neural.learning.checkpoint import atomic

LOCAL=Path(__file__).resolve().parents[1]/'local'


def main():
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('--base',type=Path,default=LOCAL/'controller-matched-v3')
    p.add_argument('--output',type=Path,default=LOCAL/'controller-guarded-v4');p.add_argument('--seconds',type=float,default=3500)
    a=p.parse_args();_,base=D.load(a.base);ids={r['id'] for r in D.contrast_seeds(200)}
    keep={r['id'] for r in base['cases'] if r['id'] in ids and 'tensors' in r}
    rows=[*D.existing_trajectory_seeds(LOCAL/'search-seeds-500-v1',LOCAL/'search-seed-teacher-current-v2',LOCAL/'search-seed-current-teachers-v1',maximum=48),
          *D.existing_trajectory_seeds(LOCAL/'search-seeds-500-v1',LOCAL/'search-seed-teacher-current-v2',LOCAL/'search-seed-current-teachers-v1',split='validation',maximum=12)]
    result=D.augment(a.base,rows,a.output,base_cases=keep,seconds=a.seconds,budget=D.replace(D.DEFAULT,max_actions=128,max_depth=8),panel_size=6,workers=8)
    print(json.dumps({k:v for k,v in result.items() if k in ('status','id','garden')},indent=2))


if __name__=='__main__':main()
