"""Consolidate headroom, matched controls and asserted ON/OFF integration evidence."""
import json
from pathlib import Path
import subprocess
import numpy as np
from wolfsymb_neural.learning.checkpoint import atomic, sha
from wolfsymb_neural.serialization import load_json

ROOT=Path(__file__).resolve().parents[1]


def clustered(rows,key):
    groups=sorted({r['component'] for r in rows})
    means=np.array([np.mean([r[key] for r in rows if r['component']==g]) for g in groups])
    draws=np.random.default_rng(0).choice(means,(4000,len(means)),replace=True).mean(axis=1)
    return {'mean':float(means.mean()),'interval':np.quantile(draws,[.025,.975]).tolist(),'components':len(groups)}


def main():
    names=('search_headroom','search_sensitivity','mined_strategies','matched_controls','search_integration_contract')
    reports={n:load_json(ROOT/'reports'/f'{n}.json') for n in names}
    build=load_json(ROOT.parent/'build-neural-priorities/verification.json')
    if not build['import_provenance_asserted'] or any(c['returncode'] for c in build['checks'].values()):
        raise ValueError('isolated build or asserted parent checks failed')
    for mode in ('on','off'):
        observed=build['packages'][mode]['observed_import']
        if sha(observed['binary'])!=observed['sha256'] or observed['neural']!=(mode=='on'):
            raise ValueError('staged binary changed or wrong optional feature state')
    on=Path('/tmp/wolf-priorities-final-module-on.log')
    off=Path('/tmp/wolf-priorities-validated-module-off.log')
    if '453 passed' not in on.read_text() or '402 passed, 51 skipped' not in off.read_text():
        raise ValueError('final module verification incomplete')
    head=reports['search_headroom'];wide=reports['search_sensitivity'];mined=reports['mined_strategies'];controls=reports['matched_controls']
    inverse_recheck=load_json(ROOT/'local/matched-inverse-v3/eligibility.json')
    if inverse_recheck['eligible']!=controls['inverse_scramble']['eligible'] or inverse_recheck['identity']['flint_threads']!=1:
        raise ValueError('single-thread reverse eligibility recheck disagrees')
    report={'schema':'search-priority-checkpoint/1','source_commit':subprocess.check_output(['git','rev-parse','HEAD'],cwd=ROOT,text=True).strip(),
        'sources':{str(p.relative_to(ROOT)):sha(p) for prefix in ('scripts','src/wolfsymb_neural/learning','tests')
                   for p in sorted((ROOT/prefix).glob('*.py'))},
        'reports_sha256':{n+'.json':sha(ROOT/'reports'/f'{n}.json') for n in names},
        'headroom':{'queries':len(head['cases']),'same_budget_cases':head['headroom_cases'],
            'training_cases':sum(r['conditional_headroom_at_512'] for r in head['cases'] if r['split']=='train'),
            'validation_cases':sum(r['conditional_headroom_at_512'] for r in head['cases'] if r['split']=='validation'),
            'oracle_discovery_is_offline':True,'global_optimum_claimed':False},
        'broader_validation':{'inputs':len(wide['identity']['cases']),'templates':len({r['template'] for r in wide['observations']}),
            'strata':sorted({r['stratum'] for r in wide['observations']}),'wins':wide['wins'],'ties':wide['ties'],'losses':wide['losses'],
            'final_cost_advantage':clustered(wide['pairs'],'delta'),'anytime_advantage':clustered(wide['pairs'],'anytime_delta'),
            'seed':0,'exclusions':sum('excluded' in r for r in wide['observations'])},
        'strategy_mining':{'patterns':len(mined['patterns']),'train_oracle_headroom':mined['train_oracle_headroom_cases'],
            'comparisons':mined['comparisons'],'validation_used_for_discovery':False},
        'matched_architecture':{'counts':controls['cohort']['counts'],'seeds':[r['seed'] for r in controls['runs']],
            'optimizer_updates':[[r['arithmetic_updates'],r['ns_s_updates']] for r in controls['runs']],
            'arithmetic_ranking_advantage':controls['arithmetic_advantage'],
            'interpretation':'old ns-s selects better known actions in this small cohort, despite worse probability CE; no equal-time search benefit established'},
        'inverse_control':{**controls['inverse_scramble'],'single_flint_thread_recheck':inverse_recheck},
        'integration':{'build':build,'behavioral_open_contracts':reports['search_integration_contract']['open_contracts'],
            'searches_consolidated':False,'current_parent_build_sanitized':False,
            'sanitizer_note':'module C++ runtime unchanged; prior ASan/UBSan and TSan evidence retained in controller receipt'},
        'final_module_tests':{'on':{'sha256':sha(on),'tail':on.read_text().splitlines()[-2:]},
            'off':{'sha256':sha(off),'tail':off.read_text().splitlines()[-3:]}},
        'prior_parent_evidence_correction':'older .venv parent tests were intercepted by its editable finder; not valid isolated ON/OFF evidence. New imports assert package path, binary hash and feature flag.',
        'frozen_test_expression_shards_opened':False,'production_promoted':False,'neural_benefit_claimed':False,
        'open_gates':['verified reverse constructions for held inverse-control seeds',
            'positive equal-time search benefit on broader validation and frozen ablations',
            'parent adapter preserving occurrence, typed action, budget, empty-catalogue and domain/status semantics',
            'cross-registry ancestry review and original Phase C scale/admission gates']}
    atomic(ROOT/'reports/search_priority_checkpoint.json',(json.dumps(report,indent=2)+'\n').encode())
    print(json.dumps({'broader_validation':report['broader_validation'],'open_gates':report['open_gates']},indent=2))


if __name__=='__main__':main()
