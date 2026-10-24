"""Fixed-work TRAIN diagnostics for the shared native scheduler; no speed claim."""
from dataclasses import asdict,replace
from pathlib import Path
import time
from .. import kernel
from ..actions import execute
from ..contracts import Action,Budget
from ..errors import ResourceLimit,VerificationError
from ..serialization import digest_json,load_json
from ..search.native import search,native_limits,from_raw_action
from . import controller_data as D
from .checkpoint import sha
from .multistep import GuardedChecker
from .round2 import pin,save
from .search_diagnostics import signature,replay_guarded
from .strong_teacher import CheckedPath


def run(teacher_report,directory,output,*,seconds=3500):
    if not 0<seconds<=3600:raise ValueError('one-hour scheduler job required')
    started=time.monotonic();root=Path(__file__).resolve().parents[3];local=root/'local'
    report=load_json(teacher_report)
    if not hasattr(kernel.ws._core.neural.Session,'search_profile'):raise ValueError('native scheduler profile missing')
    published=load_json(root/'reports/strong_teacher.json')
    if sha(teacher_report)!=published['local_full_report']['sha256'] or report['identity']!=published['identity']:
        raise ValueError('pinned checked teacher observation differs')
    # Reuse the previously qualified observations. Changes to statistics in
    # contracts.py need not pretend that an old constructor ran on new sources.
    # This diagnostic neither regenerates source seeds nor admits training data.
    cases=[]
    for ident in report['identity']['cases']:
        observations=[o for o in report['observations'] if o['case']==ident]
        if not observations or any(o['split']!='train' for o in observations):raise ValueError('scheduler accepts checked TRAIN observations only')
        origin=observations[0]['trace'];replay_guarded(origin)
        cases.append({'id':ident,'split':'train','component':observations[0]['component'],
            'expression_cbor':origin['result']['source_cbor'],'conditions':tuple(origin['initial_conditions']),
            'provenance':{'checked_teacher_sha256':sha(teacher_report)}})
    subset=sorted({p['case'] for p in report['paired'] if p['headroom'] and p['seconds']==.1})
    budget=Budget(seconds=2,catalogue='v2',max_actions=64,max_states=64,max_depth=12,max_candidates=16,max_subsets=16,max_terms=20000)
    identity={'schema':'pending-scheduling/1','kernel':kernel.provenance(),'native_version':kernel.ws._core.neural.version(),
        'teacher_sha256':sha(teacher_report),'source_sha256':sha(Path(__file__)),'cases':[r['id'] for r in cases],
        'headroom_subset':subset,'budget':asdict(budget),'action_caps':[16,32,64],
        'profiles':['legacy','audit-eager','audit-lazy','oracle-lazy'],'distinct_children_cap':64,
        'pending_limit':16384,'timing_claim':False,'oracle_discovery_excluded':True}
    directory=Path(directory);pin(directory/'identity.json',identity)
    observations=[]
    for index,row in enumerate(cases):
        source=kernel.decode(row['expression_cbor']);conditions=tuple(row.get('conditions',kernel.conditions(source,budget)))
        teachers=[o for o in report['observations'] if o['case']==row['id'] and o['status']=='checked']
        teacher=min(teachers,key=lambda o:(o['after'],o['steps'],o['method']))
        document=teacher['trace'];replay_guarded(document)
        expected_actions=[Action.from_dict(s['action']) for s in document['result']['trace']]
        probe=kernel.ws._core.neural.Session();probe.search_profile('audit-lazy')
        state=source;hints=[];coverage=True
        for raw_step,expected in zip(document['result']['trace'],expected_actions):
            raw,_=probe.enumerate(state,native_limits(budget))
            match=next((a for a in raw if signature(from_raw_action(a,budget,conditions))==signature(expected)),None)
            if match is None:coverage=False;break
            hints.append(match)
            state=execute(state,expected,budget=budget,conditions=document['initial_conditions'])
            if kernel.digest(state)!=raw_step['after']:raise VerificationError('oracle source path differs')
        checker=GuardedChecker(source,[kernel.decode(c['expression_cbor']) for c in conditions],budget,point_count=8)
        target=teacher['after']
        for cap in identity['action_caps']:
            for profile in identity['profiles']:
                path=directory/'cases'/f'{row["id"]}-{cap}-{profile}.json'
                if path.exists():observations.append(load_json(path));continue
                if time.monotonic()-started>seconds-10:return {'status':'checkpointed','completed':len(observations)}
                session=kernel.ws._core.neural.Session();session.search_profile('audit-lazy' if profile=='oracle-lazy' else profile)
                if profile=='oracle-lazy':session.pending_oracle(hints if coverage else [])
                events=[{'cost':kernel.ws.leaf_count(source),'actions':0}]
                def incumbent(raw):
                    try:checker.check(raw['value'])
                    except ResourceLimit:return
                    events.append({'cost':raw['cost_after'],'actions':raw['stats']['actions_attempted']})
                session.set_incumbent_callback(incumbent)
                result=search(source,budget=replace(budget,max_actions=cap),session=session)
                checked=CheckedPath(row,result).document(result)
                save(directory/'traces'/f'{row["id"]}-{cap}-{profile}.json',checked)
                hits=[e['actions'] for e in events if e['cost']<=target]
                value={'case':row['id'],'component':row['component'],'split':'train','profile':profile,'action_cap':cap,
                    'before':result.complexity_before,'after':result.complexity_after,'target':target,
                    'actions_to_target':min(hits) if hits else None,'oracle_catalogue_compatible':coverage,
                    'stats':asdict(result.stats),'stop_reason':result.stop_reason,'checked_events':events,
                    'trace_artifact':str((Path('local')/directory.name/'traces'/f'{row["id"]}-{cap}-{profile}.json')),
                    'checked_trace_sha256':sha(directory/'traces'/f'{row["id"]}-{cap}-{profile}.json')}
                save(path,value);observations.append(value)
        print({'completed_cases':index+1,'oracle_coverage':coverage,'target':target},flush=True)
    pairs=[]
    for ident in identity['headroom_subset']:
        rows=[r for r in observations if r['case']==ident and r['action_cap']==64]
        base=next(r for r in rows if r['profile']=='audit-eager');oracle=next(r for r in rows if r['profile']=='oracle-lazy')
        a,b=base['actions_to_target'],oracle['actions_to_target']
        won=oracle['oracle_catalogue_compatible'] and b is not None and (a is None or b<=.9*a)
        pairs.append({'case':ident,'baseline_actions_to_target':a,'oracle_actions_to_target':b,
            'catalogue_compatible':oracle['oracle_catalogue_compatible'],'passed':won})
    decision={'schema':identity['schema'],'identity':identity,'observations':observations,'headroom_pairs':pairs,
        'gate_passed':bool(pairs) and sum(r['passed'] for r in pairs)*2>=len(pairs),
        'passed_cases':sum(r['passed'] for r in pairs),'subset_cases':len(pairs),
        'neural_benefit_claimed':False,'production_promoted':False,'validation_used':False,'frozen_test_opened':False,
        'limitations':['privileged offline path hints, not a learned scheduler or a deployable speed claim',
            'legacy versus audit profiles change proposal selection; report as separate baseline revisions',
            'two-second wall safety cap can censor fixed-action observations; all overruns retained',
            'historical nine-case subset was selected on prior TRAIN outcomes, not new validation outcomes']}
    save(directory/'report.json',decision)
    published=summarize(directory/'report.json')
    save(output,published)
    return published


def summarize(path):
    """Publish a small decision record; detailed checked observations stay local."""
    path = Path(path)
    report = load_json(path)
    groups = []
    for profile in report['identity']['profiles']:
        rows = [r for r in report['observations'] if r['profile'] == profile]
        counts = {key: sum(r['stats'][key] for r in rows) for key in (
            'actions_attempted', 'cached_noops_skipped', 'identity_results', 'distinct_children')}
        groups.append({'profile': profile, 'observations': len(rows), **counts})
    root = Path(__file__).resolve().parents[3]
    return {k: v for k, v in report.items() if k != 'observations'} | {
        'groups': groups, 'observations': len(report['observations']),
        'local_full_report': {'path': str(path.resolve().relative_to(root)), 'sha256': sha(path)}}
