"""Mine delayed B2 breakthroughs as checked, ancestry-preserving teacher routes.

Search time selects observations, not mathematical negatives. A bridge starts
at an actually available frontier source, which need not be the incumbent.
"""
from collections import defaultdict
from dataclasses import asdict, replace
import math

from .. import kernel
from ..actions import domain_digest, execute
from ..check import verify
from ..contracts import ACTION_V3, Action, ActionArguments, Budget
from ..errors import VerificationError
from ..serialization import digest_json
from .failure_coverage import require_train

VERSION = 'checked-plateau-bridges/1'


def episodes(events, before, *, min_attempts=32, min_seconds=.05, min_gain=.02):
    """Only complete event prefixes establish plateaus and later breakthroughs."""
    if (type(before) is not int or before<1 or type(min_attempts) is not int or min_attempts<1
            or not math.isfinite(min_seconds) or min_seconds<0 or not 0<=min_gain<=1):
        raise ValueError('plateau thresholds')
    count=0;best=before;best_digest=None;last_count=0;last_seconds=0.;active=None;result=[];last_tick=0.
    for sequence,event in enumerate(events):
        if event['sequence']!=sequence:break  # Missing events never imply failed moves.
        tick=event['elapsed_seconds']
        if not math.isfinite(tick) or tick<last_tick:raise ValueError('non-monotone search clock')
        last_tick=tick
        if best_digest is None and event['kind']=='expand':best_digest=event['source']
        if event['kind']=='attempt':count+=1
        if (active is None and event['kind'] in ('select','expand')
                and count-last_count>=min_attempts and tick-last_seconds>=min_seconds):
            active={'cut_sequence':sequence,'cut_seconds':tick,'cut_attempts':count,
                'incumbent_cost':best,'incumbent_digest':best_digest,'last_improvement_seconds':last_seconds}
        if event['kind']=='incumbent':
            cost=event['cost']
            if type(cost) is not int or not 1<=cost<best:raise ValueError('invalid incumbent improvement')
            if active is not None and (best-cost)/before>=min_gain:
                result.append({**active,'breakthrough_sequence':sequence,'breakthrough_seconds':tick,
                    'breakthrough_attempts':count,'endpoint':event['child'],'endpoint_cost':cost,
                    'root_normalized_gain':(best-cost)/before})
            best=cost;best_digest=event['child'];last_count=count;last_seconds=tick;active=None
    return result


def mine(row, envelope, *, min_attempts=32, min_seconds=.05, min_gain=.02, maximum=2):
    require_train(row)
    if type(maximum) is not int or not 1<=maximum<=16:raise ValueError('bridge count bound')
    document=envelope['result'];log=document['stats'].get('decision_trace') or {}
    if document['strategy']!='b2':raise ValueError('bridge source must be unchanged B2')
    budget=Budget(**document['budget'])
    if budget.catalogue!='v3':raise ValueError('bridge action format requires v3')
    root=kernel.decode(row['expression_cbor']);origin=kernel.digest(root)
    if (document['source_digest']!=origin or document['complexity_before']!=kernel.ws.leaf_count(root)
            or not document['check']['accepted']):raise VerificationError('bridge source/check differs')
    original=kernel.conditions(root,budget)
    events=[]
    for i,event in enumerate(log.get('events',())):
        if event['sequence']!=i:break
        events.append(event)
    found=episodes(events,document['complexity_before'],min_attempts=min_attempts,min_seconds=min_seconds,min_gain=min_gain)
    attempts={};parents={};created={origin:-1};proposed={}
    for event in events:
        key=event['source'],event['action_id']
        if event['kind']=='proposal':proposed.setdefault(key,event['sequence'])
        if event['kind']=='attempt':attempts[key]=event
        if event['kind']=='result' and event['outcome']=='checked_child':
            attempt=attempts.get(key)
            if attempt and event['source'] in created and event['child'] not in created:
                parents[event['child']]=(event['source'],attempt,event)
                created[event['child']]=event['sequence']
    expressions={origin:root};typed={};checks={}
    audit_budget=replace(budget,seconds=30)

    def reconstruct(ident):
        if ident in expressions:return expressions[ident]
        source,attempt,result=parents[ident]
        before=reconstruct(source)
        action=Action(source,attempt['target'],attempt['operation'],ACTION_V3,
            ActionArguments(tuple(attempt['subset']),attempt['variable'],attempt['inner_op'],attempt['coeff_op']),
            domain_digest(before,original,audit_budget))
        if action.id!=attempt['action_id']:raise VerificationError('bridge action identity differs')
        after=execute(before,action,budget=audit_budget,conditions=original)
        if kernel.digest(after)!=ident:raise VerificationError('bridge step replay differs')
        check=verify(before,after,budget=audit_budget)
        if not check.accepted:raise VerificationError('bridge edge check disagrees')
        expressions[ident]=after;typed[ident]=action;checks[ident]=asdict(check)
        return after

    admitted=[];excluded=defaultdict(int)
    for episode in sorted(found,key=lambda e:(-e['root_normalized_gain'],e['cut_sequence'])):
        if len(admitted)>=maximum:break
        endpoint=episode['endpoint'];path=[];at=endpoint
        while at!=origin and at in parents:
            path.append(at);at=parents[at][0]
        if at!=origin:excluded['missing_path']+=1;continue
        path.reverse()
        crossing=next((i for i,child in enumerate(path) if parents[child][1]['sequence']>episode['cut_sequence']),None)
        if crossing is None:excluded['in_flight_breakthrough']+=1;continue
        child=path[crossing];source,attempt,_=parents[child]
        if (created.get(source,float('inf'))>episode['cut_sequence']
                or proposed.get((source,attempt['action_id']),float('inf'))>episode['cut_sequence']):
            excluded['source_or_action_not_available_at_plateau']+=1;continue
        end=reconstruct(endpoint);decision=expressions[source]
        final=verify(root,end,budget=audit_budget)
        if not final.accepted or kernel.ws.leaf_count(end)!=episode['endpoint_cost']:
            raise VerificationError('bridge endpoint check differs')
        conditions={c['digest']:c for c in (*row.get('conditions',()),*original,*kernel.conditions(decision,audit_budget))}
        conditions=tuple(conditions[k] for k in sorted(conditions))
        suffix=[]
        for ident in path[crossing:]:
            parent=parents[ident][0];action=replace(typed[ident],domain_digest=domain_digest(expressions[parent],conditions,audit_budget))
            suffix.append({'action':action.to_dict(),'after':ident})
        costs=[kernel.ws.leaf_count(expressions[s]) for s in (source,*path[crossing:])]
        route_id=digest_json([VERSION,row['id'],source,endpoint,[s['action']['id'] for s in suffix]])
        prefix=[{'action':typed[c].to_dict(),'after':c} for c in path[:crossing]]
        teacher={**row,'id':route_id,'expression_cbor':kernel.encode(decision),'conditions':conditions,
            'teacher_continuation':suffix,'provenance':{**row['provenance'],'source':'b2_plateau_bridge',
                'source_root_id':row['id'],'plateau':episode,'student_segments':[
                    {'source_digest':origin,'conditions':original,'budget':asdict(budget),'trace':prefix}],
                'temporary_growth':any(b>a for a,b in zip(costs,costs[1:])),
                'teacher_scope':'best-known checked continuation; timing-selected TRAIN observation',
                'new_independent_ancestry':False}}
        admitted.append({'id':route_id,'episode':episode,'decision_source':source,'teacher_row':teacher,
            'bridge_steps':len(suffix),'prefix_steps':crossing,'costs':costs,
            'decision_is_incumbent':source==episode['incumbent_digest'],
            'checks':{'endpoint':asdict(final),'edges':[checks[c] for c in path]},
            'unknown_alternatives_masked':True})
    return {'schema':VERSION,'case':row['id'],'component':row['component'],'episodes':len(found),
        'bridges':admitted,'excluded':dict(excluded),'complete_trace_prefix':len(events),
        'trace_omitted':log.get('omitted_events'),'timing_dependent_selection':True,
        'independent_ancestry_added':0,'evaluation_only_content_used':False}
