"""Matched sibling teachers, original contrasts, and existing train graph views.

SQLite/CBOR are the expression store; derived tensors contain features only.
Unknown continuations stay censored. A deterministic action budget is identical
for all siblings; elapsed-time truncation is recorded and excluded from ranking.
"""
from dataclasses import asdict,replace
import base64
import json
import multiprocessing
from pathlib import Path
import time
import numpy as np
from .. import kernel
from ..contracts import Budget,Action,ActionArguments,ACTION_V2,ACTION_V3
from ..actions import execute,StateCache,domain_digest
from ..errors import ResourceLimit,VerificationError
from ..garden.store import GardenStore
from ..garden.checking import EndpointChecker,check_modular
from ..serialization import digest_json,load_json
from ..search.native import native_limits,from_raw_action
from .arithmetic import Encoder,DIM,VERSION as FEATURES,contract
from .checkpoint import atomic,sha,write_tensors,read_tensors,unique_pairs

VERSION='matched-controller-data/2'
DEFAULT=Budget(catalogue='v2',seconds=10,max_actions=32,max_states=64,max_depth=4,max_candidates=4,max_subsets=4,max_terms=20000)


class InconclusiveCheck(ResourceLimit):
    """A required independent check could not establish agreement."""


def _modular(before,after,identity,budget):
    try:return check_modular(before,after,identity,budget)
    except VerificationError as error:
        if 'inconclusive' in str(error):raise InconclusiveCheck(str(error)) from error
        raise


def _manifest(path):
    path=Path(path)
    if path.is_symlink() or path.stat().st_size>128<<20:raise ValueError('dataset manifest bound/path')
    return json.loads(path.read_text(),object_pairs_hook=unique_pairs)


def _legacy_contrast_seeds(count=200):
    if type(count) is not int or not 1<=count<=10000:raise ValueError('contrast count bound')
    # Both sides of every contrast share ancestry. None are external expressions.
    for i in range(count):
        group=i//2;side=i%2;a=2+group%5;b=3+group%7;k=2+group//5
        mechanism=group%5
        if mechanism==0:
            text=f'{a*a+side}*x^2+{2*a*b}*x*y+{b*b}*y^2+{k}'
        elif mechanism==1:
            text=f'((x+{k})^2-(y+{b})^2)/((x+{k})-(y+{b}))+{side}/(x+{k})'
        elif mechanism==2:
            text=f'{a}/(x+{k})+{b}/(x+{k+1})+{side+1}/(y+{k})'
        elif mechanism==3:
            text=f'{a}*(a*d+a*e+a*f+b*d+b*e+b*f+c*d+c*e+c*f)+{k}' if not side else f'{a}*(a*b+b*c+c*a+d*e+e*f+f*d+a*d+b*e+c*f)+{k}'
        else:
            text=f'({a}*x+{b})*(x+{k})+({a}*x+{b})*(y+{k+side})+{k}'
        yield {'id':digest_json([VERSION,'contrast',i]),'expression_cbor':kernel.encode(kernel.parse(text)),
               'component':f'original-contrast-mechanism-{mechanism}','split':'train',
               'provenance':{'source':'original_constructor','constructor_version':VERSION,'index':i,
                             'ancestry':f'contrast-{mechanism}','paired_group':group,'external_expression_used':False}}


CONSTRUCTOR='arithmetic-contrasts/2'


def contrast_seeds(count=200):
    if type(count) is not int or not 1<=count<=10000:raise ValueError('contrast count bound')
    for i in range(count):
        group=i//2;side=i%2;mechanism=group%5;a=2+(group//5)%5;b=3+(group//25)%7;k=2+group//5
        if mechanism==0:
            text=f'({a*a+side}*x^2+{2*a*b}*x*y+{b*b}*y^2)/(z+{k})'
        elif mechanism==3:
            polynomial='a*d+a*e+a*f+b*d+b*e+b*f+c*d+c*e+c*f' if not side else 'a*b+b*c+c*a+d*e+e*f+f*d+a*d+b*e+c*f'
            text=f'{a}*({polynomial})*(a+b+c+{k})'
        elif mechanism==1:text=f'((x+{k})^2-(y+{b})^2)/((x+{k})-(y+{b}))+{side}/(x+{k})'
        elif mechanism==2:text=f'{a}/(x+{k})+{b}/(x+{k+1})+{side+1}/(y+{k})'
        else:text=f'({a}*x+{b})*(x+{k})+({a}*x+{b})*(y+{k+side})+{k}'
        yield {'id':digest_json([CONSTRUCTOR,i]),'expression_cbor':kernel.encode(kernel.parse(text)),
               'component':f'original-contrast-mechanism-{mechanism}','split':'train',
               'provenance':{'source':'original_constructor','constructor_version':CONSTRUCTOR,'index':i,
                             'ancestry':f'contrast-{mechanism}','paired_group':group,'external_expression_used':False}}


def existing_trajectory_seeds(source,dataset,teachers,*,split='train',maximum=200):
    """Replay owned traces, preserving original partition and unresolved roots."""
    from .search_seed_teacher import read_export
    if split not in ('train','validation'):raise ValueError('test data unavailable to this adapter')
    rows,_,_=read_export(source);dataset=Path(dataset);m=_manifest(dataset/'dataset.json')
    body=dict(m);ident=body.pop('id')
    if digest_json(body)!=ident:raise ValueError('source dataset manifest checksum')
    roles={r['seed_id']:r for r in m['identity']['partition']['records']}
    teacher_manifest=load_json(Path(teachers)/'manifest.json');body=dict(teacher_manifest);ident=body.pop('id')
    if digest_json(body)!=ident:raise ValueError('teacher manifest checksum')
    hashes={r['seed_id']:r['sha256'] for r in teacher_manifest['files']};n=0
    # Round robin across ancestry components, then source seeds. Do not fill
    # a pilot entirely with correlated states from its first construction.
    groups={}
    for r in sorted(rows,key=lambda r:r['seed_id']):
        if roles[r['seed_id']]['split']==split:groups.setdefault(roles[r['seed_id']]['component'],[]).append(r)
    ordered=[group[i] for i in range(max(map(len,groups.values()),default=0)) for _,group in sorted(groups.items()) if i<len(group)]
    for row in ordered:
        role=roles[row['seed_id']]
        if role['split']!=split:continue
        state=kernel.decode(row['expression_cbor']);items={c['digest']:c for c in row['domain']['kernel_conditions']}
        for g in row['domain']['construction_divisors']:
            guard=kernel.decode(g['expression_cbor'])
            if kernel.digest(guard)!=g['digest']:raise VerificationError('construction guard digest differs')
            items[g['digest']]={'kind':'nonzero','digest':g['digest'],'expression':kernel.text(guard),'expression_cbor':g['expression_cbor']}
        conditions=tuple(items[k] for k in sorted(items))
        path=Path(teachers)/'cases'/f'{row["seed_id"]}.json'
        if row['seed_id'] not in hashes or sha(path)!=hashes[row['seed_id']]:raise ValueError('teacher record checksum')
        teacher=load_json(path)
        # Roots with no path are retained; no terminal stop label is inferred.
        selected={0}
        uphill=[i for i,s in enumerate(teacher.get('steps',())) if s.get('leaves_after',0)>s.get('leaves_before',0)]
        selected.update(uphill[:1]);selected.add(len(teacher.get('steps',()))//2)
        for step_index,raw in enumerate([None,*teacher.get('steps',())]):
            if raw is not None:
                state=execute(state,Action.from_dict(raw['action']),budget=replace(DEFAULT,max_nodes=400000,max_terms=400000,max_coefficient_bits=131072),conditions=row['domain']['kernel_conditions'])
                if kernel.digest(state)!=raw['after']:raise VerificationError('teacher replay changed')
            if step_index not in selected:continue
            yield {'id':digest_json([VERSION,row['id'],step_index,'construction-domain/1']),'expression_cbor':kernel.encode(state),
                   'component':role['component'],'split':split,'conditions':conditions,
                   'provenance':{'source_dataset':m['id'],'source_seed':row['id'],'domain_profile':'construction-and-visible/1','step':step_index,'teacher_sha256':hashes[row['seed_id']],
                       'source_directory':str(Path(source).resolve()),'dataset_directory':str(dataset.resolve()),'teacher_directory':str(Path(teachers).resolve())}}
            n+=1
            if n>=maximum:return


def student_seeds(source_rows,policy,*,maximum=60,budget=None):
    """Train-only visited failures; base mixture is retained by the caller."""
    from .controller import search
    budget=budget or replace(DEFAULT,catalogue=policy.manifest['trained_catalogue'],seconds=.2)
    if budget.catalogue!=policy.manifest['trained_catalogue'] or not 1<=maximum<=1024:raise ValueError('student checkpoint/catalogue or count differs')
    for row in source_rows:
        if row['split']!='train' or row.get('evaluation_only'):raise ValueError('student failure mining accepts train only')
        expr=kernel.decode(row['expression_cbor']);result=search(expr,model=policy,budget=budget)
        if result.fallback_reason:raise ValueError('student mining requires active compatible guidance: '+result.fallback_reason)
        state=expr
        for step in result.trace:
            state=execute(state,step.action,budget=result.budget,conditions=kernel.conditions(expr,result.budget))
        # Preserve no-improvement failures as well as visited incumbents.
        segments=list(row['provenance'].get('student_segments',()))
        if not segments and row['provenance'].get('student_trace') is not None:
            segments.append({'source_digest':row['provenance']['student_source_digest'],'budget':row['provenance']['student_budget'],'trace':row['provenance']['student_trace']})
        segments.append({'source_digest':kernel.digest(expr),'conditions':kernel.conditions(expr,result.budget),'budget':asdict(result.budget),'trace':[s.to_dict() for s in result.trace]})
        yield {**row,'id':digest_json([VERSION,'student',row['id'],kernel.digest(state)]),'expression_cbor':kernel.encode(state),
               'provenance':{**row['provenance'],'student_checkpoint':policy.manifest['id'],'student_stop':result.stop_reason,'student_source_digest':kernel.digest(expr),
                    'student_budget':asdict(result.budget),'student_segments':segments,'student_network_seconds':result.stats.network_seconds,'student_fallback':result.fallback_reason,'student_trace':[s.to_dict() for s in result.trace]}}
        maximum-=1
        if maximum<=0:return


def matched(row,*,budget=DEFAULT,panel_size=8,maximum=64):
    features,dimension=contract(budget.catalogue)
    if row['split'] not in ('train','validation') or (row.get('evaluation_only') and row.get('usage')!='evaluation'):
        raise ValueError('training/validation provenance or explicit evaluation usage required')
    if not 1<=panel_size<=32 or not 1<=maximum<=200:raise ValueError('teacher shape bound')
    if row.get('candidate_context') is not None or row.get('path_context') is not None:
        context=row.get('candidate_context') or row['path_context']
        budget=replace(budget,max_depth=min(budget.max_depth,context['remaining_depth']),
                       max_actions=min(budget.max_actions,context['remaining_actions']))
    expr=kernel.decode(row['expression_cbor']);items={c['digest']:c for c in (*row.get('conditions',()),*kernel.conditions(expr,budget))};conditions=tuple(items[k] for k in sorted(items))
    for c in conditions:
        guard=kernel.decode(c['expression_cbor'])
        if c['kind']!='nonzero' or kernel.digest(guard)!=c['digest'] or kernel.text(guard)!=c['expression'] or guard.context!=expr.context:
            raise VerificationError('invalid or cross-context domain condition')
    encoder=Encoder();prepared=encoder.prepare(expr,budget=budget);module=kernel.ws._core.neural
    # A frame has fixed conditions and limits. Retain owning expression keys;
    # do not hash large guard documents again for every edge/action.
    domains={};digests={};typed={}
    def digest(e):
        if e not in digests:digests[e]=kernel.digest(e)
        return digests[e]
    def action_from(raw):
        key=(raw['source'],raw['target'],raw['operation'],tuple(raw['subset']),raw['variable'],raw['inner_op'],raw['coeff_op'])
        if key not in typed:
            source=raw['source']
            if source not in domains:domains[source]=domain_digest(source,conditions,budget)
            arguments=ActionArguments(tuple(raw['subset']),digest(raw['variable']) if raw['variable'] is not None else '',raw['inner_op'],raw['coeff_op'])
            typed[key]=Action(digest(source),digest(raw['target']),raw['operation'],ACTION_V3 if budget.catalogue=='v3' else ACTION_V2,arguments,domains[source])
        return typed[key]
    from .frontier_context import enumerate_panel
    raw,complete=enumerate_panel(row,budget,expr=expr,conditions=conditions)
    teacher_steps=row.get('teacher_continuation',())
    expert=Action.from_dict(teacher_steps[0]['action']) if teacher_steps else None
    preferred=next((a for a in raw if action_from(a)==expert),None) if expert else None
    if expert and preferred is None:raise VerificationError('teacher root action outside configured catalogue/domain')
    # Stable operation-diverse panel, selected without inspecting outcomes.
    reference=raw[0] if raw else None
    raw=sorted(raw,key=lambda a:digest_json([row['id'],action_from(a).id]));chosen=[reference] if reference else [];ops={reference['operation']} if reference else set()
    for a in raw:
        if a['operation'] not in ops:chosen.append(a);ops.add(a['operation'])
        if len(chosen)>=panel_size:break
    for a in raw:
        if len(chosen)>=panel_size:break
        if a not in chosen:chosen.append(a)
    if preferred is not None and preferred not in chosen:
        # Preserve the reference where the panel permits; expert discovery is
        # offline, and all executed siblings retain identical work allowances.
        chosen=chosen[:max(0,panel_size-1)]+[preferred]
    chosen=chosen[:max(0,maximum-1)] if budget.max_actions and budget.max_depth else []
    if 'required_panel_actions' in row or 'panel_action_limit' in row:
        # Opt-in contrast panels retain a small set of observed first moves.
        # They receive identical unguided continuations, not supplied suffixes.
        if teacher_steps:raise ValueError('contrast panels cannot force teacher continuations')
        limit=row.get('panel_action_limit',panel_size)
        if type(limit) is not int or not 1<=limit<=min(panel_size,maximum-1):raise ValueError('contrast panel action limit')
        required=[Action.from_dict(a) for a in row.get('required_panel_actions',())]
        if len(set(required))!=len(required) or len(required)>limit:raise ValueError('duplicate or oversized contrast actions')
        live={action_from(a):a for a in raw}
        if any(a not in live for a in required):raise VerificationError('contrast action outside live catalogue/domain')
        selected=[live[a] for a in required]
        for candidate in chosen:
            if len(selected)>=limit:break
            if candidate not in selected:selected.append(candidate)
        chosen=selected if budget.max_actions and budget.max_depth else []
    per_branch_states=max(1,(maximum-1)//max(1,len(chosen)))
    continuation=replace(budget,max_actions=max(0,budget.max_actions-1),max_depth=max(0,budget.max_depth-1),max_states=min(budget.max_states,per_branch_states))
    actions=[action_from(a) for a in chosen]
    x=np.zeros((panel_size,dimension),np.float32);x[:len(actions)]=prepared.actions(actions,budget=budget,conditions=conditions)
    result={'x':x,'mask':np.zeros(panel_size,np.float32),'benefit':np.zeros(panel_size,np.float32),
            'steps':np.zeros(panel_size,np.float32),'ns2_benefit':np.zeros(panel_size,np.float32),'log_seconds':np.zeros(panel_size,np.float32),
            'cost_mask':np.zeros(panel_size,np.float32),'censored':np.zeros(panel_size,np.float32),
            'semantic_left':prepared.local[expr].vector.copy(),'semantic_right':prepared.local[expr].vector.copy(),
            'semantic_equal':np.array(1,np.float32),'semantic_mask':np.array(0,np.float32)}
    from .multistep import GuardedChecker
    guards=[kernel.decode(c['expression_cbor']) for c in conditions if c['kind']=='nonzero']
    checker=GuardedChecker(expr,guards,budget);scale=kernel.ws.leaf_count(expr)
    nodes={};edges={};attempts=[];observations=[]
    def node(e):
        items={c['digest']:c for c in (*conditions,*kernel.conditions(e,budget))};domain=tuple(items[k] for k in sorted(items))
        identity=digest_json({'expression':kernel.digest(e),'conditions':domain,'schema':'garden-state/1'})
        if identity not in nodes:
            nodes[identity]={'id':identity,'cbor':kernel.encode(e),'conditions':domain,'cost':kernel.ws.leaf_count(e),'form':0,'check':_guarded_check(checker,e,len(guards))}
        return identity
    root=node(expr)
    family=digest_json([VERSION,row['component'],row['id'],conditions,asdict(budget),panel_size,maximum])
    def edge(source,target,action,seconds):
        source_id,target_id=node(source),node(target)
        key=digest_json({'family':family,'source':source_id,'action':action.id,'target':target_id})
        edges[key]={'id':key,'source':source_id,'target':target_id,'action':action.to_dict(),'exact':True,
            'modular':_modular(source,target,key,budget),'seconds':seconds,'output_nodes':int(kernel.node_stats(target)[0])}
        return key
    for i,a in enumerate(chosen):
        # A fresh session for each sibling prevents asymmetric result-cache reuse.
        branch=module.Session()
        if row.get('proposal_profile','legacy')!='legacy':branch.search_profile(row['proposal_profile'],512)
        tick=time.monotonic();child=None
        try:
            with kernel.ws.time_limit(budget.seconds):
                child=branch.apply(expr,a['target'],a['operation'],native_limits(budget),a['subset'],a['variable'],a['inner_op'],a['coeff_op'])
            elapsed=time.monotonic()-tick;result['cost_mask'][i]=1;result['log_seconds'][i]=np.log2(max(elapsed,1e-6))
            if elapsed>budget.seconds:raise ResourceLimit('first-action wall overrun')
            edge(expr,child,actions[i],elapsed)
            remaining=replace(continuation,seconds=max(0.,budget.seconds-(time.monotonic()-tick)))
            if expert is not None and actions[i]==expert:
                if kernel.digest(child)!=teacher_steps[0]['after']:raise VerificationError('teacher selected action endpoint differs')
                from .teacher_continuations import guided_graph
                graph=guided_graph(branch,child,teacher_steps[1:],budget=remaining,maximum=per_branch_states,conditions=conditions)
            else:graph=branch.graph(child,native_limits(remaining),per_branch_states,'best_first')
            depths={0:0};best=kernel.ws.leaf_count(child);best_steps=1;best_q=best/scale+.01
            for j,e in enumerate(graph['nodes']):node(e)
            for e in graph['edges']:
                before,after=graph['nodes'][e['source_index']],graph['nodes'][e['target_index']]
                action=action_from(e);edge(before,after,action,e['seconds'])
                # Shortest discovered distances are labels in this bounded graph.
            for _ in graph['nodes']:
                changed=False
                for e in graph['edges']:
                    s,t=e['source_index'],e['target_index']
                    if s in depths and depths.get(t,10**9)>depths[s]+1:depths[t]=depths[s]+1;changed=True
                if not changed:break
            for j,e in enumerate(graph['nodes']):
                if j not in depths:continue
                leaves=kernel.ws.leaf_count(e);steps=1+depths[j];q=leaves/scale+.01*steps
                best_q=min(best_q,q)
                if (leaves,steps)<(best,best_steps):best,best_steps=leaves,steps
            for attempt in graph['attempts']:
                attempts.append({'source':node(graph['nodes'][attempt['source_index']]),'action':action_from(attempt).to_dict(),
                    'seconds':attempt['seconds'],'status':attempt['status'],'output_nodes':attempt['output_nodes']})
            timing=graph['timing_dependent'];result['mask'][i]=not timing
            result['benefit'][i]=1-best/scale;result['steps'][i]=best_steps;result['ns2_benefit'][i]=1-best_q
            observations.append({'action':actions[i].to_dict(),'status':'timing_censored' if timing else 'checked',
                'continuation_budget':asdict(continuation),'total_branch_budget':asdict(budget),'nodes':len(graph['nodes']),'best_leaves':best,'steps':best_steps,
                'selected_action_seconds':elapsed,'selected_output_nodes':int(kernel.node_stats(child)[0]),'complete':graph['complete'],'timing_dependent':timing,'coverage':'best_known',
                'guided_actions':graph.get('guided_actions',0),'offline_teacher_proposed':expert is not None and actions[i]==expert})
            if child!=expr and not result['semantic_mask']:
                result['semantic_right']=encoder.prepare(child,budget=budget).local[child].vector.copy();result['semantic_mask']=np.array(1,np.float32)
        except VerificationError:raise
        except (ResourceLimit,kernel.ws.errors.TimeBudgetExceeded,*kernel.operation_error_types(),ValueError) as error:
            if isinstance(error,InconclusiveCheck):raise
            elapsed=time.monotonic()-tick;timeout=isinstance(error,kernel.ws.errors.TimeBudgetExceeded) or 'wall' in str(error)
            if timeout and not result['cost_mask'][i]:result['cost_mask'][i]=result['censored'][i]=1;result['log_seconds'][i]=np.log2(max(elapsed,1e-6))
            observations.append({'action':actions[i].to_dict(),'status':'unresolved','reason':str(error),'seconds':elapsed,'timeout':timeout})
        attempts.append({'source':root,'action':actions[i].to_dict(),'seconds':float(2**result['log_seconds'][i]) if result['cost_mask'][i] else time.monotonic()-tick,
                         'status':'wall_time_overrun' if result['censored'][i] or result['cost_mask'][i] and 2**float(result['log_seconds'][i])>budget.seconds else 'exact' if child is not None else 'unresolved','output_nodes':int(kernel.node_stats(child)[0]) if child is not None else -1})
    if int(row['id'][:8],16)%2:
        # Independent separating witness, not a fabricated equality edge.
        from ..check import evaluate_fraction
        negative=expr+1;point,expected=checker.points[0]
        if evaluate_fraction(negative,point,budget=budget)==expected:raise VerificationError('negative witness failed')
        result['semantic_right']=encoder.prepare(negative,budget=budget).local[negative].vector.copy()
        result['semantic_equal']=np.array(0,np.float32);result['semantic_mask']=np.array(1,np.float32)
    graph_record={'family':{'id':family,'template':str(row['component']),'split':row['split'],
        'canonical':kernel.digest(kernel.canonical_rational(expr)),
        'provenance':{**row['provenance'],'version':VERSION,'component':row['component'],'seed_id':row['id'],'conditions':conditions,'budget':asdict(budget),'root_digest':kernel.digest(expr)}},
        'nodes':list(nodes.values()),'edges':list(edges.values()),'attempts':attempts,'root':root,'complete':False}
    metadata={'id':row['id'],'component':row['component'],'split':row['split'],'root':root,'family':family,
              'provenance':row['provenance'],'actions':[a.to_dict() for a in actions],'observations':observations,'catalogue_complete':complete,
              'policy_labels':'matched finite-budget feasible endpoints; alternatives not proven bad','graph_complete':False}
    if row.get('evaluation_only'):metadata.update(evaluation_only=True,usage='evaluation')
    if row.get('candidate_context') is not None:
        metadata['candidate_context']=row['candidate_context']
    if row.get('proposal_profile') is not None:metadata['proposal_profile']=row['proposal_profile']
    if row.get('path_context') is not None:metadata['path_context']=row['path_context']
    if 'required_panel_actions' in row or 'panel_action_limit' in row:
        metadata['contrast_panel']={'required_actions':row.get('required_panel_actions',()),
            'action_limit':row.get('panel_action_limit',panel_size),'continuations':'identical unguided bounded B2',
            'padding_masked':panel_size-len(chosen)}
    return result,metadata,graph_record


def prepare(rows,output,*,budget=DEFAULT,panel_size=8,maximum=64,seconds=3500,workers=8,garden_directory=None):
    if not 0<seconds<=3600 or not 1<=workers<=8:raise ValueError('one-hour/eight-worker job bound')
    from ..search.native import available
    if not available():raise RuntimeError('matched teachers require WOLFSYMB_WITH_NEURAL=ON')
    output=Path(output);output.mkdir(parents=True,exist_ok=True);started=time.monotonic();rows=list(rows)
    if (output/'dataset.json').exists() and not (output/'identity.json').exists():raise FileExistsError('frozen derived view; use a new output directory')
    if len({r['id'] for r in rows})!=len(rows):raise ValueError('duplicate source rows')
    evaluation=any(r.get('evaluation_only') for r in rows)
    if evaluation and not all(r.get('evaluation_only') is True and r.get('usage')=='evaluation' for r in rows):
        raise ValueError('evaluation-only teachers require a separate evaluation dataset')
    components={}
    for r in rows:
        previous=components.setdefault(r['component'],r['split'])
        if previous!=r['split']:raise ValueError('ancestry crosses partitions')
    identity={'schema':VERSION,'features':contract(budget.catalogue)[0],'inputs':digest_json(rows),'kernel':kernel.provenance(),
              'budget':asdict(budget),'budget_accounting':'selected-and-continuation/1','panel_size':panel_size,'maximum':maximum,'source_sha256':sha(Path(__file__)),'garden_directory':str(Path(garden_directory).resolve()) if garden_directory else None}
    pin=output/'identity.json'
    if pin.exists() and load_json(pin)!=identity:raise ValueError('resume identity differs')
    if (output/'dataset.json').exists():
        _,frozen=load(output,allow_evaluation=evaluation)
        if frozen['identity']!=identity:raise ValueError('frozen dataset identity differs')
        return frozen
    atomic(pin,(json.dumps(identity,indent=2)+'\n').encode())
    atomic(output/'sources'/f'{identity["source_sha256"]}.py',Path(__file__).read_bytes())
    cases=[]
    with GardenStore(garden_directory or output/'garden') as store:
        if store.summary()['quarantined']:raise VerificationError('quarantine blocks dataset')
        for row,computed in _jobs(rows,output,budget,panel_size,maximum,workers,seconds,started):
            path=output/'cases'/f'{row["id"]}.json'
            if path.exists():cases.append(load_json(path));continue
            if time.monotonic()-started>=seconds:return {'status':'checkpointed','completed':len(cases),'total':len(rows)}
            try:
                if 'verification_error' in computed:raise VerificationError(computed['verification_error'])
                if 'unresolved' in computed:raise ResourceLimit(computed['unresolved'])
                arrays,metadata,graph=computed['result']
            except VerificationError as e:
                store.quarantine(row['id'],identity,str(e));raise
            except (ResourceLimit,kernel.ws.errors.TimeBudgetExceeded) as e:
                metadata={'id':row['id'],'split':row['split'],'component':row['component'],'unresolved':str(e),
                          'provenance':row['provenance'],'teacher_cpu_seconds':computed.get('teacher_cpu_seconds',0),
                          'teacher_wall_seconds':computed.get('teacher_wall_seconds',0)}
                if evaluation:metadata.update(evaluation_only=True,usage='evaluation')
                atomic(path,json.dumps(metadata).encode());cases.append(metadata);continue
            _domain_slot(store,graph)
            admitted=store.admit(graph)
            if not admitted:
                try:actual=extend_record(store,graph)
                except InconclusiveCheck as e:actual=None;metadata['unresolved']=str(e)
                except VerificationError as e:
                    old=store.db.execute('SELECT id FROM families WHERE canonical=?',(graph['family']['canonical'],)).fetchone()
                    affected=old[0] if old else graph['family']['id'];store.quarantine(affected,identity,str(e));raise
                if actual:
                    admitted=True;metadata['family']=actual;metadata['extension']=True
            # Exact canonical duplicates keep one expression graph, no duplicated tensors.
            if not admitted:
                if 'unresolved' not in metadata:metadata['duplicate']=True
            else:
                tensor=output/'cases'/f'{row["id"]}.safetensors';write_tensors(tensor,arrays)
                metadata['tensors']={'sha256':sha(tensor),'shapes':{k:list(v.shape) for k,v in arrays.items()}}
            atomic(path,(json.dumps(metadata)+'\n').encode());cases.append(metadata)
            print(json.dumps({'prepared':len(cases),'total':len(rows),'checked':int(arrays['mask'].sum())}),flush=True)
        summary=store.summary()
    cases.sort(key=lambda r:r['id'])
    if len(cases)!=len(rows):return {'status':'checkpointed','completed':len(cases),'total':len(rows)}
    manifest={'schema':VERSION,'identity':identity,'cases':cases,'garden':summary,'frozen_test_opened':False,
              'promotion_ready':False,'source_rows_count':len(rows),'garden_directory':str(Path(garden_directory).resolve()) if garden_directory else str((output/'garden').resolve()),'seconds':time.monotonic()-started}
    if evaluation:manifest.update(evaluation_only=True,usage='evaluation')
    manifest['id']=digest_json(manifest);atomic(output/'dataset.json',(json.dumps(manifest,indent=2)+'\n').encode());return manifest


def load(directory,*,allow_legacy=False,require_clean_teacher=False,allow_evaluation=False):
    directory=Path(directory);manifest=_manifest(directory/'dataset.json');body=dict(manifest);ident=body.pop('id')
    if digest_json(body)!=ident or manifest['schema']!=VERSION or manifest['identity']['features'] not in ({FEATURES,'arithmetic-relations/2','arithmetic-relations/3'} if allow_legacy else {FEATURES,contract('v3')[0]}):raise ValueError('dataset identity differs')
    if not allow_evaluation and (manifest.get('evaluation_only') or any(r.get('evaluation_only') or
            r.get('provenance',{}).get('evaluation_only') for r in manifest['cases'])):
        raise ValueError('evaluation-only data cannot enter a training loader')
    splits={'train':[],'validation':[]};owners={}
    for row in manifest['cases']:
        if row['split'] not in splits or owners.setdefault(row['component'],row['split'])!=row['split']:raise ValueError('dataset ancestry split')
        if require_clean_teacher or 'teacher_lineage' in row.get('provenance',{}):
            from .teacher_lineage import validate_case as validate_lineage
            validate_lineage(row,require_clean=require_clean_teacher)
        if 'tensors' not in row:continue
        if len(row['id'])!=64 or any(c not in '0123456789abcdef' for c in row['id']):raise ValueError('case path identity')
        path=Path(row.get('artifact_directory',directory))/'cases'/f'{row["id"]}.safetensors'
        if sha(path)!=row['tensors']['sha256']:raise ValueError('case checksum')
        arrays=read_tensors(path,row['tensors']['shapes'])
        if row.get('route_bounds_schema') is not None:
            from .route_bounds import validate_case
            validate_case(row,Path(row.get('artifact_directory',directory)),arrays)
        from .witness_floors import from_case
        arrays.update(from_case(row,arrays))
        reference=next((i for i,a in enumerate(row['actions']) if a['operation']=='factor' and a['target']==a['source']),None)
        known=reference is not None and bool(arrays['mask'][reference])
        arrays['reference_gain']=np.array(arrays['benefit'][reference] if known else 0,np.float32)
        arrays['reference_known']=np.array(known,np.float32)
        splits[row['split']].append(arrays)
    data={s:{k:np.stack([r[k] for r in rows]) for k in rows[0]} for s,rows in splits.items() if rows}
    return data,manifest


def _worker(args):
    row,budget,panel,maximum=args;kernel.ws.set_threads(1)
    cpu=time.process_time();wall=time.monotonic()
    try:
        with kernel.ws.time_limit(120):
            arrays,metadata,graph=matched(row,budget=Budget(**budget),panel_size=panel,maximum=maximum)
        metadata['teacher_cpu_seconds']=time.process_time()-cpu
        metadata['teacher_wall_seconds']=time.monotonic()-wall
        return {'result':(arrays,metadata,graph)}
    except VerificationError as e:return {'verification_error':str(e)}
    except (ResourceLimit,kernel.ws.errors.TimeBudgetExceeded,*kernel.operation_error_types()) as e:
        return {'unresolved':str(e),'teacher_cpu_seconds':time.process_time()-cpu,'teacher_wall_seconds':time.monotonic()-wall}
    except Exception as e:return {'verification_error':f'{type(e).__name__}: {e}'}


def _jobs(rows,output,budget,panel,maximum,workers,seconds,started):
    pending=[]
    for row in rows:
        if (output/'cases'/f'{row["id"]}.json').exists():yield row,None
        else:pending.append(row)
    arguments=[(r,asdict(budget),panel,maximum) for r in pending]
    if workers==1:
        for row,arg in zip(pending,arguments):
            if time.monotonic()-started>=seconds:return
            yield row,_worker(arg)
    else:
        with multiprocessing.get_context('spawn').Pool(workers) as pool:
            results=pool.imap(_worker,arguments)
            for row in pending:
                try:result=results.next(timeout=max(0.,seconds-(time.monotonic()-started)))
                except multiprocessing.TimeoutError:return
                yield row,result


def audit_family(store,family,provenance,deadline=None):
    """Replay this registered derived view; do not trust stored check strings."""
    if provenance.get('version')!=VERSION:raise ValueError('unknown controller provenance')
    budget=Budget(**provenance['budget']);rows=store.db.execute('SELECT id,blob,domain,cost,form,check_json FROM nodes WHERE id IN (SELECT source FROM edges WHERE family=? UNION SELECT target FROM edges WHERE family=? UNION SELECT root FROM seeds WHERE family=?)',(family,family,family)).fetchall()
    exprs={};domains={}
    for ident,blob,domain,cost,form,check in rows:
        if deadline:deadline()
        expr=kernel.decode(base64.b64encode(store.read_blob(blob)).decode());conditions=json.loads(domain)
        if digest_json({'expression':kernel.digest(expr),'conditions':conditions,'schema':'garden-state/1'})!=ident or kernel.ws.leaf_count(expr)!=cost:
            raise VerificationError('controller node metadata mismatch')
        if json.loads(check).get('form_status')!='not_evaluated':raise VerificationError('unknown form admission')
        exprs[ident]=expr;domains[ident]=conditions
    root=store.db.execute('SELECT root FROM seeds WHERE family=?',(family,)).fetchone()[0]
    if kernel.digest(exprs[root])!=provenance['root_digest']:raise VerificationError('root provenance differs')
    if provenance.get('source')=='original_constructor':
        from itertools import islice
        from . import reversible,inverse_seeds
        from ..data import owned_curriculum,owned_extensions
        if provenance['constructor_version']==reversible.VERSION:regenerated=reversible.regenerate(provenance)
        elif provenance['constructor_version']==owned_curriculum.VERSION:regenerated=owned_curriculum.regenerate(provenance)
        elif provenance['constructor_version']==owned_extensions.VERSION:regenerated=owned_extensions.regenerate(provenance)
        elif provenance['constructor_version']==inverse_seeds.VERSION:regenerated=inverse_seeds.regenerate(provenance)
        else:
            if provenance['constructor_version'] not in (VERSION,CONSTRUCTOR):raise VerificationError('unregistered original constructor version')
            factory=_legacy_contrast_seeds if provenance['constructor_version']==VERSION else contrast_seeds
            regenerated=next(islice(factory(provenance['index']+1),provenance['index'],None))
        if not provenance.get('student_trace') and not provenance.get('student_segments') and kernel.decode(regenerated['expression_cbor'])!=exprs[root]:raise VerificationError('contrast regeneration differs')
    else:
        if 'source_dataset' not in provenance or 'source_seed' not in provenance:raise VerificationError('unregistered origin')
        from .search_seed_teacher import read_export
        source_rows,_,_=read_export(provenance['source_directory'])
        source=next((r for r in source_rows if r['id']==provenance['source_seed']),None)
        if source is None:raise VerificationError('unknown original seed')
        original=_manifest(Path(provenance['dataset_directory'])/'dataset.json');body=dict(original);ident=body.pop('id')
        if digest_json(body)!=ident or ident!=provenance['source_dataset']:raise VerificationError('source dataset checksum')
        role=next(r for r in original['identity']['partition']['records'] if r['id']==source['id'])
        actual_split=store.db.execute('SELECT split FROM families WHERE id=?',(family,)).fetchone()[0]
        if role['split']!=actual_split or role['component']!=provenance['component']:raise VerificationError('original ancestry partition differs')
        teacher_path=Path(provenance['teacher_directory'])/'cases'/f'{source["seed_id"]}.json'
        if sha(teacher_path)!=provenance['teacher_sha256']:raise VerificationError('original teacher checksum')
        from ..data.search_seed_families import candidate
        regenerated,construction=candidate(source['family'],source['constructor']['key'])['build']()
        if set(construction.guards)!={g['digest'] for g in source['domain']['construction_divisors']}:raise VerificationError('construction guards differ')
        if provenance.get('domain_profile')=='construction-and-visible/1' and not {g['digest'] for g in source['domain']['construction_divisors']}<={c['digest'] for c in provenance['conditions']}:raise VerificationError('construction guards lost')
        if kernel.encode(regenerated)!=source['expression_cbor']:raise VerificationError('original seed regeneration differs')
        teacher=load_json(teacher_path);limits=replace(budget,max_nodes=400000,max_terms=400000,max_coefficient_bits=131072)
        for raw in teacher.get('steps',())[:provenance['step']]:
            regenerated=execute(regenerated,Action.from_dict(raw['action']),budget=limits,conditions=source['domain']['kernel_conditions'])
            if kernel.digest(regenerated)!=raw['after']:raise VerificationError('original trajectory differs')
    if provenance.get('student_segments'):
        if provenance.get('source')=='original_constructor':regenerated=kernel.decode(regenerated['expression_cbor'])
        for segment in provenance['student_segments']:
            if kernel.digest(regenerated)!=segment['source_digest']:raise VerificationError('student segment source differs')
            limits=Budget(**segment['budget']);initial=tuple(segment.get('conditions',kernel.conditions(regenerated,limits)))
            for raw in segment['trace']:
                regenerated=execute(regenerated,Action.from_dict(raw['action']),budget=limits,conditions=initial)
                if kernel.digest(regenerated)!=raw['after']:raise VerificationError('student segment replay differs')
        if regenerated!=exprs[root]:raise VerificationError('student endpoint differs')
    elif provenance.get('student_trace') is not None:
        if provenance.get('source')=='original_constructor':regenerated=kernel.decode(regenerated['expression_cbor'])
        if kernel.digest(regenerated)!=provenance['student_source_digest']:raise VerificationError('student source differs')
        initial=kernel.conditions(regenerated,budget)
        for raw in provenance['student_trace']:
            regenerated=execute(regenerated,Action.from_dict(raw['action']),budget=Budget(**provenance['student_budget']),conditions=initial)
            if kernel.digest(regenerated)!=raw['after']:raise VerificationError('student trace differs')
        if regenerated!=exprs[root]:raise VerificationError('student endpoint differs')
    elif provenance.get('source')!='original_constructor' and regenerated!=exprs[root]:raise VerificationError('derived state differs from owned trajectory')
    from .multistep import GuardedChecker
    canonical=kernel.digest(kernel.canonical_rational(exprs[root]));slot=store.db.execute('SELECT canonical FROM families WHERE id=?',(family,)).fetchone()[0]
    if slot not in (canonical,digest_json({'rational_function':canonical,'conditions':provenance['conditions']})):raise VerificationError('canonical/domain family slot differs')
    for ident,expr in exprs.items():
        expected={c['digest']:c for c in (*provenance['conditions'],*kernel.conditions(expr,budget))}
        actual={c['digest']:c for c in domains[ident]}
        if len(actual)!=len(domains[ident]) or domains[ident]!=[actual[k] for k in sorted(actual)] or any(actual.get(k)!=v for k,v in expected.items()):raise VerificationError('domain metadata differs')
        guards=[]
        for c in actual.values():
            guard=kernel.decode(c['expression_cbor'])
            if c['kind']!='nonzero' or kernel.digest(guard)!=c['digest'] or kernel.text(guard)!=c['expression'] or guard.context!=expr.context:raise VerificationError('invalid domain guard')
            guards.append(guard)
        # A reused query can carry more constraints than its family's original
        # root. Check this node on its own recorded domain, never a weaker one.
        try:GuardedChecker(exprs[root],guards,budget,point_count=8).check(expr)
        except ResourceLimit:
            # Required evidence is eight independent defined evaluations. Only
            # pay for a larger fallback pool when those eight are inconclusive.
            GuardedChecker(exprs[root],guards,budget,point_count=32).check(expr)
    replayed=0;forward={};memo=StateCache(budget)
    for eid,source,target,raw,exact,modular in store.db.execute('SELECT id,source,target,action,exact,modular FROM edges WHERE family=?',(family,)):
        if deadline:deadline()
        action=Action.from_dict(json.loads(raw));child=execute(exprs[source],action,budget=budget,memo=memo,conditions=domains[source])
        if child!=exprs[target] or exact!=1 or eid!=digest_json({'family':family,'source':source,'action':action.id,'target':target}):raise VerificationError('controller edge replay differs')
        if _modular(exprs[source],child,eid,budget)!=json.loads(modular):raise VerificationError('modular metadata differs')
        allowed={c['digest']:c for c in (*domains[source],*kernel.conditions(child,budget))}
        if any(allowed.get(c['digest'])!=c for c in domains[target]):raise VerificationError('edge introduced an unaccounted domain guard')
        forward.setdefault(source,set()).add(target);replayed+=1
    reached={root};pending=[root]
    while pending:
        for child in forward.get(pending.pop(),()):
            if child not in reached:reached.add(child);pending.append(child)
    if reached!=set(exprs):raise VerificationError('unreachable graph states')
    return replayed


def reserve(rows,corpora=(),*,seconds_per_key=3):
    """Read frozen key columns only; exclude unresolved or conflicting train groups.

    Exact scalar-symbol permutation keys support up to six variables here. They
    are leakage checks, not online features or equality certificates.
    """
    import sqlite3,itertools
    from ..data.benchmark_v1 import renaming_fingerprint
    held_digest=set();held_keys=set();receipts=[]
    for directory in map(Path,corpora):
        with sqlite3.connect(f'file:{directory/"corpus.sqlite"}?mode=ro',uri=True) as db:
            keys=db.execute("SELECT digest,fingerprint FROM tasks WHERE split!='train'").fetchall()
        held_digest.update(d for d,k in keys);held_keys.update(k for d,k in keys)
        receipts.append({'path':str(directory),'sha256':sha(directory/'corpus.sqlite'),'key_rows':len(keys)})
    rejected=[];keys={};bad=set();seen={}
    for row in rows:
        try:
            expr=kernel.decode(row['expression_cbor']);start=time.monotonic()
            with kernel.ws.time_limit(seconds_per_key):
                canonical=kernel.canonical_rational(expr);variables=kernel.symbols(canonical)
                if len(variables)<=4:key=renaming_fingerprint(expr,seconds=seconds_per_key)
                elif len(variables)<=6 and not any(v.assumptions for v in variables):
                    targets=kernel.ws.symbols(' '.join(f'wsnIso{i}' for i in range(len(variables))),context=expr.context)
                    orbit=[]
                    for permutation in itertools.permutations(targets):
                        if time.monotonic()-start>=seconds_per_key:raise ResourceLimit('renaming key time limit')
                        orbit.append(kernel.digest(kernel.canonical_rational(kernel.ws.substitute(canonical,dict(zip(variables,permutation))))))
                    key=digest_json({'schema':'rational-renaming/1','orbit_min':min(orbit)})
                else:raise ResourceLimit('renaming key variable bound')
            canonical_key=kernel.digest(canonical);keys[row['id']]={'canonical':canonical_key,'renaming':key}
            if row['split']=='train' and variables and (kernel.digest(expr) in held_digest or key in held_keys):
                bad.add(row['component']);rejected.append({'id':row['id'],'reason':'reserved_key_overlap','component':row['component']})
            if variables:
                for kind,value in (('canonical',canonical_key),('renaming',key)):
                    old=seen.setdefault((kind,value),row)
                    if old['split']!=row['split']:
                        training=row if row['split']=='train' else old;bad.add(training['component'])
                        rejected.append({'id':training['id'],'reason':'cross_partition_equivalence','component':training['component']})
        except (ResourceLimit,ValueError,TimeoutError,kernel.ws.errors.TimeBudgetExceeded) as e:
            if row['split']=='train':bad.add(row['component'])
            rejected.append({'id':row['id'],'reason':'unresolved_key: '+str(e),'component':row['component']})
    result=[r for r in rows if r['component'] not in bad and r['id'] in keys]
    return result,{'schema':'controller-reservations/1','frozen_expression_shards_opened':False,'key_sources':receipts,
                   'excluded_components':sorted(bad),'rejections':rejected,'input_count':len(rows),'eligible_count':len(result),
                   'keys':keys,'limitations':['construction ancestry across new contrasts and all historical registries still requires review; no promotion claim']}


def index_labels(directory):
    """Backfill root-query labels into the same garden; tensors stay immutable."""
    directory=Path(directory);_,manifest=load(directory)
    config={'measure':'leaf_count','required_form':None,'label_version':'matched-budget/2','work_penalty':.01,
            'temperature':.05,'continuation_budget':manifest['identity']['budget']}
    goal=digest_json(config);count=0
    with GardenStore(manifest.get('garden_directory',directory/'garden')) as store:
        with store.db:
            store.db.execute('INSERT OR IGNORE INTO goals VALUES(?,?)',(goal,json.dumps(config,sort_keys=True)))
            for row in manifest['cases']:
                if 'tensors' not in row:continue
                arrays=read_tensors(Path(row.get('artifact_directory',directory))/'cases'/f'{row["id"]}.safetensors',row['tensors']['shapes'])
                local_config={**config,'continuation_budget':next((o.get('total_branch_budget',o['continuation_budget']) for o in row.get('observations',()) if 'continuation_budget' in o),manifest['identity']['budget']),**row.get('label_configuration',{})}
                goal=digest_json(local_config)
                store.db.execute('INSERT OR IGNORE INTO goals VALUES(?,?)',(goal,json.dumps(local_config,sort_keys=True)))
                q=1-arrays['ns2_benefit'];mask=arrays['mask'];weights=np.exp(-np.clip((q-q[mask>0].min())/.05,-80,80))*mask if mask.any() else mask
                weights/=max(float(weights.sum()),1e-20)
                query=digest_json({'family':row['family'],'source':row['root'],'goal':goal})
                store.db.execute('INSERT OR IGNORE INTO queries VALUES(?,?,?,?)',(query,row['family'],row['root'],goal))
                for i,action in enumerate(row['actions']):
                    store.db.execute('INSERT OR REPLACE INTO labels VALUES(?,?,?,?,?)',(query,json.dumps(action,sort_keys=True),
                        float(q[i]) if mask[i] else None,float(weights[i]) if mask[i] else None,'best_known' if mask[i] else 'unresolved'));count+=1
        return {'dataset_id':manifest['id'],'root_labels_indexed':count,'garden':store.summary()}


def extend_record(store,record):
    """Append checked branches to an existing reachable query, retaining ownership."""
    family=record['family'];existing=store.db.execute('SELECT id,split,provenance FROM families WHERE canonical=?',(family['canonical'],)).fetchone()
    if not existing:return None
    fid,split,provenance=existing;provenance=json.loads(provenance)
    if split!=family['split'] or provenance.get('component')!=family['provenance']['component']:return None
    root=record['root']
    reachable=store.db.execute('SELECT 1 FROM seeds WHERE family=? AND root=? UNION SELECT 1 FROM edges WHERE family=? AND (source=? OR target=?)',(fid,root,fid,root,root)).fetchone()
    if not reachable:return None
    expressions={n['id']:kernel.decode(n['cbor']) for n in record['nodes']};budget=Budget(**family['provenance']['budget'])
    with store.db:
        for n in record['nodes']:
            if n['check'].get('points',0)<8:raise VerificationError('unchecked extension endpoint')
            blob=store.blob(base64.b64decode(n['cbor'],validate=True))
            store.db.execute('INSERT OR IGNORE INTO nodes VALUES(?,?,?,?,?,?)',(n['id'],blob,json.dumps(n['conditions']),n['cost'],n['form'],json.dumps(n['check'])))
            store.db.execute('INSERT OR IGNORE INTO checks VALUES(?,?,?,?)',(n['id'],'independent_endpoint','passed',json.dumps(n['check'])))
        for e in record['edges']:
            if not e['exact']:raise VerificationError('unchecked extension edge')
            eid=digest_json({'family':fid,'source':e['source'],'action':e['action']['id'],'target':e['target']})
            modular=_modular(expressions[e['source']],expressions[e['target']],eid,budget)
            store.db.execute('INSERT OR IGNORE INTO edges VALUES(?,?,?,?,?,?,?,?,?)',(eid,fid,e['source'],e['target'],json.dumps(e['action']),1,json.dumps(modular),e['seconds'],e['output_nodes']))
            store.db.execute('INSERT OR IGNORE INTO checks VALUES(?,?,?,?)',(eid,'exact_kernel','passed','{"accepted":true}'))
            store.db.execute('INSERT OR IGNORE INTO checks VALUES(?,?,?,?)',(eid,'independent_modular',modular['status'],json.dumps(modular)))
        ordinal=store.db.execute('SELECT COALESCE(MAX(ordinal)+1,0) FROM attempts WHERE family=?',(fid,)).fetchone()[0]
        for i,a in enumerate(record['attempts']):
            store.db.execute('INSERT INTO attempts VALUES(?,?,?,?,?,?,?,?)',(fid,ordinal+i,a['source'],json.dumps(a['action']),a['seconds'],a['status'],a.get('output_nodes',-1),int('time' in a['status'].lower())))
    return fid


def augment(base_dataset,rows,output,*,base_cases=None,**kwargs):
    """New tensor view over one shared expression garden; base cases are references."""
    base_dataset=Path(base_dataset);_,base=load(base_dataset);rows=list(rows)
    owners={r['component']:r['split'] for r in base['cases']}
    for row in rows:
        if owners.setdefault(row['component'],row['split'])!=row['split']:raise ValueError('augmentation ancestry crosses base partitions')
    if (Path(output)/'dataset.json').exists():
        _,frozen=load(output)
        if frozen.get('base_dataset_id')!=base['id'] or frozen['identity']['inputs']!=digest_json(rows):raise FileExistsError('frozen augmentation differs; use a new output directory')
        return frozen
    result=prepare(rows,output,garden_directory=base.get('garden_directory',base_dataset/'garden'),**kwargs)
    if result.get('status')=='checkpointed':return result
    directory=Path(output);inherited=[{**r,'artifact_directory':str(Path(r.get('artifact_directory',base_dataset)).resolve())} for r in base['cases'] if base_cases is None or r['id'] in base_cases]
    seen={r['id'] for r in inherited}
    if seen & {r['id'] for r in result['cases']}:raise ValueError('augmentation identity overlap')
    result['cases']=[*inherited,*result['cases']];result['base_dataset_id']=base['id'];result['base_case_ids']=[r['id'] for r in inherited];result['shared_expression_store']=True
    result.pop('id',None);result['id']=digest_json(result)
    atomic(directory/'dataset.json',(json.dumps(result,indent=2)+'\n').encode());return result


def audit_semantics(directory):
    """Reconstruct auxiliary pairs from the garden; negatives need a witness."""
    from ..check import evaluate_fraction
    directory=Path(directory);_,manifest=load(directory);encoder=Encoder();counts={'equal':0,'separated':0,'masked':0}
    with GardenStore(manifest.get('garden_directory',directory/'garden')) as store:
        def expression(identity):
            blob=store.db.execute('SELECT blob FROM nodes WHERE id=?',(identity,)).fetchone()[0]
            return kernel.decode(base64.b64encode(store.read_blob(blob)).decode())
        for row in manifest['cases']:
            if 'tensors' not in row:continue
            path=Path(row.get('artifact_directory',directory))/'cases'/f'{row["id"]}.safetensors'
            arrays=read_tensors(path,row['tensors']['shapes']);expr=expression(row['root'])
            budget=replace(DEFAULT,max_nodes=400000,max_terms=400000,max_coefficient_bits=131072)
            left=encoder.prepare(expr,budget=budget).local[expr].vector
            if not np.array_equal(left,arrays['semantic_left']):raise VerificationError('semantic source features differ')
            if not arrays['semantic_mask']:counts['masked']+=1;continue
            if arrays['semantic_equal']:
                candidates=[t for t, in store.db.execute('SELECT DISTINCT target FROM edges WHERE family=? AND source=?',(row['family'],row['root'])) if t!=row['root']]
                if not any(np.array_equal(encoder.prepare(expression(t),budget=budget).local[expression(t)].vector,arrays['semantic_right']) for t in candidates):
                    store.quarantine(row['family'],{'stage':'semantic_audit'},'semantic equality pair missing checked edge')
                    raise VerificationError('semantic equality pair missing checked edge')
                counts['equal']+=1
            else:
                negative=expr+1;right=encoder.prepare(negative,budget=budget).local[negative].vector
                if not np.array_equal(right,arrays['semantic_right']):raise VerificationError('semantic negative features differ')
                from .multistep import GuardedChecker
                domain=json.loads(store.db.execute('SELECT domain FROM nodes WHERE id=?',(row['root'],)).fetchone()[0])
                checker=GuardedChecker(expr,[kernel.decode(c['expression_cbor']) for c in domain],budget);point,value=checker.points[0]
                if evaluate_fraction(negative,point,budget=budget)==value:raise VerificationError('semantic negative not separated')
                counts['separated']+=1
    return {'schema':'semantic-pair-audit/1','dataset_id':manifest['id'],'passed':True,'pairs':counts,'neural_equality_certificate':False}


def _guarded_check(checker,expr,count):
    try:checker.check(expr)
    except ResourceLimit as error:raise InconclusiveCheck(str(error)) from error
    return {'checker':'guarded-fraction/1','status':'passed','points':8,'guards':count,'form_status':'not_evaluated'}


def _domain_slot(store,record):
    family=record['family'];old=store.db.execute('SELECT id FROM families WHERE canonical=?',(family['canonical'],)).fetchone()
    if not old:return
    domain=store.db.execute('SELECT n.domain FROM seeds s JOIN nodes n ON n.id=s.root WHERE s.family=?',(old[0],)).fetchone()[0]
    if json.loads(domain)!=list(family['provenance']['conditions']):
        family['canonical']=digest_json({'rational_function':family['canonical'],'conditions':family['provenance']['conditions']})


def reencode_features(base_dataset,output):
    """Upgrade derived features only; no duplicate expressions or algebra calls."""
    base_dataset,output=Path(base_dataset),Path(output);_,base=load(base_dataset,allow_legacy=True)
    if (output/'dataset.json').exists():raise FileExistsError('feature view already frozen')
    cases=[];encoder=Encoder();budget=replace(DEFAULT,max_nodes=400000,max_terms=400000,max_coefficient_bits=131072)
    with GardenStore(base.get('garden_directory',base_dataset/'garden')) as store:
        for row in base['cases']:
            if 'tensors' not in row:continue
            blob=store.db.execute('SELECT blob FROM nodes WHERE id=?',(row['root'],)).fetchone()[0]
            expr=kernel.decode(base64.b64encode(store.read_blob(blob)).decode());prepared=encoder.prepare(expr,budget=budget)
            old=Path(row.get('artifact_directory',base_dataset))/'cases'/f'{row["id"]}.safetensors'
            if sha(old)!=row['tensors']['sha256']:raise ValueError('source tensor checksum')
            arrays=read_tensors(old,row['tensors']['shapes']);actions=[Action.from_dict(a) for a in row['actions']]
            x=np.zeros_like(arrays['x']);x[:len(actions)]=prepared.actions(actions,budget=budget);arrays['x']=x
            if not np.array_equal(prepared.local[expr].vector,arrays['semantic_left']):raise ValueError('semantic node format changed; pairs require re-encoding too')
            ident=digest_json([row['id'],FEATURES]);target=output/'cases'/f'{ident}.safetensors';write_tensors(target,arrays)
            case={**row,'id':ident,'source_case_id':row['id'],'artifact_directory':str(output.resolve()),
                  'tensors':{'sha256':sha(target),'shapes':{k:list(v.shape) for k,v in arrays.items()}}}
            atomic(output/'cases'/f'{ident}.json',(json.dumps(case)+'\n').encode());cases.append(case)
    result={**base,'cases':cases,'identity':{**base['identity'],'features':FEATURES,'derived_from':base['id'],
                'encoder_sha256':sha(Path(__file__).with_name('arithmetic.py'))},'base_dataset_id':base['id'],
            'feature_only_upgrade':True,'labels_reused_without_new_algebra_calls':True}
    result.pop('id',None);result['id']=digest_json(result)
    atomic(output/'dataset.json',(json.dumps(result,indent=2)+'\n').encode());return result


def rows_from_view(directory,*,split='train',fallback_rows=()):
    """Recover owned provenance after feature upgrades and student iterations."""
    directory=Path(directory);_,manifest=load(directory);fallback={r['id']:r for r in fallback_rows}
    with GardenStore(manifest.get('garden_directory',directory/'garden')) as store:
        for case in manifest['cases']:
            if case['split']!=split or 'tensors' not in case:continue
            node=store.db.execute('SELECT blob,domain FROM nodes WHERE id=?',(case['root'],)).fetchone()
            encoded=base64.b64encode(store.read_blob(node[0])).decode();original=fallback.get(case.get('source_case_id',case['id']))
            provenance=case.get('provenance') or (original['provenance'] if original else None)
            if provenance is None:raise ValueError('case origin unavailable; supply its original input rows')
            if original and original['expression_cbor']!=encoded:raise VerificationError('feature view source differs')
            yield {'id':case['id'],'expression_cbor':encoded,'conditions':tuple(json.loads(node[1])),
                   'component':case['component'],'split':split,'provenance':provenance}
