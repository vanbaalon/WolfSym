"""Warm process isolation with independently checked incumbent snapshots.

No threads are killed inside FLINT. The supervisor returns the latest snapshot
admitted before the request deadline and replaces an overrun process. IPC and
verification consume the same allowance; this is not a real-time guarantee.
"""
from dataclasses import asdict,replace
import json
import multiprocessing
import threading
import time
from ..serialization import MAX_JSON_BYTES


def _worker(connection,checkpoint,profile,max_children,amortized,reserve_every,trace_events,trace_bytes,capture_states,reuse_admission,
            scheduler_checkpoint=None,score_mode='legacy',oracle_mode='off',proposal_schedule='legacy',handoff=None,attempt_limit=None,proposal_memoization=False):
    from .. import kernel
    from ..contracts import Budget,Goal,Statistics,SimplifyResult,Step
    from ..check import verify,domain_conditions
    from ..errors import ResourceLimit,VerificationError
    from ..search.native import search,native_limits,from_raw_action
    from .controller import ControllerPolicy
    started=time.monotonic();kernel.ws.set_threads(1)
    try:
        if proposal_memoization and kernel.ws._core.neural.capabilities().get('proposal_memoization')!='owned-denominators/1':
            raise ValueError('proposal memoization requires native runtime 0.3.9+')
        if attempt_limit is not None:
            from .attempts import install as install_attempts
            install_attempts(kernel.ws._core.neural.Session(),attempt_limit)
        policy=ControllerPolicy(checkpoint,amortized=amortized) if checkpoint else None
        scheduler=None
        if scheduler_checkpoint:
            from .scheduler import SchedulerPolicy
            scheduler=SchedulerPolicy(scheduler_checkpoint,parent_policy=policy.manifest['id'])
        if reserve_every and not hasattr(kernel.ws._core.neural.Session,'baseline_reserve'):
            raise ValueError('baseline reserve requires native runtime 0.3.1+')
        if trace_events and not hasattr(kernel.ws._core.neural.Session,'decision_trace'):
            raise ValueError('decision traces require native runtime 0.3.2+')
        if oracle_mode!='off' and not hasattr(kernel.ws._core.neural.Session,'pending_oracle'):
            raise ValueError('research oracle requires native pending hints')
        if proposal_schedule!='legacy' and not hasattr(kernel.ws._core.neural.Session,'proposal_schedule'):
            raise ValueError('staged proposals require native runtime 0.3.4+')
        if proposal_schedule=='typed' and kernel.ws._core.neural.capabilities().get('typed_proposals')!='structural-polynomial-prefix/1':
            raise ValueError('typed proposals require native runtime 0.3.5+')
        if policy:
            preflight=kernel.ws._core.neural.Session();policy.install(preflight)
            if scheduler:scheduler.install(preflight,parent_policy=policy.manifest['id'],mode=score_mode)
            if handoff is not None:
                from .handoff import install
                install(preflight,handoff)
    except Exception as e:
        connection.send_bytes(json.dumps({'error':f'checkpoint: {type(e).__name__}: {e}'}).encode());return
    connection.send_bytes(json.dumps({'ready':True,'loading_seconds':time.monotonic()-started}).encode())
    while True:
        try:request=json.loads(connection.recv_bytes(MAX_JSON_BYTES))
        except (EOFError,OSError):return
        if request.get('close'):return
        expr=kernel.decode(request['expression']);budget=Budget(**request['budget']);deadline_at=request['deadline'];initial=kernel.conditions(expr,budget)
        session=kernel.ws._core.neural.Session();session.search_profile(profile,max_children);quarantined=[False]
        if proposal_memoization:session.proposal_memoization(True)
        if proposal_schedule!='legacy':session.proposal_schedule(proposal_schedule)
        if trace_events:session.decision_trace(trace_events,trace_bytes,capture_states)
        if policy:policy.install(session)
        if handoff is not None:install(session,handoff)
        if attempt_limit is not None:install_attempts(session,attempt_limit)
        if scheduler:scheduler.install(session,parent_policy=policy.manifest['id'],mode=score_mode)
        if reserve_every:session.baseline_reserve(reserve_every)
        repeat_calls=0;repeat_seconds=0.
        handoff_calls=0;handoff_seconds=0.
        def deadline():
            if time.monotonic()>=deadline_at:raise ResourceLimit('wall_time')
        def send(kind,document):
            raw=json.dumps({'kind':kind,'result':document},allow_nan=False).encode()
            if len(raw)<=MAX_JSON_BYTES:connection.send_bytes(raw)
        def incumbent(raw):
            nonlocal repeat_calls,repeat_seconds
            try:
                deadline()
                tick=time.monotonic()
                repeat_calls+=1
                try:
                    with kernel.ws.time_limit(max(1e-9,deadline_at-time.monotonic())):
                        checked=verify(expr,raw['value'],budget=budget,deadline=deadline)
                finally:repeat_seconds+=time.monotonic()-tick
                raw['stats']['callback_check_calls']=repeat_calls
                raw['stats']['callback_check_seconds']=repeat_seconds
                if not checked.accepted:raise VerificationError('isolated incumbent failed verification')
                conditions=domain_conditions(expr,raw['value'],budget);deadline()
                result=SimplifyResult(raw['value'],tuple(Step(from_raw_action(s,budget,initial),kernel.digest(s['after'])) for s in raw['trace']),
                    raw['cost_before'],raw['cost_after'],checked,conditions,Statistics(**raw['stats']),
                    'checked_incumbent',Goal(),'neural' if policy else 'b2',False,request['expression'],kernel.digest(expr),budget)
                document=result.to_dict();document['model_digest']=policy.manifest['id'] if policy else None
                document['fallback_reason']=next((f['reason'] for f in document['stats']['failures'] if f.get('stage')=='controller_fallback'),None) if policy else 'no_model_requested'
                deadline();send('incumbent',document)
            except (ResourceLimit,kernel.ws.errors.TimeBudgetExceeded):pass
            except VerificationError as e:
                quarantined[0]=True;connection.send_bytes(json.dumps({'error':str(e)}).encode());raise
        def checked_incumbent(record):
            nonlocal handoff_calls,handoff_seconds
            tick=time.monotonic();handoff_calls+=1
            try:
                document=record.document(expr,budget,Goal(),deadline=deadline_at,source_conditions=initial)
                document['budget']=asdict(budget)
                document['model_digest']=policy.manifest['id'] if policy else None
                document['fallback_reason']=next((f['reason'] for f in document['stats']['failures'] if f.get('stage')=='controller_fallback'),None) if policy else 'no_model_requested'
                handoff_seconds+=time.monotonic()-tick
                document['stats']['admission_handoff_calls']=handoff_calls
                document['stats']['admission_handoff_seconds']=handoff_seconds
                deadline();send('incumbent',document)
            except (ResourceLimit,kernel.ws.errors.TimeBudgetExceeded):pass
            except VerificationError as e:
                quarantined[0]=True;connection.send_bytes(json.dumps({'error':str(e)}).encode());raise
        try:
            if oracle_mode!='off':
                from .oracle import decode
                hints=decode(request.get('oracle_hint'),expr,budget)
                if oracle_mode=='priority':session.pending_oracle(hints)
            callbacks={'_checked_incumbent_callback':checked_incumbent} if reuse_admission else {'incumbent_callback':incumbent}
            result=search(expr,goal=Goal(),budget=replace(budget,seconds=max(0.,deadline_at-time.monotonic())),strategy='neural' if policy else 'b2',session=session,**callbacks)
            if quarantined[0]:continue
            result.stats.callback_check_calls=repeat_calls
            result.stats.callback_check_seconds=repeat_seconds
            result.stats.admission_handoff_calls=handoff_calls
            result.stats.admission_handoff_seconds=handoff_seconds
            document=replace(result,budget=budget).to_dict();document['model_digest']=policy.manifest['id'] if policy else None
            document['fallback_reason']=next((f['reason'] for f in document['stats']['failures'] if f.get('stage')=='controller_fallback'),None) if policy else 'no_model_requested'
            send('final',document)
        except Exception as e:
            connection.send_bytes(json.dumps({'error':f'{type(e).__name__}: {e}'}).encode())


class DeadlineSolver:
    def __init__(self,checkpoint=None,*,profile="legacy",max_children=64,amortized=True,reserve_every=0,
                 trace_events=0,trace_bytes=0,capture_states=False,reuse_admission=False,
                 scheduler_checkpoint=None,score_mode='legacy',oracle_mode='off',proposal_schedule='legacy',handoff=None,attempt_limit=None,proposal_memoization=False):
        if profile not in ("legacy","audit-eager","audit-lazy") or not 0<=max_children<=1000000 or type(amortized) is not bool:raise ValueError("invalid isolated search configuration")
        self.profile,self.max_children,self.amortized=profile,max_children,amortized
        if type(proposal_memoization) is not bool:raise ValueError('proposal_memoization must be boolean')
        self.proposal_memoization=proposal_memoization
        if proposal_schedule not in ('legacy','staged','typed') or proposal_schedule!='legacy' and profile!='audit-lazy':
            raise ValueError('staged proposals require audit-lazy')
        self.proposal_schedule=proposal_schedule
        if type(reserve_every) is not int or not 0<=reserve_every<=1024 or reserve_every and (profile!='audit-lazy' or not checkpoint):
            raise ValueError('baseline reserve requires a checkpoint, audit-lazy and period 0..1024')
        self.reserve_every=reserve_every
        if (type(trace_events) is not int or not 0<=trace_events<=100000
                or type(trace_bytes) is not int or not 0<=trace_bytes<=16<<20
                or bool(trace_events)!=bool(trace_bytes) or type(capture_states) is not bool):
            raise ValueError('decision trace bounds')
        self.trace_events,self.trace_bytes,self.capture_states=trace_events,trace_bytes,capture_states
        if type(reuse_admission) is not bool:raise ValueError('invalid checked admission option')
        self.reuse_admission=reuse_admission
        if (score_mode not in ('legacy','decomposed') or score_mode!='legacy' and not scheduler_checkpoint
                or scheduler_checkpoint and (not checkpoint or profile!='audit-lazy')):
            raise ValueError('scheduler requires a policy, audit-lazy and an explicit compatible score mode')
        self.scheduler_checkpoint=str(scheduler_checkpoint) if scheduler_checkpoint else None
        self.score_mode=score_mode
        if (oracle_mode not in ('off','decode_only','priority') or oracle_mode!='off' and
                (profile!='audit-lazy' or not checkpoint or scheduler_checkpoint)):
            raise ValueError('research oracle requires audit-lazy policy search without a sidecar')
        self.oracle_mode=oracle_mode
        from .handoff import normalize
        self.handoff=normalize(handoff)
        from .attempts import normalize as normalize_attempts
        self.attempt_limit=normalize_attempts(attempt_limit)
        if self.attempt_limit is not None and 'retry' in self.attempt_limit and profile!='audit-lazy':
            raise ValueError('attempt retries require audit-lazy')
        if self.handoff is not None and self.handoff['on_timeout'] and (self.attempt_limit is None or not any(self.attempt_limit.values())):
            raise ValueError('on-timeout handoff requires attempt limits')
        if self.handoff is not None and (not checkpoint or profile!='audit-lazy' or scheduler_checkpoint or oracle_mode!='off'):
            raise ValueError('handoff requires an audit-lazy checkpoint without a scheduler or oracle')
        self.checkpoint=str(checkpoint) if checkpoint else None;self.process=self.connection=None
        self.loading_seconds=0.;self.replacements=0

    def warm(self,seconds=30):
        if self.process and self.process.is_alive():return
        ctx=multiprocessing.get_context('spawn');parent,child=ctx.Pipe()
        process=ctx.Process(target=_worker,args=(child,self.checkpoint,self.profile,self.max_children,self.amortized,self.reserve_every,self.trace_events,self.trace_bytes,self.capture_states,self.reuse_admission,self.scheduler_checkpoint,self.score_mode,self.oracle_mode,self.proposal_schedule,self.handoff,self.attempt_limit,self.proposal_memoization),daemon=True);process.start();child.close()
        self.process,self.connection=process,parent
        if not parent.poll(max(0.,seconds)):
            self._retire();raise TimeoutError('worker startup exceeded allowance')
        response=json.loads(parent.recv_bytes(MAX_JSON_BYTES))
        if 'error' in response:self._retire();raise ValueError(response['error'])
        self.loading_seconds=response['loading_seconds']

    def _retire(self):
        if self.process:
            process=self.process
            if process.is_alive():process.terminate()
            # Reap away from the request path; terminating a whole isolated
            # process cannot corrupt another process's kernel state.
            threading.Thread(target=process.join,daemon=True).start()
            self.process=None;self.replacements+=1
        if self.connection:self.connection.close();self.connection=None

    def solve_resident(self,expr,*,budget=None,_oracle_hint=None):
        """Evaluation regime: restore a retired worker before the timed request.

        A preceding timeout must not turn the next resident observation into a
        cold-start observation. Public solve() keeps its inclusive startup cost.
        """
        tick=time.monotonic();self.warm();prewarm=time.monotonic()-tick
        result=self.solve(expr,budget=budget,**({'_oracle_hint':_oracle_hint} if _oracle_hint is not None else {}))
        return {**result,'resident_prewarm_seconds':prewarm,'regime':'resident-prewarm-each-request/2'}

    def solve(self,expr,*,budget=None,_oracle_hint=None):
        from .. import kernel
        from ..contracts import Budget,Goal,Statistics,SimplifyResult,Check
        started=time.monotonic();budget=budget or Budget(catalogue='v2');limit=started+budget.seconds
        if self.handoff is not None and budget.catalogue!='v3':raise ValueError('handoff requires catalogue v3')
        if (self.oracle_mode=='off')!=(_oracle_hint is None) or _oracle_hint is not None and not isinstance(_oracle_hint,dict):
            raise ValueError('research oracle mode and hint must be explicit together')
        kernel.validate(expr,budget);encoded=kernel.encode(expr);cost=kernel.ws.leaf_count(expr)
        fallback=SimplifyResult(expr,(),cost,cost,Check(True,'true','exact','identity',0),kernel.conditions(expr,budget),Statistics(),
            'supervisor_deadline',Goal(),'neural' if self.checkpoint else 'b2',False,encoded,kernel.digest(expr),budget).to_dict()
        if self.checkpoint:fallback['fallback_reason']='worker_result_unavailable'
        latest=fallback;snapshots=0;final=False;sent=False;was_warm=bool(self.process and self.process.is_alive());startup=0.
        incumbents=[{'seconds':0.,'cost':cost,'depth':0,'actions':0,'kind':'identity'}]
        if time.monotonic()<limit:
            tick=time.monotonic()
            try:self.warm(seconds=max(0.,limit-time.monotonic()))
            except TimeoutError:pass
            startup=time.monotonic()-tick
        if self.process and time.monotonic()<limit:
            sent=True
            request={'expression':encoded,'budget':asdict(budget),'deadline':limit}
            if _oracle_hint is not None:request['oracle_hint']=_oracle_hint
            self.connection.send_bytes(json.dumps(request).encode())
            while time.monotonic()<limit and self.connection.poll(max(0.,limit-time.monotonic())):
                message=json.loads(self.connection.recv_bytes(MAX_JSON_BYTES))
                if 'error' in message:self._retire();raise ValueError('worker verification/search failed: '+message['error'])
                admitted_at=time.monotonic()
                if admitted_at>limit:break
                candidate=message['result']
                if candidate['complexity_after']<=latest['complexity_after']:
                    if candidate['complexity_after']<latest['complexity_after']:
                        incumbents.append({'seconds':admitted_at-started,'cost':candidate['complexity_after'],
                            'depth':len(candidate['trace']),'actions':candidate['stats']['actions_attempted'],'kind':message['kind']})
                    latest=candidate
                elif message['kind']=='final':
                    improvements=latest['stats']['improvements']
                    latest['stats']={**candidate['stats'],'improvements':improvements}
                    latest['stop_reason']='supervisor_checked_incumbent'
                snapshots+=message['kind']=='incumbent'
                if message['kind']=='final':final=True;break
        if sent and not final and self.process:self._retire()
        if not final:
            latest['stop_reason']='supervisor_deadline';latest['stats']['budget_limit']='wall_time'
        elapsed=time.monotonic()-started
        latest['stats']['elapsed_seconds']=elapsed;latest['stats']['budget_overrun_seconds']=max(0.,elapsed-budget.seconds)
        return {'result':latest,'wall_seconds':elapsed,'overrun_seconds':max(0.,elapsed-budget.seconds),
                'snapshots_admitted':snapshots,'worker_completed':final,'resident_worker':was_warm,
                'worker_observation_available':bool(final or snapshots),
                'scheduler_checkpoint':self.scheduler_checkpoint,'score_mode':self.score_mode,
                'oracle_mode':self.oracle_mode,'oracle_hint_id':_oracle_hint.get('id') if _oracle_hint is not None else None,
                'proposal_schedule':self.proposal_schedule,
                'handoff_config':self.handoff,
                'attempt_limit':self.attempt_limit,
                'proposal_memoization':self.proposal_memoization,
                'startup_seconds':startup,'checkpoint_loading_seconds':self.loading_seconds,'worker_replacements':self.replacements,
                'incumbents':incumbents,'incumbent_clock':'supervisor_admission',
                'protocol':'isolated_native_incumbents/1','production_promoted':False}

    def close(self):
        if self.connection:
            try:self.connection.send_bytes(b'{"close":true}')
            except (BrokenPipeError,OSError):pass
        self._retire()

    def __enter__(self):return self
    def __exit__(self,*_):self.close()
