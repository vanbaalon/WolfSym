"""Native search boundary; independently verify all returned endpoints in Python."""

import time
import base64

from .. import kernel
from ..check import domain_conditions, verify, EndpointVerifier
from ..contracts import Action, ActionArguments, ACTION_V2, ACTION_V3, Budget, Check, Goal, SimplifyResult, Statistics, Step
from ..errors import NeuralModuleError,ResourceLimit,VerificationError
from ..measures import measure


def available(catalogue=None):
    module=getattr(kernel.ws._core,'neural',None)
    if module is None:
        return False
    capabilities = module.capabilities()
    return (capabilities.get('action_version') == ACTION_V2
            and (catalogue is None or catalogue in capabilities.get('catalogues', ('v1','v2')))
            and (catalogue != 'v3' or ACTION_V3 in capabilities.get('action_versions', ())))


def native_limits(budget):
    limits = kernel.ws._core.neural.Limits()
    for name in budget.__dataclass_fields__:
        if hasattr(limits, name):
            setattr(limits, name, getattr(budget, name))
    return limits


def normalize_decision_trace(stats):
    """Convert bounded native CBOR bytes once, before JSON/IPC serialization."""
    trace = stats.get('decision_trace')
    if trace and trace.get('state_encoding') == 'raw-cbor':
        for event in trace['events']:
            if 'state_cbor' in event:
                event['state_cbor'] = base64.b64encode(event['state_cbor']).decode('ascii')
        trace['state_encoding'] = 'base64-cbor'


def from_raw_action(raw, budget, conditions=()):
    from ..actions import domain_digest

    if budget.catalogue == "v1":
        return Action(kernel.digest(raw["source"]), kernel.digest(raw["target"]), raw["operation"])
    variable = raw["variable"]
    args = ActionArguments(tuple(raw["subset"]), kernel.digest(variable) if variable is not None else "", raw["inner_op"], raw["coeff_op"])
    version = ACTION_V3 if budget.catalogue == 'v3' else ACTION_V2
    return Action(kernel.digest(raw["source"]), kernel.digest(raw["target"]), raw["operation"], version,
                  args, domain_digest(raw["source"], conditions, budget))


def search(expr, *, goal=None, budget=None, strategy="b2", session=None, incumbent_callback=None, engine="module",
           _checked_incumbent_callback=None, attempt_limit=None):
    if incumbent_callback is not None and _checked_incumbent_callback is not None:
        raise ValueError('choose one incumbent callback contract')
    if engine not in ("module","parent"):raise ValueError("engine must be module or parent")
    if engine=="parent" and strategy!="b2":raise ValueError("parent adapter currently supports checked B2 only")
    goal, budget = goal or Goal(), budget or Budget()
    if not available():
        raise NeuralModuleError("native runtime unavailable or incompatible: rebuild WolfSymb with WOLFSYMB_WITH_NEURAL=ON")
    module = kernel.ws._core.neural
    if not available(budget.catalogue):
        raise NeuralModuleError(f'native runtime does not support catalogue {budget.catalogue}; rebuild the optional runtime')
    if engine=="parent" and not hasattr(module.Session,"parent_search"):raise NeuralModuleError("parent search adapter unavailable; rebuild the optional runtime")
    limits = native_limits(budget)
    started = time.monotonic()
    supplied_session = session is not None
    session = session if supplied_session else module.Session()
    if attempt_limit is not None:
        from ..learning.attempts import normalize,install
        if strategy not in ('b2','neural') or engine!='module':raise ValueError('attempt limits require module B2 or neural search')
        settings=normalize(attempt_limit)
        if 'retry' in settings and not supplied_session:session.search_profile('audit-lazy')
        install(session,settings)
    # Prepare the identity fallback once, inside the same public allowance.
    # Previously conditions walked the original input three times, including
    # after verification had consumed the entire allowance.
    initial_conditions = kernel.conditions(expr, budget)
    source_cbor,source_digest = kernel.encode(expr),kernel.digest(expr)
    setup_seconds = time.monotonic()-started
    finish_reserve = min(.2*budget.seconds, max(.05*budget.seconds, 2*setup_seconds))
    verification_end = started+budget.seconds-finish_reserve
    # The public allowance includes independent verification and result
    # construction. Reserve 25%; a slow non-interruptible kernel call is still
    # reported as an overrun, and never starts a fresh allowance.
    limits.seconds = max(0., .75*budget.seconds-(time.monotonic()-started))
    verifier=EndpointVerifier(expr,budget)
    independent_calls=0;independent_seconds=0.
    def independent_check(value,deadline):
        nonlocal independent_calls,independent_seconds
        tick=time.monotonic();independent_calls+=1
        try:return verifier.check(value,deadline=deadline)
        finally:independent_seconds+=time.monotonic()-tick
    checked_incumbent=None;progressive_seconds=0.
    verified_improvements=[{'seconds':0.,'cost':measure(expr,goal,budget),'digest':source_digest}]
    def admit_incumbent(candidate):
        nonlocal checked_incumbent,progressive_seconds
        # A bounded portion of the same allowance, including callback work.
        # The final reserve still checks a later candidate when possible.
        remaining=.2*budget.seconds-progressive_seconds
        if goal.required_form or remaining<=0 or time.monotonic()>=started+limits.seconds:return
        tick=time.monotonic();end=min(verification_end,tick+remaining)
        def incremental_deadline():
            if time.monotonic()>=end:raise ResourceLimit('wall_time')
        try:
            normalize_decision_trace(candidate['stats'])
            incremental_deadline()
            with kernel.ws.time_limit(max(1e-9,end-time.monotonic())):
                evidence=independent_check(candidate['value'],incremental_deadline)
                if not evidence.accepted:raise VerificationError('native incumbent independent check disagrees')
                if measure(candidate['value'],goal,budget,deadline=incremental_deadline)!=candidate['cost_after']:raise VerificationError('native incumbent cost disagrees')
                incremental_deadline()
            checked_incumbent=(candidate,evidence)
            verified_improvements.append({'seconds':time.monotonic()-started,'cost':candidate['cost_after'],'digest':kernel.digest(candidate['value'])})
            candidate['stats']['independent_check_calls']=independent_calls
            candidate['stats']['independent_check_seconds']=independent_seconds
            if incumbent_callback is not None:incumbent_callback(candidate)
            if _checked_incumbent_callback is not None:
                from ._admission import _issue
                incremental_deadline()
                conditions={c['digest']:c for c in initial_conditions}
                for step in candidate['trace']:
                    for endpoint in (step['source'],step['after']):
                        conditions.update((c['digest'],c) for c in kernel.conditions(endpoint,budget))
                trace=tuple(Step(from_raw_action(s,budget,initial_conditions),kernel.digest(s['after'])) for s in candidate['trace'])
                stats=Statistics(**candidate['stats']);stats.checker_seconds+=independent_seconds
                result=SimplifyResult(candidate['value'],trace,candidate['cost_before'],candidate['cost_after'],evidence,
                    tuple(conditions[k] for k in sorted(conditions)),stats,'checked_incumbent',goal,strategy,False,
                    source_cbor,source_digest,budget,True,'not_claimed',kernel.encode(candidate['value']))
                incremental_deadline()
                record=_issue(result,expr,budget,goal,initial_conditions,started+budget.seconds)
                _checked_incumbent_callback(record)
        except (ResourceLimit,kernel.ws.errors.TimeBudgetExceeded):pass
        finally:progressive_seconds+=time.monotonic()-tick
    if hasattr(session,'set_incumbent_callback'):session.set_incumbent_callback(admit_incumbent)
    try:
        raw = session.parent_search(expr,limits,goal.measure,goal.required_form or "") if engine=="parent" else session.search(expr, limits, goal.measure, strategy, goal.required_form or "")
    finally:
        if hasattr(session,'set_incumbent_callback'):session.set_incumbent_callback(None)
    check_started = time.monotonic()
    normalize_decision_trace(raw['stats'])
    failure = None
    identity = Check(True, 'true', 'exact', 'identity', 0)
    def deadline():
        if time.monotonic() >= verification_end:
            raise ResourceLimit('wall_time')
    try:
        if checked_incumbent and raw['value']==raw['best_checked']==checked_incumbent[0]['value']:
            check=checked_incumbent[1]
        elif raw['value'] == expr and raw['best_checked'] == expr:
            check = identity
        else:
            deadline()
            with kernel.ws.time_limit(max(1e-9, verification_end-time.monotonic())):
                check = independent_check(raw['value'], deadline)
                if not check.accepted:
                    raise VerificationError(f'native endpoint failed independent checking: {check.reason}')
                if raw['best_checked'] not in (expr, raw['value']) and not independent_check(raw['best_checked'],deadline).accepted:
                    raise VerificationError('native best checked endpoint failed independent checking')
                if raw['cost_after'] != measure(raw['value'], goal, budget, deadline=deadline):
                    raise VerificationError('native complexity disagrees with Python reference')
                if raw['goal_satisfied'] != kernel.form_satisfied(raw['value'],goal):
                    raise VerificationError('native hard-form attainment disagrees with Python reference')
                deadline()
    except (ResourceLimit, kernel.ws.errors.TimeBudgetExceeded) as error:
        # An inconclusive or late endpoint is not admitted. The original input
        # is a checked identity fallback; it does not require another search.
        failure = {'stage':'endpoint_verification','reason':type(error).__name__, 'detail':str(error)}
        if checked_incumbent:
            saved,check=checked_incumbent
            for key in ('value','best_checked','cost_after','trace','goal_satisfied','improvements'):raw[key]=saved[key]
            raw['stop_reason']='verified_incumbent_after_verification_limit'
        else:
            raw['value'] = raw['best_checked'] = expr
            raw['cost_after'] = raw['cost_before'];raw['trace'] = []
            initial_form = raw.get('initial_goal_satisfied')
            raw['goal_satisfied'] = kernel.form_satisfied(expr,goal) if initial_form is None else initial_form
            raw['stop_reason'] = 'verification_budget_exhausted' if isinstance(error,kernel.ws.errors.TimeBudgetExceeded) or str(error)=='wall_time' else 'verification_resource_limit'
            raw['improvements'] = [{'seconds':0.,'cost':raw['cost_before'],'digest':source_digest}]
            check = identity
        raw['search_complete'] = False
    if raw['cost_after']<verified_improvements[-1]['cost']:
        verified_improvements.append({'seconds':time.monotonic()-started,'cost':raw['cost_after'],'digest':kernel.digest(raw['value'])})
    checker_seconds=progressive_seconds+time.monotonic()-check_started
    trace = tuple(Step(from_raw_action(step, budget, initial_conditions),
                       kernel.digest(step["after"])) for step in raw["trace"])
    conditions_by_id = {item['digest']:item for item in initial_conditions}
    for step in raw['trace']:
        for endpoint in (step['source'],step['after']):conditions_by_id.update((item['digest'],item) for item in kernel.conditions(endpoint,budget))
    conditions=tuple(conditions_by_id[key] for key in sorted(conditions_by_id))
    best_cbor=source_cbor if raw['best_checked']==expr else kernel.encode(raw['best_checked'])
    stats = Statistics(**raw["stats"])
    stats.independent_check_calls=independent_calls
    stats.independent_check_seconds=independent_seconds
    stats.native_search_allowance_seconds = limits.seconds
    if failure:
        stats.failures.append(failure)
    stats.checker_seconds += checker_seconds
    stats.elapsed_seconds = time.monotonic() - started
    stats.budget_overrun_seconds=max(0.,stats.elapsed_seconds-budget.seconds)
    stats.orchestration_seconds = max(0., stats.elapsed_seconds-stats.checker_seconds-stats.kernel_seconds)
    stats.improvements = raw["improvements"]
    stats.verified_improvements=verified_improvements
    return SimplifyResult(raw["value"], trace, raw["cost_before"], raw["cost_after"], check,
                          conditions, stats, raw["stop_reason"], goal,
                          strategy, raw["search_complete"], source_cbor, source_digest, budget,
                          raw["goal_satisfied"], "bounded_catalogue_depth" if strategy == "b4" and raw["search_complete"] and raw['goal_satisfied'] else "not_claimed",
                          best_cbor)
