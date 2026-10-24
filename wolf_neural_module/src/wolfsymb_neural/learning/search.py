"""Checked action ranking and opt-in learned frontier priorities with in-run fallback."""
from dataclasses import dataclass,replace
import time
from ..contracts import Budget,Goal
from ..errors import ResourceLimit
from ..search.baselines import search as baseline
from .inference import NeuralPolicy


@dataclass(frozen=True)
class NeuralResult:
    result: object
    model_digest: str|None
    fallback_reason: str|None
    checkpoint_loading_seconds: float

    def __getattr__(self,name):return getattr(self.result,name)

    def to_dict(self):
        return {**self.result.to_dict(),'strategy':'neural','model_digest':self.model_digest,
                'fallback_reason':self.fallback_reason,'checkpoint_loading_seconds':self.checkpoint_loading_seconds,
                'neural_usage':'engineering_only','production_promoted':False}


def search(expr,*,goal=None,budget=None,model,_started=None):
    started=time.monotonic() if _started is None else _started
    goal,budget=goal or Goal(),budget or Budget()
    reason=None;manifest=policy=None
    try:
        policy=model if isinstance(model,NeuralPolicy) else NeuralPolicy(model)
        manifest=policy.manifest
        if budget.catalogue!=manifest.get('training',{}).get('trained_catalogue','v1'):
            raise ValueError('checkpoint action catalogue differs from the search catalogue')
        if goal.measure!='leaf_count' or goal.required_form is not None:raise ValueError('pilot checkpoint trained on leaf-count goal only')
    except (ValueError,OSError,KeyError,TypeError,OverflowError,RecursionError) as error:
        reason=f'incompatible_checkpoint: {type(error).__name__}: {error}'
    loading=time.monotonic()-started;network=[0.]
    disabled=[reason is not None]
    def rank(current,actions,conditions,deadline):
        nonlocal reason
        if disabled[0] or not actions:return actions
        deadline();tick=time.monotonic()
        try:
            return policy.rank(current,actions,goal=goal,budget=budget,conditions=conditions,deadline=deadline)
        except (ValueError,ResourceLimit,OverflowError,FloatingPointError) as error:
            disabled[0]=True;reason=f'neural_fallback: {type(error).__name__}: {error}'
            return actions
        finally:network[0]+=time.monotonic()-tick
    def priority(current,cost,conditions,deadline):
        nonlocal reason
        if disabled[0]:return cost
        deadline();tick=time.monotonic()
        try:return policy.estimate(current,cost,goal=goal,budget=budget,conditions=conditions,deadline=deadline)
        except (ValueError,ResourceLimit,OverflowError,FloatingPointError) as error:
            disabled[0]=True;reason=f'neural_fallback: {type(error).__name__}: {error}';return cost
        finally:network[0]+=time.monotonic()-tick
    remaining=replace(budget,seconds=max(0.,budget.seconds-loading))
    use_value=manifest is not None and manifest.get('training',{}).get('search_control')=='value_frontier/1'
    result=baseline(expr,goal=goal,budget=remaining,strategy='b2',_rank_actions=rank,
                    _frontier_priority=priority if use_value else None,_priority_active=lambda:not disabled[0])
    elapsed=time.monotonic()-started
    result.stats.network_seconds=network[0]
    result.stats.elapsed_seconds=elapsed
    result.stats.orchestration_seconds=max(0.,elapsed-result.stats.kernel_seconds-result.stats.checker_seconds-network[0])
    result.stats.budget_overrun_seconds=max(0.,elapsed-budget.seconds)
    result=replace(result,budget=budget,strategy='neural',search_complete=False,optimality='not_claimed')
    return NeuralResult(result,manifest['id'] if manifest is not None else None,reason,loading)
