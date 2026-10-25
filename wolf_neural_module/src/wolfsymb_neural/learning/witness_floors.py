"""One-sided feasible-route value bounds from admitted censored teachers.

A timeout does not erase an already checked endpoint, and does not establish
that a different action is bad. Bounds concern reachable cost under the recorded
action/depth limits, not a promise to finish within a deployment wall deadline.
"""
import numpy as np

VERSION='checked-witness-floors/1'


def from_case(case, arrays):
    if case.get('route_bounds_schema') is not None:
        from .route_bounds import floors
        return floors(case,arrays)
    mask=np.zeros_like(arrays['mask'],dtype=np.float32)
    terminal=np.zeros_like(mask);penalized=np.zeros_like(mask)
    for i,observation in enumerate(case.get('observations',())):
        if i>=len(mask):raise ValueError('witness candidate correspondence')
        if observation.get('status')!='timing_censored' or arrays['mask'][i] or not arrays['cost_mask'][i]:continue
        benefit=float(arrays['benefit'][i]);ns2=float(arrays['ns2_benefit'][i])
        if not np.isfinite(benefit) or not np.isfinite(ns2) or ns2>benefit+1e-5:
            raise ValueError('invalid witnessed benefit bound')
        if benefit>0:
            mask[i]=1;terminal[i]=benefit;penalized[i]=ns2
    return {'witness_floor_mask':mask,'witness_benefit':terminal,'witness_ns2_benefit':penalized}


def loss(scores,batch,*,xp=np,objective='terminal'):
    if objective not in ('terminal','ns2','b2_advantage'):raise ValueError('unknown witness objective')
    if 'witness_floor_mask' not in batch:return xp.sum(scores*0)
    bound=batch['witness_ns2_benefit'] if objective=='ns2' else batch['witness_benefit']
    mask=batch['witness_floor_mask']*(bound>0)
    if objective=='b2_advantage':
        bound=bound-batch['reference_gain'][:,None];mask=mask*batch['reference_known'][:,None]
    bound=xp.where(mask>0,bound,0.)
    shortfall=xp.maximum(bound-scores,0.)
    return xp.sum(shortfall*shortfall*mask)/xp.maximum(xp.sum(mask),1.)
