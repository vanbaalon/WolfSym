"""Opt-in cooperative limits on one native transformation/check attempt."""
import math


def normalize(value):
    if value is None:return None
    if not isinstance(value,dict) or set(value)-{'seconds','fraction'}:raise ValueError('attempt_limit must be a settings dictionary')
    result={'seconds':0,'fraction':0,**value}
    for name,maximum in (('seconds',3600),('fraction',1)):
        v=result[name]
        if type(v) not in (int,float) or not math.isfinite(v) or not 0<=v<=maximum:raise ValueError('invalid attempt limit '+name)
    return result


def install(session,value):
    from .. import kernel
    if kernel.ws._core.neural.capabilities().get('attempt_limits')!='cooperative-per-attempt/1':
        raise ValueError('attempt limits require native runtime 0.3.7+')
    session.attempt_limits(**value)
