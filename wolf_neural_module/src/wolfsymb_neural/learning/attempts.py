"""Opt-in cooperative limits on one native transformation/check attempt."""
import math


def normalize(value):
    if value is None:return None
    if not isinstance(value,dict) or set(value)-{'seconds','fraction','retry'}:raise ValueError('attempt_limit must be a settings dictionary')
    result={'seconds':0,'fraction':0,**value}
    for name,maximum in (('seconds',3600),('fraction',1)):
        v=result[name]
        if type(v) not in (int,float) or not math.isfinite(v) or not 0<=v<=maximum:raise ValueError('invalid attempt limit '+name)
    if 'retry' in result:
        settings=result['retry']
        if not isinstance(settings,dict) or set(settings)-{'seconds','fraction','every','max_pending'}:raise ValueError('invalid attempt retry settings')
        retry={'seconds':.2,'fraction':.75,'every':4,'max_pending':64,**settings}
        for name,maximum in (('seconds',3600),('fraction',1)):
            v=retry[name]
            if type(v) not in (int,float) or not math.isfinite(v) or not 0<=v<=maximum:raise ValueError('invalid attempt retry '+name)
        for name in ('every','max_pending'):
            if type(retry[name]) is not int or not 1<=retry[name]<=1024:raise ValueError('invalid attempt retry '+name)
        if not (result['seconds'] or result['fraction']) or not (retry['seconds'] or retry['fraction']):
            raise ValueError('attempt retries require active initial and retry limits')
        result['retry']=retry
    return result


def install(session,value):
    from .. import kernel
    if kernel.ws._core.neural.capabilities().get('attempt_limits')!='cooperative-per-attempt/1':
        raise ValueError('attempt limits require native runtime 0.3.7+')
    options=dict(value);retry=options.pop('retry',None)
    capability=kernel.ws._core.neural.capabilities().get('attempt_retries')=='bounded-deferral/1'
    if retry is not None and not capability:raise ValueError('attempt retries require native runtime 0.3.8+')
    session.attempt_limits(**options)
    if capability:session.attempt_retries(**(retry or {}))
