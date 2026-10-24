"""Censored TRAIN-only cost baselines with frozen policy/stop parameters.

Target: selected-action wall time in a fresh native Session, as recorded by the
matched sibling teacher. This excludes independent endpoint admission and does
not establish cold shared-kernel caches. Intermediate edge timings are excluded.
"""
from collections import Counter, defaultdict
import json
from pathlib import Path
import time

import numpy as np

from .. import kernel
from ..contracts import OPERATIONS_V3
from ..serialization import digest_json, load_json
from . import controller as M, controller_data as D
from .checkpoint import atomic, read_tensors, sha
from .performance import constant_cost, save

VERSION='selected-action-cost/1'
OP_COLUMNS=tuple(range(384,394))+(412,)


def weights(rows):
    """Equal components, then panels, then selected actions within each panel."""
    components=defaultdict(lambda:Counter())
    for row in rows:components[row['component']][row['panel']]+=1
    return np.asarray([1/len(components)/len(components[r['component']])/components[r['component']][r['panel']]
                       for r in rows],dtype=np.float64)


def censored_median(values, censored, weight=None):
    """Weighted product-limit median; right-censored values remain lower bounds.

    Events occur before censor removals at tied times. A nonidentified median
    has a lower bound, never a fabricated exact value.
    """
    values=np.asarray(values,np.float64);censored=np.asarray(censored,bool)
    weight=np.ones(len(values),np.float64) if weight is None else np.asarray(weight,np.float64)
    if (values.ndim!=1 or not len(values) or censored.shape!=values.shape or weight.shape!=values.shape
            or not np.isfinite(values).all() or not np.isfinite(weight).all() or np.any(weight<=0)):
        raise ValueError('censored cost sample contract')
    survival=1.;risk=float(weight.sum())
    for value in np.unique(values):
        at=values==value;events=float(weight[at & ~censored].sum())
        survival*=max(0.,1-events/risk)
        if survival<=.5+1e-12:
            return {'identified':True,'log2_seconds':float(value),'survival_at_value':survival}
        risk-=float(weight[at].sum())
        if risk<=1e-15:break
    return {'identified':False,'log2_seconds':None,'lower_bound_log2_seconds':float(values.max()),
            'survival_at_last_observation':survival}


def fit(rows):
    if not rows or any(r['split']!='train' for r in rows):raise ValueError('TRAIN-only timing fit')
    def estimate(group):return censored_median([r['target'] for r in group],[r['censored'] for r in group],weights(group))
    global_estimate=estimate(rows)
    if not global_estimate['identified']:raise ValueError('global cost median not identified; no export')
    operations={}
    for name in OPERATIONS_V3:
        group=[r for r in rows if r['operation']==name]
        observed=estimate(group) if group else {'identified':False,'log2_seconds':None}
        supported=len(group)>=8 and len({r['component'] for r in group})>=2 and observed['identified']
        operations[name]={'rows':len(group),'components':len({r['component'] for r in group}),
                          'censored':sum(r['censored'] for r in group),'median':observed,
                          'uses_global_fallback':not supported,
                          'log2_seconds':observed['log2_seconds'] if supported else global_estimate['log2_seconds']}
    return {'schema':VERSION,'global':global_estimate,'operations':operations,
            'fitting_rows':len(rows),'fitting_components':len({r['component'] for r in rows}),
            'weighting':'equal ancestry, then equal panel, then equal selected action',
            'minimum_operation_support':{'rows':8,'components':2},'censoring':'right-censored lower bounds'}


def apply_cost(parameters, estimate, *, mode):
    if mode not in ('floor','global','per_operation'):raise ValueError('cost mode')
    if 'output.w' in parameters:raise ValueError('cost-only baseline requires the fixed linear controller')
    base=-30 if mode=='floor' else float(estimate['global']['log2_seconds'])
    p=constant_cost(parameters,0,base)
    if mode=='per_operation':
        for name,col in zip(OPERATIONS_V3,OP_COLUMNS):
            value=estimate['operations'][name]['log2_seconds']
            if not np.isfinite(value) or not -30<=value<=30:raise ValueError('cost estimate outside native bounds')
            p['input.w'][col,1]=value-base
    return p


def observations(dataset, manifest, split):
    """Read only the requested split; fresh-session first-action timers only."""
    rows=[];excluded=Counter()
    for case in manifest['cases']:
        if case['split']!=split or 'tensors' not in case:continue
        if not case.get('observations'):
            excluded['no_selected_action_observations']+=1;continue
        if (case.get('evaluation_only') or case.get('provenance',{}).get('external_expression_used') is not False):
            raise ValueError('owned timing provenance required')
        path=Path(case.get('artifact_directory',dataset))/'cases'/(case['id']+'.safetensors')
        if sha(path)!=case['tensors']['sha256']:raise ValueError('timing tensor checksum')
        arrays=read_tensors(path,case['tensors']['shapes'])
        by={o['action']['id']:o for o in case['observations']}
        for i,action in enumerate(case['actions']):
            if not arrays['cost_mask'][i]:continue
            observed=by[action['id']];censored=bool(arrays['censored'][i])
            # A selected-action completed timer remains valid even if its later
            # continuation is timing-censored. Other unresolved durations may
            # include checking/continuation work and are not first-action cost.
            if not censored and 'selected_action_seconds' not in observed:
                excluded['non_selected_action_duration']+=1;continue
            x=arrays['x'][i];tags=x[list(OP_COLUMNS)]
            if not np.all((tags==0)|(tags==1)) or tags.sum()!=1 or OPERATIONS_V3[int(tags.argmax())]!=action['operation']:
                raise ValueError('timing action/feature correspondence')
            target=float(arrays['log_seconds'][i])
            if not np.isfinite(target):raise ValueError('nonfinite cost observation')
            leaves=int(round(np.expm1(float(x[6]))))
            size='under_100' if leaves<100 else '100_299' if leaves<300 else '300_999' if leaves<1000 else '1000_10000'
            rows.append({'split':split,'panel':case['id'],'component':case['component'],'operation':action['operation'],
                         'target':target,'censored':censored,'size':size,'x':x.copy()})
    return rows,dict(excluded)


def metrics(rows,predictions):
    p=np.asarray(predictions,np.float64);y=np.asarray([r['target'] for r in rows]);c=np.asarray([r['censored'] for r in rows])
    if p.shape!=y.shape or not np.isfinite(p).all():raise ValueError('cost calibration prediction contract')
    def group(indices):
        selected=[rows[i] for i in indices]
        if not selected:return {'rows':0}
        w=weights(selected);ix=np.asarray(indices);uncensored=~c[ix];wa=w[uncensored]
        error=p[ix][uncensored]-y[ix][uncensored]
        return {'rows':len(ix),'uncensored':int(uncensored.sum()),'censored':int((~uncensored).sum()),
                'log2_mae':float(np.sum(wa*np.abs(error))/wa.sum()) if wa.size else None,
                'log2_bias':float(np.sum(wa*error)/wa.sum()) if wa.size else None,
                'censored_lower_bound_violations':int(np.sum(p[ix][~uncensored]<y[ix][~uncensored])),
                'censored_mean_shortfall':float(np.mean(np.maximum(y[ix][~uncensored]-p[ix][~uncensored],0))) if (~uncensored).any() else None}
    return {'overall':group(list(range(len(rows)))),
            'by_operation':{name:group([i for i,r in enumerate(rows) if r['operation']==name]) for name in OPERATIONS_V3},
            'by_size':{name:group([i for i,r in enumerate(rows) if r.get('size','unrecorded')==name]) for name in sorted({r.get('size','unrecorded') for r in rows})},
            'by_component':{name:group([i for i,r in enumerate(rows) if r['component']==name]) for name in sorted({r['component'] for r in rows})}}


def prepare(dataset, models, output, *, seconds=900):
    if not 0<seconds<=3600:raise ValueError('cost calibration job bound')
    started=time.monotonic();dataset,models,output=map(Path,(dataset,models,output))
    manifest=D._manifest(dataset/'dataset.json');body=dict(manifest);ident=body.pop('id')
    if digest_json(body)!=ident:raise ValueError('dataset identity differs')
    parents=[models/f'seed-{s}'/'best' for s in (0,1,2)]
    identity={'schema':VERSION,'dataset_id':ident,'dataset_sha256':sha(dataset/'dataset.json'),
              'models':[sha(p/'checkpoint.json') for p in parents],'kernel':kernel.provenance(),
              'sources':{Path(p).name:sha(p) for p in (__file__,M.__file__,D.__file__)}}
    pin=output/'identity.json'
    if pin.exists() and load_json(pin)!=identity:raise ValueError('cost calibration sources/config changed; use a fresh output')
    if (output/'report.json').exists():
        report=load_json(output/'report.json')
        for name in ('control','global_cost','failure'):
            for seed in (0,1,2):M.load(output/name/'models/fit'/f'seed-{seed}'/'best')
        return report
    save(pin,identity)
    for source in (__file__,M.__file__,D.__file__):atomic(output/'sources'/(sha(source)+'.py'),Path(source).read_bytes())
    train,excluded=observations(dataset,manifest,'train');estimate=fit(train)
    save(output/'train-estimate.json',estimate) # frozen BEFORE held tensor reads
    parity=[]
    # Both comparison views reference exactly the same immutable data and order.
    view={**manifest,'cases':[{**r,'artifact_directory':str(Path(r.get('artifact_directory',dataset)).resolve())} for r in manifest['cases']]}
    view.pop('id',None);view['id']=digest_json(view)
    for name in ('control','failure'):save(output/'views'/name/'dataset.json',view)
    for name,mode in (('control','floor'),('global_cost','global'),('failure','per_operation')):
        for seed,parent in enumerate(parents):
            if time.monotonic()-started>=seconds:return {'status':'checkpointed'}
            p,m=M.load(parent)
            if m['width']!=0 or m['trained_catalogue']!='v3':raise ValueError('fixed v3 linear reference required')
            frozen=apply_cost(p,estimate,mode=mode)
            x=np.stack([r['x'] for r in train[:64]])
            np.testing.assert_array_equal(M.forward(p,x)[:,[0,2]],M.forward(frozen,x)[:,[0,2]])
            native=np.asarray(kernel.ws._core.neural.controller_predict_typed(0,frozen['input.w'].ravel().tolist(),
                frozen['input.b'].tolist(),[],[],413,*[frozen['policy.'+k].ravel().tolist() for k in ('op','inner','coeff')],x.tolist()),np.float32)
            expected=M.forward(frozen,x);np.testing.assert_allclose(native,expected,atol=1e-5,rtol=1e-4)
            target=output/name/'models/fit'/f'seed-{seed}'/'best'
            M.save(target,frozen,width=0,training={'configuration':{'frozen_policy_cost_control':mode,'fitting_split':'train'},
                'parent_checkpoint_id':m['id'],'train_estimate_sha256':sha(output/'train-estimate.json'),'source_sha256':sha(__file__)})
            parity.append({'arm':name,'seed':seed,'max_abs':float(np.max(np.abs(native-expected))),
                           'benefit_and_stop_bit_identical':True})
    held,held_excluded=observations(dataset,manifest,'validation')
    if not held:raise ValueError('held calibration observations missing')
    x=np.stack([r['x'] for r in held]);calibration={}
    for name in ('control','global_cost','failure'):
        p,_=M.load(output/name/'models/fit/seed-0/best')
        calibration[name]=metrics(held,M.forward(p,x)[:,1])
    result={'schema':VERSION,'status':'complete','identity':identity,'estimate_sha256':sha(output/'train-estimate.json'),
            'train_rows':len(train),'validation_rows':len(held),'train_exclusions':excluded,'validation_exclusions':held_excluded,
            'target':'fresh-native-session selected-action timer; not admission or cold shared-kernel time',
            'censoring':'lower bounds; never treated as completed exact times','validation_calibration':calibration,
            'numpy_native_parity':parity,'three_distinct_policy_seeds':True,'cost_estimator_repeated_not_independently_fitted':True,
            'new_policy_training':False,'frozen_test_opened':False,'production_promoted':False}
    save(output/'report.json',result);return result
